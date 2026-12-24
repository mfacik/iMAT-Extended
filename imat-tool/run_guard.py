"""Process safety for analysis runs (standard library only).

- Worker subprocesses die with their parent: Linux PR_SET_PDEATHSIG(SIGTERM), plus an
  atexit / SIGTERM handler in the parent that terminates every registered worker.
- One analysis at a time per results folder: an OS file lock in <results_root>/.imat_run.lock.
  The OS releases it when the holder dies, so stale lock files are reused, never trusted.
"""
from __future__ import annotations

import atexit
import os
import signal
import socket
import subprocess
import sys
import threading
from pathlib import Path

LOCK_NAME = ".imat_run.lock"
_WIN_LOCK_OFFSET = 1 << 30  # byte locked on Windows (msvcrt); keeps the pid text readable by others
HOST = socket.gethostname()

_workers: set[subprocess.Popen] = set()
_workers_lock = threading.Lock()
_handlers_installed = False


# --------------------------------------------------------------------------- workers

def _set_parent_death_signal() -> None:  # runs in the child between fork and exec
    try:
        import ctypes
        libc = ctypes.CDLL(None, use_errno=True)
        libc.prctl(1, signal.SIGTERM, 0, 0, 0)  # PR_SET_PDEATHSIG = 1
    except Exception:  # noqa: BLE001 - best effort only
        pass


def worker_preexec():
    """preexec_fn for worker Popen calls: Linux only, otherwise None.

    Windows: called before every worker Popen, so the kill-on-close Job Object is guaranteed
    to exist before the child is created (children inherit the job)."""
    attach_kill_on_close_job()
    return _set_parent_death_signal if sys.platform.startswith("linux") else None


_job_handle = None


def attach_kill_on_close_job() -> bool:
    """Windows: put this process in a Job Object that kills every member (this process and all
    children, incl. workers) when the last handle closes, i.e. when this process dies for any reason.
    Replaces PR_SET_PDEATHSIG. Returns True when the job is active."""
    global _job_handle
    if os.name != "nt":
        return False
    if _job_handle:
        return True
    try:
        import ctypes
        from ctypes import wintypes

        class BasicLimits(ctypes.Structure):
            _fields_ = [("PerProcessUserTimeLimit", ctypes.c_int64), ("PerJobUserTimeLimit", ctypes.c_int64),
                        ("LimitFlags", wintypes.DWORD), ("MinimumWorkingSetSize", ctypes.c_size_t),
                        ("MaximumWorkingSetSize", ctypes.c_size_t), ("ActiveProcessLimit", wintypes.DWORD),
                        ("Affinity", ctypes.c_size_t), ("PriorityClass", wintypes.DWORD),
                        ("SchedulingClass", wintypes.DWORD)]

        class IoCounters(ctypes.Structure):
            _fields_ = [(name, ctypes.c_uint64) for name in
                        ("ReadOps", "WriteOps", "OtherOps", "ReadBytes", "WriteBytes", "OtherBytes")]

        class ExtendedLimits(ctypes.Structure):
            _fields_ = [("BasicLimitInformation", BasicLimits), ("IoInfo", IoCounters),
                        ("ProcessMemoryLimit", ctypes.c_size_t), ("JobMemoryLimit", ctypes.c_size_t),
                        ("PeakProcessMemoryUsed", ctypes.c_size_t), ("PeakJobMemoryUsed", ctypes.c_size_t)]

        kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
        kernel32.CreateJobObjectW.restype = wintypes.HANDLE
        kernel32.CreateJobObjectW.argtypes = [wintypes.LPVOID, wintypes.LPCWSTR]
        kernel32.SetInformationJobObject.argtypes = [wintypes.HANDLE, ctypes.c_int, wintypes.LPVOID, wintypes.DWORD]
        kernel32.AssignProcessToJobObject.argtypes = [wintypes.HANDLE, wintypes.HANDLE]
        kernel32.GetCurrentProcess.restype = wintypes.HANDLE
        job = kernel32.CreateJobObjectW(None, None)
        if not job:
            return False
        limits = ExtendedLimits()
        limits.BasicLimitInformation.LimitFlags = 0x2000  # JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE
        if not kernel32.SetInformationJobObject(job, 9, ctypes.byref(limits), ctypes.sizeof(limits)):
            return False
        if not kernel32.AssignProcessToJobObject(job, kernel32.GetCurrentProcess()):
            return False
        _job_handle = job  # never closed: the OS closes it when this process exits
        return True
    except Exception:  # noqa: BLE001 - best effort only
        return False


def _kill_tree(process: subprocess.Popen) -> None:
    """Windows: end the worker and everything it started (venv python.exe is a launcher process)."""
    try:
        subprocess.run(["taskkill", "/PID", str(process.pid), "/T", "/F"], stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL, timeout=30)
    except (OSError, subprocess.SubprocessError):
        pass


def terminate_workers(timeout: float = 15.0) -> None:
    """Terminate (then kill) every registered worker that is still running."""
    with _workers_lock:
        processes = list(_workers)
    for process in processes:
        if process.poll() is None:
            try:
                if os.name == "nt":
                    _kill_tree(process)
                else:
                    process.terminate()
            except OSError:
                pass
    for process in processes:
        try:
            process.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            process.kill()
            process.wait()
        except OSError:
            pass
        unregister_worker(process)


def _on_sigterm(signum, frame) -> None:
    terminate_workers(timeout=5.0)
    signal.signal(signal.SIGTERM, signal.SIG_DFL)
    os.kill(os.getpid(), signal.SIGTERM)


def _install_handlers() -> None:
    global _handlers_installed
    if _handlers_installed:
        return
    _handlers_installed = True
    attach_kill_on_close_job()
    atexit.register(terminate_workers, 5.0)
    if threading.current_thread() is threading.main_thread() and hasattr(signal, "SIGTERM"):
        try:
            if signal.getsignal(signal.SIGTERM) in (signal.SIG_DFL, None):
                signal.signal(signal.SIGTERM, _on_sigterm)
        except (ValueError, OSError):
            pass


def register_worker(process: subprocess.Popen) -> None:
    _install_handlers()
    with _workers_lock:
        _workers.add(process)


def unregister_worker(process: subprocess.Popen) -> None:
    with _workers_lock:
        _workers.discard(process)


# --------------------------------------------------------------------------- liveness

def pid_alive(pid: int | None) -> bool | None:
    """True/False when it can be told, None when unknown (e.g. no API on this OS)."""
    if not pid or pid <= 0:
        return False
    if os.name == "nt":
        try:
            import ctypes
            handle = ctypes.windll.kernel32.OpenProcess(0x1000, False, int(pid))  # QUERY_LIMITED_INFORMATION
            if not handle:
                return False
            code = ctypes.c_ulong()
            ctypes.windll.kernel32.GetExitCodeProcess(handle, ctypes.byref(code))
            ctypes.windll.kernel32.CloseHandle(handle)
            return code.value == 259  # STILL_ACTIVE
        except Exception:  # noqa: BLE001
            return None
    try:
        os.kill(int(pid), 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    except OSError:
        return None
    try:  # a zombie child of ours is not "alive"
        state = Path(f"/proc/{int(pid)}/stat").read_text().rsplit(")", 1)[1].split()[0]
        return state != "Z"
    except (OSError, IndexError):
        return True


# --------------------------------------------------------------------------- lock

class LockHeld(RuntimeError):
    def __init__(self, pid: int | None):
        super().__init__(f"lock held by pid {pid}")
        self.pid = pid


def _read_owner(path: Path) -> int | None:
    try:
        return int(path.read_text(encoding="utf-8").split()[0])
    except (OSError, ValueError, IndexError):
        return None


class ResultsLock:
    """Exclusive, non-blocking lock for one results folder (context manager)."""

    def __init__(self, results_root: Path):
        self.path = Path(results_root) / LOCK_NAME
        self._handle = None

    def acquire(self) -> "ResultsLock":
        """Take the lock. The owner deletes the file on release, so after locking we check that
        the path still names the file we locked (another owner may have just released and
        removed it); if not, we retry on the new file."""
        self.path.parent.mkdir(parents=True, exist_ok=True)
        for _ in range(20):
            if self._try_acquire():
                return self
        raise LockHeld(_read_owner(self.path))

    def _same_file(self, handle) -> bool:
        try:
            current = os.stat(self.path)
        except FileNotFoundError:
            return False
        opened = os.fstat(handle.fileno())
        return (current.st_dev, current.st_ino) == (opened.st_dev, opened.st_ino)

    def _try_acquire(self) -> bool:
        handle = open(self.path, "a+", encoding="utf-8")
        try:
            if os.name == "nt":
                import msvcrt
                handle.seek(_WIN_LOCK_OFFSET)  # Windows locks are mandatory: lock a byte past the text
                msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except ImportError:
            handle.close()
            self._acquire_by_pid_file()
            return True
        except OSError as exc:
            handle.close()
            raise LockHeld(_read_owner(self.path)) from exc
        if os.name != "nt" and not self._same_file(handle):
            handle.close()  # the file we locked was released and removed meanwhile; retry
            return False
        handle.seek(0)
        handle.truncate()
        handle.write(f"{os.getpid()} {HOST}\n")
        handle.flush()
        self._handle = handle
        return True

    def _acquire_by_pid_file(self) -> None:
        """Fallback without OS locks: pid file; a dead owner's file is removed."""
        for _ in range(2):
            try:
                descriptor = os.open(self.path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
            except FileExistsError:
                owner = _read_owner(self.path)
                if pid_alive(owner) is False:
                    self.path.unlink(missing_ok=True)
                    continue
                raise LockHeld(owner) from None
            with os.fdopen(descriptor, "w", encoding="utf-8") as stream:
                stream.write(f"{os.getpid()} {HOST}\n")
            self._handle = "pidfile"
            return
        raise LockHeld(_read_owner(self.path))

    def release(self) -> None:
        if self._handle is None:
            return
        if self._handle == "pidfile":
            self.path.unlink(missing_ok=True)
        elif os.name == "nt":
            try:
                import msvcrt
                self._handle.seek(_WIN_LOCK_OFFSET)
                msvcrt.locking(self._handle.fileno(), msvcrt.LK_UNLCK, 1)
            except OSError:
                pass
            self._handle.close()
            try:  # best effort: another process may already have it open
                self.path.unlink(missing_ok=True)
            except OSError:
                pass
        else:
            # Remove the file while still holding the lock (only if it is still ours), then unlock;
            # a waiter that locked the old file notices the path changed and retries.
            try:
                if self._same_file(self._handle):
                    self.path.unlink()
            except OSError:
                pass
            try:
                import fcntl
                fcntl.flock(self._handle.fileno(), fcntl.LOCK_UN)
            except OSError:
                pass
            self._handle.close()
        self._handle = None

    def __enter__(self) -> "ResultsLock":
        return self.acquire()

    def __exit__(self, *exc) -> None:
        self.release()
