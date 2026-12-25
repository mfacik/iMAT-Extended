"""Adaptive, bounded sample dispatch; standard library only (Windows/Linux)."""
from __future__ import annotations

import ctypes
import os
from solver_support import MULTI_THREAD_SOLVERS
import queue
import subprocess
import threading
import time
from collections import deque
from dataclasses import dataclass
from pathlib import Path

GIB = 1024 ** 3


@dataclass(frozen=True)
class Resources:
    total: int | None
    available: int | None
    cpu: float | None


class ResourceProbe:
    def __init__(self):
        self.previous = None

    def read(self) -> Resources:
        total = available = None
        ticks = None
        try:
            if os.name == "nt":
                class MemoryStatus(ctypes.Structure):
                    _fields_ = [("length", ctypes.c_uint32), ("load", ctypes.c_uint32)] + [
                        (name, ctypes.c_uint64) for name in (
                            "total", "available", "total_commit", "available_commit",
                            "total_virtual", "available_virtual", "extended")]
                status = MemoryStatus()
                status.length = ctypes.sizeof(status)
                if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status)):
                    total = int(status.total)
                    available = min(int(status.available), int(status.available_commit))
                idle, kernel, user = ctypes.c_uint64(), ctypes.c_uint64(), ctypes.c_uint64()
                if ctypes.windll.kernel32.GetSystemTimes(ctypes.byref(idle), ctypes.byref(kernel), ctypes.byref(user)):
                    ticks = (idle.value, kernel.value + user.value)
            elif Path("/proc/meminfo").exists():
                info = {}
                for line in Path("/proc/meminfo").read_text().splitlines():
                    if line.startswith(("MemAvailable:", "MemTotal:")):
                        key, value, *_ = line.split()
                        info[key] = int(value) * 1024
                total, available = info.get("MemTotal:"), info.get("MemAvailable:")
                # Respect a finite cgroup v2 memory ceiling when present.
                try:
                    limit = int(Path("/sys/fs/cgroup/memory.max").read_text())
                    used = int(Path("/sys/fs/cgroup/memory.current").read_text())
                    total = min(total, limit) if total is not None else limit
                    available = min(available, max(0, limit-used)) if available is not None else max(0, limit-used)
                except (OSError, ValueError):
                    pass
                fields = [int(x) for x in Path("/proc/stat").read_text().splitlines()[0].split()[1:9]]
                ticks = (fields[3] + fields[4], sum(fields))
        except (OSError, ValueError, AttributeError, IndexError):
            pass
        cpu = None
        if ticks is not None:
            if self.previous is not None:
                idle_delta, total_delta = (a-b for a,b in zip(ticks, self.previous))
                if total_delta > 0:
                    cpu = max(0., min(100., 100. * (1-idle_delta/total_delta)))
            self.previous = ticks
        return Resources(total, available, cpu)


def cpu_slots():
    try:
        count = len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        count = os.cpu_count() or 1
    try:
        quota, period = Path("/sys/fs/cgroup/cpu.max").read_text().split()
        if quota != "max":
            count = min(count, max(1, int(quota)//int(period)))
    except (OSError, ValueError):
        pass
    return max(1, count - 1)  # leave one logical CPU for OS/UI where possible


@dataclass(frozen=True)
class Policy:
    max_workers: int
    threads: int
    estimated_bytes: int
    reserve_bytes: int
    cpu_target: float

    def can_add(self, state: Resources, pending_growth: int = 0) -> bool:
        return (state.available is not None
                and state.available >= self.reserve_bytes + self.estimated_bytes + pending_growth
                and (state.cpu is None or state.cpu < self.cpu_target))


def make_policy(tasks, requested, solver, state, slots=None):
    slots = cpu_slots() if slots is None else max(1, slots)
    cap = min(tasks, slots, requested if requested is not None else slots)
    default_estimate = 0.25 if solver == "MOCK" else (12 if os.environ.get("IMAT_MATRIX_STORAGE", "sparse").strip().lower() == "dense" else 4)
    estimate_gib = float(os.environ.get("IMAT_WORKER_RAM_GIB", default_estimate))
    if not 0.25 <= estimate_gib <= 1024:
        raise ValueError("IMAT_WORKER_RAM_GIB must be between 0.25 and 1024")
    estimate = int(estimate_gib * GIB)
    reserve = max(2 * GIB, int((state.total or 0) * 0.10))
    target = float(os.environ.get("IMAT_CPU_TARGET", "90"))
    if not 20 <= target <= 100:
        raise ValueError("IMAT_CPU_TARGET must be between 20 and 100")
    if state.available is None:
        cap = 1
    threads = 1
    if solver in MULTI_THREAD_SOLVERS:
        # Divide the CPU between the initially memory-feasible workers; do not
        # change solver thread counts mid-run or oversubscribe the CPU budget.
        feasible = max(1, (max(0, (state.available or 0)-reserve))//estimate)
        cap = min(cap, feasible)
        threads = max(1, slots//max(1, cap))
    return Policy(max(1, cap), threads, estimate, reserve, target)


def live_policy(tasks, solver, state, settings, slots):
    """Caps new work only; current optimizations keep their original threads."""
    cap = min(tasks, slots, settings.workers or slots)
    if state.available is None:
        cap = 1
    threads = 1
    if solver in MULTI_THREAD_SOLVERS:
        threads = min(slots, settings.threads or max(1, slots // cap))
    return Policy(max(1, cap), threads, int(settings.estimate_gib * GIB),
                  int(settings.reserve_gib * GIB), settings.cpu_target)


def worker_memory(pid):
    """Conservative currently resident bytes for an existing worker, or zero if unknown."""
    try:
        if os.name == "nt":
            from ctypes import wintypes
            class Counters(ctypes.Structure):
                _fields_ = [("cb", wintypes.DWORD), ("faults", wintypes.DWORD)] + [
                    (name, ctypes.c_size_t) for name in (
                        "peak_ws", "ws", "peak_paged", "paged", "peak_nonpaged", "nonpaged",
                        "pagefile", "peak_pagefile", "private")]
            kernel = ctypes.WinDLL("kernel32", use_last_error=True)
            kernel.OpenProcess.argtypes = (wintypes.DWORD, wintypes.BOOL, wintypes.DWORD)
            kernel.OpenProcess.restype = wintypes.HANDLE
            kernel.CloseHandle.argtypes = (wintypes.HANDLE,)
            handle = kernel.OpenProcess(0x0410, False, pid)  # QUERY_INFORMATION | VM_READ
            if not handle:
                return 0
            try:
                counters = Counters()
                counters.cb = ctypes.sizeof(counters)
                psapi = ctypes.WinDLL("psapi", use_last_error=True)
                psapi.GetProcessMemoryInfo.argtypes = (wintypes.HANDLE, ctypes.POINTER(Counters), wintypes.DWORD)
                if psapi.GetProcessMemoryInfo(handle, ctypes.byref(counters), counters.cb):
                    return min(counters.ws, counters.private)
            finally:
                kernel.CloseHandle(handle)
        else:
            for line in Path(f"/proc/{pid}/status").read_text().splitlines():
                if line.startswith("VmRSS:"):
                    return int(line.split()[1])*1024
    except (OSError, AttributeError, ValueError, IndexError):
        pass
    return 0


def _describe(state):
    cpu = "unknown" if state.cpu is None else f"{state.cpu:.0f}%"
    memory = "unknown" if state.available is None else f"{state.available/GIB:.2f} GiB"
    return f"system CPU {cpu}; available RAM/commit {memory}"


@dataclass(frozen=True)
class PoolResult:
    peak_workers: int
    policy: Policy


@dataclass
class Slot:
    process: subprocess.Popen
    ready: bool = False
    task: int | None = None
    closing: bool = False
    assigned_at: float = 0.0
    threads: int = 1
    failure: str = ""


def run_pool(task_count, command, *, solver, requested, cwd, ctx,
             register, unregister, preexec, probe=None, slots=None,
             launch_interval=2.0, report_interval=30.0):
    """Parent sends each task once; real dense solvers recycle after DONE."""
    # A full dense TROPPO build can temporarily allocate multiple GiB. Native
    # solver and Python allocations may remain committed after a solve even
    # if the Python objects become unreachable. Exiting the process releases
    # its resources before the following sample. MOCK keeps its light workers.
    recycle_per_sample = solver.upper() != "MOCK"
    if task_count < 1:
        raise ValueError("No samples to dispatch")
    probe = probe or ResourceProbe()
    state = probe.read()
    slots = cpu_slots() if slots is None else max(1, slots)
    policy = make_policy(task_count, requested, solver, state, slots)
    pause_request = getattr(ctx, "pause_requested", None)
    pause_ack = getattr(ctx, "pause_ack", None)
    control = getattr(ctx, "live_resources", None)
    applied = control.get() if control is not None else None
    if applied is not None:
        policy = live_policy(task_count, solver, state, applied, slots)
    pending = deque(range(task_count))
    active: dict[int, Slot] = {}
    events = queue.Queue()
    done = set()
    serial = peak = 0
    next_start = 0.0
    next_report = time.monotonic()
    next_probe = 0.0
    waiting_memory = False
    ctx.log(f"Adaptive resources: max {policy.max_workers} workers; {policy.threads} solver thread(s)/worker; "
            f"estimated {policy.estimated_bytes/GIB:g} GiB/worker; reserve {policy.reserve_bytes/GIB:g} GiB; "
            f"CPU target {policy.cpu_target:g}%; {_describe(state)}")
    if state.available is not None and state.available < policy.reserve_bytes + policy.estimated_bytes:
        ctx.log("Resource headroom is low. " + ("Waiting for sufficient memory; change Advanced settings or free RAM."
                if control is not None and solver != "MOCK" else
                "Starting only one worker initially. A single solve can still exceed available RAM."))
    ctx.report("imat", 0, task_count)

    def forward(stream, number):
        try:
            for line in stream:
                events.put((number, line.rstrip("\r\n")))
        finally:
            stream.close()
            events.put((number, None))

    def launch():
        nonlocal serial, peak, next_start
        serial += 1
        env = os.environ.copy()
        # Restrict numerical library thread pools in each worker, not the parent.
        for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
            env[var] = "1"
        env["IMAT_SOLVER_THREADS"] = str(policy.threads)
        process = subprocess.Popen(command(serial), cwd=cwd, env=env, stdin=subprocess.PIPE,
                                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                   bufsize=1, preexec_fn=preexec())
        active[serial] = Slot(process, threads=policy.threads)
        register(process)
        threading.Thread(target=forward, args=(process.stdout, serial), daemon=True).start()
        peak = max(peak, len(active))
        next_start = time.monotonic() + launch_interval
        ctx.log(f"Starting {len(active)} concurrent worker(s); worker {serial} PID {process.pid}")

    def close(slot):
        if not slot.closing:
            slot.closing = True
            slot.process.stdin.close()

    try:
        while pending or active:
            ctx.check_cancel()
            now = time.monotonic()
            if now >= next_probe:
                state = probe.read()
                next_probe = now + 1.0
            if control is not None:
                settings = control.get()
                if settings is not None and settings != applied:
                    applied = settings
                    policy = live_policy(task_count, solver, state, settings, slots)
                    ctx.log(f"Live resource settings applied: max {policy.max_workers} worker(s); "
                            f"{policy.threads} threads per NEW worker; reserve {policy.reserve_bytes/GIB:g} GiB; "
                            f"estimate {policy.estimated_bytes/GIB:g} GiB; CPU target {policy.cpu_target:g}%. "
                            "Active solves are not interrupted.")
                    waiting_memory = False
            pausing = bool(pause_request is not None and pause_request.is_set())
            if pause_ack is not None:
                if pausing and pending and not active:
                    if not pause_ack.is_set():
                        ctx.log("Paused at sample boundaries. Completed checkpoints retained; resume to continue.")
                    pause_ack.set()
                else:
                    pause_ack.clear()
            for slot in list(active.values()):
                if slot.ready and slot.task is None and not slot.closing:
                    if pausing or not pending or sum(not s.closing for s in active.values()) > policy.max_workers:
                        close(slot)
                    else:
                        # Loaded worker can proceed without spawning another model.
                        # If resources are under pressure, wait until active solves finish.
                        busy_elsewhere = any(s.task is not None for s in active.values())
                        if busy_elsewhere and state.available is not None and state.available < policy.reserve_bytes:
                            continue
                        task = pending.popleft()
                        slot.task = task
                        slot.assigned_at = now
                        slot.process.stdin.write(str(task) + "\n")
                        slot.process.stdin.flush()
            starting = sum(not s.ready for s in active.values())
            busy = sum(s.task is not None for s in active.values())
            idle = sum(s.ready and s.task is None and not s.closing for s in active.values())
            if pausing:
                pass  # Existing solves finish; no new tasks or workers are dispatched.
            elif pending and not active:
                insufficient = (control is not None and solver != "MOCK" and state.available is not None
                                and state.available < policy.reserve_bytes + policy.estimated_bytes)
                if insufficient:
                    if not waiting_memory:
                        ctx.log(f"Waiting for RAM: need {((policy.reserve_bytes+policy.estimated_bytes)/GIB):g} GiB "
                                f"estimated headroom; {_describe(state)}. Free memory, adjust Advanced settings, or cancel.")
                        waiting_memory = True
                else:
                    waiting_memory = False
                    launch()  # Unknown memory: allow only a single worker.
            elif (pending and not starting and not idle and len(active) < policy.max_workers
                  and sum(s.threads for s in active.values()) + policy.threads <= slots
                  and not any(s.closing for s in active.values())
                  and now >= next_start and policy.can_add(state, sum(
                      max(0, policy.estimated_bytes-worker_memory(s.process.pid)) for s in active.values()))):
                launch()
            if now >= next_report:
                durations = ", ".join(f"{i}:{int(now-s.assigned_at)}s" for i,s in active.items() if s.task is not None)
                ctx.log(f"Resources: {len(done)}/{task_count} completed; {busy} solving, {len(pending)} queued; "
                        f"{_describe(state)}" + (f"; worker elapsed {durations}" if durations else ""))
                next_report = now + report_interval
            if not active:
                time.sleep(.2)
                continue
            try:
                number, line = events.get(timeout=0.2)
            except queue.Empty:
                continue
            slot = active[number]
            if line is None:
                code = slot.process.wait()
                if not slot.process.stdin.closed:
                    slot.process.stdin.close()
                unregister(slot.process)
                del active[number]
                if code != 0 or not slot.closing or slot.task is not None:
                    if slot.failure:
                        raise RuntimeError(f"iMAT worker {number} exited unexpectedly (code {code}): "
                                           f"{slot.failure}. Finished checkpoints retained.")
                    raise RuntimeError(f"iMAT worker {number} exited unexpectedly (code {code}); finished checkpoints retained.")
            elif line == "IMAT_POOL_READY":
                if slot.ready:
                    raise RuntimeError(f"Duplicate READY from worker {number}")
                slot.ready = True
                ctx.log(f"Worker {number}: model loaded; ready")
            elif line.startswith("IMAT_POOL_DONE "):
                task = int(line.split()[1])
                if task != slot.task or task in done:
                    raise RuntimeError(f"Unexpected task completion from worker {number}: {task}")
                done.add(task)
                slot.task = None
                ctx.report("imat", len(done), task_count)
                if recycle_per_sample:
                    # DONE is emitted only after the checkpoint and shard files
                    # are written. Close stdin and let the worker exit cleanly.
                    # The parent will wait/reap it before spawning a replacement.
                    close(slot)
                    ctx.log(f"Worker {number}: sample completed; recycling process to release dense MILP memory.")
            else:
                if "MemoryError" in line or "Unable to allocate" in line or "Out of memory" in line:
                    slot.failure = "insufficient RAM/commit during MILP construction or solving: " + line.strip()[:500]
                ctx.log(f"[worker {number}] {line}")
        if len(done) != task_count:
            raise RuntimeError("Incomplete adaptive worker results")
        return PoolResult(peak, policy)
    finally:
        if pause_ack is not None:
            pause_ack.clear()
        for slot in active.values():
            if slot.process.poll() is None:
                slot.process.terminate()
        for slot in active.values():
            try:
                slot.process.wait(timeout=5)
            except subprocess.TimeoutExpired:
                slot.process.kill()
                slot.process.wait()
            finally:
                try:
                    if not slot.process.stdin.closed:
                        slot.process.stdin.close()
                except OSError:
                    pass
                if not slot.process.stdout.closed:
                    slot.process.stdout.close()
                unregister(slot.process)
