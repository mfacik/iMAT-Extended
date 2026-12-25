"""Best-effort process RSS and CPU sampling without changing solver packages."""
import os
from pathlib import Path

def sample(pid):
    try:
        import psutil
        p=psutil.Process(pid);t=p.cpu_times()
        return int(p.memory_info().rss),float(t.user+t.system)
    except ImportError:pass
    except Exception:return None,None
    try:
        if os.name=="nt":
            import ctypes as c
            from ctypes import wintypes as w
            class Counters(c.Structure):
                _fields_=[("cb",w.DWORD),("PageFaultCount",w.DWORD),("PeakWorkingSetSize",c.c_size_t),("WorkingSetSize",c.c_size_t),
                ("QuotaPeakPagedPoolUsage",c.c_size_t),("QuotaPagedPoolUsage",c.c_size_t),("QuotaPeakNonPagedPoolUsage",c.c_size_t),
                ("QuotaNonPagedPoolUsage",c.c_size_t),("PagefileUsage",c.c_size_t),("PeakPagefileUsage",c.c_size_t)]
            k=c.WinDLL("kernel32",use_last_error=True);p=c.WinDLL("psapi",use_last_error=True)
            k.OpenProcess.argtypes=[w.DWORD,w.BOOL,w.DWORD];k.OpenProcess.restype=w.HANDLE
            k.CloseHandle.argtypes=[w.HANDLE];k.CloseHandle.restype=w.BOOL
            k.GetProcessTimes.argtypes=[w.HANDLE]+[c.POINTER(w.FILETIME)]*4;k.GetProcessTimes.restype=w.BOOL
            p.GetProcessMemoryInfo.argtypes=[w.HANDLE,c.POINTER(Counters),w.DWORD];p.GetProcessMemoryInfo.restype=w.BOOL
            h=k.OpenProcess(0x0400|0x0010,False,pid)
            if not h:return None,None
            try:
                mem=Counters();mem.cb=c.sizeof(mem)
                rss=int(mem.WorkingSetSize) if p.GetProcessMemoryInfo(h,c.byref(mem),mem.cb) else None
                a,b,sys,user=(w.FILETIME() for _ in range(4))
                def num(x):return (int(x.dwHighDateTime)<<32)|int(x.dwLowDateTime)
                cpu=(num(sys)+num(user))/1e7 if k.GetProcessTimes(h,c.byref(a),c.byref(b),c.byref(sys),c.byref(user)) else None
                return rss,cpu
            finally:k.CloseHandle(h)
        proc=Path("/proc")/str(pid)
        s=(proc/"stat").read_text().rsplit(")",1)[1].split()
        cpu=(int(s[11])+int(s[12]))/os.sysconf("SC_CLK_TCK")
        rss=int(s[21])*os.sysconf("SC_PAGE_SIZE")
        return rss,cpu
    except (OSError,ValueError,IndexError,AttributeError):return None,None
