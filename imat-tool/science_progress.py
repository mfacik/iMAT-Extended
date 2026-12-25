"""Thread-safe scientific operation status and bounded local diagnostics."""
from __future__ import annotations
from pathlib import Path
import threading,time,traceback,zipfile,json,re
from science_solver_recovery import attach,detach,_tracker

class Tracker:
    def __init__(self):
        self.start=time.monotonic();self.lock=threading.RLock();self.path=None
        self.events=[];self.done=0;self.total=0;self.finished=False;self.failed=False
    def event(self,text):
        with self.lock:
            line=f"{time.monotonic()-self.start:7.1f}s | {text}"
            self.events.append(line);self.events=self.events[-300:]
            if self.path:
                with (self.path/"progress.log").open("a",encoding="utf-8") as f:f.write(line+"\n")
    def bind(self,path):
        with self.lock:
            if self.path==Path(path):return
            self.path=Path(path)
            if self.events:
                with (self.path/"progress.log").open("a",encoding="utf-8") as f:f.write("\n".join(self.events)+"\n")
    def progress(self,label,done,total):
        with self.lock:self.done=int(done);self.total=int(total)
        self.event(str(label))
    def snapshot(self):
        with self.lock:
            path=self.path;events=self.events[-60:];done=self.done;total=self.total
        if path:
            try:
                logs=sorted(path.rglob("worker.log"),key=lambda p:p.stat().st_mtime,reverse=True)[:2]
                for log in logs:
                    with log.open("rb") as f:
                        f.seek(max(0,log.stat().st_size-8192));lines=f.read().decode("utf-8",errors="replace").splitlines()
                    events.extend([f"[{log.parent.name}] "+line for line in lines[-35:]])
                    for line in reversed(lines):
                        match=re.match(r"\[IMAT_PROGRESS\] (\d+)/(\d+) ",line)
                        if match and not total:
                            done,total=map(int,match.groups());break
            except OSError:pass
        return {"elapsed":int(time.monotonic()-self.start),"events":events,"done":done,"total":total,"path":path}
    def diagnostics(self):
        if not self.path:return None
        target=self.path/"local_diagnostics.zip"
        with zipfile.ZipFile(target,"w",zipfile.ZIP_DEFLATED) as z:
            for p in self.path.rglob("*"):
                if p.is_file() and p.name in {"progress.log","worker.log","execution_status.json","operation_error.json","result.json"}:
                    # Limit raw logs to 2 MiB, retain most recent output.
                    with p.open("rb") as f:
                        f.seek(max(0,p.stat().st_size-2*1024**2));data=f.read()
                    z.writestr(p.relative_to(self.path).as_posix(),data)
        return target

def tracked(tracker,fn,*args):
    token=attach(tracker)
    try:
        tracker.event("Preparing scientific operation")
        value=fn(*args)
        tracker.event("Worker/operation returned; review solver status before interpreting results")
        return value
    except Exception as exc:
        tracker.failed=True
        tracker.event(f"Operation stopped: {exc}")
        if tracker.path:
            (tracker.path/"operation_error.json").write_text(json.dumps({"status":"failed","error":str(exc),"traceback":traceback.format_exc()},indent=2),encoding="utf-8")
        raise
    finally:
        tracker.finished=True
        detach(token)

def bind_current(path):
    tracker=_tracker.get()
    if tracker:tracker.bind(path)
