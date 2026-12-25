import threading
import time
import sys
import unittest
from pathlib import Path
from resource_manager import run_pool,GIB
from test_resource_manager import Context,Probe,FAKE_WORKER

class PauseTests(unittest.TestCase):
    def test_pause_resume_no_dispatch(self):
        ctx=Context(cancel_after=15);ctx.pause_requested=threading.Event();ctx.pause_ack=threading.Event()
        original=ctx.report
        def report(stage,done,total):
            original(stage,done,total)
            if done==1:ctx.pause_requested.set()
        ctx.report=report
        processes=[];active=set();errors=[]
        def register(p):processes.append(p);active.add(p)
        def run():
            try:
                run_pool(3,lambda i:[sys.executable,"-u","-c",FAKE_WORKER],solver="SCIP",requested=1,cwd=Path.cwd(),ctx=ctx,register=register,unregister=active.discard,preexec=lambda:None,probe=Probe(50*GIB),slots=1,launch_interval=.01,report_interval=.1)
            except BaseException as exc:errors.append(exc)
        thread=threading.Thread(target=run,daemon=True);thread.start()
        try:
            self.assertTrue(ctx.pause_ack.wait(6),ctx.logs)
            self.assertEqual(len(processes),1)
            time.sleep(.35)
            self.assertEqual(len(processes),1)
            self.assertEqual([n for _,n,_ in ctx.progress],[0,1])
        finally:
            ctx.pause_requested.clear();thread.join(10)
        self.assertFalse(thread.is_alive());self.assertFalse(errors);self.assertFalse(active)
        self.assertEqual([n for _,n,_ in ctx.progress],[0,1,2,3])
        self.assertFalse(ctx.pause_ack.is_set())
    def test_cancel_while_paused_before_start(self):
        ctx=Context(cancel_after=.6);ctx.pause_requested=threading.Event();ctx.pause_ack=threading.Event();ctx.pause_requested.set()
        with self.assertRaises(InterruptedError):
            run_pool(2,lambda i:self.fail("unexpected dispatch"),solver="SCIP",requested=1,cwd=Path.cwd(),ctx=ctx,register=lambda p:None,unregister=lambda p:None,preexec=lambda:None,probe=Probe(50*GIB),slots=1,launch_interval=.01,report_interval=.1)
        self.assertFalse(ctx.pause_ack.is_set())
