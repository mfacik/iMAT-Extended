"""Portable scheduler tests; no solver or biological data dependency."""
from pathlib import Path
import os
import sys
import time
import unittest
from unittest.mock import patch
from resource_manager import GIB, Resources, ResourceProbe, make_policy, run_pool

FAKE_WORKER = """
import sys,time
print("IMAT_POOL_READY",flush=True)
for line in sys.stdin:
    sample=int(line)
    time.sleep(.30 if sample%2==0 else .40)
    print(f"IMAT_POOL_DONE {sample}",flush=True)
"""
FAIL_WORKER = """
import sys
print("IMAT_POOL_READY",flush=True)
next(sys.stdin)
sys.exit(7)
"""

class Probe:
    def __init__(self, available, cpu=10):
        self.available=available
        self.cpu=cpu
    def read(self):
        return Resources(64*GIB,self.available,self.cpu)

class Context:
    def __init__(self,cancel_after=None):
        self.progress=[]
        self.logs=[]
        self.cancel_after=cancel_after
        self.begin=time.monotonic()
    def log(self,line): self.logs.append(line)
    def report(self,stage,done,total): self.progress.append((stage,done,total))
    def check_cancel(self):
        if self.cancel_after is not None and time.monotonic()-self.begin>self.cancel_after:
            raise InterruptedError("cancel test")

class Tests(unittest.TestCase):
    def pool(self, n, requested, probe, context=None, worker=FAKE_WORKER, solver="GLPK"):
        ctx=context or Context()
        processes=set()
        all_processes=[]
        def register(p):
            processes.add(p); all_processes.append(p)
        try:
            result=run_pool(n,lambda i:[sys.executable,"-u","-c",worker],
                          solver=solver,requested=requested,cwd=Path.cwd(),ctx=ctx,
                          register=register,unregister=processes.discard,preexec=lambda:None,
                          probe=probe,slots=4,launch_interval=.01,report_interval=.10)
            return result.peak_workers,ctx,len(all_processes)
        finally:
            self.assertFalse(processes)
            self.assertTrue(all(p.poll() is not None for p in all_processes))

    def test_parallel_and_recycled(self):
        peak,ctx,spawned=self.pool(12,4,Probe(50*GIB))
        self.assertGreaterEqual(peak,2)
        self.assertLessEqual(peak,4)
        self.assertEqual(spawned,12)
        self.assertEqual([n for _,n,_ in ctx.progress],list(range(13)))
        self.assertTrue(any("Resources:" in line for line in ctx.logs))

    def test_low_ram(self):
        peak,ctx,spawned=self.pool(3,None,Probe(4*GIB))
        self.assertEqual((peak,spawned),(1,3))
        self.assertEqual([n for _,n,_ in ctx.progress],list(range(4)))

    def test_mock_stays_persistent(self):
        peak,ctx,spawned=self.pool(3,1,Probe(50*GIB),solver="MOCK")
        self.assertEqual((peak,spawned),(1,1))
        self.assertEqual([n for _,n,_ in ctx.progress],list(range(4)))

    def test_single_native_worker_recycles(self):
        peak,ctx,spawned=self.pool(3,1,Probe(4*GIB),solver="SCIP")
        self.assertEqual((peak,spawned),(1,3))
        self.assertEqual(sum("recycling process" in s for s in ctx.logs),3)
        self.assertEqual([n for _,n,_ in ctx.progress],list(range(4)))

    def test_ramps_when_ram_becomes_available(self):
        class ChangingProbe:
            def __init__(self):
                self.reads = 0
            def read(self):
                self.reads += 1
                return Resources(64*GIB, (4 if self.reads <= 3 else 50)*GIB, 10)
        peak,ctx,_ = self.pool(12,4,ChangingProbe())
        self.assertGreaterEqual(peak,2)
        self.assertEqual([n for _,n,_ in ctx.progress],list(range(13)))

    def test_high_cpu(self):
        peak,_,_=self.pool(3,None,Probe(50*GIB,99))
        self.assertEqual(peak,1)

    def test_manual_limit(self):
        peak,_,_=self.pool(4,1,Probe(50*GIB))
        self.assertEqual(peak,1)

    def test_unknown_ram(self):
        peak,_,_=self.pool(3,None,Probe(None))
        self.assertEqual(peak,1)

    def test_gurobi_thread_budget(self):
        p=make_policy(200,None,"GUROBI",Resources(128*GIB,40*GIB,5),slots=32)
        self.assertLessEqual(p.max_workers*p.threads,32)
        self.assertGreater(p.max_workers,1)

    def test_reserve_future_growth(self):
        p=make_policy(100,8,"GLPK",Resources(64*GIB,20*GIB,5),slots=16)
        self.assertFalse(p.can_add(Resources(64*GIB,12*GIB,5),8*GIB))

    def test_failure_cleanup(self):
        with self.assertRaisesRegex(RuntimeError,"exited unexpectedly"):
            self.pool(3,2,Probe(50*GIB),worker=FAIL_WORKER)

    def test_cancel_cleanup(self):
        with self.assertRaises(InterruptedError):
            self.pool(10,3,Probe(50*GIB),context=Context(.55))

    def test_real_probe(self):
        state=ResourceProbe().read()
        if state.available is not None:
            self.assertGreaterEqual(state.available,0)

if __name__ == "__main__":
    unittest.main(verbosity=2)
