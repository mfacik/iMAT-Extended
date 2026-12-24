"""Live settings tests using only simulated worker processes."""
import os
from pathlib import Path
import sys
import unittest
from test_resource_manager import Context, Probe, FAKE_WORKER
from live_resources import LiveResources, ResourceSettings
from resource_manager import GIB, Resources, live_policy, run_pool

class Tests(unittest.TestCase):
    def run_workers(self, ctx, n=6, probe=None, solver="GLPK", requested=1):
        active = set()
        spawned = []
        def register(p):
            active.add(p)
            spawned.append(p)
        result = run_pool(n, lambda i: [sys.executable, "-u", "-c", FAKE_WORKER],
                          solver=solver, requested=requested, cwd=Path.cwd(), ctx=ctx,
                          register=register, unregister=active.discard, preexec=lambda: None,
                          slots=4, probe=probe or Probe(50*GIB), launch_interval=.01, report_interval=.1)
        self.assertFalse(active)
        self.assertEqual(len(spawned), n)
        self.assertTrue(all(p.poll() == 0 for p in spawned))
        self.assertEqual([d for _, d, _ in ctx.progress], list(range(n+1)))
        return result

    def test_validation(self):
        for kwargs in ({"workers": -1}, {"threads": 1.2}, {"reserve_gib": 0},
                       {"estimate_gib": float("nan")}, {"cpu_target": 101}):
            with self.assertRaises(ValueError):
                ResourceSettings(**kwargs)

    def test_update_while_sample_running(self):
        ctx = Context(cancel_after=15)
        ctx.live_resources = LiveResources()
        original = ctx.log
        def log(line):
            original(line)
            if "Resources:" in line and "1 solving" in line and ctx.live_resources.get() is None:
                ctx.live_resources.apply(ResourceSettings(workers=3, threads=1, reserve_gib=1, estimate_gib=1))
        ctx.log = log
        result = self.run_workers(ctx, n=10)
        self.assertGreater(result.peak_workers, 1)
        self.assertLessEqual(result.peak_workers, 3)
        self.assertTrue(any("Live resource settings applied" in s for s in ctx.logs))

    def test_wait_and_resume_after_setting_change(self):
        ctx = Context(cancel_after=10)
        ctx.live_resources = LiveResources()
        original = ctx.log
        def log(line):
            original(line)
            if line.startswith("Waiting for RAM:"):
                ctx.live_resources.apply(ResourceSettings(workers=1, reserve_gib=1, estimate_gib=1))
        ctx.log = log
        result = self.run_workers(ctx, n=3, probe=Probe(4*GIB))
        self.assertEqual(result.peak_workers, 1)
        self.assertTrue(any(s.startswith("Waiting for RAM:") for s in ctx.logs))

    def test_reduce_worker_limit_without_killing_samples(self):
        ctx = Context(cancel_after=15)
        ctx.live_resources = LiveResources()
        ctx.live_resources.apply(ResourceSettings(workers=3, reserve_gib=1, estimate_gib=1))
        original = ctx.report
        def report(stage, done, total):
            original(stage, done, total)
            if done == 1:
                ctx.live_resources.apply(ResourceSettings(workers=1, reserve_gib=1, estimate_gib=1))
        ctx.report = report
        result = self.run_workers(ctx, n=8, requested=3)
        self.assertEqual(result.policy.max_workers, 1)
        self.assertTrue(any("Active solves are not interrupted" in s for s in ctx.logs))

    def test_live_thread_budget_limits(self):
        p = live_policy(8, "CPLEX", Resources(32*GIB, 20*GIB, 10),
                        ResourceSettings(workers=8, threads=99), 4)
        self.assertEqual(p.threads, 4)
        self.assertEqual(p.max_workers, 4)

if __name__ == "__main__":
    unittest.main()
