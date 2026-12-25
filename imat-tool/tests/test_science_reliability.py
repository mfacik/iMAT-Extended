"""Recovery and diagnostics regression tests; no commercial license needed."""
import tempfile, unittest, zipfile
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import numpy as np
from scipy import sparse
from science_solver_recovery import robust_lp
from science_progress import Tracker, tracked
from science_runtime import archive

class Recovery(unittest.TestCase):
    def lp(self, fake):
        return robust_lp(sparse.csr_matrix([[2.,-2.]]),np.zeros(2),np.ones(2),
                         np.array([1.,0.]),"max",None,None,5,scipy_solver=fake,prefer_native=False)
    def test_retry_preserves_original_rows(self):
        seen=[]
        def fake(c,**kwargs):
            seen.append(kwargs)
            if len(seen)==1:return SimpleNamespace(status=4,message="numerical")
            return SimpleNamespace(status=0,x=np.ones(2),message="OK",fun=-1.)
        r=self.lp(fake)
        self.assertEqual(r["status"],"optimal")
        self.assertEqual(len(r["attempts"]),2)
        np.testing.assert_allclose(seen[0]["A_eq"].toarray(),[[2,-2]])
        np.testing.assert_allclose(seen[1]["A_eq"].toarray(),[[1,-1]])
        self.assertEqual(seen[0]["bounds"],seen[1]["bounds"])
    def test_no_retry_proven_infeasible(self):
        calls=[]
        def fake(*args,**kwargs):
            calls.append(1);return SimpleNamespace(status=2,message="infeasible")
        self.assertEqual(self.lp(fake)["status"],"infeasible")
        self.assertEqual(len(calls),1)
    def test_invalid_primal_never_returned(self):
        def fake(*args,**kwargs):return SimpleNamespace(status=0,x=np.array([1.,0.]),message="invalid",fun=-1.)
        with patch("science_solver_recovery.cplex_solve",return_value=(np.array([1.,0.]),"optimal","invalid")):
            r=self.lp(fake)
        self.assertEqual(r["status"],"verification_failed");self.assertIsNone(r["x"])
    def test_wrong_objective_never_returned(self):
        def fake(*args,**kwargs):return SimpleNamespace(status=0,x=np.ones(2),message="invalid",fun=0.)
        with patch("science_solver_recovery.cplex_solve",side_effect=ImportError("not installed")):
            r=self.lp(fake)
        self.assertEqual(r["status"],"verification_failed");self.assertIsNone(r["x"])
    def test_cplex_budget_reserved_after_numerical_failure(self):
        seen=[]
        def fake(*args,**kwargs):
            seen.append(kwargs["options"]["time_limit"])
            return SimpleNamespace(status=4 if len(seen)==1 else 1,message="retry")
        with patch("science_solver_recovery.importlib.util.find_spec",return_value=object()),patch("science_solver_recovery.cplex_solve",return_value=(np.ones(2),"optimal","verified")):
            r=self.lp(fake)
        self.assertEqual(r["status"],"optimal");self.assertEqual(r["engine"],"CPLEX LP")
        self.assertLess(seen[1],seen[0]*.5)
    def test_recorded_cplex_fallback(self):
        def fake(*args,**kwargs):return SimpleNamespace(status=4,message="numerical")
        with patch("science_solver_recovery.cplex_solve",return_value=(np.ones(2),"optimal","verified")):
            r=self.lp(fake)
        self.assertEqual(r["engine"],"CPLEX LP");self.assertEqual(r["value"],1.)
        self.assertEqual(len(r["attempts"]),3)

class Progress(unittest.TestCase):
    def test_log_and_archive(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);t=Tracker();t.bind(p)
            (p/"worker.log").write_text("[IMAT_PROGRESS] 2/5 scenarios\n",encoding="utf-8")
            self.assertEqual(t.snapshot()["done"],2)
            def fail():raise ValueError("sample failed")
            with self.assertRaises(ValueError):tracked(t,fail)
            self.assertTrue(t.failed and t.finished)
            with zipfile.ZipFile(t.diagnostics()) as z:
                self.assertIn("worker.log",z.namelist());self.assertIn("operation_error.json",z.namelist())
            with zipfile.ZipFile(archive(p)) as z:
                self.assertNotIn("worker.log",z.namelist());self.assertNotIn("operation_error.json",z.namelist())

if __name__=="__main__":unittest.main()
