"""Native HiGHS LP checks and routing; no commercial licenses."""
import importlib.util
import unittest
from unittest.mock import patch
import numpy as np
from scipy import sparse
from native_highs_lp import solve_highs_lp
from native_milp import Problem
from science_solver_recovery import robust_lp

def problem(rhs=0.,cost=(1.,0.)):
    return Problem(sparse.csr_matrix([[1.,-1.]]),np.zeros(2),np.ones(2),np.array([rhs]),np.array([rhs]),("continuous",)*2,("a","b"),np.array(cost))

class Native(unittest.TestCase):
    def test_native_only_real_toy(self):
        if importlib.util.find_spec("highspy") is None:self.skipTest("Public highspy not installed")
        for p,wanted in [(problem(),1.),(problem(.5),1.),(problem(cost=(-1.,0.)),0.)]:
            x,status,msg=solve_highs_lp(p,10)
            self.assertEqual(status,"optimal",msg);self.assertAlmostEqual(float(p.c@x),wanted,places=6)
        x,status,msg=solve_highs_lp(problem(2.),10)
        self.assertEqual(status,"infeasible",msg);self.assertIsNone(x)
    def test_native_priority_and_original_verification(self):
        p=problem()
        with patch("science_solver_recovery.importlib.util.find_spec",return_value=object()),patch("native_highs_lp.solve_highs_lp",return_value=(np.ones(2),"optimal","native")) as native:
            r=robust_lp(p.A,p.lb,p.ub,p.c,"max",None,None,10,scipy_solver=lambda *a,**k:self.fail("Unnecessary fallback"))
            self.assertEqual(r["engine"],"Native highspy LP");self.assertEqual(r["value"],1.)
            q=native.call_args.args[0];np.testing.assert_array_equal(q.A.toarray(),p.A.toarray())
    def test_infeasible_status_not_replaced(self):
        p=problem()
        with patch("science_solver_recovery.importlib.util.find_spec",return_value=object()),patch("native_highs_lp.solve_highs_lp",return_value=(None,"infeasible","native")):
            r=robust_lp(p.A,p.lb,p.ub,p.c,"max",None,None,10,scipy_solver=lambda *a,**k:self.fail("Unnecessary fallback"))
            self.assertEqual(r["status"],"infeasible");self.assertIsNone(r["x"])
    def test_invalid_native_solution_cannot_pass(self):
        p=problem()
        from types import SimpleNamespace
        def fake(*a,**k):return SimpleNamespace(status=0,x=np.ones(2),fun=-1.,message="valid")
        with patch("science_solver_recovery.importlib.util.find_spec",return_value=object()),patch("native_highs_lp.solve_highs_lp",return_value=(np.array([1.,0.]),"optimal","invalid")):
            r=robust_lp(p.A,p.lb,p.ub,p.c,"max",None,None,10,scipy_solver=fake)
            self.assertEqual(r["attempts"][0]["status"],"verification_failed");self.assertEqual(r["engine"],"SciPy highs")
