import unittest
from types import SimpleNamespace
from scipy import sparse
import numpy as np
from native_milp import Problem
from science_milp import enumerate_optima,construct
from science_runtime import operation,busy

class MILPTests(unittest.TestCase):
    def test_alternate_assignments(self):
        try:from scipy.optimize import milp
        except ImportError:self.skipTest("SciPy MILP not in pinned Windows SciPy; native adapters used at runtime.")
        p=Problem(sparse.csr_matrix([[1,1]]),np.zeros(2),np.ones(2),np.array([1.]),np.array([1.]),("binary","binary"),("a","b"),np.ones(2))
        masks,meta=enumerate_optima(p,"SCIPY_TEST",2,4,recorded=1.)
        self.assertEqual(meta["indicator_assignments"],2);self.assertEqual(meta["distinct_activity_masks"],2)
        self.assertEqual(meta["stop_reason"],"infeasible")
        with self.assertRaises(ValueError):enumerate_optima(p,"SCIPY_TEST",2,2,recorded=99.)
    def test_original_generator(self):
        try:from troppo.methods.reconstruction.imat import IMAT
        except ImportError:self.skipTest("Real TROPPO unavailable in development environment.")
        p,counts=construct(IMAT.generate_imat_problem,np.array([[1.,-1.,0.]]),np.zeros(3),np.ones(3)*10,np.array([5.,5.,0.]),1.,3.,1.)
        self.assertEqual(p.A.shape,(7,8));self.assertEqual(counts,{"high_count":2,"low_count":1})
        self.assertEqual(p.c.sum(),5)
    def test_job_guard(self):
        with operation(SimpleNamespace(busy=False)):
            self.assertTrue(busy())
            with self.assertRaises(RuntimeError):
                with operation(SimpleNamespace(busy=False)):pass
        self.assertFalse(busy())
        with self.assertRaises(RuntimeError):
            with operation(SimpleNamespace(busy=True)):pass
    def test_gui_import(self):
        try:import nicegui
        except ImportError:self.skipTest("NiceGUI unavailable in development environment.")
        from gui.science import MODES
        self.assertEqual(len(MODES),13)
