"""Local regression tests for transfer/validation and availability gating.
Run without args for pure NumPy/stdlib tests; use --native to actually solve
three TROPPO toy problems for installed optional packages."""
import sys
import unittest
from unittest.mock import patch
from types import SimpleNamespace
import numpy as np
from native_milp import Problem, NativeOptimizer
from solver_support import OPTIONAL_SOLVERS, REAL_SOLVERS, solver_status, install_solver_package

def example():
    a = np.array([[1., -1., 0.], [0., 1., -1.]])
    names = ['V0','V1','L0']
    objective = SimpleNamespace(direction='max', get_linear_coefficients=lambda vs: {vs[2]:1.})
    model = SimpleNamespace(variables=dict(zip(names,names)), objective=objective)
    return SimpleNamespace(S=a, lb=[0,0,0], ub=[1,1,1], b_lb=[0,0], b_ub=[0,0],
                           var_types=['continuous','continuous','binary'], names=names, model=model)

class Tests(unittest.TestCase):
    def test_original_matrix_not_rebuilt(self):
        system = example()
        p = Problem.from_system(system)
        self.assertIs(p.A, system.S)
        np.testing.assert_array_equal(p.c,[0,0,1])
        self.assertEqual(p.names, tuple(system.names))
        self.assertEqual(p.types,tuple(system.var_types))
        np.testing.assert_array_equal(p.validate([1,1,1],1),[1,1,1])

    def test_invalid_results_rejected(self):
        p = Problem.from_system(example())
        for bad, objective in [([1,0,1],1),([1.1,1.1,1.1],1.1),
                               ([.5,.5,.5],.5),([1,1,1],0),([1,np.nan,1],1),([1,1],1)]:
            with self.subTest(x=bad):
                with self.assertRaises(RuntimeError):
                    p.validate(bad, objective)

    def test_adapter_dispatch_preserves_order(self):
        import native_milp
        for solver, fn in [('SCIP','_scip'),('HIGHS','_highs'),('CBC','_cbc')]:
            with self.subTest(solver=solver), patch.object(native_milp,fn,return_value=([1.,1.,1.],1.)):
                result = NativeOptimizer(example(),solver,lambda _:None).optimize()
                self.assertEqual(result.status(),'optimal')
                self.assertEqual(result.objective_value(),1)
                np.testing.assert_array_equal(result.x(),[1,1,1])

    def test_missing_package(self):
        with patch('solver_support.importlib.util.find_spec',return_value=None):
            for solver in OPTIONAL_SOLVERS:
                s = solver_status(solver)
                self.assertFalse(s['ready'])
                self.assertFalse(s['package'])

    def test_nonzero_exit_never_ready(self):
        with patch('solver_support.importlib.util.find_spec',return_value=object()), \
             patch('solver_support.subprocess.run',return_value=SimpleNamespace(
                 returncode=1,stdout='IMAT_PROBE:{"ready": true}',stderr='backend failure')):
            self.assertFalse(solver_status('SCIP')['ready'])

    def test_install_is_not_readiness(self):
        with patch("solver_support.subprocess.run", return_value=SimpleNamespace(returncode=0)) as call:
            result = install_solver_package("SCIP")
            self.assertFalse(result["ready"])
            self.assertTrue(result["restart_required"])
            self.assertIn("pyscipopt",call.call_args.args[0])
            self.assertIn("-c",call.call_args.args[0])

    def test_all_registry_entries(self):
        self.assertEqual(set(REAL_SOLVERS),{'GUROBI','GLPK','CPLEX','SCIP','HIGHS','CBC'})

if __name__ == '__main__':
    if '--native' in sys.argv:
        failures = False
        for solver in OPTIONAL_SOLVERS:
            state = solver_status(solver)
            print(solver, state['title'], state['message'])
            failures |= bool(state['package'] and not state['ready'])
        raise SystemExit(int(failures))
    unittest.main()
