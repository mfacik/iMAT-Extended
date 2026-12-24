"""Check exact MILP representation against the actual installed TROPPO generator."""
import unittest
import numpy as np
from scipy import sparse
from sparse_troppo import run_generator

class Capture:
    def __init__(self, **kwargs):
        self.fields = kwargs
    def set_objective(self, coefficients, minimize):
        self.objective = np.asarray(coefficients)
        self.minimize = minimize

def compare(original, S, lb, ub, hi, lo, eps):
    fields = []
    for mode in (False, True):
        _, captured = run_generator(original, S, lb, ub, hi, lo, eps,
                                     system_factory=Capture, optimizer_factory=lambda x: x,
                                     use_sparse=mode)
        fields.append(captured)
    dense, compressed = fields
    assert sparse.isspmatrix_csr(compressed.fields["S"])
    np.testing.assert_array_equal(dense.fields["S"], compressed.fields["S"].toarray())
    for key in ("lb", "ub", "b_lb", "b_ub", "var_types", "var_names"):
        np.testing.assert_array_equal(dense.fields[key], compressed.fields[key])
    np.testing.assert_array_equal(dense.objective, compressed.objective)
    assert dense.minimize == compressed.minimize == False

def random_cases(original):
    rng = np.random.RandomState(42)
    for i in range(100):
        m, n = rng.randint(1, 12), rng.randint(1, 25)
        S = rng.randint(-3, 4, size=(m, n)).astype(float)
        S[rng.rand(m, n) < .8] = 0
        lb = -rng.randint(0, 10, size=n).astype(float)
        ub = rng.randint(0, 10, size=n).astype(float)
        if i % 4 == 0:
            hi, lo = np.array([], dtype=int), np.array([], dtype=int)
        elif i % 4 == 1:
            hi, lo = np.arange(n), np.array([], dtype=int)
        elif i % 4 == 2:
            hi, lo = np.array([], dtype=int), np.arange(n)
        else:
            order = rng.permutation(n)
            hi, lo = np.sort(order[:n//3]), np.sort(order[n//3:2*n//3])
        compare(original, S, lb, ub, hi, lo, (0.1, 1.0, 2.0)[i%3])

class Tests(unittest.TestCase):
    def test_original_matrix_equivalence(self):
        from troppo.methods.reconstruction.imat import IMAT
        random_cases(IMAT.generate_imat_problem)

    def test_native_csr_transfer(self):
        from native_milp import Problem
        A = np.array([[1., -1., 0.], [0., 1., -1.]])
        args = (np.zeros(3), np.ones(3), np.zeros(2), np.zeros(2),
                ("continuous", "continuous", "binary"), ("V0", "V1", "L0"), np.array([0., 0., 1.]))
        dense, compressed = Problem(A, *args), Problem(sparse.csr_matrix(A), *args)
        for left, right in zip(dense.rows(), compressed.rows()):
            self.assertEqual(left[0], right[0])
            np.testing.assert_array_equal(left[1], right[1])
            np.testing.assert_array_equal(left[2], right[2])
        np.testing.assert_array_equal(dense.validate([1., 1., 1.], 1.),
                                      compressed.validate([1., 1., 1.], 1.))

    def test_actual_glpk_dense_sparse(self):
        # Isolate the two runs from the optlang/SymPy cache and native solver state.
        import json
        import os
        from pathlib import Path
        import subprocess
        import sys
        code = (
            "import json,numpy as np; from pipeline_common import selected_solver,_solve_original_imat; "
            "selected_solver('GLPK'); S=np.array([[1.,-1.,0.],[0.,1.,-1.]]); "
            "lb=np.zeros(3); ub=np.full(3,10.); "
            "r=[_solve_original_imat(S,lb,ub,v,(1.,3.),'GLPK') for v in (np.full(3,4.),np.zeros(3))]; "
            "print('COMPARE:'+json.dumps([(k.tolist(),s,o) for k,s,o in r]))")
        results = []
        for storage in ("dense", "sparse"):
            p = subprocess.run([sys.executable, "-c", code], cwd=Path(__file__).resolve().parents[1],
                               env=dict(os.environ, SYMPY_USE_CACHE="no", IMAT_MATRIX_STORAGE=storage),
                               capture_output=True, text=True, errors="replace", timeout=120)
            self.assertEqual(p.returncode, 0, p.stdout + p.stderr)
            results.append(json.loads(next(line[8:] for line in p.stdout.splitlines()
                                           if line.startswith("COMPARE:"))))
        self.assertEqual(results[0], results[1])

if __name__ == "__main__":
    unittest.main()
