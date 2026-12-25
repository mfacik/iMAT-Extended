"""Run from the original app directory using the bundled Python."""
import sys

import numpy as np
from scipy import sparse
from troppo.methods.reconstruction.imat import IMAT, IMATProperties
from pipeline_common import selected_solver, _solve_sparse_imat

solver = selected_solver(sys.argv[1] if len(sys.argv) > 1 else "GLPK")
S = np.array([[-1., 1., 0.], [0., -1., 1.]])
lb = np.zeros(3)
ub = np.full(3, 8.0)
cutoffs = (0.5, 1.5)
for values in (np.array([2., 2., 2.]), np.array([0., 0., 0.]),
               np.array([2., 0., np.nan]), np.array([-1., 1., np.nan])):
    original = IMAT(S, lb, ub, IMATProperties(exp_vector=values,
                    exp_thresholds=cutoffs, tolerance=1e-8, epsilon=1))
    old_kept = original.run()
    assert original.sol.status() == "optimal", original.sol.status()
    new_kept, status, objective = _solve_sparse_imat(
        sparse.csr_matrix(S), lb, ub, values, cutoffs, solver)
    assert status == "optimal", status
    np.testing.assert_allclose(objective, original.sol.objective_value(), atol=1e-7)
    if np.all(values == 2) or np.all(values == 0):
        np.testing.assert_array_equal(new_kept, old_kept)
    print(f"scores={values}, objective={objective}, original={old_kept}, sparse={new_kept}")
print(f"PASS: original and sparse iMAT objectives match using {solver}")
