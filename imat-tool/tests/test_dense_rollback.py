"""Small GLPK regression test in the installed iMAT environment."""
import os
import sys
from pathlib import Path

if __name__ == "__main__":
    os.environ["SYMPY_USE_CACHE"] = "no"
    os.environ["IMAT_MATRIX_STORAGE"] = "dense"
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
from troppo.methods.reconstruction.imat import IMAT, IMATProperties
from pipeline_common import _solve_original_imat, selected_solver

if __name__ == "__main__":
    selected_solver("GLPK")
    # A unique flux pattern at the optimum: all three reactions carry flux.
    S = np.array([[1., -1., 0.], [0., 1., -1.]])
    lb, ub = np.zeros(3), np.full(3, 10.)
    values, cutoffs = np.array([4., 4., 4.]), (1., 3.)
    props = IMATProperties(exp_vector=values, exp_thresholds=cutoffs,
                           tolerance=1e-8, epsilon=1)
    reference = IMAT(S, lb, ub, props)
    expected = reference.run()
    kept, status, objective = _solve_original_imat(S, lb, ub, values, cutoffs, "GLPK")
    assert status == reference.sol.status() == "optimal"
    assert np.isclose(objective, reference.sol.objective_value())
    np.testing.assert_array_equal(kept, expected)
    print("PASS: original TROPPO and dense rollback agree on the toy GLPK problem.")
