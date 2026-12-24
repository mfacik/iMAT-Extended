"""Run the original TROPPO generator with sparse storage, not altered equations."""
from __future__ import annotations
import hashlib
import inspect
import textwrap
from types import FunctionType, SimpleNamespace

import numpy as np
from scipy import sparse

# The normalized source of the uploaded TROPPO IMAT.generate_imat_problem.
# Unknown upstream versions must be reviewed, never silently substituted.
EXPECTED_GENERATOR = "f08771fed27beb946c737ed4e1f4e70200260b88ba965159255da5a3c7d4f315"


def generator_digest(original):
    source = textwrap.dedent(inspect.getsource(original)).strip()
    return hashlib.sha256(source.encode()).hexdigest()


class SparseNumpy:
    """Only the original generator's matrix assembly calls are redirected."""
    def __getattr__(self, name):
        return getattr(np, name)

    @staticmethod
    def diag_indices_from(a):
        if not sparse.issparse(a):
            return np.diag_indices_from(a)
        if a.shape[0] != a.shape[1]:
            raise ValueError("Expected square original diagonal block")
        return np.diag_indices(a.shape[0])

    @staticmethod
    def hstack(blocks):
        return sparse.hstack(blocks, format="csr", dtype=np.float64)

    @staticmethod
    def vstack(blocks):
        matrix = sparse.vstack(blocks, format="csr", dtype=np.float64)
        matrix.sum_duplicates()
        matrix.eliminate_zeros()
        matrix.sort_indices()
        return matrix


def run_generator(original, S, lb, ub, high_idx, low_idx, epsilon, *,
                  system_factory, optimizer_factory, use_sparse):
    if generator_digest(original) != EXPECTED_GENERATOR:
        raise RuntimeError("Unsupported TROPPO generator version. Sparse storage not enabled; review the upstream formulation.")
    local = dict(original.__globals__)
    local.update(GenericLinearSystem=system_factory, LinearSystemOptimizer=optimizer_factory)
    if use_sparse:
        local["np"] = SparseNumpy()
        factory = SimpleNamespace(empty_matrix=lambda r, c: sparse.lil_matrix((r, c), dtype=np.float64))
        S = sparse.csr_matrix(S, dtype=np.float64)
    else:
        factory = SimpleNamespace(empty_matrix=lambda r, c: np.zeros((r, c)))
    generator = FunctionType(original.__code__, local, original.__name__,
                             original.__defaults__, original.__closure__)
    generator.__kwdefaults__ = original.__kwdefaults__
    return generator(factory, S, lb, ub, high_idx, low_idx, epsilon)


def build_sparse_problem(original, S, lb, ub, high_idx, low_idx, epsilon):
    from cobamp.core.linear_systems import GenericLinearSystem
    from cobamp.core.optimization import LinearSystemOptimizer

    class SparseLinearSystem(GenericLinearSystem):
        def populate_constraints_from_matrix(self, S, constraints, vars, only_nonzero=False):
            if not sparse.issparse(S) or not only_nonzero:
                return super().populate_constraints_from_matrix(S, constraints, vars, only_nonzero)
            matrix = S.tocsr(copy=False)
            variables = list(vars)
            for i, constraint in enumerate(constraints):
                if constraint.indicator_variable is None:
                    start, stop = matrix.indptr[i:i+2]
                    coefs = {variables[int(j)]: float(v) for j, v in
                             zip(matrix.indices[start:stop], matrix.data[start:stop])}
                    if coefs:
                        constraint.set_linear_coefficients(coefs)
            self.model.update()

    return run_generator(original, S, lb, ub, high_idx, low_idx, epsilon,
                         system_factory=SparseLinearSystem,
                         optimizer_factory=LinearSystemOptimizer, use_sparse=True)
