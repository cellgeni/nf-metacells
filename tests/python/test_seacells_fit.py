"""The faster SEACells fit (modules/cellgeni/seacells/.../seacells_fit.py) against upstream SEACells a1173c8.

The claim under test: A, B, the RSS and the hard labels are bitwise identical to `SEACells.model.SEACellsModel` at
every iteration, in both Frank-Wolfe modes. In both modes A and B are built with upstream's operations from the
vertices each step picks, so equal A and B after an iteration mean every step of it picked the same vertex.
Also: the ordered sparse products against SciPy's, an exact gradient tie upstream breaks by index, and the module's
tie preflight. Needs the seacells CPU image (docker/seacells); skipped elsewhere.
"""

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("SEACells")
pytest.importorskip("numba")
import anndata as ad  # noqa: E402
from SEACells.model import SEACellsModel  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "modules/cellgeni/seacells/resources/usr/bin"))
from seacells_fit import fast_model_class  # noqa: E402

FastModel = fast_model_class()
OPTIONS = dict(build_kernel_on="X_rep", n_waypoint_eigs=10, n_neighbors=15, convergence_epsilon=1e-5, verbose=False)


def clusters(n=300, dims=10, groups=6, seed=0):
    """A clustered embedding, like a PCA of a few cell types."""
    rng = np.random.default_rng(seed)
    centers = rng.normal(0.0, 5.0, (groups, dims))
    return (centers[rng.integers(groups, size=n)] + rng.normal(0.0, 1.0, (n, dims))).astype(np.float32)


def adata(X):
    a = ad.AnnData(obs=pd.DataFrame(index=[f"cell{i}" for i in range(len(X))]))
    a.obsm["X_rep"] = X
    return a


def pair(seed, fw, refresh=0, n_metacells=10, X=None):
    """Upstream and the fast model with the same kernel and initial archetypes, and the random state for fit()."""
    X = clusters(seed=seed) if X is None else X
    np.random.seed(seed)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        up = SEACellsModel(adata(X), n_SEACells=n_metacells, **OPTIONS)
        up.construct_kernel_matrix()
        up.initialize_archetypes()
    fast = FastModel(adata(X), n_SEACells=n_metacells, fw=fw, refresh=refresh, **OPTIONS)
    fast.kernel_matrix, fast.K, fast._Mnorm2 = up.kernel_matrix, up.K, up._Mnorm2
    fast.archetypes = up.archetypes.copy()
    return up, fast, np.random.get_state()


def iterate(model, state, min_iter=10, max_iter=50):
    """upstream's _fit loop, yielding after initialize() and after every step"""
    np.random.set_state(state)
    model.initialize()
    yield 0
    converged, n_iter = False, 0
    while (not converged and n_iter < max_iter) or n_iter < min_iter:
        n_iter += 1
        model.step()
        yield n_iter
        converged = abs(model.RSS_iters[-2] - model.RSS_iters[-1]) < model.convergence_threshold


@pytest.mark.parametrize("fw,refresh", [("exact", 0), ("incremental", 0), ("incremental", 5)])
@pytest.mark.parametrize("seed", [0, 1, 2])
def test_fit_is_bitwise_upstream(fw, refresh, seed):
    up, fast, state = pair(seed, fw, refresh)
    for i, j in zip(iterate(up, state), iterate(fast, state), strict=True):
        assert i == j
        assert np.array_equal(up.A_, fast.A_), f"A differs after iteration {i}"
        assert np.array_equal(up.B_, fast.B_), f"B differs after iteration {i}"
        assert up.RSS_iters[-1] == fast.RSS_iters[-1], f"RSS differs after iteration {i}"
    assert up.RSS_iters == fast.RSS_iters
    assert np.array_equal(up.get_hard_assignments(), fast.get_hard_assignments())
    assert np.array_equal(up.get_hard_archetypes(), fast.get_hard_archetypes())


def test_sparse_products_match_scipy():
    up, fast, _ = pair(0, "exact")
    rng = np.random.default_rng(0)
    n, k = up.K.shape[0], 10
    B = np.zeros((n, k))
    for c in range(k):  # a few non-zeros per column, as Frank-Wolfe leaves them
        B[rng.choice(n, 4, replace=False), c] = rng.random(4)
    A = np.zeros((k, n))
    A[rng.integers(k, size=n), np.arange(n)] = 0.5
    A[rng.integers(k, size=n), np.arange(n)] += 0.5
    assert np.array_equal(fast._K_times(B), up.K.dot(B))
    assert np.array_equal(fast._K_times_T(A), up.K.dot(A.T))
    assert np.array_equal(fast._K_times(np.zeros((n, k))), np.zeros((n, k)))


def test_archetype_cells_tie_exactly():
    """While B is one-hot, an archetype's own cell has a zero gradient for every archetype, which upstream breaks by
    index: carried forward naively, Q drifts by an ulp and picks another archetype."""
    up, fast, state = pair(0, "incremental")
    n, k = up.K.shape[0], len(up.archetypes)
    B = np.zeros((n, k))
    B[up.archetypes, np.arange(k)] = 1.0
    t2 = up.K.dot(B).T
    t1 = t2.dot(B)
    # upstream's gradient at the archetype cells when each sits on its own archetype: t1.e_c - t2[:, cell]
    assert np.all(2.0 * (t1 - t2[:, up.archetypes]) == 0.0), "the test needs upstream's exact tie"
    np.random.set_state(state)
    A0 = np.random.random((k, n))
    A0 /= A0.sum(0)
    assert np.array_equal(up._updateA(B, A0.copy()), fast._updateA(B, A0.copy()))


def test_nan_kernel_raises():
    up, fast, state = pair(0, "exact")
    fast.K = fast.K.copy()
    fast.K.data[:5] = np.nan
    np.random.set_state(state)
    with pytest.raises(FloatingPointError, match="NaN"):
        fast.initialize()
        fast.step()


@pytest.mark.parametrize("copies,jittered", [(6, False), (7, True)])
def test_preflight_jitters_seven_copies(copies, jittered):
    """SEACells' bandwidth is the distance to neighbour 15 // 2 = 7 (self is 0): seven copies of a cell zero it."""
    from seacells_membership import jitter_exact_ties

    X = clusters(n=200, seed=3).astype(np.float64)
    X[1:copies + 1] = X[0]
    out, scale = jitter_exact_ties(X.copy(), n_neighbors=15, seed=0)
    assert (scale > 0) == jittered
    if jittered:
        assert len(np.unique(out, axis=0)) == len(X)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            model = SEACellsModel(adata(out), n_SEACells=5, **OPTIONS)
            model.construct_kernel_matrix()
        assert np.isfinite(model.K.data).all()
