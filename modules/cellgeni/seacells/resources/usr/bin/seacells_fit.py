"""Faster Frank-Wolfe updates for the SEACells unified model (a1173c8), with upstream's arithmetic.

Each SEACells iteration runs two Frank-Wolfe solvers of `max_franke_wolfe_iters` (50) steps: one on the
assignments A (k x n), one on the archetypes B (n x k). Upstream recomputes K.B (sparse n x n times dense n x k,
single-threaded in SciPy) and (K.B).(A.A^T) in every B step, and (B^T.K.B).A in every A step. Two facts make
this cheaper:

1. The first Frank-Wolfe step has f = 2 / (0 + 2) = 1, so every update replaces its matrix with one-hot columns
   and then adds one vertex per step: A and B never hold more than 50 non-zeros per column. K.B and K.A^T then need
   only those. Summed in K's row order, as SciPy's dense product sums them, they are bitwise equal to it: every
   skipped term is an exact zero (K, A and B are non-negative).
2. A step moves column c to (1 - f) x + f e_J[c], so the products the gradients need move the same way:
   P = K.B.(A.A^T)  becomes  (1 - f) P + f K[:, J].(A.A^T)   (B steps)
   Q = (B^T.K.B).A  becomes  (1 - f) Q + f (B^T.K.B)[:, J]   (A steps)

fw="exact" uses (1) only. Every other operation is upstream's, in upstream's order, on the same BLAS: A, B, the
RSS and the labels are bitwise identical to `SEACells.model.SEACellsModel`. fw="incremental" adds (2). It is the
same maths with different rounding (about 1e-15 relative), and recomputes P and Q from scratch every `refresh`
steps (0: never).

On the CPU the steps are fused numba kernels. device="gpu" keeps the kernel matrix, the archetype initialisation
and the RSS on the CPU, so both devices start from the same kernel and the same random draws, and runs the
Frank-Wolfe updates on the GPU in float64 (upstream's GPU model uses float32 there). The GPU sparse products are
ordered like the CPU's and compiled without fused multiply-adds, so they match bitwise. The dense products run in
cuBLAS, so the GPU differs from the CPU by rounding only.
"""

import time

import numpy as np
from numba import get_num_threads, njit, prange

# ------------------------------------------------------------------------------------------------ CPU kernels


@njit(parallel=True, cache=True)
def _csr_dense_rows(X, parts):
    """CSR arrays (indptr, indices, data) of the non-zeros of the rows of X (n x k, C order)."""
    n, k = X.shape
    counts = np.zeros(n + 1, np.int64)
    for b in prange(parts):
        for r in range(b * n // parts, (b + 1) * n // parts):
            m = 0
            for c in range(k):
                if X[r, c] != 0.0:
                    m += 1
            counts[r + 1] = m
    indptr = np.cumsum(counts)
    indices = np.empty(indptr[n], np.int64)
    data = np.empty(indptr[n], X.dtype)
    for b in prange(parts):
        for r in range(b * n // parts, (b + 1) * n // parts):
            p = indptr[r]
            for c in range(k):
                if X[r, c] != 0.0:
                    indices[p] = c
                    data[p] = X[r, c]
                    p += 1
    return indptr, indices, data


@njit(parallel=True, cache=True)
def _csr_dense_columns(X, parts):
    """CSR arrays of the non-zeros of the columns of X (k x n, C order): the rows of X^T."""
    k, n = X.shape
    counts = np.zeros(n + 1, np.int64)
    for b in prange(parts):
        for c in range(k):
            for i in range(b * n // parts, (b + 1) * n // parts):
                if X[c, i] != 0.0:
                    counts[i + 1] += 1
    indptr = np.cumsum(counts)
    indices = np.empty(indptr[n], np.int64)
    data = np.empty(indptr[n], X.dtype)
    for b in prange(parts):
        i0 = b * n // parts
        i1 = (b + 1) * n // parts
        pos = indptr[i0:i1].copy()
        for c in range(k):
            for i in range(i0, i1):
                if X[c, i] != 0.0:
                    indices[pos[i - i0]] = c
                    data[pos[i - i0]] = X[c, i]
                    pos[i - i0] += 1
    return indptr, indices, data


@njit(parallel=True, cache=True)
def _csr_times_sparse(indptr, indices, data, s_indptr, s_indices, s_data, out):
    """out = K.S, dense (n x k), for CSR K (n x n) and CSR S (n x k).

    out[r, c] accumulates K[r, j] * S[j, c] over row r of K in stored order, as SciPy's CSR times dense product
    (csr_matvecs) does; the terms it skips are those where S[j, c] is zero, which add an exact zero there.
    """
    n, k = out.shape
    for r in prange(n):
        for c in range(k):
            out[r, c] = 0.0
        for jj in range(indptr[r], indptr[r + 1]):
            j = indices[jj]
            v = data[jj]
            for ss in range(s_indptr[j], s_indptr[j + 1]):
                out[r, s_indices[ss]] += v * s_data[ss]


@njit(cache=True)
def _reduce_argmin(vals, args):
    """Combine per-block minima in block order, so ties keep the first row (numpy's argmin)."""
    best = vals[0].copy()
    out = args[0].copy()
    for b in range(1, vals.shape[0]):
        for c in range(vals.shape[1]):
            if vals[b, c] < best[c]:
                best[c] = vals[b, c]
                out[c] = args[b, c]
    return out


@njit(parallel=True, cache=True)
def _argmin_rows(P, T2, parts):
    """numpy's argmin(2.0 * (P - T2), axis=0), without the temporaries; also counts NaNs."""
    n, k = P.shape
    vals = np.full((parts, k), np.inf)
    args = np.zeros((parts, k), np.int64)
    nans = np.zeros(parts, np.int64)
    for b in prange(parts):
        for r in range(b * n // parts, (b + 1) * n // parts):
            for c in range(k):
                g = 2.0 * (P[r, c] - T2[r, c])
                if g < vals[b, c]:
                    vals[b, c] = g
                    args[b, c] = r
                elif g != g:
                    nans[b] += 1
    return _reduce_argmin(vals, args), nans.sum()


@njit(parallel=True, cache=True)
def _step_columns(Q, T2T, A, lam, f, parts):
    """One upstream A step, in place: G = 2.0 * (Q - T2T) - lam * A; j = argmin over rows; A = (1 - f) * A; A[j] += f."""
    k, n = A.shape
    scale = 1.0 - f
    nans = np.zeros(parts, np.int64)
    for b in prange(parts):
        i0 = b * n // parts
        i1 = (b + 1) * n // parts
        best = np.full(i1 - i0, np.inf)
        arg = np.zeros(i1 - i0, np.int64)
        for c in range(k):
            for i in range(i0, i1):
                a = A[c, i]
                g = 2.0 * (Q[c, i] - T2T[c, i]) - lam * a
                if g < best[i - i0]:
                    best[i - i0] = g
                    arg[i - i0] = c
                elif g != g:
                    nans[b] += 1
                A[c, i] = scale * a
        for i in range(i0, i1):
            A[arg[i - i0], i] += f
    return nans.sum()


@njit(cache=True)
def _scale_support(B, rows, counts, J, f):
    """One upstream B step on a dense B whose non-zeros are listed per column: B = (1 - f) * B; B[J, cols] += f."""
    k = B.shape[1]
    scale = 1.0 - f
    for c in range(k):
        if scale == 0.0:
            # every listed entry becomes an exact zero, as upstream's 0.0 * B makes it
            for p in range(counts[c]):
                B[rows[c, p], c] = 0.0
            counts[c] = 0
        else:
            for p in range(counts[c]):
                B[rows[c, p], c] = scale * B[rows[c, p], c]
        j = J[c]
        B[j, c] += f
        seen = False
        for p in range(counts[c]):
            if rows[c, p] == j:
                seen = True
                break
        if not seen:
            rows[c, counts[c]] = j
            counts[c] += 1


@njit(cache=True)
def _support_csr(B, rows, counts):
    """CSR arrays of B (n x k) from its per-column support lists."""
    n, k = B.shape
    indptr = np.zeros(n + 1, np.int64)
    for c in range(k):
        for p in range(counts[c]):
            indptr[rows[c, p] + 1] += 1
    for r in range(n):
        indptr[r + 1] += indptr[r]
    pos = indptr[:n].copy()
    indices = np.empty(indptr[n], np.int64)
    data = np.empty(indptr[n], B.dtype)
    for c in range(k):
        for p in range(counts[c]):
            r = rows[c, p]
            indices[pos[r]] = c
            data[pos[r]] = B[r, c]
            pos[r] += 1
    return indptr, indices, data


@njit(cache=True)
def _gather_columns(csc_indptr, csc_indices, csc_data, J, n):
    """CSR arrays (n x k) of K[:, J]: row r holds (c, K[r, J[c]])."""
    k = J.shape[0]
    indptr = np.zeros(n + 1, np.int64)
    for c in range(k):
        for pp in range(csc_indptr[J[c]], csc_indptr[J[c] + 1]):
            indptr[csc_indices[pp] + 1] += 1
    for r in range(n):
        indptr[r + 1] += indptr[r]
    pos = indptr[:n].copy()
    indices = np.empty(indptr[n], np.int64)
    data = np.empty(indptr[n], csc_data.dtype)
    for c in range(k):
        for pp in range(csc_indptr[J[c]], csc_indptr[J[c] + 1]):
            r = csc_indices[pp]
            indices[pos[r]] = c
            data[pos[r]] = csc_data[pp]
            pos[r] += 1
    return indptr, indices, data


@njit(parallel=True, cache=True)
def _incremental_rows(P, T2, s_indptr, s_indices, s_data, t1, f, parts):
    """P = (1 - f) * P + f * S.t1 in place (S = K[:, J], CSR), then argmin(2.0 * (P - T2), axis=0)."""
    n, k = P.shape
    scale = 1.0 - f
    vals = np.full((parts, k), np.inf)
    args = np.zeros((parts, k), np.int64)
    nans = np.zeros(parts, np.int64)
    for b in prange(parts):
        tmp = np.empty(k)
        for r in range(b * n // parts, (b + 1) * n // parts):
            for m in range(k):
                tmp[m] = 0.0
            for ss in range(s_indptr[r], s_indptr[r + 1]):
                c = s_indices[ss]
                v = s_data[ss]
                for m in range(k):
                    tmp[m] += v * t1[c, m]
            for m in range(k):
                p = scale * P[r, m] + f * tmp[m]
                P[r, m] = p
                g = 2.0 * (p - T2[r, m])
                if g < vals[b, m]:
                    vals[b, m] = g
                    args[b, m] = r
                elif g != g:
                    nans[b] += 1
    return _reduce_argmin(vals, args), nans.sum()


@njit(parallel=True, cache=True)
def _incremental_columns(AT, QT, KB, t1, t1T, lam, n_steps, refresh, parts):
    """All Frank-Wolfe steps of the A update, one cell at a time in cache.

    The columns of A are independent problems; AT and QT (n x k: A^T and (t1.A)^T) are updated in place. KB is
    (K.B) (n x k), whose row i is column i of upstream's t2; t1T is t1 transposed, so that t1[:, j] is a row. A's
    values follow upstream's arithmetic exactly; only Q is carried forward instead of recomputed, and refreshed from
    the support of A every `refresh` steps. While a column is a single vertex, Q is set exactly, as upstream's
    product of a one-hot column is exact: carried forward, it would be off by an ulp and break upstream's exact ties.
    """
    n, k = AT.shape
    nans = np.zeros(parts, np.int64)
    for b in prange(parts):
        picked = np.empty(n_steps, np.int64)
        for i in range(b * n // parts, (b + 1) * n // parts):
            a = AT[i]
            q = QT[i]
            kb = KB[i]
            n_picked = 0
            for t in range(n_steps):
                if refresh > 0 and t > 0 and t % refresh == 0:
                    for c in range(k):
                        s = 0.0
                        for p in range(n_picked):
                            s += t1[c, picked[p]] * a[picked[p]]
                        q[c] = s
                best = np.inf
                j = 0
                for c in range(k):
                    g = 2.0 * (q[c] - kb[c]) - lam * a[c]
                    if g < best:
                        best = g
                        j = c
                    elif g != g:
                        nans[b] += 1
                f = 2.0 / (t + 2.0)
                scale = 1.0 - f
                for c in range(k):
                    a[c] = scale * a[c]
                a[j] += f
                if t == 0:
                    n_picked = 0
                seen = False
                for p in range(n_picked):
                    if picked[p] == j:
                        seen = True
                        break
                if not seen:
                    picked[n_picked] = j
                    n_picked += 1
                if t + 1 < n_steps:
                    if n_picked == 1:
                        # a is the vertex e_j (a[j] stays exactly 1.0): upstream's t1.A is then exactly t1[:, j] * a[j],
                        # and its gradient can tie exactly (an archetype's own cell, while B is one-hot); keep it exact
                        for c in range(k):
                            q[c] = t1T[j, c] * a[j]
                    else:
                        for c in range(k):
                            q[c] = scale * q[c] + f * t1T[j, c]
    return nans.sum()


# ------------------------------------------------------------------------------------------------ GPU kernels

_GPU_SOURCE = r"""
extern "C" __global__
void csr_times_sparse(const int* indptr, const int* indices, const double* data,
                      const long long* s_indptr, const long long* s_indices, const double* s_data,
                      double* out, const long long n, const long long k) {
    long long r = (long long)blockDim.x * blockIdx.x + threadIdx.x;
    if (r >= n) return;
    double* row = out + r * k;
    for (int jj = indptr[r]; jj < indptr[r + 1]; ++jj) {
        const int j = indices[jj];
        const double v = data[jj];
        for (long long ss = s_indptr[j]; ss < s_indptr[j + 1]; ++ss) row[s_indices[ss]] += v * s_data[ss];
    }
}
"""


class _Device:
    """The kernel matrix and the ordered sparse product on the GPU."""

    def __init__(self, K):
        import cupy as cp
        import cupyx.scipy.sparse as csp

        self.cp = cp
        self.K = csp.csr_matrix(K.astype(np.float64))
        # K = M.M^T is symmetric, so the rows of K serve as its columns when it is so bitwise
        self.Kt = self.K if (K != K.T).nnz == 0 else csp.csr_matrix(K.T.tocsr().astype(np.float64))
        # no fused multiply-adds, so the sums round as the CPU's do
        module = cp.RawModule(code=_GPU_SOURCE, options=("--fmad=false",))
        self._kernel = module.get_function("csr_times_sparse")

    def times(self, S):
        """K.S for a dense S (n x k), summed like _csr_times_sparse."""
        cp = self.cp
        n, k = S.shape
        rows, cols = S.nonzero()  # row-major order
        s_indptr = cp.zeros(n + 1, cp.int64)
        s_indptr[1:] = cp.cumsum(cp.bincount(rows, minlength=n))
        out = cp.zeros((n, k), cp.float64)
        threads = 128
        self._kernel(((n + threads - 1) // threads,), (threads,),
                     (self.K.indptr, self.K.indices, self.K.data, s_indptr, cols.astype(cp.int64),
                      cp.ascontiguousarray(S[rows, cols], dtype=cp.float64), out, np.int64(n), np.int64(k)))
        return out

    def columns_times(self, J, t1):
        """K[:, J].t1 (n x k)."""
        return self.Kt[J].T.tocsr().dot(t1)


def fast_model_class():
    """`SEACells.model.SEACellsModel` with the faster updates (imported here: SEACells is slow to import)."""
    from SEACells.model import SEACellsModel

    class FastSEACellsModel(SEACellsModel):
        """SEACellsModel with fw ("exact" or "incremental"), refresh and device ("cpu" or "gpu") options."""

        def __init__(self, *args, fw="exact", refresh=0, device="cpu", progress=None, **kwargs):
            if fw not in ("exact", "incremental"):
                raise ValueError(f"fw must be 'exact' or 'incremental', not {fw!r}")
            if device not in ("cpu", "gpu"):
                raise ValueError(f"device must be 'cpu' or 'gpu', not {device!r}")
            if kwargs.get("use_gpu"):
                raise ValueError("use device='gpu': the kernel and the initialisation stay on the CPU")
            super().__init__(*args, **kwargs)
            self.fw = fw
            self.refresh = int(refresh)
            self.device = device
            self.progress = progress
            self.iteration_seconds = []
            self._parts = 4 * get_num_threads()
            self._csc = None
            self._gpu = None

        # ---------------------------------------------------------------------------------------- products
        def _K_times(self, S, csr=None):
            """K.S (n x k, C order), bitwise equal to self.K.dot(S) for a non-negative S with few non-zeros."""
            K = self.K
            if csr is None:
                csr = _csr_dense_rows(np.ascontiguousarray(S), self._parts)
            out = np.empty((K.shape[0], S.shape[1]), np.result_type(K.dtype, S.dtype))
            _csr_times_sparse(K.indptr, K.indices, K.data, *csr, out)
            return out

        def _K_times_T(self, A):
            """K.A^T (n x k, C order), bitwise equal to self.K.dot(A.T)."""
            K = self.K
            out = np.empty((K.shape[0], A.shape[0]), np.result_type(K.dtype, A.dtype))
            _csr_times_sparse(K.indptr, K.indices, K.data, *_csr_dense_columns(np.ascontiguousarray(A), self._parts),
                              out)
            return out

        def _check(self, nans, where):
            if nans:
                raise FloatingPointError(f"{nans} NaN gradient entries in the {where} update")

        # ---------------------------------------------------------------------------------------- updates
        def _updateA(self, B, A_prev):
            if self.device == "gpu":
                return self._gpu_updateA(B, A_prev)
            lam = float(self.l2_penalty)
            KB = self._K_times(B)
            t2 = KB.T
            t1 = t2.dot(B)
            if self.fw == "exact":
                T2T = np.ascontiguousarray(t2)
                A = np.array(A_prev, order="C", copy=True)
                Q = np.empty_like(A)
                for t in range(self.max_FW_iter):
                    np.dot(t1, A, out=Q)
                    self._check(_step_columns(Q, T2T, A, lam, 2.0 / (t + 2.0), self._parts), "A")
                return A
            AT = np.ascontiguousarray(A_prev.T)
            QT = np.ascontiguousarray(t1.dot(A_prev).T)
            self._check(_incremental_columns(AT, QT, KB, np.ascontiguousarray(t1), np.ascontiguousarray(t1.T), lam,
                                             self.max_FW_iter, self.refresh, self._parts), "A")
            return np.ascontiguousarray(AT.T)

        def _updateB(self, A, B_prev):
            if self.device == "gpu":
                return self._gpu_updateB(A, B_prev)
            n, k = B_prev.shape
            t1 = A.dot(A.T)
            t2 = self._K_times_T(A)
            B = np.array(B_prev, order="C", copy=True)
            # per-column support of B: whatever B_prev holds, plus one vertex per step
            r_idx, c_idx = np.nonzero(B)
            counts = np.bincount(c_idx, minlength=k).astype(np.int64)
            rows = np.zeros((k, int(counts.max()) + self.max_FW_iter), np.int64)
            order = np.argsort(c_idx, kind="stable")
            starts = np.cumsum(counts) - counts
            rows[c_idx[order], np.arange(order.size) - np.repeat(starts, counts)] = r_idx[order]
            del r_idx, c_idx, order
            KB = np.empty((n, k), np.result_type(self.K.dtype, B.dtype))
            K = self.K
            for t in range(self.max_FW_iter):
                f = 2.0 / (t + 2.0)
                if self.fw == "exact" or t == 0 or (self.refresh > 0 and t % self.refresh == 0):
                    _csr_times_sparse(K.indptr, K.indices, K.data, *_support_csr(B, rows, counts), KB)
                    P = KB.dot(t1)
                    amins, nans = _argmin_rows(P, t2, self._parts)
                else:
                    S = _gather_columns(self._csc.indptr, self._csc.indices, self._csc.data, amins, n)
                    amins, nans = _incremental_rows(P, t2, *S, t1, f_prev, self._parts)
                self._check(nans, "B")
                _scale_support(B, rows, counts, amins, f)
                f_prev = f
            return B

        # ---------------------------------------------------------------------------------------- GPU updates
        def _gpu_updateA(self, B, A_prev):
            cp = self._gpu.cp
            A = cp.asarray(A_prev, dtype=cp.float64)
            Bd = cp.asarray(B, dtype=cp.float64)
            n = A.shape[1]
            t2 = self._gpu.times(Bd).T
            t1 = t2.dot(Bd)
            del Bd
            cols = cp.arange(n)
            lam = self.l2_penalty
            Q = t1.dot(A)
            for t in range(self.max_FW_iter):
                G = 2.0 * (Q - t2) - lam * A
                amins = cp.argmin(G, axis=0)
                del G
                f = 2.0 / (t + 2.0)
                A = (1.0 - f) * A
                A[amins, cols] += f
                # columns still on the vertex picked first, whose Q is kept exact (see _incremental_columns)
                single = cp.ones(n, bool) if t == 0 else single & (amins == first)
                first = amins if t == 0 else first
                if t + 1 < self.max_FW_iter:
                    if self.fw == "exact" or (self.refresh > 0 and (t + 1) % self.refresh == 0):
                        Q = t1.dot(A)
                    else:
                        Q = (1.0 - f) * Q + f * t1[:, amins]
                        Q[:, single] = t1[:, amins[single]] * A[amins[single], cols[single]]
            return cp.asnumpy(A)

        def _gpu_updateB(self, A, B_prev):
            cp = self._gpu.cp
            Ad = cp.asarray(A, dtype=cp.float64)
            B = cp.asarray(B_prev, dtype=cp.float64)
            k = Ad.shape[0]
            t1 = Ad.dot(Ad.T)
            t2 = self._gpu.times(cp.ascontiguousarray(Ad.T))
            del Ad
            cols = cp.arange(k)
            P = self._gpu.times(B).dot(t1)
            for t in range(self.max_FW_iter):
                G = 2.0 * (P - t2)
                amins = cp.argmin(G, axis=0)
                del G
                f = 2.0 / (t + 2.0)
                B = (1.0 - f) * B
                B[amins, cols] += f
                if t + 1 < self.max_FW_iter:
                    if self.fw == "exact" or (self.refresh > 0 and (t + 1) % self.refresh == 0):
                        P = self._gpu.times(B).dot(t1)
                    else:
                        P = (1.0 - f) * P + f * self._gpu.columns_times(amins, t1)
            return cp.asnumpy(B)

        # ---------------------------------------------------------------------------------------- objective
        def compute_RSS(self, A=None, B=None):
            """Upstream's reduced RSS, with K.B from the sparse product (bitwise the same)."""
            if A is None:
                A = self.A_
            if B is None:
                B = self.B_
            if A is None or B is None:
                raise RuntimeError("Either assignment matrix A or archetype matrix B is None.")
            KB = self._K_times(B)
            cross = float((KB * A.T).sum())
            C = B.T.dot(KB)
            D = A.dot(A.T)
            quad = float((C * D).sum())
            val = self._Mnorm2 - 2.0 * cross + quad
            return float(np.sqrt(max(val, 0.0)))

        # ---------------------------------------------------------------------------------------- driving
        def initialize(self, initial_archetypes=None, initial_assignments=None):
            if self.fw == "incremental" and self.device == "cpu":
                self._csc = self.K.tocsc()
            if self.device == "gpu" and self._gpu is None:
                self._gpu = _Device(self.K)
            super().initialize(initial_archetypes=initial_archetypes, initial_assignments=initial_assignments)

        def step(self):
            start = time.perf_counter()
            super().step()
            seconds = time.perf_counter() - start
            self.iteration_seconds.append(seconds)
            if self.progress is not None:
                self.progress(f"iteration {len(self.iteration_seconds)}: RSS {self.RSS_iters[-1]:.6f}, "
                              f"{seconds:.1f} s")

    return FastSEACellsModel
