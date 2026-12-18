"""GPU smoke test of the rapids-singlecell image: the CUDA stack runs on the farm driver (550, CUDA 12.4).

Covers the GPU paths nf-metacells uses: cuML/cuVS neighbours on an embedding (hmetacells), rapids-singlecell's
aggregate (scanpy/aggregate), the scio GPU helpers and scikit-network (hmetacells' hierarchies, on the CPU).
Prints one SMOKE_REPORT JSON line; exits non-zero when a check fails.

    python tests/gpu/smoke_rapids.py        (with shared/python on PYTHONPATH for the scio checks)
"""

import json
import sys
import time

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

report = {"image": "rapids-singlecell", "ok": True}
started = time.time()


def check(name, fn):
    t = time.time()
    try:
        value = fn()
        import cupy

        cupy.cuda.Stream.null.synchronize()
        report[name] = round(time.time() - t, 3) if value is None else value
    except Exception as error:  # report every failing check, not only the first
        report[name] = f"FAILED {type(error).__name__}: {str(error)[:200]}"
        report["ok"] = False


rng = np.random.default_rng(0)
n_cells, n_genes, k = 20000, 3000, 8
labels = rng.integers(0, k, n_cells)
counts = sp.csr_matrix(rng.poisson(rng.gamma(0.6, 1.5, size=(k, n_genes))[labels]).astype(np.float32))
adata = ad.AnnData(counts)

import cupy as cp  # noqa: E402

props = cp.cuda.runtime.getDeviceProperties(0)
report.update(
    device=props["name"].decode(),
    compute_capability=f"{props['major']}.{props['minor']}",
    driver=cp.cuda.runtime.driverGetVersion(),
    runtime=cp.cuda.runtime.runtimeGetVersion(),
)

try:
    import scio

    def scio_round_trip():
        if (scio.to_cpu(scio.to_gpu(counts)) != counts).nnz:
            raise ValueError("to_gpu/to_cpu changed the matrix")

    check("scio_gpu_init", lambda: scio.gpu_init())
    check("scio_round_trip", scio_round_trip)
except ImportError:
    import rmm
    from rmm.allocators.cupy import rmm_cupy_allocator

    rmm.reinitialize(managed_memory=True, pool_allocator=False)
    cp.cuda.set_allocator(rmm_cupy_allocator)
    report["scio"] = "not on PYTHONPATH"

import rapids_singlecell as rsc  # noqa: E402

embedding = rng.normal(size=(n_cells, 30)).astype(np.float32) + 4 * rng.normal(size=(k, 30)).astype(np.float32)[labels]
cells = ad.AnnData(np.zeros((n_cells, 1), dtype=np.float32), obsm={"X_pca": embedding})
check("neighbors", lambda: rsc.pp.neighbors(cells, n_neighbors=15, use_rep="X_pca"))
adata.obs["metacell"] = pd.Categorical(labels.astype(str))
check("to_gpu", lambda: rsc.get.anndata_to_GPU(adata))
check("aggregate_sum", lambda: rsc.get.aggregate(adata, by="metacell", func="sum", return_sparse=True) and None)


def sknetwork():
    import sknetwork  # hmetacells hierarchies (CPU code in the GPU image)

    return sknetwork.__version__


check("sknetwork", sknetwork)
report["total_s"] = round(time.time() - started, 1)
print("SMOKE_REPORT " + json.dumps(report), flush=True)
sys.exit(0 if report["ok"] else 1)
