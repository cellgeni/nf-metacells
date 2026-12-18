"""CPU/GPU parity of scanpy/aggregate's step script on synthetic sparse counts (in the rapids-singlecell image).

The CPU path sums with an indicator matrix product, the GPU path with rapids-singlecell's get.aggregate (sparse
output). Both must write CSR float32 with the same metacells in the same order, equal sums and non-zero counts
(integer counts sum exactly in float64), means and variances within float32 rounding, and a one-cell metacell's
variance at 0. Prints one SMOKE_REPORT JSON line; exits non-zero when a check fails.

    python tests/gpu/parity_aggregate.py        (with shared/python on PYTHONPATH)
"""

import importlib.util
import json
import os
import sys
import tempfile
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "modules/cellgeni/scanpy/aggregate/resources/usr/bin/scanpy_aggregate.py"
FUNCS = ["sum", "mean", "count_nonzero", "var"]
TOLERANCE = {"sum": 0.0, "count_nonzero": 0.0, "mean": 1e-6, "var": 1e-5}  # relative to the largest value


def aggregate(args: list[str]) -> int:
    spec = importlib.util.spec_from_file_location("scanpy_aggregate", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.main(args)


def write_inputs() -> None:
    """5000 cells x 20000 features at 2% density (integer counts 1-4), 60 metacells, 50 unassigned cells and one
    metacell of a single cell."""
    rng = np.random.default_rng(0)
    n_cells, n_features, n_metacells = 5000, 20000, 60
    counts = sp.random(n_cells, n_features, density=0.02, format="csr", rng=rng,
                       data_rvs=lambda size: rng.integers(1, 5, size)).astype(np.float32)
    names = [f"c{i}" for i in range(n_cells)]
    ad.AnnData(counts, obs=pd.DataFrame(index=names),
               var=pd.DataFrame(index=[f"f{j}" for j in range(n_features)])).write_h5ad("base.h5ad")
    labels = np.array([f"mc{i}" for i in rng.integers(0, n_metacells, n_cells)], dtype=object)
    labels[:50] = ""
    labels[50] = "single"
    pd.DataFrame({"barcode": names, "metacell": labels}).to_csv("membership.csv", index=False)


def main() -> int:
    report = {"check": "parity_aggregate", "ok": True}

    def check(name, value, ok):
        report[name] = value
        report["ok"] = report["ok"] and bool(ok)

    try:
        with tempfile.TemporaryDirectory() as tmp:
            os.chdir(tmp)
            write_inputs()
            out = {}
            for device, extra in (("cpu", []), ("gpu", ["--gpu"])):
                started = time.time()
                status = aggregate(["--adata", "base.h5ad", "--prefix", device, "--membership", "membership.csv",
                                    "--funcs", ",".join(FUNCS), *extra])
                report[f"{device}_s"] = round(time.time() - started, 1)
                if status != 0:
                    raise RuntimeError(f"scanpy_aggregate.py {' '.join(extra)} exited {status}")
                out[device] = ad.read_h5ad(f"{device}.aggregate.h5ad")
            cpu, gpu = out["cpu"], out["gpu"]

            same = list(cpu.obs_names) == list(gpu.obs_names)
            check("same_metacells", same, same)
            recorded = json.loads(gpu.uns["nf_metacells"]["aggregate"])["params"]["gpu"]
            check("device_recorded", recorded, recorded is True)
            single = list(gpu.obs_names).index("single")
            for name in FUNCS:
                a, b = (o.X if name == "sum" else o.layers[name] for o in (cpu, gpu))
                csr = all(sp.issparse(m) and m.format == "csr" and m.dtype == np.float32 for m in (a, b))
                check(f"{name}_csr_float32", csr, csr)
                scale = max(float(abs(a).max()), 1e-12)
                diff = float(abs(a - b).max()) / scale
                check(f"{name}_max_rel_diff", diff, diff <= TOLERANCE[name])
            zero = gpu.layers["var"][single].nnz == 0 and cpu.layers["var"][single].nnz == 0
            check("single_cell_var_zero", zero, zero)
    except Exception as error:  # noqa: BLE001 - the report is the only output, so no traceback escapes
        report.update(ok=False, error=f"{type(error).__name__}: {str(error)[:300]}")

    print("SMOKE_REPORT " + json.dumps(report), flush=True)
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
