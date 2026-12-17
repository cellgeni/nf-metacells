"""CPU/GPU parity of the method step scripts (seacells, hmetacells) on a synthetic embedding.

The two methods run in different images, so each is its own check:

    python tests/gpu/parity_methods.py seacells      (in the seacells GPU image)
    python tests/gpu/parity_methods.py hmetacells    (in the rapids-singlecell image)

Both run the step script on CPU and with --gpu and require the summary to record the device that produced the
partition. seacells (2.1): the kernel and the initial archetypes are built on the CPU and the GPU runs the
Frank-Wolfe updates in float64, so the GPU must give the CPU's partition and RSS exactly, with --fw exact and with
--fw incremental; purity against the generating clusters (>= 0.95) and the metacell count are checked too.
hmetacells: the GPU changes only how the kNN graph of each group is built, and the subclusters here are far enough
apart that the graphs should agree, so the two cuts are compared directly (ARI >= 0.9). Prints one SMOKE_REPORT
JSON line; exits non-zero when a check fails.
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
from sklearn.metrics import adjusted_rand_score

ROOT = Path(__file__).resolve().parents[2]

N_METACELLS = 40  # seacells, over 3000 cells
N_MIN, N_MAX = 5, 60  # hmetacells, over groups of 300


def step(method: str):
    """The method's step script, imported from its module (shared/python must be on PYTHONPATH)."""
    path = ROOT / f"modules/cellgeni/{method}/resources/usr/bin/{method}_membership.py"
    sys.path.insert(0, str(path.parent))  # its sibling modules (seacells_fit.py), as when run from bin/
    spec = importlib.util.spec_from_file_location(f"{method}_membership", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def write_base(path: str, embedding: np.ndarray, obs: dict) -> None:
    """A base object holding the embedding in obsm/X_pca, which is where a step output would put it."""
    n_obs = embedding.shape[0]
    ad.AnnData(
        np.zeros((n_obs, 1), dtype=np.float32),
        obs=pd.DataFrame(obs, index=[f"c{i}" for i in range(n_obs)]),
        var=pd.DataFrame(index=["g0"]),
        obsm={"X_pca": embedding},
    ).write_h5ad(path)


def seacells_data() -> tuple[np.ndarray, dict, np.ndarray]:
    """3000 cells in 8 Gaussian clusters on a 20-dimensional embedding (the smoke test's data)."""
    rng = np.random.default_rng(0)
    n_cells, n_dims, n_clusters = 3000, 20, 8
    centres = rng.normal(scale=4, size=(n_clusters, n_dims))
    truth = rng.integers(0, n_clusters, n_cells)
    return (centres[truth] + rng.normal(size=(n_cells, n_dims))).astype(np.float32), {}, truth


def hmetacells_data() -> tuple[np.ndarray, dict, np.ndarray]:
    """5 cell types of 300 cells, each 6 subclusters of 50 on a 10-dimensional embedding.

    The subclusters sit about 11 apart with unit spread, so a cell's 15 nearest neighbours come from its own
    subcluster and both devices should cut the same way. Each group is cut on its own, so the types need no
    separation of their own.
    """
    rng = np.random.default_rng(0)
    n_types, n_sub, n_each, n_dims = 5, 6, 50, 10
    blocks, truth, celltype = [], [], []
    for cell_type in range(n_types):
        for sub in range(n_sub):
            centre = rng.normal(scale=2.5, size=n_dims)
            blocks.append(centre + rng.normal(size=(n_each, n_dims)))
            truth += [cell_type * n_sub + sub] * n_each
            celltype += [f"T{cell_type}"] * n_each
    return np.vstack(blocks).astype(np.float32), {"celltype": celltype}, np.array(truth)


def run(method: str, prefix: str, gpu: bool, args: list[str]) -> tuple[np.ndarray, dict, float]:
    """Run the step script as the module does and read back its two output files."""
    started = time.time()
    status = step(method).main(["--adata", "base.h5ad", "--prefix", prefix, *args, *(["--gpu"] if gpu else [])])
    if status != 0:
        raise RuntimeError(f"{method}_membership.py exited {status}")
    # An unassigned cell is an empty field, which pandas would otherwise read as a missing value
    labels = pd.read_csv(f"{prefix}.membership.csv", keep_default_na=False)["metacell"].to_numpy(dtype=str)
    with open(f"{prefix}.{method}.json") as handle:
        return labels, json.load(handle), round(time.time() - started, 1)


def purity(labels: np.ndarray, truth: np.ndarray) -> float:
    """Mean share of a metacell's cells that come from its commonest generating cluster."""
    shares = [np.bincount(truth[labels == m]).max() / (labels == m).sum() for m in np.unique(labels) if m]
    return round(float(np.mean(shares)), 4)


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1 or argv[0] not in ("seacells", "hmetacells"):
        raise SystemExit(__doc__)
    method = argv[0]
    report = {"check": f"parity_{method}", "ok": True}

    def check(name, value, ok):
        report[name] = value
        report["ok"] = report["ok"] and bool(ok)

    try:
        with tempfile.TemporaryDirectory() as tmp:
            os.chdir(tmp)
            if method == "seacells":
                embedding, obs, truth = seacells_data()
                args = ["--embedding-key", "obsm/X_pca", "--n-metacells", str(N_METACELLS)]
            else:
                embedding, obs, truth = hmetacells_data()
                args = ["--embedding-key", "obsm/X_pca", "--constrain-by", "celltype", "--method", "paris",
                        "--n-min", str(N_MIN), "--n-max", str(N_MAX)]
            write_base("base.h5ad", embedding, obs)

            cpu, cpu_summary, report["cpu_s"] = run(method, "cpu", False, args)
            gpu, gpu_summary, report["gpu_s"] = run(method, "gpu", True, args)
            report["ari_cpu_gpu"] = round(float(adjusted_rand_score(cpu, gpu)), 4)
            report["purity_cpu"] = purity(cpu, truth)
            report["n_metacells"] = {"cpu": cpu_summary["n_metacells"], "gpu": gpu_summary["n_metacells"]}
            check("purity_gpu", purity(gpu, truth), purity(gpu, truth) >= 0.95)
            # The device the partition came from, not the one asked for: a seacells cuSPARSE fallback lands on
            # the CPU, and a check that read a CPU result as a GPU one would pass without touching the device
            recorded = bool(gpu_summary["gpu"]) and not gpu_summary.get("gpu_fallback", False)
            check("device_recorded", recorded, recorded)

            if method == "seacells":
                check("labels_equal", bool(np.array_equal(cpu, gpu)), np.array_equal(cpu, gpu))
                check("rss_equal", gpu_summary["rss"] == cpu_summary["rss"], gpu_summary["rss"] == cpu_summary["rss"])
                check("n_metacells_requested", gpu_summary["n_metacells"],
                      gpu_summary["n_metacells"] == N_METACELLS)
                inc, inc_summary, report["gpu_incremental_s"] = run(method, "inc", True, [*args, "--fw", "incremental"])
                check("incremental_labels_equal", bool(np.array_equal(cpu, inc)), np.array_equal(cpu, inc))
                check("incremental_rss_equal", inc_summary["rss"] == cpu_summary["rss"],
                      inc_summary["rss"] == cpu_summary["rss"])
            else:
                check("ari_agrees", report["ari_cpu_gpu"], report["ari_cpu_gpu"] >= 0.9)
                check("largest_metacell", gpu_summary["metacell_size"]["max"],
                      gpu_summary["metacell_size"]["max"] <= N_MAX)
                check("unassigned", gpu_summary["unassigned"], gpu_summary["unassigned"] == 0)
                check("n_groups", gpu_summary["n_groups"], gpu_summary["n_groups"] == 5)
    except Exception as error:  # noqa: BLE001 - the report is the only output, so no traceback escapes
        report.update(ok=False, error=f"{type(error).__name__}: {str(error)[:300]}")

    print("SMOKE_REPORT " + json.dumps(report), flush=True)
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
