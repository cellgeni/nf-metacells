"""GPU smoke test of the metaq GPU image: the module's driver trains MetaQ on the GPU as well as on the CPU.

Synthetic data: 3000 cells of 8 types, negative binomial counts of 2000 genes, 40 metacells (75 cells each). The GPU's
random streams differ from the CPU's, so the partitions differ: the check asks for metacells as pure as the CPU's
(purity >= 0.95 on both) and reports the ARI between the devices, and between two GPU runs, without judging them.
Prints one SMOKE_REPORT JSON line; exits non-zero when a check fails.

    python tests/gpu/smoke_metaq.py     (from the repository root)
"""

import json
import sys
import tempfile
import time
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.metrics import adjusted_rand_score

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "modules/cellgeni/metaq/resources/usr/bin"))
import metaq_membership  # noqa: E402

report = {"image": "metaq-gpu", "ok": True}
rng = np.random.default_rng(0)
n_cells, n_genes, n_types = 3000, 2000, 8
types = rng.integers(n_types, size=n_cells)
means = rng.gamma(0.5, 1.0, (n_types, n_genes))
for t in range(n_types):
    means[t, rng.choice(n_genes, 50, replace=False)] += 10.0
mu = means[types] * rng.uniform(0.5, 1.5, (n_cells, 1))
x = sp.csr_matrix(rng.negative_binomial(2, 2 / (2 + mu)).astype(np.float32))


def fit(work, name, gpu):
    start = time.time()
    args = ["--adata", str(work / "counts.h5ad"), "--prefix", str(work / name), "--metacell-size", "75"]
    metaq_membership.main(args + (["--gpu"] if gpu else []))
    labels = pd.read_csv(work / f"{name}.membership.csv")["metacell"].to_numpy()
    summary = json.loads((work / f"{name}.metaq.json").read_text())
    purity = float(pd.crosstab(labels, types).max(axis=1).sum() / n_cells)
    keys = ("n_metacells", "epochs", "early_stopped", "device", "peak_gpu_mb", "peak_rss_mb")
    return labels, {"seconds": round(time.time() - start, 1), "purity": round(purity, 4),
                    **{key: summary[key] for key in keys}}


try:
    import torch

    report.update(torch=torch.__version__, cuda=torch.version.cuda, device=torch.cuda.get_device_name(0))
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        ad.AnnData(X=x, obs=pd.DataFrame(index=[f"c{i}" for i in range(n_cells)]),
                   var=pd.DataFrame(index=[f"g{j}" for j in range(n_genes)])).write_h5ad(work / "counts.h5ad")
        gpu_labels, report["gpu"] = fit(work, "gpu", gpu=True)
        gpu_again, report["gpu_again"] = fit(work, "gpu_again", gpu=True)
        cpu_labels, report["cpu"] = fit(work, "cpu", gpu=False)
    report["ari_cpu_gpu"] = round(float(adjusted_rand_score(cpu_labels, gpu_labels)), 4)
    report["ari_gpu_gpu"] = round(float(adjusted_rand_score(gpu_labels, gpu_again)), 4)
    report["ok"] = (report["gpu"]["device"] != "cpu" and report["gpu"]["purity"] >= 0.95
                    and report["cpu"]["purity"] >= 0.95 and report["gpu"]["n_metacells"] > n_types)
except Exception as error:
    report.update(ok=False, error=f"{type(error).__name__}: {str(error)[:300]}")
print("SMOKE_REPORT " + json.dumps(report), flush=True)
sys.exit(0 if report["ok"] else 1)
