"""Copy the PBMC10K run's metacell figures and numbers into the documentation site.

    python3 collect_figures.py <outdir> <docs>

For every embedding in <outdir>/index/plots.csv (pca, lsi), the pipeline's UMAP figures (placed by --plot_placement
knn, the default) go to <docs>/assets/pbmc10k/<run>.<method>.knn.png and <run>.compare.knn.png. An embedding's
methods are those that ran on it and those that ran on its dataset's counts (run gex_counts or atac_counts), which the
pipeline measures and draws in the dataset's first space (runs.csv order), as here. The same memberships
are drawn again with the other placements, mean and transform, by the pipeline's own plot script (METACELLS_PLOT's,
with its arguments), into <run>.<method>.<placement>.png and <run>.compare.<placement>.png. The pipeline's t-SNE is
computed inside its figure task and not kept, so the t-SNE figures (knn and mean, into
<run>.<method>.tsne.<placement>.png) are drawn from one t-SNE computed here by the plot script's own function with the
same arguments; the pipeline's t-SNE figures must exist.

<docs>/_data/pbmc10k.json gets the numbers the method pages read as site.data.pbmc10k:
  n_obs, label_key, labels      the cells and their CellTypist labels
  runs.<run>                    modality, key, n_dims, figures.<placement>.<method|compare>,
                                methods.<method>: run (the embedding's, or <modality>_counts), metacells, sizes,
                                coverage, unassigned, metric medians, device, runtime (from the trace), iterations
                                and convergence (SEACells), below_n_min (hmetacells), approx (SuperCell), outliers
                                and excluded cells (MC2), chunks (EpiCarousel), singletons (LSMetacell), epochs
                                (MetaQ),
                                placement.<method>.<placement>: on_own (share of metacells whose nearest cell is
                                one of their own) and median_gap (UMAP distance to the nearest own cell),
                                plot_runtime_s.<layout> (the figure task), tsne.figures.<placement>.<method|compare>
                                and tsne.placement.<method>.<placement> (knn and mean)
  cells.<modality>              the single cells' counts: shape, density, median counts and features per cell
  aggregates.<run>.<method>.<modality>   the same for each metacell object
"""

import csv
import json
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

LABELS = "celltype"
PLACEMENTS = ("knn", "mean", "transform")
TSNE_PLACEMENTS = ("knn", "mean")
BIN = Path(__file__).resolve().parents[3] / "modules/cellgeni/metacells/plot/resources/usr/bin"
PLOT = BIN / "metacells_plot.py"
PLOT_ARGS = ["--labels", LABELS, "--seed", "0"]  # METACELLS_PLOT's ext.args with pbmc10k.config's params
PROCESSES = {"seacells": "SEACELLS", "hmetacells": "HMETACELLS", "supercell": "SUPERCELL", "mc2": "MC2",
             "epicarousel": "EPICAROUSEL", "lsmetacell": "LSMETACELL", "metaq": "METAQ"}


def rows_of(outdir: Path, name: str) -> list[dict]:
    return rows_of_top(outdir, f"index/{name}")


def rows_of_top(outdir: Path, name: str) -> list[dict]:
    with open(outdir / name, newline="") as handle:
        return list(csv.DictReader(handle))


def seconds(text: str) -> float | None:
    """Nextflow's trace durations ('1h 2m 3s', '4.5s', '350ms') in seconds."""
    if not text or text == "-":
        return None
    units = {"ms": 0.001, "s": 1, "m": 60, "h": 3600, "d": 86400}
    total = 0.0
    for value, unit in re.findall(r"([\d.]+)\s*(ms|s|m|h|d)", text):
        total += float(value) * units[unit]
    return round(total, 1)


def runtimes(outdir: Path) -> dict[str, float]:
    """Each method task's run time, by its name in the trace (the latest record of a name wins)."""
    trace = outdir / "pipeline_info" / "trace.txt"
    found = {}
    if trace.exists():
        with open(trace, newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if row.get("status") in ("COMPLETED", "CACHED"):
                    found[row["name"]] = seconds(row.get("realtime", ""))
    return found


def counts_summary(path: Path, key: str = "X") -> dict:
    import anndata as ad
    import numpy as np
    from scipy import sparse

    adata = ad.read_h5ad(path, backed=None)
    matrix = adata.X if key == "X" else adata.layers[key.split("/", 1)[1]]
    matrix = sparse.csr_matrix(matrix)
    matrix.eliminate_zeros()
    n_obs, n_vars = matrix.shape
    return {
        "n_obs": int(n_obs),
        "n_vars": int(n_vars),
        "nnz": int(matrix.nnz),
        "density": matrix.nnz / (n_obs * n_vars),
        "size_mb": round(path.stat().st_size / 1e6, 1),
        "median_counts": float(np.median(np.asarray(matrix.sum(axis=1)).ravel())),
        "median_features": float(np.median(np.diff(matrix.indptr))),
    }


def placement_stats(embedding, coords, memberships: dict, placements=PLACEMENTS) -> dict:
    """For each method and placement: how often a metacell's dot lands nearest one of its own cells, and how far it
    is from them, with the plot script's own placement functions."""
    import numpy as np
    from sklearn.neighbors import NearestNeighbors

    sys.path.insert(0, str(BIN))
    import metacells_plot as mp

    placers = {"mean": None, "knn": mp.knn_placer(embedding, coords, 10)}
    if "transform" in placements:
        placers["transform"] = mp.transform_placer(embedding, coords, 15, 0.5, 0)
    nearest = NearestNeighbors(n_neighbors=1).fit(coords)
    stats = {}
    for method, membership in memberships.items():
        for placement, place in placers.items():
            points = mp.metacell_points(coords, membership, None, place)
            _, index = nearest.kneighbors(points[["x", "y"]].to_numpy())
            own = membership[index[:, 0]] == points.index.to_numpy()
            gaps = []
            for name, (x, y) in zip(points.index, points[["x", "y"]].to_numpy()):
                cells = coords[membership == name]
                gaps.append(float(np.min(np.hypot(cells[:, 0] - x, cells[:, 1] - y))))
            stats.setdefault(method, {})[placement] = {"on_own": float(own.mean()),
                                                       "median_gap": float(np.median(gaps))}
    return stats


def main(outdir: Path, docs: Path) -> None:
    import anndata as ad
    import numpy as np

    sys.path.insert(0, str(BIN))
    import metacells_plot as mp

    assets = docs / "assets" / "pbmc10k"
    assets.mkdir(parents=True, exist_ok=True)
    embeddings = {r["id"]: r for r in rows_of(outdir, "embeddings.csv")}
    memberships = rows_of(outdir, "memberships.csv")
    metrics = {r["id"]: r for r in rows_of(outdir, "metrics.csv")}
    datasets = rows_of(outdir, "datasets.csv")
    trace = runtimes(outdir)
    order = [r["run"] for r in rows_of_top(outdir, "runs.csv")]

    def space_of(m: dict) -> str:
        """The space a membership is drawn in: its own, or for a counts membership its dataset's first."""
        if not m["run"].endswith("_counts"):
            return f"{m['dataset']}.{m['run']}"
        own = [e for e in embeddings.values() if e["dataset"] == m["dataset"]]
        first = min(own, key=lambda e: (order.index(e["run"]) if e["run"] in order else len(order), e["run"]))
        return first["id"]

    gex = next(d for d in datasets if d["modality"] == "gex")
    obs = ad.read_h5ad(gex["adata"], backed="r").obs
    labels = obs[LABELS].astype(str) if LABELS in obs else None
    numbers: dict = {"n_obs": int(gex["n_obs"]), "label_key": LABELS,
                     "labels": int(labels.nunique()) if labels is not None else 0, "runs": {}}

    plots = rows_of(outdir, "plots.csv")
    for plot in (p for p in plots if p["layout"] == "umap"):
        space_id = f"{plot['dataset']}.{plot['run']}"
        space = embeddings[space_id]
        run = plot["run"]
        mine = sorted((m for m in memberships if space_of(m) == space_id), key=lambda m: m["method"])
        methods = [m["method"] for m in mine]
        folder = outdir / plot["dir"] / "plots" / "umap"
        figures = {"knn": {}}
        for method in methods:
            shutil.copyfile(folder / f"{run}.{method}.metacells.png", assets / f"{run}.{method}.knn.png")
            figures["knn"][method] = f"assets/pbmc10k/{run}.{method}.knn.png"
        if len(methods) > 1:
            shutil.copyfile(folder / f"{run}.compare.metacells.png", assets / f"{run}.compare.knn.png")
            figures["knn"]["compare"] = f"assets/pbmc10k/{run}.compare.knn.png"

        # The other placements, drawn by the pipeline's own script with its arguments
        obj = space["embeddings"]
        for placement in PLACEMENTS[1:]:
            with tempfile.TemporaryDirectory() as tmp:
                # not -I: the script imports scio.py from its own folder, as the module runs it
                command = [sys.executable, str(PLOT), "--adata", obj, "--prefix", f"{tmp}/{run}",
                           "--embedding-key", f"obsm/{space['key']}", "--layout", "umap", "--coords", obj,
                           "--coords-key", f"obsm/{space['umap_key']}",
                           "--membership", *[m["membership"] for m in mine],
                           "--names", *methods, "--placement", placement, *PLOT_ARGS]
                subprocess.run(command, check=True)
                figures[placement] = {}
                for method in methods + (["compare"] if len(methods) > 1 else []):
                    target = assets / f"{run}.{method}.{placement}.png"
                    shutil.copyfile(Path(tmp) / f"{run}.{method}.metacells.png", target)
                    figures[placement][method] = f"assets/pbmc10k/{target.name}"

        # The numbers of each method run: its evaluation, its own summary and its task's run time
        entry = {"modality": space["modality"], "key": space["key"], "figures": figures, "methods": {}}
        data = ad.read_h5ad(obj, backed="r")
        embedding = np.asarray(data.obsm[space["key"]], dtype=np.float64)
        coords = np.asarray(data.obsm[space["umap_key"]], dtype=np.float64)
        entry["n_dims"] = int(embedding.shape[1])
        tables = {}
        for m in mine:
            run_id = m["id"]
            task = run_id.rsplit(".", 1)[0]  # the method task's id: the space, or <dataset>.<modality>_counts
            folder_m = Path(metrics[run_id]["metrics"]).parent
            evaluation = json.loads((folder_m / f"{run_id}.evaluate.json").read_text())
            summary = json.loads((folder_m / f"{run_id}.json").read_text())
            numbers_m = {
                "run": m["run"],
                "n_metacells": evaluation["n_metacells"],
                "size": evaluation["metacell_size"],
                "coverage": evaluation["coverage"],
                "unassigned": summary.get("unassigned"),
                "compactness": evaluation["median"].get("compactness"),
                "separation": evaluation["median"].get("separation"),
                "purity": evaluation["median"].get("purity"),
                "device": "gpu" if summary.get("gpu") else "cpu",
                "runtime_s": trace.get(f"METACELLS:{PROCESSES[m['method']]} ({task})"),
            }
            if m["method"] == "seacells":
                numbers_m.update(iterations=summary.get("n_iterations"), converged=summary.get("converged"))
            elif m["method"] == "hmetacells":
                numbers_m.update(below_n_min=summary.get("below_n_min"), n_min=summary.get("n_min"),
                                 n_max=summary.get("n_max"), hierarchy=summary.get("hierarchy"))
            elif m["method"] == "supercell":
                numbers_m.update(approx=summary.get("approx"), requested=summary.get("requested_metacells"))
            elif m["method"] == "mc2":
                numbers_m.update(outliers=summary.get("outliers"), excluded=summary.get("excluded_cells"))
            elif m["method"] == "epicarousel":
                numbers_m.update(chunks=(summary.get("chunks") or {}).get("n"),
                                 requested=summary.get("requested_metacells"))
            elif m["method"] == "lsmetacell":
                numbers_m.update(singletons=summary.get("singletons"), groups=summary.get("n_groups"))
            elif m["method"] == "metaq":
                numbers_m.update(epochs=summary.get("epochs"), early_stopped=summary.get("early_stopped"))
            entry["methods"][m["method"]] = numbers_m
            tables[m["method"]] = mp.read_membership(m["membership"], data.obs_names)
        entry["placement"] = placement_stats(embedding, coords, tables)
        entry["plot_runtime_s"] = {layout: trace.get(f"METACELLS:METACELLS_PLOT ({space_id}.{layout})")
                                   for layout in ("umap", "tsne")}

        # The t-SNE: the pipeline's figures, then one t-SNE drawn here for every placement and the numbers
        if any(p["layout"] == "tsne" and p["dataset"] == plot["dataset"] and p["run"] == run for p in plots):
            pipeline_figures = outdir / plot["dir"] / "plots" / "tsne"
            for method in methods:
                if not (pipeline_figures / f"{run}.{method}.metacells.png").exists():
                    raise SystemExit(f"no t-SNE figure of {method} on {run} in {pipeline_figures}")
            tsne = mp.tsne_of(embedding, 30.0, 0)
            entry["tsne"] = {"figures": {}, "placement": placement_stats(embedding, tsne, tables, TSNE_PLACEMENTS)}
            with tempfile.TemporaryDirectory() as tmp:
                coords_file = Path(tmp) / "tsne.h5ad"
                ad.AnnData(obs=data.obs[[]].copy(), obsm={"X_tsne": tsne}).write_h5ad(coords_file)
                for placement in TSNE_PLACEMENTS:
                    command = [sys.executable, str(PLOT), "--adata", obj, "--prefix", f"{tmp}/{run}",
                               "--embedding-key", f"obsm/{space['key']}", "--layout", "tsne",
                               "--coords", str(coords_file), "--coords-key", "obsm/X_tsne",
                               "--membership", *[m["membership"] for m in mine], "--names", *methods,
                               "--placement", placement, *PLOT_ARGS]
                    subprocess.run(command, check=True)
                    entry["tsne"]["figures"][placement] = {}
                    for method in methods + (["compare"] if len(methods) > 1 else []):
                        target = assets / f"{run}.{method}.tsne.{placement}.png"
                        shutil.copyfile(Path(tmp) / f"{run}.{method}.metacells.png", target)
                        entry["tsne"]["figures"][placement][method] = f"assets/pbmc10k/{target.name}"
        numbers["runs"][run] = entry

    numbers["cells"] = {d["modality"]: counts_summary(Path(d["adata"])) for d in datasets}
    numbers["aggregates"] = {
        f"{r['run']}.{r['method']}.{r['modality']}": counts_summary(Path(r["metacells"]))
        for r in sorted(rows_of(outdir, "metacells.csv"), key=lambda r: (r["run"], r["method"], r["modality"]))
    }

    out = docs / "_data"
    out.mkdir(exist_ok=True)
    (out / "pbmc10k.json").write_text(json.dumps(numbers, indent=2, sort_keys=True) + "\n")
    print(f"{len(numbers['runs'])} embeddings, {len(numbers['aggregates'])} aggregates: figures in {assets}, "
          f"numbers in {out / 'pbmc10k.json'}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    main(Path(sys.argv[1]), Path(sys.argv[2]))
