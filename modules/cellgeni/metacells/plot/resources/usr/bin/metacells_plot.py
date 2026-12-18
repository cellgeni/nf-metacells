#!/usr/bin/env python3
"""Metacells drawn on a UMAP of the cells: `<prefix>.<name>.metacells.png` per membership and, with more than one,
`<prefix>.compare.metacells.png` with a panel each.

The cells are small points, coloured by --labels when given. Each metacell is a larger point at the mean UMAP
position of its cells, sized by its cell count and coloured by its cells' majority label, as SEACells' plot_2D draws
them. The UMAP is read from --umap (element --umap-key) when given; otherwise it is computed once from the embedding
the methods ran on (a kNN graph, then UMAP, seeded), so every membership is drawn on the same layout. The membership
tables are the methods' `barcode,metacell` contract; cells they leave unassigned are drawn but belong to no metacell.
"""

import argparse
import re
import sys

import numpy as np
import pandas as pd

import scio

STEP = "plot"
GREY = "#c8c8c8"


def safe(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.+-]", "_", str(name))


def read_membership(path: str, obs_names) -> np.ndarray:
    """Each cell's metacell, '' for the unassigned (empty in the table or not in it at all)."""
    table = pd.read_csv(path, dtype=str, keep_default_na=False)
    if list(table.columns[:2]) != ["barcode", "metacell"]:
        raise SystemExit(f"{path}: expected columns barcode,metacell, found {list(table.columns)}")
    membership = pd.Series(table["metacell"].to_numpy(), index=table["barcode"].to_numpy())
    membership = membership.reindex(obs_names).fillna("").to_numpy()
    if not (membership != "").any():
        raise SystemExit(f"{path}: none of its barcodes are cells of the object")
    return membership


def metacell_points(coords: np.ndarray, membership: np.ndarray, labels: np.ndarray | None) -> pd.DataFrame:
    """One row per metacell: the mean UMAP position of its cells, its cell count and its majority label."""
    assigned = membership != ""
    frame = pd.DataFrame({"metacell": membership[assigned], "x": coords[assigned, 0], "y": coords[assigned, 1]})
    points = frame.groupby("metacell", sort=True).agg(x=("x", "mean"), y=("y", "mean"), n_cells=("x", "size"))
    if labels is not None:
        known = pd.DataFrame({"metacell": membership[assigned], "label": labels[assigned]})
        known = known[known["label"] != ""]
        # ties go to the first label in sort order, as pandas' mode returns them (and metacells/evaluate reports)
        majority = known.groupby("metacell")["label"].agg(lambda values: values.mode().iat[0])
        points["label"] = majority.reindex(points.index).fillna("")
    return points


def umap_of(embedding: np.ndarray, n_neighbors: int, min_dist: float, seed: int) -> np.ndarray:
    import anndata as ad
    import scanpy as sc

    adata = ad.AnnData(obs=pd.DataFrame(index=[str(i) for i in range(embedding.shape[0])]),
                       obsm={"X_rep": embedding.astype(np.float32)})
    sc.pp.neighbors(adata, use_rep="X_rep", n_neighbors=min(n_neighbors, adata.n_obs - 1), random_state=seed)
    sc.tl.umap(adata, min_dist=min_dist, random_state=seed)
    return np.asarray(adata.obsm["X_umap"], dtype=np.float64)


def palette(categories: list[str]) -> dict[str, str]:
    from scanpy.plotting import palettes

    choices = palettes.default_20 if len(categories) <= 20 else (
        palettes.default_28 if len(categories) <= 28 else palettes.default_102)
    return {category: choices[i % len(choices)] for i, category in enumerate(categories)}


def draw(ax, coords, membership, labels, colours, title):
    """Cells, then metacells on top of them; returns the number of metacells drawn."""
    n = coords.shape[0]
    cell_size = float(np.clip(120000 / n, 0.3, 10))
    cell_colour = [colours.get(label, GREY) for label in labels] if labels is not None else GREY
    ax.scatter(coords[:, 0], coords[:, 1], s=cell_size, c=cell_colour, alpha=0.35 if labels is not None else 0.6,
               linewidths=0, rasterized=True)
    points = metacell_points(coords, membership, labels)
    sizes = points["n_cells"].to_numpy(dtype=float)
    face = [colours.get(label, "#3c3c3c") for label in points["label"]] if labels is not None else "#3c3c3c"
    ax.scatter(points["x"], points["y"], s=12 + 60 * sizes / sizes.max(), c=face, edgecolors="black",
               linewidths=0.4)
    ax.set_title(f"{title}: {len(points)} metacells, {int(sizes.sum())} of {n} cells", fontsize=10)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("UMAP 1")
    ax.set_ylabel("UMAP 2")
    return len(points)


def legend(ax, colours):
    """The label colours beside the (rightmost) panel, when there are few enough to read."""
    if not colours or len(colours) > 40:
        return
    from matplotlib.lines import Line2D

    handles = [Line2D([], [], marker="o", linestyle="", markersize=6, color=colour, label=label)
               for label, colour in colours.items()]
    ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=False, fontsize=8,
              ncols=1 if len(handles) <= 20 else 2)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--adata", required=True, help="base AnnData object (.h5ad or .zarr)")
    parser.add_argument("--prefix", required=True, help="output name prefix, usually the embedding's id")
    parser.add_argument("--membership", nargs="+", required=True, help="the methods' barcode,metacell tables")
    parser.add_argument("--names", nargs="+", required=True, help="a name per membership (the method)")
    parser.add_argument("--embedding", help="step output with the embedding (default: the base object)")
    parser.add_argument("--embedding-key", default="obsm/X_pca")
    parser.add_argument("--umap", help="object or step output with a 2-D UMAP of the cells (default: compute one)")
    parser.add_argument("--umap-key", default="obsm/X_umap")
    parser.add_argument("--labels", help="obs column to colour cells and metacells by")
    parser.add_argument("--n-neighbors", type=int, default=15)
    parser.add_argument("--min-dist", type=float, default=0.5)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--dpi", type=int, default=150)
    args = parser.parse_args(argv)
    scio.setup_logging()
    if len(args.membership) != len(args.names):
        raise SystemExit(f"{len(args.membership)} memberships but {len(args.names)} names")
    if len(set(args.names)) != len(args.names):
        raise SystemExit(f"names must be unique: {args.names}")

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if args.umap:
        coords = np.asarray(scio.Reader(args.adata, [args.umap]).read(args.umap_key), dtype=np.float64)
        reader = scio.Reader(args.adata, [])
    else:
        reader = scio.Reader(args.adata, [args.embedding])
        embedding = np.asarray(reader.read(args.embedding_key), dtype=np.float64)
        scio.log.info("UMAP of %s (%s x %s)", args.embedding_key, *embedding.shape)
        coords = umap_of(embedding, args.n_neighbors, args.min_dist, args.seed)
    if coords.ndim != 2 or coords.shape[1] < 2 or coords.shape[0] != reader.n_obs:
        raise SystemExit(f"the UMAP has shape {coords.shape} for {reader.n_obs} cells: expected ({reader.n_obs}, 2)")
    coords = coords[:, :2]

    labels = None
    colours = {}
    if args.labels:
        if reader.has(f"obs/{args.labels}"):
            values = pd.Series(reader.read(f"obs/{args.labels}")).astype("object")
            labels = values.where(values.notna(), "").astype(str).to_numpy()
            colours = palette(sorted(set(labels) - {""}))
        else:
            scio.log.warning("no obs/%s in %s: cells are drawn uncoloured", args.labels, args.adata)

    memberships = [read_membership(path, reader.obs_names) for path in args.membership]
    for name, membership in zip(args.names, memberships):
        fig, ax = plt.subplots(figsize=(6.5, 6))
        k = draw(ax, coords, membership, labels, colours, name)
        legend(ax, colours)
        fig.savefig(f"{args.prefix}.{safe(name)}.metacells.png", dpi=args.dpi, bbox_inches="tight")
        plt.close(fig)
        scio.log.info("%s: %s metacells drawn", name, k)

    if len(memberships) > 1:
        fig, axes = plt.subplots(1, len(memberships), figsize=(6 * len(memberships), 5.5), sharex=True, sharey=True)
        for ax, name, membership in zip(np.atleast_1d(axes), args.names, memberships):
            draw(ax, coords, membership, labels, colours, name)
        legend(np.atleast_1d(axes)[-1], colours)
        fig.savefig(f"{args.prefix}.compare.metacells.png", dpi=args.dpi, bbox_inches="tight")
        plt.close(fig)
    return 0


if __name__ == "__main__":
    sys.exit(main())
