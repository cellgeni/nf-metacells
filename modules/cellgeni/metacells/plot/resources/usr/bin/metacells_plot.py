#!/usr/bin/env python3
"""Metacells drawn on a 2-D layout of the cells, a UMAP or a t-SNE (--layout): `<prefix>.<name>.metacells.png` per
membership and, with more than one, `<prefix>.compare.metacells.png` with a panel each.

The cells are small points, coloured by --labels when given. Each metacell is a larger point, sized by its cell count
and coloured by its cells' majority label. --placement puts it on the layout:
  mean       the mean position of its cells, as SEACells' plot_2D draws them. A metacell whose cells lie in separate
             parts of the layout lands between them, away from every cell.
  knn        the median position of the --knn-k (10) cells nearest its centroid in the embedding, as Kobak and
             Berens (2019) position new cells on a t-SNE atlas (the default).
  transform  UMAP only: its centroid in the embedding embedded by UMAP's transform, started from its neighbours'
             positions, then optimised against the cells, which stay fixed (umap-learn; --n-neighbors, --min-dist and
             --seed should be those of the UMAP). A t-SNE has no transform here, and uses knn instead.
A metacell's centroid is the mean of its cells' rows of the embedding; in a PCA, that is the projection of their mean
profile. The layout is read from --coords (element --coords-key, default obsm/X_umap or obsm/X_tsne) when given;
otherwise it is computed once from the embedding the methods ran on, seeded: a kNN graph and UMAP (scanpy), or
scikit-learn's Barnes-Hut t-SNE (perplexity --perplexity, PCA initialisation). Every membership is drawn on the same
layout. The membership tables are the methods' `barcode,metacell` contract; cells they leave unassigned are drawn but
belong to no metacell.
"""

import argparse
import os
import re
import sys
import warnings

import numpy as np
import pandas as pd

import scio

STEP = "plot"
GREY = "#c8c8c8"
PLACEMENTS = ("mean", "knn", "transform")
LAYOUTS = {"umap": "UMAP", "tsne": "t-SNE"}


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


def centroids(values: np.ndarray, membership: np.ndarray, names) -> np.ndarray:
    """Each metacell's mean row of values (cells x dimensions), in the order of names."""
    assigned = membership != ""
    means = pd.DataFrame(values[assigned]).groupby(membership[assigned], sort=True).mean()
    return means.reindex(list(names)).to_numpy(dtype=np.float64)


def metacell_points(coords: np.ndarray, membership: np.ndarray, labels: np.ndarray | None,
                    place=None) -> pd.DataFrame:
    """One row per metacell: its position (the mean position of its cells on the layout, or place(membership,
    names)), its cell count and its majority label."""
    assigned = membership != ""
    frame = pd.DataFrame({"metacell": membership[assigned], "x": coords[assigned, 0], "y": coords[assigned, 1]})
    points = frame.groupby("metacell", sort=True).agg(x=("x", "mean"), y=("y", "mean"), n_cells=("x", "size"))
    if place is not None:
        xy = place(membership, points.index)
        points["x"], points["y"] = xy[:, 0], xy[:, 1]
    if labels is not None:
        known = pd.DataFrame({"metacell": membership[assigned], "label": labels[assigned]})
        known = known[known["label"] != ""]
        # ties go to the first label in sort order, as pandas' mode returns them (and metacells/evaluate reports)
        majority = known.groupby("metacell")["label"].agg(lambda values: values.mode().iat[0])
        points["label"] = majority.reindex(points.index).fillna("")
    return points


def knn_placer(embedding: np.ndarray, coords: np.ndarray, k: int):
    """Kobak and Berens' positioning: a metacell goes to the median layout position of the k cells nearest its centroid
    in the embedding (Euclidean)."""
    from sklearn.neighbors import NearestNeighbors

    index = NearestNeighbors(n_neighbors=min(k, embedding.shape[0])).fit(embedding)

    def place(membership, names):
        _, nearest = index.kneighbors(centroids(embedding, membership, names))
        return np.median(coords[nearest], axis=1)

    return place


def transform_placer(embedding: np.ndarray, coords: np.ndarray, n_neighbors: int, min_dist: float, seed: int):
    """UMAP's transform of the metacells' centroids onto the given UMAP of the cells.

    nf-sc-embedding's UMAPs (scanpy's and rapids-singlecell's) embed a kNN graph and leave no fitted model, so one
    is fitted here on the embedding with no layout epochs (its kNN search index and graph, and the curve parameters
    a and b from min_dist), and the given UMAP replaces its layout. transform then starts each centroid at the
    weighted mean position of its n_neighbors nearest cells and optimises it with the cells held in place.
    """
    import inspect

    import umap

    # umap-learn 0.6 adds an Adam layout and will make it the default: keep the SGD layout scanpy and
    # rapids-singlecell draw their UMAPs with
    legacy = {"compatibility_layout": True} if "compatibility_layout" in inspect.signature(umap.UMAP).parameters else {}
    with warnings.catch_warnings():
        # a seed makes umap-learn run single-threaded, and says so
        warnings.filterwarnings("ignore", message=".*overridden to 1 by setting random_state.*")
        model = umap.UMAP(n_neighbors=min(n_neighbors, embedding.shape[0] - 1), min_dist=min_dist, init="random",
                          n_epochs=0, random_state=seed, transform_seed=seed, **legacy)
        model.fit(embedding.astype(np.float32))
    model.embedding_ = np.ascontiguousarray(coords, dtype=np.float32)
    model.n_epochs = None  # transform's own schedule (100 epochs), not the fit's 0

    def place(membership, names):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message=".*overridden to 1 by setting random_state.*")
            moved = model.transform(centroids(embedding, membership, names).astype(np.float32))
        return np.asarray(moved, dtype=np.float64)

    return place


def umap_of(embedding: np.ndarray, n_neighbors: int, min_dist: float, seed: int) -> np.ndarray:
    import anndata as ad
    import scanpy as sc

    adata = ad.AnnData(obs=pd.DataFrame(index=[str(i) for i in range(embedding.shape[0])]),
                       obsm={"X_rep": embedding.astype(np.float32)})
    sc.pp.neighbors(adata, use_rep="X_rep", n_neighbors=min(n_neighbors, adata.n_obs - 1), random_state=seed)
    sc.tl.umap(adata, min_dist=min_dist, random_state=seed)
    return np.asarray(adata.obsm["X_umap"], dtype=np.float64)


def tsne_of(embedding: np.ndarray, perplexity: float, seed: int) -> np.ndarray:
    """scikit-learn's Barnes-Hut t-SNE of the embedding: PCA initialisation, learning rate n / 48 (its 'auto'), and a
    perplexity below a third of the cells, which the method needs."""
    from sklearn.manifold import TSNE

    n = embedding.shape[0]
    perplexity = min(perplexity, max((n - 1) / 3, 1.0))
    threads = int(os.environ.get("OMP_NUM_THREADS", "1"))
    model = TSNE(n_components=2, perplexity=perplexity, init="pca", learning_rate="auto", random_state=seed,
                 n_jobs=threads)
    return np.asarray(model.fit_transform(embedding.astype(np.float32)), dtype=np.float64)


def palette(categories: list[str]) -> dict[str, str]:
    from scanpy.plotting import palettes

    choices = palettes.default_20 if len(categories) <= 20 else (
        palettes.default_28 if len(categories) <= 28 else palettes.default_102)
    return {category: choices[i % len(choices)] for i, category in enumerate(categories)}


def caption(placement: str, k: int) -> str:
    return {
        "mean": "at the mean position of their cells",
        "knn": f"at the median position of the {k} cells nearest their centroid",
        "transform": "at their centroid, by UMAP transform",
    }[placement]


def draw(ax, coords, points, labels, colours, title, subtitle, axis):
    """Cells, then metacells on top of them."""
    n = coords.shape[0]
    cell_size = float(np.clip(120000 / n, 0.3, 10))
    cell_colour = [colours.get(label, GREY) for label in labels] if labels is not None else GREY
    ax.scatter(coords[:, 0], coords[:, 1], s=cell_size, c=cell_colour, alpha=0.35 if labels is not None else 0.6,
               linewidths=0, rasterized=True)
    sizes = points["n_cells"].to_numpy(dtype=float)
    face = [colours.get(label, "#3c3c3c") for label in points["label"]] if labels is not None else "#3c3c3c"
    ax.scatter(points["x"], points["y"], s=12 + 60 * sizes / sizes.max(), c=face, edgecolors="black",
               linewidths=0.4)
    ax.set_title(f"{title}: {len(points)} metacells, {int(sizes.sum())} of {n} cells\n{subtitle}", fontsize=10)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel(f"{axis} 1")
    ax.set_ylabel(f"{axis} 2")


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
    parser.add_argument("--layout", choices=sorted(LAYOUTS), default="umap", help="the layout drawn on (default umap)")
    parser.add_argument("--coords", help="object or step output with the layout of the cells (default: compute one)")
    parser.add_argument("--coords-key", help="element of the layout (default obsm/X_umap or obsm/X_tsne)")
    parser.add_argument("--labels", help="obs column to colour cells and metacells by")
    parser.add_argument("--placement", choices=PLACEMENTS, default="knn",
                        help="where a metacell goes on the layout (default knn)")
    parser.add_argument("--knn-k", type=int, default=10, help="cells whose median position --placement knn takes")
    parser.add_argument("--n-neighbors", type=int, default=15,
                        help="the UMAP's kNN size: to compute one, and for --placement transform")
    parser.add_argument("--min-dist", type=float, default=0.5,
                        help="the UMAP's min_dist: to compute one, and for --placement transform")
    parser.add_argument("--perplexity", type=float, default=30.0, help="the t-SNE's perplexity, to compute one")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--dpi", type=int, default=150)
    args = parser.parse_args(argv)
    scio.setup_logging()
    if len(args.membership) != len(args.names):
        raise SystemExit(f"{len(args.membership)} memberships but {len(args.names)} names")
    if len(set(args.names)) != len(args.names):
        raise SystemExit(f"names must be unique: {args.names}")
    if args.knn_k < 1:
        raise SystemExit(f"--knn-k must be at least 1, not {args.knn_k}")
    axis = LAYOUTS[args.layout]
    coords_key = args.coords_key or f"obsm/X_{args.layout}"
    if args.placement == "transform" and args.layout != "umap":
        scio.log.warning("--placement transform is for a UMAP: the %s uses knn", axis)
        args.placement = "knn"

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    reader = scio.Reader(args.adata, [args.embedding, args.coords])
    embedding = None
    if not args.coords or args.placement != "mean":
        embedding = np.asarray(reader.read(args.embedding_key), dtype=np.float64)
        if embedding.ndim != 2 or embedding.shape[0] != reader.n_obs:
            raise SystemExit(f"the embedding has shape {embedding.shape} for {reader.n_obs} cells")
    if args.coords:
        coords = np.asarray(reader.read(coords_key), dtype=np.float64)
    elif args.layout == "tsne":
        scio.log.info("t-SNE of %s (%s x %s), perplexity %s", args.embedding_key, *embedding.shape, args.perplexity)
        coords = tsne_of(embedding, args.perplexity, args.seed)
    else:
        scio.log.info("UMAP of %s (%s x %s)", args.embedding_key, *embedding.shape)
        coords = umap_of(embedding, args.n_neighbors, args.min_dist, args.seed)
    if coords.ndim != 2 or coords.shape[1] < 2 or coords.shape[0] != reader.n_obs:
        raise SystemExit(f"the {axis} has shape {coords.shape} for {reader.n_obs} cells: expected ({reader.n_obs}, 2)")
    coords = coords[:, :2]

    place = None
    if args.placement == "knn":
        place = knn_placer(embedding, coords, args.knn_k)
    elif args.placement == "transform":
        scio.log.info("UMAP transform onto %s (n_neighbors %s, min_dist %s)", coords_key if args.coords else
                      "the computed UMAP", args.n_neighbors, args.min_dist)
        place = transform_placer(embedding, coords, args.n_neighbors, args.min_dist, args.seed)

    labels = None
    colours = {}
    if args.labels:
        if reader.has(f"obs/{args.labels}"):
            values = pd.Series(reader.read(f"obs/{args.labels}")).astype("object")
            labels = values.where(values.notna(), "").astype(str).to_numpy()
            colours = palette(sorted(set(labels) - {""}))
        else:
            scio.log.warning("no obs/%s in %s: cells are drawn uncoloured", args.labels, args.adata)

    subtitle = caption(args.placement, min(args.knn_k, reader.n_obs))
    points = {}
    for name, path in zip(args.names, args.membership):
        points[name] = metacell_points(coords, read_membership(path, reader.obs_names), labels, place)
        fig, ax = plt.subplots(figsize=(6.5, 6))
        draw(ax, coords, points[name], labels, colours, name, subtitle, axis)
        legend(ax, colours)
        fig.savefig(f"{args.prefix}.{safe(name)}.metacells.png", dpi=args.dpi, bbox_inches="tight")
        plt.close(fig)
        scio.log.info("%s: %s metacells drawn on the %s, %s", name, len(points[name]), axis, subtitle)

    if len(points) > 1:
        fig, axes = plt.subplots(1, len(points), figsize=(6 * len(points), 5.5), sharex=True, sharey=True)
        for ax, (name, mine) in zip(np.atleast_1d(axes), points.items()):
            draw(ax, coords, mine, labels, colours, name, subtitle, axis)
        legend(np.atleast_1d(axes)[-1], colours)
        fig.savefig(f"{args.prefix}.compare.metacells.png", dpi=args.dpi, bbox_inches="tight")
        plt.close(fig)
    return 0


if __name__ == "__main__":
    sys.exit(main())
