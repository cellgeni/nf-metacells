#!/usr/bin/env python3
"""LSMetacell, library size-stabilised metacells, within groups: `<prefix>.membership.csv` (barcode,metacell).

Written from the paper's Algorithm 1 (Zhang & Zhu 2025, PLoS Comput Biol 21:e1013697). For each group of
--constrain-by, with a target library size mu_L of --metacell-size times the group's median library size (a
library is a cell's total count):

1. seed a metacell with the group's unassigned cell of the smallest library;
2. draw a candidate from the group's unassigned cells with a probability proportional to its mean similarity to the
   metacell's cells, and keep it only if it brings the metacell's total count closer to mu_L (or leaves it as
   close); repeat while the total is below mu_L and some unassigned cell would bring it closer;
3. seed the next metacell, until every cell of the group is in one.

The draw is made among the cells that would be kept, which is the paper's draw-then-reject without the rejections,
and it stops where the paper stops: when no suitable candidate remains. A cell whose library alone reaches mu_L is
a metacell of its own. Similarity is the Pearson correlation of two cells over the group's --n-top-genes highly
variable genes (scanpy's seurat flavour) of the counts normalised to 10,000 per cell and log1p-transformed. A
negative correlation counts as no affinity; when no candidate has any, the draw is uniform. The similarity matrix
of a group is dense, so a group of more than --max-group cells is refused. Cells whose group is missing are left
unassigned (an empty metacell).
"""

import argparse
import json
import resource
import sys
import time
import zlib

import numpy as np
import pandas as pd
import scipy.sparse as sp

import scio

METHOD = "lsmetacell"
# Counts per cell after normalisation, before log1p: the paper's preprocessing
SCALE = 1e4


def library_sizes(counts) -> np.ndarray:
    """Total count of each cell."""
    return np.asarray(counts.sum(axis=1), dtype=np.float64).ravel()


def check_counts(counts) -> None:
    """Refuse negative values; warn when the values are not whole numbers (normalised data, not counts)."""
    values = counts.data if sp.issparse(counts) else np.asarray(counts).ravel()
    if values.size and values.min() < 0:
        raise SystemExit("the counts hold negative values: point --counts-key at raw counts (X, layers/<name> or raw/X)")
    sample = values[: 1_000_000]
    if not np.array_equal(sample, np.round(sample)):
        scio.log.warning("the counts are not whole numbers: is --counts-key a normalised matrix?")


def similarity_matrix(counts: sp.csr_matrix, n_top_genes: int) -> tuple[np.ndarray, int]:
    """Pearson correlations between a group's cells over its highly variable genes, negatives set to 0 (float32)."""
    import anndata as ad
    import scanpy as sc

    expressed = np.flatnonzero(np.bincount(counts.indices[counts.data != 0], minlength=counts.shape[1]) > 0)
    adata = ad.AnnData(X=counts[:, expressed].astype(np.float32))
    # Only genes without counts in the group are left out, so each cell's total is unchanged
    sc.pp.normalize_total(adata, target_sum=SCALE)
    sc.pp.log1p(adata)
    if n_top_genes and expressed.size > n_top_genes:
        selected = sc.pp.highly_variable_genes(adata, flavor="seurat", n_top_genes=n_top_genes, inplace=False)
        adata = adata[:, selected["highly_variable"].to_numpy()]
    values = adata.X.toarray() if sp.issparse(adata.X) else np.array(adata.X)
    values -= values.mean(axis=1, keepdims=True)
    norms = np.linalg.norm(values, axis=1)
    # A cell without counts on these genes is correlated with no one
    values /= np.where(norms > 0, norms, 1.0)[:, None]
    similarity = values @ values.T
    np.maximum(similarity, 0, out=similarity)
    return similarity, values.shape[1]


def grow(library: np.ndarray, similarity: np.ndarray | None, target: float, rng: np.random.Generator) -> np.ndarray:
    """Metacell number of each cell of one group (Algorithm 1)."""
    n = library.size
    metacell = np.full(n, -1, dtype=np.int64)
    free = np.ones(n, dtype=bool)
    # Summed, not averaged: the mean over the metacell's cells divides every candidate by the same count
    affinity = np.zeros(n, dtype=np.float64)
    count = 0
    for seed in np.argsort(library, kind="stable"):
        if not free[seed]:
            continue
        free[seed] = False
        metacell[seed] = count
        total = library[seed]
        if similarity is not None:
            affinity[:] = similarity[seed]
        while total < target:
            # Adding a library l keeps the total at least as close to the target when l <= 2 (target - total)
            candidates = np.flatnonzero(free & (library <= 2.0 * (target - total)))
            if candidates.size == 0:
                break
            weights = np.cumsum(affinity[candidates])
            if weights[-1] > 0:
                drawn = np.searchsorted(weights, rng.random() * weights[-1], side="right")
                pick = candidates[min(drawn, candidates.size - 1)]
            else:
                pick = candidates[rng.integers(candidates.size)]
            free[pick] = False
            metacell[pick] = count
            total += library[pick]
            if similarity is not None:
                affinity += similarity[pick]
        count += 1
    return metacell


def group_rng(seed: int, group: object) -> np.random.Generator:
    """One generator per group, so that a group's metacells do not depend on the other groups."""
    return np.random.default_rng([seed, zlib.crc32(str(group).encode())])


def spread(values: pd.Series) -> dict[str, float] | None:
    if values.empty:
        return None
    return {"min": float(values.min()), "median": float(values.median()), "max": float(values.max())}


def main(argv: list[str] | None = None) -> int:
    started = time.perf_counter()
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--adata", required=True, help="AnnData object with the counts (.h5ad or .zarr)")
    parser.add_argument("--prefix", required=True, help="output name prefix, usually the record id")
    parser.add_argument("--counts-key", default="X", help="element with the counts: X, layers/<name> or raw/X")
    parser.add_argument("--constrain-by", required=True, help="obs column whose groups metacells are built within")
    parser.add_argument("--metacell-size", type=float, default=75.0,
                        help="target library size of a metacell, in median library sizes of its group")
    parser.add_argument("--n-top-genes", type=int, default=2000,
                        help="highly variable genes of each group the similarity is computed on (0: all)")
    parser.add_argument("--max-group", type=int, default=20000,
                        help="largest group: its dense similarity matrix takes 4 bytes per pair of cells")
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args(argv)
    scio.setup_logging()
    if args.metacell_size <= 0:
        raise SystemExit(f"--metacell-size {args.metacell_size} must be positive")
    if args.n_top_genes < 0:
        raise SystemExit(f"--n-top-genes {args.n_top_genes} must be 0 (all genes) or positive")

    reader = scio.Reader(args.adata)
    groups = pd.Series(reader.read(f"obs/{args.constrain_by}")).astype("object")
    known = groups.notna().to_numpy()
    sizes = groups[known].value_counts(sort=False)
    too_large = sizes[sizes > args.max_group]
    if not too_large.empty:
        largest = int(too_large.max())
        listed = ", ".join(f"{group} ({n} cells)" for group, n in too_large.sort_values(ascending=False).items())
        raise SystemExit(
            f"groups of {args.constrain_by} larger than --max-group {args.max_group}: {listed}. LSMetacell compares "
            f"every pair of cells of a group in a dense matrix ({largest ** 2 * 4 / 1e9:.1f} GB for {largest} cells): "
            "build within a finer column (for example cell type by donor) or raise --max-group"
        )

    counts = reader.read(args.counts_key)
    counts = counts.tocsr() if sp.issparse(counts) else sp.csr_matrix(np.asarray(counts))
    check_counts(counts)
    library = library_sizes(counts)

    metacells = np.full(reader.n_obs, "", dtype=object)
    targets = np.full(reader.n_obs, np.nan)
    skipped = 0
    for group in pd.unique(groups[known]):
        index = np.flatnonzero(known & (groups == group).to_numpy())
        median = float(np.median(library[index]))
        target = args.metacell_size * median
        if target <= 0:
            scio.log.warning("group %s: median library size 0, its %s cells are left unassigned", group, index.size)
            skipped += index.size
            continue
        similarity, n_genes = (None, 0) if index.size == 1 else similarity_matrix(counts[index], args.n_top_genes)
        labels = grow(library[index], similarity, target, group_rng(args.seed, group))
        del similarity
        metacells[index] = [f"{group}_{label}" for label in labels]
        targets[index] = target
        scio.log.info("group %s: %s cells, target library %.0f (%s x median %.0f) on %s genes: %s metacells",
                      group, index.size, target, args.metacell_size, median, n_genes, labels.max() + 1)

    membership = pd.DataFrame({"barcode": reader.obs_names, "metacell": metacells})
    membership.to_csv(f"{args.prefix}.membership.csv", index=False)

    assigned = membership["metacell"] != ""
    per_metacell = pd.DataFrame({"metacell": metacells[assigned], "library": library[assigned],
                                 "target": targets[assigned]}).groupby("metacell", sort=False)
    cells = per_metacell.size()
    libraries = per_metacell["library"].sum()
    ratio = libraries / per_metacell["target"].first()
    summary = {
        "method": METHOD,
        "n_cells": int(len(membership)),
        "n_metacells": int(cells.size),
        "n_groups": int(sizes.size),
        "unassigned": int((~assigned).sum()),
        "metacell_size": {"min": int(cells.min()), "median": float(cells.median()), "max": int(cells.max())}
        if cells.size else None,
        # Total count of each metacell, and as a share of its group's target: what LSMetacell stabilises
        "metacell_library": spread(libraries),
        "library_to_target": None if ratio.empty else {
            **spread(ratio), "cv": float(ratio.std(ddof=0) / ratio.mean()) if ratio.mean() > 0 else None},
        # Metacells of one cell: libraries that reach the target alone, and the last cells of a group
        "singletons": int((cells == 1).sum()),
        "seed": args.seed,
        "parameters": {
            "constrain_by": args.constrain_by,
            "counts_key": args.counts_key,
            "metacell_size": args.metacell_size,
            "n_top_genes": args.n_top_genes,
            "max_group": args.max_group,
        },
        "versions": scio.versions("anndata", "scanpy", "numpy"),
        "runtime_s": round(time.perf_counter() - started, 3),
        # ru_maxrss is in KiB on Linux
        "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1),
    }
    with open(f"{args.prefix}.{METHOD}.json", "w") as out:
        json.dump(summary, out, indent=2, sort_keys=True)

    unassigned = summary["unassigned"]
    if unassigned:
        scio.log.warning("%s cells are unassigned: %s without %s, %s in groups without counts", unassigned,
                         unassigned - skipped, args.constrain_by, skipped)
    scio.log.info("%s metacells for %s cells in %s groups (%s of one cell)", cells.size, len(membership),
                  summary["n_groups"], summary["singletons"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
