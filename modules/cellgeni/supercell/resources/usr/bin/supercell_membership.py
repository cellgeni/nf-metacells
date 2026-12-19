#!/usr/bin/env python3
"""SuperCell metacells of an embedding: `<prefix>.membership.csv` (barcode,metacell) and `<prefix>.supercell.json`.

A port of SuperCell's `SCimplify_from_embedding` (Bilous et al. 2022, the R package SuperCell): an exact kNN graph of
the embedding (k counting the cell itself, as RANN::nn2; undirected, without loops or repeated edges, unweighted),
igraph's walktrap (random walks of --steps), and its dendrogram cut into round(n / --gamma) metacells. Cells are
taken in the order of the object, as R takes them, so the partition is SuperCell's own.

Above --approx-n cells, SuperCell's approximation: walktrap on a seeded sample of --approx-n cells, cut into
round(n / gamma) metacells, then every other cell joins the metacell whose centroid in the embedding is nearest. The
sample is drawn with NumPy, not R, so it is not R's sample. --approx-n 0 always runs the exact method.
"""

import argparse
import json
import os
import resource
import sys
import time

import numpy as np
import pandas as pd

import scio

METHOD = "supercell"


def knn_graph(embedding: np.ndarray, k: int, threads: int):
    """SuperCell's single-cell graph: each cell joined to its k - 1 nearest other cells, found exactly."""
    import igraph as ig
    from sklearn.neighbors import NearestNeighbors

    n = embedding.shape[0]
    k = min(k, n)
    # Queried with the cells themselves, as RANN::nn2(X, k = k): each list holds the cell (or an exact copy of it)
    index = NearestNeighbors(n_neighbors=k, n_jobs=threads).fit(embedding).kneighbors(
        embedding, return_distance=False)
    pairs = np.sort(np.column_stack([np.repeat(np.arange(n), k), index.ravel()]), axis=1)
    # igraph's simplify(): no loops, no repeated edges; edges sorted as it leaves them
    edges = np.unique(pairs[pairs[:, 0] != pairs[:, 1]], axis=0)
    return ig.Graph(n=n, edges=edges.tolist())


def walktrap(graph, n_metacells: int, steps: int) -> tuple[np.ndarray, int]:
    """The walktrap dendrogram cut into n_metacells clusters (no fewer than the graph's components)."""
    components = len(graph.connected_components())
    if n_metacells < components:
        scio.log.warning("the kNN graph has %s components, more than the %s metacells asked for: cutting at %s",
                         components, n_metacells, components)
        n_metacells = components
    dendrogram = graph.community_walktrap(steps=steps)
    return np.asarray(dendrogram.as_clustering(n_metacells).membership), components


def nearest_centroid(embedding: np.ndarray, centroids: np.ndarray, block: int = 10000) -> np.ndarray:
    """For each row, the index of its nearest centroid (Euclidean; the first one on a tie), block by block."""
    from scipy.spatial.distance import cdist

    nearest = np.empty(embedding.shape[0], dtype=np.int64)
    for start in range(0, embedding.shape[0], block):
        rows = slice(start, start + block)
        nearest[rows] = cdist(embedding[rows], centroids).argmin(axis=1)
    return nearest


def supercell(embedding: np.ndarray, gamma: float, k: int, steps: int, approx_n: int, seed: int,
              threads: int) -> dict:
    """Metacell indices (0-based) for every cell, and how they were found."""
    n = embedding.shape[0]
    # R's round(): halves to even, as Python's
    n_metacells = min(max(round(n / gamma), 1), n)
    approx = 0 < approx_n < n
    if approx:
        # SuperCell samples at least as many cells as metacells
        approx_n = max(approx_n, n_metacells)
        rng = np.random.default_rng(seed)
        sample = np.sort(rng.choice(n, size=approx_n, replace=False))
    else:
        sample = np.arange(n)

    graph = knn_graph(embedding[sample], k, threads)
    clusters, components = walktrap(graph, n_metacells, steps)
    membership = np.empty(n, dtype=np.int64)
    membership[sample] = clusters
    if approx:
        rest = np.setdiff1d(np.arange(n), sample, assume_unique=True)
        labels = np.unique(clusters)
        centroids = np.vstack([embedding[sample][clusters == label].mean(axis=0) for label in labels])
        membership[rest] = labels[nearest_centroid(embedding[rest], centroids)]
    return {"membership": membership, "requested": n_metacells, "approx": approx,
            "sampled": int(sample.size), "components": components, "edges": graph.ecount()}


def main(argv: list[str] | None = None) -> int:
    started = time.perf_counter()
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--adata", required=True, help="base AnnData object (.h5ad or .zarr)")
    parser.add_argument("--prefix", required=True, help="output name prefix, usually the record id")
    parser.add_argument("--embedding", help="step output with the embedding (default: the base object)")
    parser.add_argument("--embedding-key", default="obsm/X_pca")
    parser.add_argument("--gamma", type=float, required=True, help="graining level: cells per metacell")
    parser.add_argument("--k", type=int, default=5, help="neighbours per cell, the cell itself included")
    parser.add_argument("--steps", type=int, default=4, help="length of walktrap's random walks")
    parser.add_argument("--n-dims", type=int, help="use the first n columns of the embedding (default: all)")
    parser.add_argument("--approx-n", type=int, default=0,
                        help="above this many cells, run on a sample of that size and map the rest (0: never)")
    parser.add_argument("--seed", type=int, default=0, help="the sample of the approximation")
    args = parser.parse_args(argv)
    scio.setup_logging()
    if args.gamma < 1:
        raise SystemExit(f"--gamma {args.gamma} must be at least 1 cell per metacell")
    if args.k < 2:
        raise SystemExit(f"--k {args.k} must be at least 2: it counts the cell itself")

    reader = scio.Reader(args.adata, [args.embedding])
    embedding = np.asarray(reader.read(args.embedding_key), dtype=np.float64)
    if args.n_dims:
        embedding = embedding[:, : args.n_dims]
    threads = int(os.environ.get("OMP_NUM_THREADS", "1"))
    result = supercell(embedding, args.gamma, args.k, args.steps, args.approx_n, args.seed, threads)

    metacells = np.array([f"SuperCell-{index}" for index in result["membership"]], dtype=object)
    membership = pd.DataFrame({"barcode": reader.obs_names, "metacell": metacells})
    membership.to_csv(f"{args.prefix}.membership.csv", index=False)

    sizes = membership["metacell"].value_counts()
    summary = {
        "method": METHOD,
        "n_cells": int(len(membership)),
        "n_metacells": int(sizes.size),
        "requested_metacells": result["requested"],
        "unassigned": 0,
        "metacell_size": {"min": int(sizes.min()), "median": float(sizes.median()), "max": int(sizes.max())},
        "gamma": args.gamma,
        "k": args.k,
        "steps": args.steps,
        "n_dims": int(embedding.shape[1]),
        "embedding_key": args.embedding_key,
        "approx": result["approx"],
        "approx_n": args.approx_n,
        "sampled_cells": result["sampled"],
        "graph": {"edges": result["edges"], "components": result["components"]},
        "seed": args.seed,
        "versions": scio.versions("anndata", "igraph", "scikit-learn"),
        # The run's own wall time, reading and writing included, and its peak memory (ru_maxrss is in KiB on Linux)
        "runtime_s": round(time.perf_counter() - started, 3),
        "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1),
    }
    with open(f"{args.prefix}.supercell.json", "w") as out:
        json.dump(summary, out, indent=2, sort_keys=True)

    scio.log.info("%s metacells (%s asked for) for %s cells%s in %.1f s", sizes.size, result["requested"],
                  len(membership), f", walktrap on {result['sampled']} of them" if result["approx"] else "",
                  summary["runtime_s"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
