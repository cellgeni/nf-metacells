#!/usr/bin/env python3
"""EpiCarousel metacells of scATAC-seq counts: `<prefix>.membership.csv` (barcode,metacell) and `<prefix>.epicarousel.json`.

A port of EpiCarousel's metacell step (Li et al. 2024; github.com/BioX-NKU/EpiCarousel, MIT). The cells are split
into chunks of at most --chunk-size consecutive cells, as EpiCarousel splits them, and each chunk is processed on its
own, as EpiCarousel's identify_metacells.py does:

  1. counts binarised;
  2. peaks open in fewer than ceil(--min-cells-fraction x cells) of the chunk's cells dropped (scanpy filter_genes);
  3. TF-IDF: scikit-learn's TfidfTransformer(smooth_idf=False, norm="l2") with 1 taken off its idf, i.e.
     log(cells / cells with the peak), each cell scaled to unit length;
  4. PCA of --n-comps components (scanpy, ARPACK, centred, seed 0);
  5. --n-neighbors nearest neighbours in the PCA and their UMAP connectivities (scanpy, seed 0);
  6. the connectivities as a weighted undirected graph, igraph's walktrap (random walks of --steps), its dendrogram
     cut into int(cells / --gamma) metacells.

The calls are EpiCarousel's own (its episcanpy wrappers pass the same settings to scanpy), so a chunk's partition is
the package's. Two differences, both for robustness: chunks are balanced (25,000 cells give three chunks of 8,333 or
8,334 rather than 10,000, 10,000 and 5,000, so no chunk is left with a handful of cells), and with --constrain-by
each group of that obs column is chunked on its own, so metacells never mix groups. --shuffle draws the chunks at
random (seeded) instead of in the object's order. Metacells never cross chunks.

Each chunk runs on one thread (BLAS and numba), and --jobs chunks at once: walktrap turns the rounding differences of
multithreaded BLAS in the PCA into other partitions, so the partition must not depend on the machine's thread count.
"""

import argparse
import itertools
import json
import math
import resource
import sys
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp

import scio

METHOD = "epicarousel"


def chunks_of(cells: np.ndarray, chunk_size: int) -> list[np.ndarray]:
    """Cells split into ceil(n / chunk_size) consecutive chunks of balanced sizes."""
    if cells.size == 0:
        return []
    return np.array_split(cells, math.ceil(cells.size / chunk_size))


def tfidf(binary: sp.csr_matrix) -> sp.csr_matrix:
    """EpiCarousel's TF-IDF of a cells x peaks matrix, float32."""
    from sklearn.feature_extraction.text import TfidfTransformer

    model = TfidfTransformer(smooth_idf=False, norm="l2").fit(binary)
    model.idf_ -= 1
    return sp.csr_matrix(model.transform(binary).astype(np.float32))


def walktrap(graph, n_metacells: int, steps: int, weights) -> tuple[np.ndarray, int]:
    """The walktrap dendrogram cut into n_metacells clusters (no fewer than the graph's components)."""
    components = len(graph.connected_components())
    if n_metacells < components:
        scio.log.warning("a chunk's graph has %s components, more than the %s metacells asked for: cutting at %s",
                         components, n_metacells, components)
        n_metacells = components
    dendrogram = graph.community_walktrap(weights=weights, steps=steps)
    return np.asarray(dendrogram.as_clustering(n_metacells).membership), components


def chunk_metacells(counts: sp.csr_matrix, gamma: float, steps: int, min_cells_fraction: float, n_comps: int,
                    n_neighbors: int) -> dict:
    """Metacell indices (0-based, within the chunk) of one chunk's cells, and how they were found."""
    import anndata as ad
    import igraph as ig
    import scanpy as sc

    n = counts.shape[0]
    # int(), as EpiCarousel: the number of metacells is truncated, not rounded
    requested = max(int(n / gamma), 1)
    info = {"cells": n, "requested": requested, "peaks": 0, "n_comps": 0, "components": 1}
    if requested == 1:
        return {**info, "membership": np.zeros(n, dtype=np.int64)}

    # The pattern of the counts as int8 ones, as EpiCarousel's chunks (cast after binarising: 256 counts are not 0)
    pattern = counts.copy()
    pattern.sum_duplicates()
    pattern.eliminate_zeros()
    binary = sp.csr_matrix((np.ones(pattern.nnz, dtype=np.int8), pattern.indices, pattern.indptr), shape=pattern.shape)
    chunk = ad.AnnData(X=binary)
    sc.pp.filter_genes(chunk, min_cells=np.ceil(min_cells_fraction * n))
    info["peaks"] = chunk.n_vars
    if chunk.n_vars < 2:
        scio.log.warning("a chunk of %s cells keeps %s peaks: it is one metacell", n, chunk.n_vars)
        return {**info, "membership": np.zeros(n, dtype=np.int64)}

    chunk.X = tfidf(chunk.X)
    # ARPACK needs fewer components than either side of the matrix
    info["n_comps"] = min(n_comps, n - 1, chunk.n_vars - 1)
    sc.pp.pca(chunk, n_comps=info["n_comps"], zero_center=True, svd_solver="arpack", random_state=0,
              dtype="float32")
    sc.pp.neighbors(chunk, n_neighbors=min(n_neighbors, n), use_rep="X_pca", method="umap", metric="euclidean",
                    random_state=0)
    graph = ig.Graph.Weighted_Adjacency(chunk.obsp["connectivities"], mode="undirected")
    membership, info["components"] = walktrap(graph, requested, steps, graph.es["weight"])
    return {**info, "membership": membership}


def _run(task: tuple) -> dict:
    """One chunk on one thread: walktrap turns the rounding of multithreaded BLAS in the PCA into another partition
    (adjusted Rand index 0.79 between 1 and 4 BLAS threads on 10,000 cells; numba's threads change nothing, but are
    pinned too), so the thread count must not depend on the machine. Chunks run in parallel instead."""
    counts, settings = task
    import numba
    from threadpoolctl import threadpool_limits

    numba.set_num_threads(1)
    with threadpool_limits(1):
        return chunk_metacells(counts, **settings)


def epicarousel(counts: sp.csr_matrix, groups: pd.Series | None, gamma: float, chunk_size: int, steps: int,
                min_cells_fraction: float, n_comps: int, n_neighbors: int, shuffle: bool, seed: int,
                jobs: int) -> dict:
    """Metacell indices for every cell (-1: unassigned, its group missing), and the chunks they came from."""
    n = counts.shape[0]
    order = np.random.default_rng(seed).permutation(n) if shuffle else np.arange(n)
    if groups is None:
        cells_by_group = [order]
    else:
        labels = groups.to_numpy()[order]
        known = pd.notna(labels)
        # groups in order of first appearance, each keeping the cells' order
        codes, _ = pd.factorize(labels[known])
        cells_by_group = [order[known][codes == code] for code in range(codes.max() + 1 if codes.size else 0)]
    chunks = [chunk for cells in cells_by_group for chunk in chunks_of(cells, chunk_size)]

    settings = {"gamma": gamma, "steps": steps, "min_cells_fraction": min_cells_fraction, "n_comps": n_comps,
                "n_neighbors": n_neighbors}
    jobs = max(1, min(jobs, len(chunks)))
    # Each chunk's counts are sliced only when it is processed, so no more than `jobs` copies exist at once
    results: list[dict] = [{}] * len(chunks)
    if jobs == 1:
        for index, cells in enumerate(chunks):
            results[index] = _run((counts[cells], settings))
    else:
        import multiprocessing
        from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait

        queue = iter(enumerate(chunks))
        # spawn: no fork of a process whose BLAS and numba threads are running
        with ProcessPoolExecutor(max_workers=jobs, mp_context=multiprocessing.get_context("spawn")) as pool:
            def submit(count: int) -> None:
                for index, cells in itertools.islice(queue, count):
                    pending[pool.submit(_run, (counts[cells], settings))] = index

            pending: dict = {}
            submit(jobs)
            while pending:
                done, _ = wait(pending, return_when=FIRST_COMPLETED)
                for future in done:
                    results[pending.pop(future)] = future.result()
                submit(len(done))

    membership = np.full(n, -1, dtype=np.int64)
    offset = 0
    for cells, result in zip(chunks, results):
        membership[cells] = result["membership"] + offset
        offset += int(result["membership"].max()) + 1
    return {"membership": membership, "chunks": [{k: v for k, v in r.items() if k != "membership"} for r in results]}


def main(argv: list[str] | None = None) -> int:
    started = time.perf_counter()
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--adata", required=True, help="base AnnData object (.h5ad or .zarr) with the counts")
    parser.add_argument("--prefix", required=True, help="output name prefix, usually the record id")
    parser.add_argument("--counts-key", default="X", help="counts element: X, layers/<name> or raw/X")
    parser.add_argument("--gamma", type=float, required=True, help="graining level: cells per metacell")
    parser.add_argument("--chunk-size", type=int, default=10000, help="most cells in a chunk")
    parser.add_argument("--constrain-by", help="obs column whose groups are chunked apart (default: none)")
    parser.add_argument("--steps", type=int, default=4, help="length of walktrap's random walks")
    parser.add_argument("--min-cells-fraction", type=float, default=0.01,
                        help="keep peaks open in at least this fraction of a chunk's cells")
    parser.add_argument("--n-comps", type=int, default=50, help="principal components of a chunk")
    parser.add_argument("--n-neighbors", type=int, default=15, help="neighbours of a cell in a chunk's graph")
    parser.add_argument("--shuffle", action="store_true", help="chunk the cells in a random order")
    parser.add_argument("--seed", type=int, default=0, help="the order of --shuffle")
    parser.add_argument("--jobs", type=int, default=1, help="chunks processed at once")
    args = parser.parse_args(argv)
    scio.setup_logging()
    if args.gamma < 1:
        raise SystemExit(f"--gamma {args.gamma} must be at least 1 cell per metacell")
    if args.chunk_size < 2:
        raise SystemExit(f"--chunk-size {args.chunk_size} must be at least 2 cells")
    if not 0 <= args.min_cells_fraction < 1:
        raise SystemExit(f"--min-cells-fraction {args.min_cells_fraction} must be in [0, 1)")
    if args.n_comps < 1 or args.n_neighbors < 2:
        raise SystemExit("--n-comps must be at least 1 and --n-neighbors at least 2")

    reader = scio.Reader(args.adata)
    counts = sp.csr_matrix(reader.read(args.counts_key))
    groups = None
    if args.constrain_by:
        groups = pd.Series(reader.read(f"obs/{args.constrain_by}")).astype("object")
    jobs = max(1, args.jobs)
    result = epicarousel(counts, groups, args.gamma, args.chunk_size, args.steps, args.min_cells_fraction,
                         args.n_comps, args.n_neighbors, args.shuffle, args.seed, jobs)

    index = result["membership"]
    metacells = np.array([f"EpiCarousel-{i}" if i >= 0 else "" for i in index], dtype=object)
    membership = pd.DataFrame({"barcode": reader.obs_names, "metacell": metacells})
    membership.to_csv(f"{args.prefix}.membership.csv", index=False)

    chunks = result["chunks"]
    workers = jobs * resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss if min(jobs, len(chunks)) > 1 else 0
    sizes = pd.Series(index[index >= 0]).value_counts()
    unassigned = int((index < 0).sum())
    if unassigned:
        scio.log.warning("%s cells have no %s and are unassigned", unassigned, args.constrain_by)
    summary = {
        "method": METHOD,
        "n_cells": int(len(membership)),
        "n_metacells": int(sizes.size),
        "requested_metacells": int(sum(c["requested"] for c in chunks)),
        "unassigned": unassigned,
        "metacell_size": ({"min": int(sizes.min()), "median": float(sizes.median()), "max": int(sizes.max())}
                          if sizes.size else None),
        "gamma": args.gamma,
        "counts_key": args.counts_key,
        "constrain_by": args.constrain_by,
        "chunk_size": args.chunk_size,
        "chunks": {
            "n": len(chunks),
            "cells": {"min": min(c["cells"] for c in chunks), "max": max(c["cells"] for c in chunks)}
            if chunks else None,
            "peaks": {"min": min(c["peaks"] for c in chunks), "max": max(c["peaks"] for c in chunks)}
            if chunks else None,
            "components": int(sum(c["components"] for c in chunks)),
        },
        "steps": args.steps,
        "min_cells_fraction": args.min_cells_fraction,
        "n_comps": args.n_comps,
        "n_neighbors": args.n_neighbors,
        "shuffle": args.shuffle,
        "seed": args.seed,
        "versions": scio.versions("anndata", "igraph", "scanpy", "scikit-learn"),
        # The run's own wall time, reading and writing included, and its peak memory (ru_maxrss is in KiB on Linux).
        # With --jobs above 1, the largest worker's peak counted once per job is added: an upper bound.
        "runtime_s": round(time.perf_counter() - started, 3),
        "peak_rss_mb": round((resource.getrusage(resource.RUSAGE_SELF).ru_maxrss + workers) / 1024, 1),
    }
    with open(f"{args.prefix}.epicarousel.json", "w") as out:
        json.dump(summary, out, indent=2, sort_keys=True)

    scio.log.info("%s metacells (%s asked for) for %s cells in %s chunks in %.1f s", sizes.size,
                  summary["requested_metacells"], len(membership), len(chunks), summary["runtime_s"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
