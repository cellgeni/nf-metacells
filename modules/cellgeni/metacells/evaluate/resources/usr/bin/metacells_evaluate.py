#!/usr/bin/env python3
"""Metrics of one metacell partition: `<prefix>.evaluate.csv`, a row per metacell, and `<prefix>.evaluate.json`.

The membership table is the method's contract (`barcode,metacell`, an empty metacell meaning unassigned), so the
same module evaluates any method's partition. Everything is measured in the embedding the method ran on, which is
what keeps two methods on one sample comparable: compactness is a metacell's mean variance over the embedding's
dimensions as a fraction of the whole embedding's, so 0 is a point and 1 is no tighter than the data; separation
is the distance from its centroid to the nearest other metacell's; purity is the share of its labelled cells
carrying its majority --labels value. A metacell of one cell has no variance and a partition of one metacell has
nothing to be separated from: both are reported empty rather than guessed.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import scio

STEP = "evaluate"


def purity_of(values: pd.Series) -> tuple[str, float]:
    """The majority label of a metacell's labelled cells and the share that carry it."""
    known = values.dropna().astype(str)
    known = known[known != ""]
    if known.empty:
        return "", float("nan")
    majority = known.mode().iat[0]  # ties go to the first value in sort order, as pandas' mode returns
    return majority, float((known == majority).mean())


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--adata", required=True, help="base AnnData object (.h5ad or .zarr)")
    parser.add_argument("--prefix", required=True, help="output name prefix, usually the record id")
    parser.add_argument("--membership", required=True, help="the method's barcode,metacell table")
    parser.add_argument("--embedding", help="step output with the embedding (default: the base object)")
    parser.add_argument("--embedding-key", default="obsm/X_pca")
    parser.add_argument("--labels", help="obs column whose purity to report")
    parser.add_argument("--n-dims", type=int, help="use the first n columns of the embedding (default: all)")
    args = parser.parse_args(argv)
    scio.setup_logging()

    reader = scio.Reader(args.adata, [args.embedding])
    embedding = np.asarray(reader.read(args.embedding_key), dtype=np.float64)
    if args.n_dims:
        embedding = embedding[:, : args.n_dims]

    table = pd.read_csv(args.membership, dtype=str, keep_default_na=False)
    if list(table.columns[:2]) != ["barcode", "metacell"]:
        raise SystemExit(f"{args.membership}: expected columns barcode,metacell, found {list(table.columns)}")
    # Cells the table does not mention are unassigned, like the ones it leaves empty
    membership = pd.Series(table["metacell"].to_numpy(), index=table["barcode"].to_numpy())
    membership = membership.reindex(reader.obs_names).fillna("").to_numpy()
    assigned = membership != ""
    if not assigned.any():
        raise SystemExit(f"{args.membership}: none of its barcodes are cells of {args.adata}")

    annotation = None
    labels = args.labels
    if labels and not reader.has(f"obs/{labels}"):  # one setting serves every dataset: skip it where it is missing
        scio.log.warning("obs/%s is not in %s: no purity", labels, args.adata)
        labels = None
    if labels:
        annotation = pd.Series(reader.read(f"obs/{labels}")).astype("object")
        if len(annotation) != reader.n_obs:
            raise SystemExit(f"obs/{labels} has {len(annotation)} values for {reader.n_obs} cells")

    names = np.array(sorted(set(membership[assigned])))
    # The scale compactness is reported against: the spread of the assigned cells over the whole embedding
    total = float(embedding[assigned].var(axis=0, ddof=1).mean())
    centroids = np.zeros((names.size, embedding.shape[1]))
    rows = []
    for position, name in enumerate(names):
        index = membership == name
        cells = embedding[index]
        centroids[position] = cells.mean(axis=0)
        within = float(cells.var(axis=0, ddof=1).mean()) if cells.shape[0] > 1 else float("nan")
        row = {"metacell": name, "n_cells": int(index.sum()),
               "compactness": within / total if total else float("nan")}
        if annotation is not None:
            row["label"], row["purity"] = purity_of(annotation[index])
        rows.append(row)

    metrics = pd.DataFrame(rows)
    if names.size > 1:
        from sklearn.neighbors import NearestNeighbors

        # kneighbors on the fitted points returns the point itself first, so the second is the nearest other one
        distances, _ = NearestNeighbors(n_neighbors=2).fit(centroids).kneighbors(centroids)
        metrics.insert(3, "separation", distances[:, 1])
    else:
        metrics.insert(3, "separation", float("nan"))
    metrics.to_csv(f"{args.prefix}.{STEP}.csv", index=False)

    sizes = metrics["n_cells"]
    summary = {
        "n_cells": int(membership.size),
        "n_assigned": int(assigned.sum()),
        "coverage": float(assigned.mean()),
        "n_metacells": int(names.size),
        "metacell_size": {"min": int(sizes.min()), "median": float(sizes.median()), "max": int(sizes.max()),
                          "mean": float(sizes.mean())},
        "median": {name: (None if metrics[name].isna().all() else float(metrics[name].median()))
                   for name in ("compactness", "separation", "purity") if name in metrics},
        "embedding_key": args.embedding_key,
        "embedding_variance": total,
        "labels": labels,
        "membership": Path(args.membership).name,
        "versions": scio.versions("anndata", "scikit-learn"),
    }
    with open(f"{args.prefix}.{STEP}.json", "w") as out:
        json.dump(summary, out, indent=2, sort_keys=True)

    if not assigned.all():
        scio.log.warning("%s of %s cells are unassigned", int((~assigned).sum()), membership.size)
    scio.log.info("%s metacells over %s cells: compactness %s, separation %s", names.size, int(assigned.sum()),
                  summary["median"]["compactness"], summary["median"]["separation"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
