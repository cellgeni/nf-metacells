#!/usr/bin/env python3
"""Aggregate the cells of each metacell into one object: `<prefix>.aggregate.<h5ad|zarr>` (metacells x features).

Sums a metacell's cells as the product of a metacells x cells indicator matrix with the counts on CPU, and with
rapids-singlecell's `get.aggregate` (sparse output) with --gpu; --funcs asks for mean, count_nonzero or var as
well, the first of them becoming X and the rest layers. Sparse counts give CSR results that never pass through a
dense metacells x features array (ATAC bins would make that tens of GB), dense counts dense ones; both are written
in float32. The membership table is the method's contract (`barcode,metacell`, an empty metacell meaning
unassigned): its barcodes are matched to the object's obs names, cells that are unassigned or absent from it are
left out, and the new obs holds the number of cells behind each metacell and the majority value of every
--carry-obs column the object has (missing for a metacell none of whose cells has a value): one such setting serves
every modality of a dataset, so columns this object lacks are skipped. This writes a new object with its own cells,
so it attaches nothing to the input.
"""

import argparse
import json
import sys
from pathlib import Path

import scio

STEP = "aggregate"
FUNCS = ("sum", "mean", "count_nonzero", "var")


def majority(values):
    """A metacell's most common value of a column, ties going to the first in sort order (pandas' mode); missing values
    do not vote, and a metacell whose cells all lack one gets a missing value."""
    modes = values.mode()
    return modes.iat[0] if len(modes) else float("nan")


def group_stats(counts, codes, n_groups: int, funcs: list[str]) -> dict:
    """Each group's sum, mean, count of non-zero values and variance (1 degree of freedom) per feature, in float64.

    All four are products of the groups x cells indicator matrix with the counts (or their squares, or their non-zero
    pattern), which keep sparse counts sparse; the variance is E[x²] - E[x]², scaled by n / (n - 1).
    """
    import numpy as np
    import scipy.sparse as sp

    sparse = sp.issparse(counts)
    data = counts.astype(np.float64)
    indicator = sp.csr_matrix((np.ones(codes.size), (codes, np.arange(codes.size))), shape=(n_groups, codes.size))
    n = np.bincount(codes, minlength=n_groups).astype(np.float64)

    def rows_times(factors, matrix):
        return sp.diags(factors) @ matrix

    total = indicator @ data
    stats = {"sum": total}
    if "mean" in funcs:
        stats["mean"] = rows_times(1 / n, total)
    if "count_nonzero" in funcs:
        if sparse:
            nonzero = data.copy()
            nonzero.data = (nonzero.data != 0).astype(np.float64)
        else:
            nonzero = (data != 0).astype(np.float64)
        stats["count_nonzero"] = indicator @ nonzero
    if "var" in funcs:
        squares = indicator @ (data.power(2) if sparse else data**2)
        spread = squares - rows_times(1 / n, total.power(2) if sparse else total**2)
        stats["var"] = rows_times(np.divide(1, n - 1, out=np.zeros_like(n), where=n > 1), spread)
    return {name: stats[name] for name in funcs}


def finish(name: str, matrix, n_cells):
    """One aggregation as it is written: float32, CSR without stored zeros when sparse. A metacell of one cell has no
    variance: its row is 0 (a sparse matrix cannot hold scanpy's NaN in its implicit entries), and E[x²] - E[x]² a
    hair below zero is 0."""
    import numpy as np
    import scipy.sparse as sp

    if not sp.issparse(matrix):
        matrix = np.array(matrix, dtype=np.float64)
        if name == "var":
            matrix[np.asarray(n_cells) <= 1] = 0
            np.maximum(matrix, 0, out=matrix)
        return matrix.astype(np.float32)
    matrix = sp.csr_matrix(matrix, dtype=np.float64)
    if name == "var":
        row = np.repeat(np.arange(matrix.shape[0]), np.diff(matrix.indptr))
        matrix.data[(np.asarray(n_cells) <= 1)[row]] = 0
        np.maximum(matrix.data, 0, out=matrix.data)
    matrix = matrix.astype(np.float32)
    matrix.eliminate_zeros()
    return matrix


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adata", required=True, help="base AnnData object (.h5ad or .zarr)")
    parser.add_argument("--prefix", required=True, help="output name prefix, usually the record id")
    parser.add_argument("--membership", required=True, help="the method's barcode,metacell table")
    parser.add_argument("--counts-key", default="X", help="element to aggregate: X, layers/<name> or raw/X")
    parser.add_argument("--funcs", default="sum", help=f"comma-separated aggregations of {', '.join(FUNCS)}")
    parser.add_argument("--carry-obs", help="comma-separated obs columns to carry over by majority vote")
    parser.add_argument("--adata-format", choices=scio.ADATA_FORMATS, default="h5ad")
    parser.add_argument("--gpu", action="store_true", help="aggregate on the GPU")
    args = parser.parse_args(argv)
    scio.setup_logging()

    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    funcs = [name.strip() for name in args.funcs.split(",") if name.strip()]
    unknown = [name for name in funcs if name not in FUNCS]
    if unknown or not funcs:
        raise SystemExit(f"--funcs {args.funcs}: expected a comma-separated list of {', '.join(FUNCS)}")
    carry = [column.strip() for column in (args.carry_obs or "").split(",") if column.strip()]

    reader = scio.Reader(args.adata)
    table = pd.read_csv(args.membership, dtype=str, keep_default_na=False)
    if list(table.columns[:2]) != ["barcode", "metacell"]:
        raise SystemExit(f"{args.membership}: expected columns barcode,metacell, found {list(table.columns)}")
    # Cells the table does not mention are unassigned, like the ones it leaves empty
    labels = pd.Series(table["metacell"].to_numpy(), index=table["barcode"].to_numpy())
    labels = labels.reindex(reader.obs_names).fillna("").to_numpy()
    keep = labels != ""
    if not keep.any():
        raise SystemExit(f"{args.membership}: none of its barcodes are cells of {args.adata}")

    # The same --carry-obs serves every assay of a sample, so columns this object lacks are skipped, not fatal
    absent = [column for column in carry if not reader.has(f"obs/{column}")]
    if absent:
        scio.log.warning("%s has no obs column %s: not carried over", args.adata, ", ".join(absent))
        carry = [column for column in carry if column not in absent]

    counts = reader.read(args.counts_key)
    if sp.issparse(counts) and counts.format != "csr":
        counts = counts.tocsr()  # both the row subset below and the group sums want CSR
    obs = pd.DataFrame({"metacell": labels[keep]}, index=np.asarray(reader.obs_names)[keep])
    for column in carry:
        obs[column] = np.asarray(pd.Series(reader.read(f"obs/{column}")))[keep]
    # The features do not change, so the object keeps the base object's var annotation (gene ids and the rest)
    var = pd.DataFrame(index=np.asarray(reader.var_names))
    for key in reader.base.keys():
        if key.startswith("var/"):
            var[key.split("/", 1)[1]] = np.asarray(pd.Series(reader.read(key)))
    matrix = counts[keep].astype(np.float32)

    if args.gpu:
        import warnings

        scio.gpu_init()
        import rapids_singlecell as rsc

        scio.check_nnz(matrix)
        cells = ad.AnnData(X=scio.to_gpu(matrix), obs=obs[["metacell"]], var=var)
        # Its sparse output leaves a one-cell metacell's variance at 0 and warns; finish() makes that the rule
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="Sparse output cannot represent")
            grouped = rsc.get.aggregate(cells, by="metacell", func=funcs, return_sparse=True)
        names = np.asarray(grouped.obs_names)
        layers = {name: scio.to_cpu(grouped.layers[name]) for name in funcs}
    else:
        # Groups in sorted order, as scanpy's and rapids-singlecell's get.aggregate give them
        groups = pd.Categorical(obs["metacell"])
        names = np.asarray(groups.categories)
        layers = group_stats(matrix, np.asarray(groups.codes), len(names), funcs)

    summarised = pd.DataFrame(index=names)
    summarised["n_cells"] = obs["metacell"].value_counts().reindex(names).to_numpy()
    for column in carry:
        votes = obs.groupby("metacell", observed=True)[column].agg(majority)
        summarised[column] = votes.reindex(names).to_numpy()

    layers = {name: finish(name, value, summarised["n_cells"]) for name, value in layers.items()}
    metacells = ad.AnnData(
        X=layers[funcs[0]],
        obs=summarised,
        var=var,
        layers={name: value for name, value in layers.items() if name != funcs[0]},
    )
    # One JSON string per step, as the slim and attach writers store their manifests
    metacells.uns[scio.UNS_KEY] = {
        STEP: json.dumps({
            "params": {"counts_key": args.counts_key, "funcs": funcs, "carry_obs": carry,
                       "carry_obs_absent": absent, "gpu": args.gpu, "adata": Path(args.adata).name,
                       "membership": Path(args.membership).name},
            "n_cells": int(keep.sum()),
            "n_unassigned": int((~keep).sum()),
            "n_metacells": int(metacells.n_obs),
            "versions": scio.versions("anndata", "scipy", "rapids-singlecell-cu12"),
        })
    }

    out = Path(f"{args.prefix}.{STEP}.{args.adata_format}")
    metacells.write_zarr(out) if args.adata_format == "zarr" else metacells.write_h5ad(out)
    if not keep.all():
        scio.log.warning("%s of %s cells are unassigned and were left out", int((~keep).sum()), keep.size)
    scio.log.info("%s metacells over %s cells (%s) into %s", metacells.n_obs, int(keep.sum()),
                  ", ".join(funcs), out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
