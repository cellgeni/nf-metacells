#!/usr/bin/env python3
"""Aggregate the cells of each metacell into one object: `<prefix>.aggregate.<h5ad|zarr>` (metacells x features).

Sums a metacell's cells with scanpy's `get.aggregate` on CPU and rapids-singlecell's with --gpu; --funcs asks for
mean, count_nonzero or var as well, the first of them becoming X and the rest layers. The membership table is the
method's contract (`barcode,metacell`, an empty metacell meaning unassigned): its barcodes are matched to the
object's obs names, cells that are unassigned or absent from it are left out, and the new obs holds the number of
cells behind each metacell and the majority value of every --carry-obs column the object has (missing for a
metacell none of whose cells has a value): one such setting serves every modality of a dataset, so columns this
object lacks are skipped. This writes a new object with its
own cells, so it attaches nothing to the input.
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
    cells = ad.AnnData(X=counts[keep].astype(np.float32), obs=obs, var=var)

    if args.gpu:
        scio.gpu_init()
        import rapids_singlecell as rsc

        scio.check_nnz(cells.X)
        cells.X = scio.to_gpu(cells.X)
        grouped = rsc.get.aggregate(cells, by="metacell", func=funcs)
    else:
        import scanpy as sc

        grouped = sc.get.aggregate(cells, by="metacell", func=funcs)

    names = np.asarray(grouped.obs_names)
    summarised = pd.DataFrame(index=names)
    summarised["n_cells"] = obs["metacell"].value_counts().reindex(names).to_numpy()
    for column in carry:
        votes = obs.groupby("metacell", observed=True)[column].agg(majority)
        summarised[column] = votes.reindex(names).to_numpy()

    layers = {name: scio.to_cpu(grouped.layers[name]) for name in funcs}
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
            "versions": scio.versions("anndata", "scanpy", "rapids-singlecell-cu12"),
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
