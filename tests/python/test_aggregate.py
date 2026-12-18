"""scanpy/aggregate: a membership table + an object whose cells it names -> one metacells x features object."""

import importlib.util
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[2]
RNA = ROOT / "tests/data/rna.h5ad"
ATAC = ROOT / "tests/data/atac.h5ad"
sys.path.insert(0, str(ROOT / "shared/python"))

SCRIPT = ROOT / "modules/cellgeni/scanpy/aggregate/resources/usr/bin/scanpy_aggregate.py"


def aggregate(*args):
    spec = importlib.util.spec_from_file_location("scanpy_aggregate", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.main([str(a) for a in args])


def write_membership(path, names, labels):
    pd.DataFrame({"barcode": names, "metacell": labels}).to_csv(path, index=False)


def rows(matrix, i):
    row = matrix[i]
    return np.asarray(row.todense() if sp.issparse(row) else row).ravel()


def manifest_of(adata):
    return json.loads(adata.uns["nf_metacells"]["aggregate"])


@pytest.fixture
def workdir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    return tmp_path


# The last 20 cells are left unassigned, as a method that drops outliers would leave them
def blocks(n_obs, size=40, assigned=380):
    return np.array([f"mc{i // size}" if i < assigned else "" for i in range(n_obs)])


def test_sums_and_means_match_a_grouped_reference(workdir):
    base = ad.read_h5ad(RNA)
    labels = blocks(base.n_obs)
    write_membership(workdir / "m.csv", np.asarray(base.obs_names), labels)

    assert aggregate("--adata", RNA, "--prefix", "S1", "--membership", workdir / "m.csv",
                     "--funcs", "sum,mean", "--carry-obs", "celltype") == 0

    out = ad.read_h5ad("S1.aggregate.h5ad")
    counts = np.asarray(base.X.todense() if sp.issparse(base.X) else base.X, dtype=np.float32)
    for i, name in enumerate(out.obs_names):
        cells = counts[labels == name]
        np.testing.assert_allclose(rows(out.X, i), cells.sum(axis=0), rtol=1e-6)
        np.testing.assert_allclose(rows(out.layers["mean"], i), cells.mean(axis=0), rtol=1e-6)
        assert out.obs["n_cells"].iloc[i] == len(cells)
    assert out.n_obs == 10 and out.obs["n_cells"].sum() == 380
    # the features are untouched, so their annotation comes along
    assert list(out.var_names) == list(base.var_names) and "gene_ids" in out.var
    assert manifest_of(out)["n_unassigned"] == 20


@pytest.mark.parametrize("dense", [False, True], ids=["sparse", "dense"])
def test_every_aggregation_matches_scanpy_in_the_counts_format(workdir, dense):
    # Sparse counts stay sparse (CSR), dense ones dense, all in float32. A metacell of one cell has no variance:
    # scanpy gives NaN, which a sparse matrix cannot hold in its implicit entries, so its row is 0 here
    import warnings

    import scanpy as sc

    funcs = ["sum", "mean", "count_nonzero", "var"]
    base = ad.read_h5ad(RNA)
    assert sp.issparse(base.X), "the test object holds sparse counts"
    counts = np.asarray(base.X.todense(), dtype=np.float32)
    if dense:
        base.X = counts
    base.write_h5ad(workdir / "base.h5ad")
    labels = blocks(base.n_obs).astype(object)
    labels[380] = "single"  # one of the unassigned cells becomes a metacell of its own
    write_membership(workdir / "m.csv", np.asarray(base.obs_names), labels)

    assert aggregate("--adata", workdir / "base.h5ad", "--prefix", "F", "--membership", workdir / "m.csv",
                     "--funcs", ",".join(funcs)) == 0
    out = ad.read_h5ad("F.aggregate.h5ad")
    written = {"sum": out.X, **{name: out.layers[name] for name in funcs[1:]}}
    for name, matrix in written.items():
        assert sp.issparse(matrix) != dense and matrix.dtype == np.float32, name
        assert dense or matrix.format == "csr", name

    keep = labels != ""
    cells = ad.AnnData(counts[keep], obs=pd.DataFrame({"metacell": labels[keep].astype(str)},
                                                      index=np.asarray(base.obs_names)[keep]))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # the one-cell metacell's undefined variance
        reference = sc.get.aggregate(cells, by="metacell", func=funcs)
    assert list(out.obs_names) == list(reference.obs_names)
    single = list(out.obs_names).index("single")
    assert np.isnan(reference.layers["var"][single]).all()
    for name, matrix in written.items():
        expected = np.nan_to_num(reference.layers[name], nan=0.0)
        got = matrix.toarray() if sp.issparse(matrix) else matrix
        np.testing.assert_allclose(got, expected, rtol=1e-5, atol=1e-6, err_msg=name)
    assert out.obs.loc["single", "n_cells"] == 1


def test_a_metacell_of_unlabelled_cells_carries_a_missing_label(workdir):
    # Real annotations leave cells out: a metacell of such cells has no majority, and missing values do not vote
    base = ad.read_h5ad(RNA)
    labels = blocks(base.n_obs)
    mc1 = np.flatnonzero(labels == "mc1")
    unlabelled = (labels == "mc0") | np.isin(np.arange(base.n_obs), mc1[:30])  # all of mc0, 30 of mc1's 40
    celltype = base.obs["celltype"].astype("category").mask(unlabelled)
    base.obs["celltype"] = celltype
    base.write_h5ad(workdir / "partial.h5ad")
    write_membership(workdir / "m.csv", np.asarray(base.obs_names), labels)

    assert aggregate("--adata", workdir / "partial.h5ad", "--prefix", "P", "--membership", workdir / "m.csv",
                     "--carry-obs", "celltype") == 0
    out = ad.read_h5ad("P.aggregate.h5ad")
    assert pd.isna(out.obs.loc["mc0", "celltype"])
    rest = celltype[np.isin(np.arange(base.n_obs), mc1[30:])]
    assert out.obs.loc["mc1", "celltype"] == rest.mode().iat[0]
    assert out.obs["celltype"].notna().sum() == out.n_obs - 1


def test_the_same_membership_pools_the_sample_s_other_assay(workdir):
    rna, atac = ad.read_h5ad(RNA), ad.read_h5ad(ATAC)
    assert list(rna.obs_names) == list(atac.obs_names), "the test objects are a paired sample"
    labels = blocks(rna.n_obs)
    write_membership(workdir / "m.csv", np.asarray(rna.obs_names), labels)

    for prefix, adata in (("R", RNA), ("A", ATAC)):
        assert aggregate("--adata", adata, "--prefix", prefix, "--membership", workdir / "m.csv",
                         "--carry-obs", "celltype,batch") == 0
    summed_rna, summed_atac = ad.read_h5ad("R.aggregate.h5ad"), ad.read_h5ad("A.aggregate.h5ad")

    # the same cells are pooled in both assays, each keeping its own features
    assert list(summed_rna.obs_names) == list(summed_atac.obs_names)
    assert summed_rna.obs["n_cells"].equals(summed_atac.obs["n_cells"])
    assert (summed_rna.n_vars, summed_atac.n_vars) == (rna.n_vars, atac.n_vars)
    # celltype is in both objects; batch is in the RNA one only, so the ATAC run skips it
    assert "batch" in summed_rna.obs and "batch" not in summed_atac.obs
    assert "celltype" in summed_atac.obs
    assert manifest_of(summed_atac)["params"]["carry_obs_absent"] == ["batch"]
    assert manifest_of(summed_atac)["params"]["adata"] == "atac.h5ad"
    # every assigned cell's peak counts are in the metacell object, and no others
    assert float(summed_atac.X.sum()) == pytest.approx(float(atac.X[labels != ""].sum()))


def test_a_membership_of_other_cells_is_an_error(workdir):
    write_membership(workdir / "m.csv", ["AAAACCCCGGGGTTTT-1", "TTTTGGGGCCCCAAAA-1"], ["mc0", "mc0"])
    with pytest.raises(SystemExit):
        aggregate("--adata", ATAC, "--prefix", "S1", "--membership", workdir / "m.csv")
