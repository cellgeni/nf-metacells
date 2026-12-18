"""metacells/assemble: counts object + objects of the same cells + membership tables -> one metacells object."""

import importlib.util
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "tests/data/rna.h5ad"
SLIM = ROOT / "tests/data/rna.embeddings.h5ad"
sys.path.insert(0, str(ROOT / "shared/python"))
import scio  # noqa: E402

SCRIPT = ROOT / "modules/cellgeni/metacells/assemble/resources/usr/bin/metacells_assemble.py"


def assemble(*args):
    spec = importlib.util.spec_from_file_location("metacells_assemble", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    assert module.main([str(a) for a in args]) == 0


@pytest.fixture
def workdir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    return tmp_path


@pytest.mark.parametrize("adata_format", ["h5ad", "zarr"])
def test_counts_and_a_slim_object(workdir, adata_format):
    assemble("--adata", DATA, "--prefix", "S1.gex", "--sources", SLIM, "--adata-format", adata_format)
    out = f"S1.gex.metacells.{adata_format}"
    adata = ad.read_zarr(out) if adata_format == "zarr" else ad.read_h5ad(out)
    base, slim = ad.read_h5ad(DATA), ad.read_h5ad(SLIM)
    assert adata.shape == base.shape and (adata.X != base.X).nnz == 0
    assert list(adata.obs.columns) == list(base.obs.columns)
    assert list(adata.var_names) == list(base.var_names)
    for key in ("X_pca", "X_umap_pca"):
        np.testing.assert_array_equal(adata.obsm[key], slim.obsm[key])
    assert set(adata.uns["nf_metacells"]) == {"metacells"}


def test_add_obs_writes_a_column_matched_by_barcode(workdir):
    base = ad.read_h5ad(DATA)
    names = np.asarray(base.obs_names)
    # A membership of 300 of the 400 cells, in shuffled order, so position cannot pass for alignment
    order = np.random.default_rng(0).permutation(base.n_obs)[:300]
    labels = [f"mc{i % 5}" for i in order]
    pd.DataFrame({"barcode": names[order], "metacell": labels}).to_csv("m.csv", index=False)

    assemble("--adata", DATA, "--prefix", "S1.gex", "--add-obs", "pca_hmetacells=m.csv")

    column = ad.read_h5ad("S1.gex.metacells.h5ad").obs["pca_hmetacells"]
    assert isinstance(column.dtype, pd.CategoricalDtype)
    expected = pd.Series("", index=names, dtype=object)
    expected.loc[names[order]] = labels
    assert list(column.astype(str)) == list(expected)
    # the cells the table does not name are left empty, as unassigned cells are
    assert (column.astype(str) == "").sum() == base.n_obs - 300


def test_without_sources_copies_the_counts_object(workdir):
    assemble("--adata", DATA, "--prefix", "S1.gex")
    adata = ad.read_h5ad("S1.gex.metacells.h5ad")
    assert adata.shape == (400, 1000) and set(adata.uns["nf_metacells"]) == {"metacells"}


def test_a_slim_object_of_other_cells_is_refused(workdir):
    with pytest.raises(scio.AlignmentError, match="cells"):
        assemble("--adata", DATA, "--prefix", "S1.gex", "--sources", ROOT / "tests/data/rna_s2.embeddings.h5ad")
