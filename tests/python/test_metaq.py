"""The metaq module's driver (modules/cellgeni/metaq/.../metaq_membership.py) and its vendored MetaQ code.

The claims under test: the vendored files are MetaQ's at commit 9289d5d below their header; the number of metacells
and the batch size follow the documented rules; a run assigns every cell, in the input's order, to one metacell; a
seeded CPU run is reproducible and does not depend on where the counts are stored; MetaQ's own count checks still
apply. Needs PyTorch (the metaq CPU image, docker/metaq-cpu); skipped elsewhere.
"""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

pytest.importorskip("torch")
pytest.importorskip("einops")
import anndata as ad  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
BIN = ROOT / "modules/cellgeni/metaq/resources/usr/bin"
sys.path.insert(0, str(BIN))
import metaq_membership as driver  # noqa: E402

# sha256 of the files at https://github.com/XLearning-SCU/MetaQ/tree/9289d5d5969a637084e2572e7233c5b8333235a3
UPSTREAM = {
    "model.py": "66d755775a0ec387e49e82125767d0a3fa97f53fbb4592eaf8e28f4d5befaea4",
    "engine.py": "03106c9f216d98070e048ee1c0970a6af3fa08b9e132f844bf39fbb6821f2e1f",
    "data_utils.py": "193f5bf7ea8359fea3dd66abe5f2489f85ae36b57c600855136a0075ae24425f",
    "streaming_data.py": "d4207bc6c049fbe54377886a88dc342c59480d269f03c38a705c6bdb7c2e32b1",
}
HEADER_LINES = 3


def counts(n=300, genes=200, groups=3, seed=0):
    """Negative binomial counts of a few cell types, each with its own highly expressed genes."""
    rng = np.random.default_rng(seed)
    labels = rng.integers(groups, size=n)
    means = rng.gamma(0.5, 2.0, (groups, genes))
    for g in range(groups):
        means[g, rng.choice(genes, 20, replace=False)] += 20.0
    mu = means[labels] * rng.uniform(0.5, 1.5, (n, 1))
    x = rng.negative_binomial(2, 2 / (2 + mu)).astype(np.float32)
    return sp.csr_matrix(x), labels


def write(path, x, layer=None):
    obs = pd.DataFrame(index=[f"cell{i}" for i in range(x.shape[0])])
    var = pd.DataFrame(index=[f"gene{j}" for j in range(x.shape[1])])
    adata = ad.AnnData(X=x if layer is None else np.log1p(x.toarray()), obs=obs, var=var)
    if layer is not None:
        adata.layers[layer] = x
    adata.write_h5ad(path)
    return path


def run(tmp_path, adata, prefix="out", *args):
    driver.main(["--adata", str(adata), "--prefix", str(tmp_path / prefix), "--train-epoch", "20", *args])
    membership = pd.read_csv(tmp_path / f"{prefix}.membership.csv", keep_default_na=False)
    summary = json.loads((tmp_path / f"{prefix}.metaq.json").read_text())
    return membership, summary


@pytest.mark.parametrize("name", sorted(UPSTREAM))
def test_vendored_files_are_upstream(name):
    lines = (BIN / name).read_bytes().splitlines(keepends=True)
    assert lines[0].startswith(b"# Vendored from MetaQ") and b"9289d5d" in lines[0]
    assert hashlib.sha256(b"".join(lines[HEADER_LINES:])).hexdigest() == UPSTREAM[name]


def test_licence_is_shipped():
    text = (BIN / "METAQ_LICENSE").read_text()
    assert "MIT License" in text and "XLearning Group" in text


@pytest.mark.parametrize(
    "n_obs, size, n_metacells, expected",
    [(10849, 75, None, 145), (400, 20, None, 20), (100, 75, None, 2), (30, 75, None, 2), (400, 20, 7, 7)],
)
def test_metacell_count(n_obs, size, n_metacells, expected):
    assert driver.metacell_count(n_obs, size, n_metacells) == expected


@pytest.mark.parametrize("n_obs, size, n_metacells", [(1, 75, None), (100, 0, None), (100, 75, 101)])
def test_metacell_count_refuses(n_obs, size, n_metacells):
    with pytest.raises(SystemExit):
        driver.metacell_count(n_obs, size, n_metacells)


def test_batch_size():
    assert driver.batch_size(512, 145, 10849) == 512
    # upstream's rule for many metacells
    assert driver.batch_size(512, 1001, 100000) == 4096
    assert driver.batch_size(1024, 1001, 100000) == 1024
    # capped at the cells: MetaQ drops incomplete batches
    assert driver.batch_size(512, 20, 400) == 400


def test_membership_and_summary(tmp_path):
    x, labels = counts()
    membership, summary = run(tmp_path, write(tmp_path / "rna.h5ad", x), "out", "--metacell-size", "15")
    assert list(membership.columns) == ["barcode", "metacell"]
    assert membership["barcode"].tolist() == [f"cell{i}" for i in range(300)]
    assert membership["metacell"].str.match(r"^MetaQ-\d+$").all()
    sizes = membership["metacell"].value_counts()
    assert summary["n_metacells"] == sizes.size <= summary["requested_metacells"] == 20
    assert summary["metacell_size"] == {"min": int(sizes.min()), "median": float(sizes.median()),
                                        "max": int(sizes.max())}
    assert summary["unassigned"] == 0 and summary["n_cells"] == 300
    assert summary["batch_size"] == 300 and summary["epochs"] <= 20
    assert summary["n_features"] == 200 and summary["data_type"] == "RNA"
    assert summary["versions"]["MetaQ"] == "9289d5d"
    assert summary["runtime_s"] > 0 and summary["peak_rss_mb"] > 0 and summary["peak_gpu_mb"] is None
    # three well separated types: metacells should not mix them
    purity = pd.crosstab(membership["metacell"], labels).max(axis=1).sum() / len(labels)
    assert purity > 0.95


def test_seeded_and_storage_independent(tmp_path):
    x, _ = counts()
    first, _ = run(tmp_path, write(tmp_path / "x.h5ad", x), "first")
    again, _ = run(tmp_path, write(tmp_path / "x.h5ad", x), "again")
    layer_file = write(tmp_path / "layer.h5ad", x, "counts")
    layer, summary = run(tmp_path, layer_file, "layer", "--counts-key", "layers/counts")
    assert first.equals(again)
    assert first.equals(layer) and summary["counts_key"] == "layers/counts"
    other, _ = run(tmp_path, write(tmp_path / "x.h5ad", x), "other", "--seed", "1")
    assert not first["metacell"].equals(other["metacell"])


def test_atac(tmp_path):
    x, _ = counts(genes=500)
    x.data = np.minimum(x.data, 4)
    membership, summary = run(tmp_path, write(tmp_path / "atac.h5ad", x), "atac", "--data-type", "ATAC")
    assert len(membership) == 300 and summary["data_type"] == "ATAC"
    # fewer peaks than MetaQ's 30,000 highly variable ones: scanpy flags nearly all of them
    assert 400 < summary["n_features"] <= 500


def test_refuses_normalised_values(tmp_path):
    x, _ = counts()
    x.data = x.data - 1.5
    with pytest.raises(ValueError, match="negative or non-finite"):
        run(tmp_path, write(tmp_path / "bad.h5ad", x))
