"""metacells/evaluate: a membership and the embedding it was built in -> per-metacell metrics and a summary."""

import importlib.util
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "shared/python"))

SCRIPT = ROOT / "modules/cellgeni/metacells/evaluate/resources/usr/bin/metacells_evaluate.py"
TYPES = np.repeat(["A", "B", "C", "D"], 25)


def evaluate(*args):
    spec = importlib.util.spec_from_file_location("metacells_evaluate", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    assert module.main([str(a) for a in args]) == 0


def write_membership(path, barcodes, labels):
    pd.DataFrame({"barcode": barcodes, "metacell": labels}).to_csv(path, index=False)


def read(prefix="S1"):
    return pd.read_csv(f"{prefix}.evaluate.csv"), json.loads(Path(f"{prefix}.evaluate.json").read_text())


@pytest.fixture
def blobs(tmp_path, monkeypatch):
    """100 cells as four tight, well-separated blobs in a 5-dimensional embedding, one cell type each."""
    monkeypatch.chdir(tmp_path)
    rng = np.random.default_rng(0)
    centres = np.eye(4, 5) * 20
    embedding = np.repeat(centres, 25, axis=0) + rng.normal(scale=0.1, size=(100, 5))
    names = [f"cell{i}" for i in range(100)]
    ad.AnnData(
        X=np.zeros((100, 2), dtype=np.float32),
        obs=pd.DataFrame({"celltype": TYPES}, index=names),
        obsm={"X_pca": embedding},
    ).write_h5ad("base.h5ad")
    return names


def test_a_partition_of_the_blobs_scores_well(blobs):
    write_membership("m.csv", blobs, [f"mc{t}" for t in TYPES])

    evaluate("--adata", "base.h5ad", "--prefix", "S1", "--membership", "m.csv", "--labels", "celltype")

    metrics, summary = read()
    assert list(metrics.columns) == ["metacell", "n_cells", "compactness", "separation", "label", "purity"]
    assert summary["n_metacells"] == 4 and summary["coverage"] == 1.0 and summary["n_assigned"] == 100
    assert (metrics["n_cells"] == 25).all()
    # the blobs are 0.1 wide and 28 apart: far tighter than the embedding, far from each other, one type each
    assert (metrics["compactness"] < 0.01).all()
    assert (metrics["separation"] > 15).all()
    assert (metrics["purity"] == 1.0).all() and sorted(metrics["label"]) == ["A", "B", "C", "D"]


def test_a_partition_that_ignores_the_blobs_scores_worse(blobs):
    """The same metacell sizes, but each takes a quarter of every blob."""
    write_membership("good.csv", blobs, [f"mc{t}" for t in TYPES])
    write_membership("bad.csv", blobs, [f"mc{i % 4}" for i in range(len(blobs))])

    for prefix in ("good", "bad"):
        evaluate("--adata", "base.h5ad", "--prefix", prefix, "--membership", f"{prefix}.csv",
                 "--labels", "celltype")

    good, bad = pd.read_csv("good.evaluate.csv"), pd.read_csv("bad.evaluate.csv")
    assert (good["n_cells"] == bad["n_cells"]).all()  # size alone says nothing about the partition
    assert good["compactness"].median() < 0.01 < bad["compactness"].median()
    assert good["separation"].median() > bad["separation"].median()
    assert good["purity"].median() == 1.0 and bad["purity"].median() < 0.5


def test_a_missing_label_column_is_skipped(blobs):
    # --label_key serves every dataset of a run, and some may not have it
    write_membership("m.csv", blobs, ["mc0"] * 50 + ["mc1"] * 50)
    evaluate("--adata", "base.h5ad", "--prefix", "S1", "--membership", "m.csv", "--labels", "no_such_column")

    metrics, summary = read()
    assert "purity" not in metrics and summary["labels"] is None


def test_what_is_undefined_is_left_empty(blobs):
    write_membership("m.csv", blobs, ["mc0"] * 99 + ["mc1"])
    evaluate("--adata", "base.h5ad", "--prefix", "S1", "--membership", "m.csv")

    metrics, summary = read()
    assert "purity" not in metrics  # the label columns appear only with --labels
    assert summary["n_metacells"] == 2
    # one cell has no variance to measure
    assert pd.isna(metrics.loc[metrics["n_cells"] == 1, "compactness"]).all()

    write_membership("one.csv", blobs, ["mc0"] * 100)
    evaluate("--adata", "base.h5ad", "--prefix", "one", "--membership", "one.csv")
    # a partition of one metacell has nothing to be separated from
    assert pd.read_csv("one.evaluate.csv")["separation"].isna().all()


def test_unassigned_cells_are_counted_but_not_measured(blobs):
    labels = [f"mc{t}" for t in TYPES]
    labels[:10] = [""] * 10
    order = np.random.default_rng(1).permutation(len(blobs))  # shuffled: matched by barcode, not by position
    write_membership("m.csv", np.array(blobs)[order], np.array(labels)[order])

    evaluate("--adata", "base.h5ad", "--prefix", "S1", "--membership", "m.csv", "--labels", "celltype")

    metrics, summary = read()
    assert summary["n_cells"] == 100 and summary["n_assigned"] == 90 and summary["coverage"] == 0.9
    assert metrics["n_cells"].sum() == 90
    assert metrics.loc[metrics["metacell"] == "mcA", "n_cells"].iat[0] == 15
