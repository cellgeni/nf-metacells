"""metacells/plot: memberships of one embedding -> a figure each on one UMAP, and a comparison."""

import importlib.util
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "shared/python"))

SCRIPT = ROOT / "modules/cellgeni/metacells/plot/resources/usr/bin/metacells_plot.py"
TYPES = np.repeat(["A", "B", "C", "D"], 25)


def load():
    spec = importlib.util.spec_from_file_location("metacells_plot", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def plot(*args):
    assert load().main([str(a) for a in args]) == 0


def write_membership(path, barcodes, labels):
    pd.DataFrame({"barcode": barcodes, "metacell": labels}).to_csv(path, index=False)


def is_png(path):
    return Path(path).read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"


@pytest.fixture
def blobs(tmp_path, monkeypatch):
    """100 cells as four separated blobs in a 5-dimensional embedding and a 2-D UMAP, one cell type each."""
    monkeypatch.chdir(tmp_path)
    rng = np.random.default_rng(0)
    centres = np.eye(4, 5) * 20
    embedding = np.repeat(centres, 25, axis=0) + rng.normal(scale=0.1, size=(100, 5))
    umap = np.repeat(np.eye(4, 2) * 10 + [[0, 0], [0, 0], [-10, 0], [0, -10]], 25, axis=0)
    names = [f"cell{i}" for i in range(100)]
    ad.AnnData(
        X=np.zeros((100, 2), dtype=np.float32),
        obs=pd.DataFrame({"celltype": TYPES}, index=names),
        obsm={"X_pca": embedding, "X_umap": umap + rng.normal(scale=0.1, size=(100, 2))},
    ).write_h5ad("base.h5ad")
    # ten metacells of ten cells; the last ten cells are unassigned in the second table
    write_membership("a.csv", names, [f"m{i // 10}" for i in range(100)])
    write_membership("b.csv", names, [f"m{i // 20}" if i < 90 else "" for i in range(100)])
    return names


def test_metacell_points_are_centroids_with_majority_labels():
    module = load()
    coords = np.array([[0.0, 0.0], [2.0, 2.0], [10.0, 0.0], [12.0, 2.0], [5.0, 5.0]])
    membership = np.array(["m1", "m1", "m2", "m2", ""])
    labels = np.array(["A", "A", "B", "C", "A"])
    points = module.metacell_points(coords, membership, labels)
    assert list(points.index) == ["m1", "m2"]
    assert points.loc["m1", ["x", "y"]].tolist() == [1.0, 1.0]
    assert points.loc["m2", ["x", "y"]].tolist() == [11.0, 1.0]
    assert points["n_cells"].tolist() == [2, 2]
    # a tie goes to the first label in sort order, as metacells/evaluate reports it; the unassigned cell counts nowhere
    assert points["label"].tolist() == ["A", "B"]


def test_figures_per_membership_and_a_comparison(blobs):
    plot("--adata", "base.h5ad", "--prefix", "S1.rna", "--membership", "a.csv", "b.csv",
         "--names", "seacells", "hmetacells", "--umap", "base.h5ad", "--labels", "celltype", "--dpi", "40")
    for name in ("seacells", "hmetacells", "compare"):
        assert is_png(f"S1.rna.{name}.metacells.png")


def test_one_membership_has_no_comparison(blobs):
    plot("--adata", "base.h5ad", "--prefix", "S1.rna", "--membership", "a.csv", "--names", "seacells",
         "--umap", "base.h5ad", "--dpi", "40")
    assert is_png("S1.rna.seacells.metacells.png")
    assert not Path("S1.rna.compare.metacells.png").exists()


def test_umap_computed_from_the_embedding(blobs):
    plot("--adata", "base.h5ad", "--prefix", "S1.rna", "--membership", "a.csv", "--names", "seacells",
         "--embedding-key", "obsm/X_pca", "--n-neighbors", "10", "--labels", "absent", "--dpi", "40")
    assert is_png("S1.rna.seacells.metacells.png")


def test_names_must_match_memberships(blobs):
    with pytest.raises(SystemExit, match="2 memberships but 1 names"):
        plot("--adata", "base.h5ad", "--prefix", "S1", "--membership", "a.csv", "b.csv", "--names", "seacells")


def test_a_table_without_these_cells_is_refused(blobs):
    write_membership("other.csv", ["x1", "x2"], ["m0", "m0"])
    with pytest.raises(SystemExit, match="none of its barcodes"):
        plot("--adata", "base.h5ad", "--prefix", "S1", "--membership", "other.csv", "--names", "seacells",
             "--umap", "base.h5ad")
