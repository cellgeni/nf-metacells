"""metacells/plot: memberships of one embedding -> a figure each on one layout (a UMAP or a t-SNE), and a
comparison; three ways to place a metacell on the layout."""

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


# the blobs' centres on the UMAP: blob 0 at (10, 0), blob 1 at (0, 10), blob 2 at (-10, 0), blob 3 at (0, -10)
UMAP_CENTRES = np.array([[10.0, 0.0], [0.0, 10.0], [-10.0, 0.0], [0.0, -10.0]])


def blob_arrays():
    """100 cells as four separated blobs of 25 in a 5-dimensional embedding and on a 2-D UMAP."""
    rng = np.random.default_rng(0)
    embedding = np.repeat(np.eye(4, 5) * 20, 25, axis=0) + rng.normal(scale=0.1, size=(100, 5))
    umap = np.repeat(UMAP_CENTRES, 25, axis=0) + rng.normal(scale=0.1, size=(100, 2))
    return embedding, umap


@pytest.fixture
def blobs(tmp_path, monkeypatch):
    """The blobs in an object, one cell type each, and two membership tables."""
    monkeypatch.chdir(tmp_path)
    embedding, umap = blob_arrays()
    names = [f"cell{i}" for i in range(100)]
    ad.AnnData(
        X=np.zeros((100, 2), dtype=np.float32),
        obs=pd.DataFrame({"celltype": TYPES}, index=names),
        obsm={"X_pca": embedding, "X_umap": umap, "X_tsne": umap[:, ::-1].copy()},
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


def straddling_membership():
    """m0: eight cells of blob 0 and two of blob 1, whose mean UMAP position lies between the blobs; m1: blob 2."""
    membership = np.full(100, "", dtype=object)
    membership[[0, 1, 2, 3, 4, 5, 6, 7, 25, 26]] = "m0"
    membership[50:60] = "m1"
    return membership


@pytest.mark.parametrize("placement", ["knn", "transform"])
def test_a_straddling_metacell_lands_on_its_cells(placement):
    module = load()
    embedding, umap = blob_arrays()
    membership = straddling_membership()
    mean = module.metacell_points(umap, membership, None)
    # the mean of 8 x (10, 0) and 2 x (0, 10): (8, 2), 2.8 from blob 0 and 1 from the nearest cell
    assert np.allclose(mean.loc["m0", ["x", "y"]], [8, 2], atol=0.1)
    place = (module.knn_placer(embedding, umap, 10) if placement == "knn"
             else module.transform_placer(embedding, umap, n_neighbors=15, min_dist=0.5, seed=0))
    points = module.metacell_points(umap, membership, None, place)
    assert list(points.index) == ["m0", "m1"] and points["n_cells"].tolist() == [10, 10]
    # its centroid in the embedding is nearest blob 0, so it goes there; m1 stays on blob 2. UMAP's repulsion holds a
    # transformed point about min_dist off blobs this tight (0.1 across): 1.3 from blob 0, where the mean is 2.8
    for metacell, blob in (("m0", 0), ("m1", 2)):
        assert np.linalg.norm(points.loc[metacell, ["x", "y"]].to_numpy(float) - UMAP_CENTRES[blob]) < 2


def test_knn_takes_the_median_of_the_nearest_cells():
    module = load()
    embedding = np.array([[0.0], [1.0], [2.0], [10.0], [11.0]])
    coords = np.array([[0.0, 0.0], [1.0, 5.0], [9.0, 1.0], [50.0, 50.0], [60.0, 60.0]])
    membership = np.array(["m", "m", "m", "", ""])
    # m's centroid is 1: its nearest cells are 1, 0 and 2, at the median (1, 1) of their positions
    assert module.knn_placer(embedding, coords, 3)(membership, ["m"]).tolist() == [[1.0, 1.0]]


@pytest.mark.parametrize("placement", ["mean", "knn", "transform"])
def test_every_placement_draws(blobs, placement):
    write_membership("s.csv", blobs, straddling_membership())
    plot("--adata", "base.h5ad", "--prefix", "S1.rna", "--membership", "a.csv", "s.csv", "--names", "seacells",
         "hmetacells", "--coords", "base.h5ad", "--coords-key", "obsm/X_umap", "--embedding-key", "obsm/X_pca",
         "--placement", placement, "--labels", "celltype", "--dpi", "40")
    for name in ("seacells", "hmetacells", "compare"):
        assert is_png(f"S1.rna.{name}.metacells.png")


def test_figures_per_membership_and_a_comparison(blobs):
    plot("--adata", "base.h5ad", "--prefix", "S1.rna", "--membership", "a.csv", "b.csv",
         "--names", "seacells", "hmetacells", "--coords", "base.h5ad", "--labels", "celltype", "--dpi", "40")
    for name in ("seacells", "hmetacells", "compare"):
        assert is_png(f"S1.rna.{name}.metacells.png")


def test_one_membership_has_no_comparison(blobs):
    plot("--adata", "base.h5ad", "--prefix", "S1.rna", "--membership", "a.csv", "--names", "seacells",
         "--coords", "base.h5ad", "--dpi", "40")
    assert is_png("S1.rna.seacells.metacells.png")
    assert not Path("S1.rna.compare.metacells.png").exists()


def test_umap_computed_from_the_embedding(blobs):
    plot("--adata", "base.h5ad", "--prefix", "S1.rna", "--membership", "a.csv", "--names", "seacells",
         "--embedding-key", "obsm/X_pca", "--n-neighbors", "10", "--labels", "absent", "--dpi", "40")
    assert is_png("S1.rna.seacells.metacells.png")


def test_tsne_computed_from_the_embedding(blobs):
    plot("--adata", "base.h5ad", "--prefix", "S1.rna", "--membership", "a.csv", "b.csv", "--names", "seacells",
         "hmetacells", "--layout", "tsne", "--embedding-key", "obsm/X_pca", "--labels", "celltype", "--dpi", "40")
    for name in ("seacells", "hmetacells", "compare"):
        assert is_png(f"S1.rna.{name}.metacells.png")


def test_tsne_keeps_the_blobs_apart():
    """Each blob's cells end up together, far from the others; the perplexity is capped below a third of the cells."""
    embedding, _ = blob_arrays()
    coords = load().tsne_of(embedding, perplexity=50, seed=0)
    assert coords.shape == (100, 2)
    centres = np.array([coords[i * 25:(i + 1) * 25].mean(axis=0) for i in range(4)])
    spread = max(np.linalg.norm(coords[i * 25:(i + 1) * 25] - centres[i], axis=1).max() for i in range(4))
    apart = min(np.linalg.norm(centres[i] - centres[j]) for i in range(4) for j in range(i + 1, 4))
    assert apart > 2 * spread


def test_tsne_is_read_from_its_default_key(blobs):
    plot("--adata", "base.h5ad", "--prefix", "S1.rna", "--membership", "a.csv", "--names", "seacells",
         "--layout", "tsne", "--coords", "base.h5ad", "--placement", "mean", "--dpi", "40")
    assert is_png("S1.rna.seacells.metacells.png")


def test_transform_on_a_tsne_uses_knn(blobs, caplog):
    plot("--adata", "base.h5ad", "--prefix", "S1.rna", "--membership", "a.csv", "--names", "seacells",
         "--layout", "tsne", "--coords", "base.h5ad", "--placement", "transform", "--dpi", "40")
    assert is_png("S1.rna.seacells.metacells.png")
    assert "the t-SNE uses knn" in caplog.text


def test_names_must_match_memberships(blobs):
    with pytest.raises(SystemExit, match="2 memberships but 1 names"):
        plot("--adata", "base.h5ad", "--prefix", "S1", "--membership", "a.csv", "b.csv", "--names", "seacells")


def test_a_table_without_these_cells_is_refused(blobs):
    write_membership("other.csv", ["x1", "x2"], ["m0", "m0"])
    with pytest.raises(SystemExit, match="none of its barcodes"):
        plot("--adata", "base.h5ad", "--prefix", "S1", "--membership", "other.csv", "--names", "seacells",
             "--coords", "base.h5ad")
