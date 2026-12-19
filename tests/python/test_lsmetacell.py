"""lsmetacell: library size-stabilised metacells within groups (the paper's Algorithm 1), from counts."""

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
RNA_LAYER = ROOT / "tests/data/rna_layercounts.h5ad"
sys.path.insert(0, str(ROOT / "shared/python"))

SCRIPT = ROOT / "modules/cellgeni/lsmetacell/resources/usr/bin/lsmetacell_membership.py"
spec = importlib.util.spec_from_file_location("lsmetacell_membership", SCRIPT)
lsm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lsm)


def run(*args):
    return lsm.main([str(a) for a in args])


def outputs(prefix="S1"):
    membership = pd.read_csv(f"{prefix}.membership.csv", keep_default_na=False)
    summary = json.loads(Path(f"{prefix}.lsmetacell.json").read_text())
    return membership, summary


@pytest.fixture
def workdir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    return tmp_path


def counts_of(adata):
    return np.asarray(adata.X.sum(axis=1)).ravel()


# Growth (Algorithm 1) on hand-made groups --------------------------------------------------------------------------


def test_metacells_stop_at_the_target():
    # Libraries of 1 and a target of 3: three cells reach it exactly, and the tenth cell is left alone
    labels = lsm.grow(np.ones(10), np.ones((10, 10), np.float32), 3.0, np.random.default_rng(0))
    assert sorted(np.bincount(labels)) == [1, 3, 3, 3]


def test_a_cell_is_kept_only_if_it_brings_the_total_closer():
    # Target 10. The 6 seeds first; 9 would take it to 15 (farther than 6 is), the other 6 to 12 (closer): kept.
    # The 9 then seeds its own metacell, and nothing is left to bring it closer
    labels = lsm.grow(np.array([6.0, 9.0, 6.0]), np.ones((3, 3), np.float32), 10.0, np.random.default_rng(0))
    assert labels[0] == labels[2] != labels[1]


def test_a_cell_of_the_target_size_is_a_metacell_of_its_own():
    labels = lsm.grow(np.array([1.0, 1.0, 20.0, 1.0]), np.ones((4, 4), np.float32), 3.0, np.random.default_rng(0))
    assert np.sum(labels == labels[2]) == 1


def test_seeds_are_the_smallest_libraries_first():
    library = np.array([5.0, 1.0, 4.0, 2.0, 3.0])
    # A target of 1: every cell is a metacell, numbered in the order seeds are taken
    labels = lsm.grow(library, np.ones((5, 5), np.float32), 1.0, np.random.default_rng(0))
    assert list(labels) == list(np.argsort(np.argsort(library)))


def test_cells_are_drawn_by_similarity():
    # Two blocks of 30 cells, similar within and not across: metacells of 5 never mix them
    block = np.repeat([0, 1], 30)
    similarity = (block[:, None] == block[None, :]).astype(np.float32)
    labels = lsm.grow(np.ones(60), similarity, 5.0, np.random.default_rng(1))
    assert all(len(set(block[labels == m])) == 1 for m in np.unique(labels))
    assert sorted(np.bincount(labels)) == [5] * 12


def test_without_any_affinity_the_draw_is_uniform():
    labels = lsm.grow(np.ones(12), np.zeros((12, 12), np.float32), 4.0, np.random.default_rng(0))
    assert sorted(np.bincount(labels)) == [4, 4, 4]


def test_the_draw_is_seeded():
    rng = np.random.default_rng(7)
    library = rng.integers(1, 20, 200).astype(float)
    similarity = rng.random((200, 200)).astype(np.float32)
    first = lsm.grow(library, similarity, 60.0, np.random.default_rng(3))
    assert np.array_equal(first, lsm.grow(library, similarity, 60.0, np.random.default_rng(3)))
    assert not np.array_equal(first, lsm.grow(library, similarity, 60.0, np.random.default_rng(4)))


def test_similarity_is_the_clipped_pearson_correlation_of_log_normalised_genes():
    counts = sp.csr_matrix(np.random.default_rng(0).poisson(1.0, (40, 300)).astype(np.float32))
    similarity, n_genes = lsm.similarity_matrix(counts, 0)
    dense = counts.toarray()
    expected = np.corrcoef(np.log1p(dense / dense.sum(axis=1, keepdims=True) * 1e4))
    assert n_genes == 300
    np.testing.assert_allclose(similarity, np.maximum(expected, 0), atol=1e-4)
    # With fewer genes than expressed, only the highly variable ones count: scanpy's seurat flavour, in place
    import scanpy as sc

    lognorm = ad.AnnData(X=counts.copy())
    sc.pp.normalize_total(lognorm, target_sum=1e4)
    sc.pp.log1p(lognorm)
    sc.pp.highly_variable_genes(lognorm, flavor="seurat", n_top_genes=50)
    hvg = lognorm.X[:, lognorm.var["highly_variable"].to_numpy()].toarray()
    similarity, n_genes = lsm.similarity_matrix(counts, 50)
    assert n_genes == 50
    np.testing.assert_allclose(similarity, np.maximum(np.nan_to_num(np.corrcoef(hvg)), 0), atol=1e-4)


# The script on the test data ----------------------------------------------------------------------------------------


def test_metacells_within_celltypes_with_stabilised_libraries(workdir):
    assert run("--adata", RNA, "--prefix", "S1", "--constrain-by", "celltype", "--metacell-size", 10) == 0
    membership, summary = outputs()
    base = ad.read_h5ad(RNA)
    assert list(membership["barcode"]) == list(base.obs_names)
    # every cell assigned, each metacell within one cell type
    assert (membership["metacell"] != "").all()
    groups = membership["metacell"].str.rsplit("_", n=1).str[0]
    assert (groups == base.obs["celltype"].astype(str).to_numpy()).all()

    library = pd.Series(counts_of(base), index=base.obs_names)
    totals = library.groupby(membership.set_index("barcode")["metacell"]).sum()
    cells = membership["metacell"].value_counts()
    medians = library.groupby(base.obs["celltype"].astype(str)).median()
    targets = 10 * medians[totals.index.str.rsplit("_", n=1).str[0]].to_numpy()
    ratio = totals.to_numpy() / targets
    # a metacell of several cells stays below twice the target; most land close to it
    assert (ratio[cells[totals.index].to_numpy() > 1] < 2).all()
    assert 0.8 < np.median(ratio) < 1.2

    assert summary["method"] == "lsmetacell" and summary["n_cells"] == 400 and summary["unassigned"] == 0
    assert summary["n_groups"] == 5 and summary["n_metacells"] == membership["metacell"].nunique()
    assert summary["metacell_size"]["max"] == cells.max()
    assert summary["library_to_target"]["median"] == pytest.approx(np.median(ratio))
    assert summary["parameters"] == {"constrain_by": "celltype", "counts_key": "X", "metacell_size": 10.0,
                                     "n_top_genes": 2000, "max_group": 20000}
    assert summary["seed"] == 0 and summary["versions"]["scanpy"]
    assert summary["runtime_s"] > 0 and summary["peak_rss_mb"] > 0


def test_a_larger_size_makes_fewer_metacells_and_the_seed_reproduces_them(workdir):
    run("--adata", RNA, "--prefix", "a", "--constrain-by", "celltype", "--metacell-size", 10)
    run("--adata", RNA, "--prefix", "b", "--constrain-by", "celltype", "--metacell-size", 10)
    run("--adata", RNA, "--prefix", "c", "--constrain-by", "celltype", "--metacell-size", 30)
    (a, sa), (b, _), (c, sc_) = outputs("a"), outputs("b"), outputs("c")
    assert a.equals(b)
    assert sc_["n_metacells"] < sa["n_metacells"]


def test_a_group_does_not_depend_on_the_others(workdir):
    base = ad.read_h5ad(RNA)
    base[base.obs["celltype"] == "B"].copy().write_h5ad(workdir / "b_only.h5ad")
    run("--adata", RNA, "--prefix", "all", "--constrain-by", "celltype", "--metacell-size", 10)
    run("--adata", workdir / "b_only.h5ad", "--prefix", "b", "--constrain-by", "celltype", "--metacell-size", 10)
    everything, _ = outputs("all")
    alone, _ = outputs("b")
    assert everything.set_index("barcode").loc[alone["barcode"], "metacell"].tolist() == alone["metacell"].tolist()


def test_counts_from_a_layer(workdir, caplog):
    run("--adata", RNA, "--prefix", "x", "--constrain-by", "celltype", "--metacell-size", 10)
    run("--adata", RNA_LAYER, "--prefix", "layer", "--constrain-by", "celltype", "--metacell-size", 10,
        "--counts-key", "layers/counts")
    assert outputs("x")[0].equals(outputs("layer")[0])
    assert outputs("layer")[1]["parameters"]["counts_key"] == "layers/counts"
    # its X is log-normalised: not counts, which the script says
    run("--adata", RNA_LAYER, "--prefix", "lognorm", "--constrain-by", "celltype", "--metacell-size", 10)
    assert "not whole numbers" in caplog.text


def test_cells_without_a_group_are_unassigned(workdir):
    base = ad.read_h5ad(RNA)
    celltype = base.obs["celltype"].astype(object)
    celltype.iloc[:25] = np.nan
    base.obs["celltype"] = pd.Categorical(celltype)
    base.write_h5ad(workdir / "partial.h5ad")
    run("--adata", workdir / "partial.h5ad", "--prefix", "S1", "--constrain-by", "celltype", "--metacell-size", 10)
    membership, summary = outputs()
    assert (membership["metacell"].iloc[:25] == "").all() and (membership["metacell"].iloc[25:] != "").all()
    assert summary["unassigned"] == 25 and summary["n_cells"] == 400


def test_a_group_larger_than_max_group_is_refused(workdir):
    with pytest.raises(SystemExit, match=r"larger than --max-group 50: .*cells.*finer column"):
        run("--adata", RNA, "--prefix", "S1", "--constrain-by", "celltype", "--max-group", 50)
    assert not Path("S1.membership.csv").exists()


def test_negative_counts_are_refused(workdir):
    base = ad.read_h5ad(RNA)
    base.X = base.X.astype(np.float32)
    base.X.data[0] = -1
    base.write_h5ad(workdir / "negative.h5ad")
    with pytest.raises(SystemExit, match="negative"):
        run("--adata", workdir / "negative.h5ad", "--prefix", "S1", "--constrain-by", "celltype")


def test_a_group_of_one_cell(workdir):
    base = ad.read_h5ad(RNA)
    celltype = base.obs["celltype"].astype(str).to_numpy()
    celltype[0] = "lonely"
    base.obs["celltype"] = pd.Categorical(celltype)
    base.write_h5ad(workdir / "lonely.h5ad")
    run("--adata", workdir / "lonely.h5ad", "--prefix", "S1", "--constrain-by", "celltype", "--metacell-size", 10)
    membership, summary = outputs()
    assert membership["metacell"].iloc[0] == "lonely_0"
    assert summary["n_groups"] == 6 and summary["singletons"] >= 1
