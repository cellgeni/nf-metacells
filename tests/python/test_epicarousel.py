"""epicarousel: a port of EpiCarousel's metacell step, checked against the package's own per-chunk labels.

`data/epicarousel_counts.npz` holds 400 synthetic cells x 800 peaks (five groups, each with its own open peaks), and
`data/epicarousel_upstream.csv` EpiCarousel's labels of them as one chunk at gamma 10 and 25: its preprocess.py and
identify_metacells.py lines (commit 1971544) on scanpy 1.12, made by `.dev/epicarousel/make_fixture.py`. Runs in the
igraph image (CI's "python tests (igraph)" job); elsewhere it is skipped.
"""

import json
import logging
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("igraph")
pytest.importorskip("scanpy")

import anndata as ad  # noqa: E402
import scipy.sparse as sp  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
BIN = ROOT / "modules/cellgeni/epicarousel/resources/usr/bin"
sys.path.insert(0, str(ROOT / "shared/python"))
# Imported by name, not from a file spec: --jobs' worker processes import it again
sys.path.insert(1, str(BIN))
import epicarousel_membership as ec  # noqa: E402

DATA = Path(__file__).resolve().parent / "data"
SETTINGS = {"steps": 4, "min_cells_fraction": 0.01, "n_comps": 50, "n_neighbors": 15}


def counts() -> sp.csr_matrix:
    return sp.load_npz(DATA / "epicarousel_counts.npz").tocsr()


def same_partition(a, b) -> bool:
    """True when the two labelings group the cells identically, whatever the labels."""
    pairs = set(zip(a, b))
    return len(pairs) == len(set(a)) == len(set(b))


def run(matrix, groups=None, **overrides):
    settings = {"gamma": 10, "chunk_size": 10000, **SETTINGS, "shuffle": False, "seed": 0, "jobs": 1}
    settings.update(overrides)
    return ec.epicarousel(matrix, groups, **settings)


@pytest.mark.parametrize("gamma", [10, 25])
def test_matches_epicarousel(gamma):
    upstream = pd.read_csv(DATA / "epicarousel_upstream.csv")[f"gamma_{gamma}"].to_numpy()
    result = ec.chunk_metacells(counts(), gamma=gamma, **SETTINGS)
    assert result["requested"] == int(400 / gamma)
    assert same_partition(result["membership"], upstream)


def test_balanced_chunks():
    sizes = [len(c) for c in ec.chunks_of(np.arange(25000), 10000)]
    assert sizes == [8334, 8333, 8333]
    assert [len(c) for c in ec.chunks_of(np.arange(10003), 10000)] == [5002, 5001]
    assert [len(c) for c in ec.chunks_of(np.arange(7), 10000)] == [7]
    assert ec.chunks_of(np.arange(0), 10) == []


def test_metacells_stay_in_their_chunk():
    result = run(counts(), chunk_size=150)
    chunks = ec.chunks_of(np.arange(400), 150)
    assert [c["cells"] for c in result["chunks"]] == [134, 133, 133]
    chunk_of = np.concatenate([np.full(len(c), i) for i, c in enumerate(chunks)])
    for metacell in np.unique(result["membership"]):
        assert len(set(chunk_of[result["membership"] == metacell])) == 1
    assert len(np.unique(result["membership"])) == sum(c["requested"] for c in result["chunks"]) == 13 + 13 + 13


def test_constrain_by_groups_and_missing_labels():
    labels = np.repeat(["a", "b", "c", "d", "e"], 80).astype(object)
    labels[:5] = None
    result = run(counts(), pd.Series(labels))
    membership = result["membership"]
    assert (membership[:5] == -1).all() and (membership[5:] >= 0).all()
    for metacell in np.unique(membership[5:]):
        assert len(set(labels[membership == metacell])) == 1
    assert [c["cells"] for c in result["chunks"]] == [75, 80, 80, 80, 80]


def test_jobs_do_not_change_the_partition():
    # five chunks, two at a time: finished workers are refilled, results kept in chunk order
    one = run(counts(), chunk_size=80)
    two = run(counts(), chunk_size=80, jobs=2)
    assert len(two["chunks"]) == 5
    assert np.array_equal(one["membership"], two["membership"]) and one["chunks"] == two["chunks"]


def test_shuffle_is_seeded():
    a = run(counts(), chunk_size=200, shuffle=True, seed=3)["membership"]
    b = run(counts(), chunk_size=200, shuffle=True, seed=3)["membership"]
    c = run(counts(), chunk_size=200, shuffle=True, seed=4)["membership"]
    assert np.array_equal(a, b)
    assert not same_partition(a, c)


def test_large_counts_are_binarised_not_wrapped():
    # int8 would wrap 256 to 0: binarising first keeps every open peak
    plain = ec.chunk_metacells(counts(), gamma=10, **SETTINGS)["membership"]
    scaled = counts()
    scaled.data = scaled.data * 256
    assert same_partition(plain, ec.chunk_metacells(scaled, gamma=10, **SETTINGS)["membership"])


def test_small_chunks():
    matrix = counts()
    # gamma above the chunk: one metacell, no graph
    one = ec.chunk_metacells(matrix[:8], gamma=10, **SETTINGS)
    assert one["requested"] == 1 and set(one["membership"]) == {0}
    # fewer cells than components or neighbours
    few = ec.chunk_metacells(matrix[:30], gamma=5, **SETTINGS)
    assert few["n_comps"] == 29 and len(set(few["membership"])) == 6


@pytest.fixture
def h5ad(tmp_path, monkeypatch):
    """The fixture as an object: counts in layers/counts, X empty-ish, named cells, a celltype column."""
    monkeypatch.chdir(tmp_path)
    matrix = counts()
    obs = pd.DataFrame({"celltype": np.repeat(list("abcde"), 80)}, index=[f"cell{i}" for i in range(400)])
    var = pd.DataFrame(index=[f"chr1:{i * 1000}-{i * 1000 + 500}" for i in range(800)])
    adata = ad.AnnData(X=sp.csr_matrix(matrix.shape, dtype=np.float32), obs=obs, var=var,
                       layers={"counts": matrix})
    adata.write_h5ad(tmp_path / "atac.h5ad")
    return tmp_path / "atac.h5ad"


def test_outputs(h5ad, caplog):
    with caplog.at_level(logging.INFO):
        assert ec.main(["--adata", str(h5ad), "--prefix", "S1", "--counts-key", "layers/counts", "--gamma", "10",
                        "--chunk-size", "200"]) == 0
    membership = pd.read_csv("S1.membership.csv")
    assert list(membership.columns) == ["barcode", "metacell"]
    assert membership["barcode"].tolist() == [f"cell{i}" for i in range(400)]
    assert membership["metacell"].str.startswith("EpiCarousel-").all()
    summary = json.loads(Path("S1.epicarousel.json").read_text())
    assert summary["method"] == "epicarousel"
    assert summary["n_cells"] == 400 and summary["unassigned"] == 0
    assert summary["requested_metacells"] == 40 and summary["n_metacells"] == membership["metacell"].nunique()
    assert summary["chunks"]["n"] == 2 and summary["chunks"]["cells"] == {"min": 200, "max": 200}
    assert summary["counts_key"] == "layers/counts" and summary["constrain_by"] is None
    assert summary["runtime_s"] > 0 and summary["peak_rss_mb"] > 0
    assert {"anndata", "igraph", "scanpy", "scikit-learn"} <= set(summary["versions"])


def test_outputs_with_groups(h5ad):
    assert ec.main(["--adata", str(h5ad), "--prefix", "S1", "--counts-key", "layers/counts", "--gamma", "10",
                    "--constrain-by", "celltype"]) == 0
    membership = pd.read_csv("S1.membership.csv", keep_default_na=False)
    celltype = np.repeat(list("abcde"), 80)
    for _, cells in membership.groupby("metacell").groups.items():
        assert len(set(celltype[cells])) == 1
    assert json.loads(Path("S1.epicarousel.json").read_text())["chunks"]["n"] == 5


@pytest.mark.parametrize("args", [["--gamma", "0.5"], ["--gamma", "10", "--chunk-size", "1"],
                                  ["--gamma", "10", "--min-cells-fraction", "1"],
                                  ["--gamma", "10", "--n-neighbors", "1"]])
def test_bad_settings(h5ad, args):
    with pytest.raises(SystemExit):
        ec.main(["--adata", str(h5ad), "--prefix", "S1", "--counts-key", "layers/counts", *args])


def test_requested_metacells_truncate():
    # int(), as EpiCarousel: 134 cells at gamma 10 ask for 13 metacells, not 13.4 rounded
    result = run(counts(), chunk_size=150)
    assert [c["requested"] for c in result["chunks"]] == [math.floor(n / 10) for n in (134, 133, 133)]
