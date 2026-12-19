"""supercell: a port of R SuperCell's SCimplify_from_embedding, checked against the R package's own partitions.

`data/supercell_embedding.csv` holds 600 synthetic cells in 10 dimensions (six groups, one of them far from the rest,
so the kNN graph has two components), and `data/supercell_r.csv` R SuperCell 1.1's memberships of them at gamma 10,
20 and 75 (k.knn 5, every component), made by `.dev/supercell/fixture.R`. Runs in the igraph image (CI's
"python tests (igraph)" job); elsewhere it is skipped.
"""

import importlib.util
import json
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("igraph")
pytest.importorskip("sklearn")

import anndata as ad  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "shared/python"))

SCRIPT = ROOT / "modules/cellgeni/supercell/resources/usr/bin/supercell_membership.py"
DATA = Path(__file__).resolve().parent / "data"


def load():
    spec = importlib.util.spec_from_file_location("supercell_membership", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def fixture_embedding() -> np.ndarray:
    return np.loadtxt(DATA / "supercell_embedding.csv", delimiter=",")


def same_partition(a, b) -> bool:
    """True when the two labelings group the cells identically, whatever the labels."""
    pairs = set(zip(a, b))
    return len(pairs) == len(set(a)) == len(set(b))


@pytest.mark.parametrize("gamma", [10, 20, 75])
def test_matches_r_supercell(gamma):
    r = pd.read_csv(DATA / "supercell_r.csv")[f"gamma_{gamma}"].to_numpy()
    result = load().supercell(fixture_embedding(), gamma, k=5, steps=4, approx_n=0, seed=0, threads=1)
    assert result["requested"] == round(600 / gamma)
    assert len(set(result["membership"])) == len(set(r))
    assert same_partition(result["membership"], r)
    assert result["components"] == 2 and not result["approx"]


@pytest.fixture
def h5ad(tmp_path, monkeypatch):
    """The fixture as an object: the embedding in obsm/X_pca, named cells."""
    monkeypatch.chdir(tmp_path)
    embedding = fixture_embedding()
    names = [f"cell{i}" for i in range(embedding.shape[0])]
    ad.AnnData(X=np.zeros((embedding.shape[0], 1), dtype=np.float32), obs=pd.DataFrame(index=names),
               obsm={"X_pca": embedding}).write_h5ad("cells.h5ad")
    return tmp_path / "cells.h5ad"


def run(*args) -> int:
    return load().main([str(a) for a in args])


def test_writes_membership_and_summary(h5ad):
    assert run("--adata", h5ad, "--prefix", "S1", "--gamma", 20) == 0
    membership = pd.read_csv("S1.membership.csv")
    summary = json.loads(Path("S1.supercell.json").read_text())
    assert list(membership.columns) == ["barcode", "metacell"]
    assert membership["barcode"].tolist() == [f"cell{i}" for i in range(600)]
    assert membership["metacell"].str.startswith("SuperCell-").all()
    r = pd.read_csv(DATA / "supercell_r.csv")["gamma_20"].to_numpy()
    assert same_partition(membership["metacell"].to_numpy(), r)
    assert summary["method"] == "supercell" and summary["n_metacells"] == 30 == summary["requested_metacells"]
    assert summary["unassigned"] == 0 and summary["n_cells"] == 600
    assert summary["metacell_size"]["max"] >= summary["metacell_size"]["median"] >= summary["metacell_size"]["min"]
    assert summary["graph"]["components"] == 2 and summary["n_dims"] == 10
    assert summary["runtime_s"] > 0 and summary["peak_rss_mb"] > 0
    assert summary["versions"]["igraph"]


def test_n_dims_uses_the_first_columns(h5ad):
    assert run("--adata", h5ad, "--prefix", "S1", "--gamma", 20, "--n-dims", 3) == 0
    summary = json.loads(Path("S1.supercell.json").read_text())
    assert summary["n_dims"] == 3
    expected = load().supercell(fixture_embedding()[:, :3], 20, 5, 4, 0, 0, 1)["membership"]
    assert same_partition(pd.read_csv("S1.membership.csv")["metacell"].to_numpy(), expected)


def test_approximation_maps_every_cell(h5ad):
    assert run("--adata", h5ad, "--prefix", "S1", "--gamma", 10, "--approx-n", 200, "--seed", 3) == 0
    membership = pd.read_csv("S1.membership.csv")
    summary = json.loads(Path("S1.supercell.json").read_text())
    assert summary["approx"] and summary["sampled_cells"] == 200
    assert membership["metacell"].notna().all()
    # every metacell has sampled cells, so the mapped cells add none
    assert summary["n_metacells"] == 60


def test_approximation_is_seeded():
    module = load()
    first = module.supercell(fixture_embedding(), 10, 5, 4, 200, 3, 1)["membership"]
    again = module.supercell(fixture_embedding(), 10, 5, 4, 200, 3, 1)["membership"]
    other = module.supercell(fixture_embedding(), 10, 5, 4, 200, 4, 1)["membership"]
    assert (first == again).all()
    assert not same_partition(first, other)


def test_far_cells_join_their_own_group():
    """A mapped cell joins the metacell of the nearest centroid: the far group's cells stay in its metacells."""
    embedding = fixture_embedding()
    membership = load().supercell(embedding, 10, 5, 4, 200, 0, 1)["membership"]
    far = np.arange(560, 600)  # the last 40 cells form the far group
    assert set(membership[far]).isdisjoint(membership[:560])


def test_no_approximation_at_or_below_its_size():
    result = load().supercell(fixture_embedding(), 10, 5, 4, 600, 0, 1)
    assert not result["approx"] and result["sampled"] == 600


def test_fewer_metacells_than_components_cut_at_the_components(caplog):
    with caplog.at_level(logging.WARNING):
        result = load().supercell(fixture_embedding(), 600, 5, 4, 0, 0, 1)
    assert result["requested"] == 1
    assert len(set(result["membership"])) == 2
    assert "2 components" in caplog.text


def test_tiny_inputs():
    module = load()
    three = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
    assert len(set(module.supercell(three, 1, 5, 4, 0, 0, 1)["membership"])) == 3
    assert len(set(module.supercell(three, 3, 5, 4, 0, 0, 1)["membership"])) == 1


@pytest.mark.parametrize("bad", [["--gamma", "0.5"], ["--gamma", "10", "--k", "1"]])
def test_refuses_bad_settings(h5ad, bad):
    with pytest.raises(SystemExit):
        run("--adata", h5ad, "--prefix", "S1", *bad)
