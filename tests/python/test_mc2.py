"""mc2: MC2 (metacells 0.9.5) metacells from counts -> a membership table and a JSON summary.

Runs the module's script on the synthetic test data (400 cells of 5 types, about 180 UMIs each, so the UMI targets
are scaled down). Needs the metacells image (docker/metacells); skipped elsewhere.
"""

import importlib.util
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

pytest.importorskip("metacells")

ROOT = Path(__file__).resolve().parents[2]
RNA = ROOT / "tests/data/rna.h5ad"
LAYER = ROOT / "tests/data/rna_layercounts.h5ad"
BIN = ROOT / "modules/cellgeni/mc2/resources/usr/bin"
sys.path.insert(0, str(BIN))
SMALL = ["--min-cell-umis", "50", "--target-umis", "4000", "--metacell-size", "20"]


def script():
    spec = importlib.util.spec_from_file_location("mc2_membership", BIN / "mc2_membership.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def mc2(*args):
    return script().main([str(a) for a in args])


def outputs(prefix):
    membership = pd.read_csv(f"{prefix}.membership.csv", keep_default_na=False, dtype=str)
    return membership, json.loads(Path(f"{prefix}.mc2.json").read_text())


@pytest.fixture
def workdir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    return tmp_path


def test_metacells_follow_the_cell_types(workdir):
    assert mc2("--adata", RNA, "--prefix", "S1", *SMALL) == 0
    membership, summary = outputs("S1")
    base = ad.read_h5ad(RNA)

    # One row per cell, in the input's order
    assert list(membership.columns) == ["barcode", "metacell"]
    assert (membership["barcode"].to_numpy() == base.obs_names.to_numpy()).all()

    assigned = membership["metacell"] != ""
    assert summary["unassigned"] == (~assigned).sum() == summary["excluded_cells"] + summary["outliers"]
    # The one cell below 50 UMIs is excluded, so unassigned
    umis = np.asarray(base.X.sum(axis=1)).ravel()
    assert summary["excluded_cells"] == (umis < 50).sum() == 1
    assert membership.loc[umis < 50, "metacell"].eq("").all()
    assert summary["outliers"] < 0.05 * base.n_obs

    sizes = membership.loc[assigned, "metacell"].value_counts()
    assert summary["n_metacells"] == sizes.size and 10 <= sizes.size <= 40
    assert summary["sizes"] == {"min": sizes.min(), "median": sizes.median(), "max": sizes.max()}
    assert all(name.startswith("M") for name in sizes.index)

    # Marker genes separate the 5 types: each metacell holds one
    types = base.obs["celltype"].to_numpy()[assigned.to_numpy()]
    purity = pd.crosstab(membership.loc[assigned, "metacell"].to_numpy(), types)
    assert (purity.max(axis=1) / purity.sum(axis=1)).min() == 1.0

    assert summary["method"] == "mc2" and summary["n_cells"] == 400
    assert summary["seed"] == 0 and summary["random_seed"] == 1
    assert summary["parameters"]["metacell_size"] == 20 and summary["parameters"]["target_umis"] == 4000
    assert summary["parameters"]["gene_names"] == "var_names"
    assert summary["versions"]["metacells"] == "0.9.5"
    assert summary["runtime_s"] > 0 and summary["peak_rss_mb"] > 0 and summary["peak_rss_workers_mb"] >= 0


def test_a_seed_gives_one_partition_and_a_layer_the_same_counts(workdir):
    assert mc2("--adata", RNA, "--prefix", "a", "--seed", "3", *SMALL) == 0
    assert mc2("--adata", RNA, "--prefix", "b", "--seed", "3", *SMALL) == 0
    # rna_layercounts.h5ad holds the same counts in layers/counts, and log-normalised values in X
    assert mc2("--adata", LAYER, "--prefix", "c", "--seed", "3", "--counts-key", "layers/counts", *SMALL) == 0
    a, b, c = (outputs(p)[0] for p in "abc")
    assert a.equals(b) and a.equals(c)
    assert outputs("a")[1]["random_seed"] == 4


def test_refuses_values_that_are_not_counts(workdir):
    with pytest.raises(SystemExit, match="MC2 needs UMI counts"):
        mc2("--adata", LAYER, "--prefix", "x", *SMALL)


def symbol_data(path):
    """The test counts with Ensembl-style var names and symbols in var/gene_symbols, eleven of them lateral or
    excluded by the default lists, two symbols twice (MALAT1, MKI67)."""
    base = ad.read_h5ad(RNA)
    symbols = base.var_names.to_numpy().astype(object)
    # The eleven most expressed genes outside the markers (genes 0-299): broadly expressed, so never excluded as unseen
    totals = np.asarray(base.X.sum(axis=0)).ravel()
    named = 300 + np.argsort(-totals[300:])[:11]
    symbols[named] = ["MKI67", "TOP2A", "MLF1IP", "RPL3", "RPS6", "rps27", "MT-CO1", "MT-ND1", "MALAT1", "MALAT1",
                      "MKI67"]
    base.var = pd.DataFrame({"gene_symbols": symbols}, index=[f"ENSG{i:011d}" for i in range(base.n_vars)])
    base.write_h5ad(path)


def test_gene_lists_match_symbols(workdir):
    symbol_data(workdir / "sym.h5ad")
    # GENE0100-GENE0149: markers of two types, those with UMIs left after the exclusion of genes never seen
    (workdir / "noisy.txt").write_text("# noisy\nRPL3\nGENE01[0-4].*  # up to 50 more\n")
    seen = int((np.asarray(ad.read_h5ad(RNA).X.sum(axis=0)).ravel()[100:150] > 0).sum())
    assert mc2("--adata", workdir / "sym.h5ad", "--prefix", "s", "--noisy-genes", workdir / "noisy.txt", *SMALL) == 0
    assert mc2("--adata", RNA, "--prefix", "r", *SMALL) == 0
    summary, plain = outputs("s")[1], outputs("r")[1]
    assert summary["parameters"]["gene_names"] == "var/gene_symbols"
    # Cell cycle (an old symbol among them) and ribosomal genes, in any case, are lateral; mitochondrial genes and
    # MALAT1 are excluded, besides the genes never seen. Both copies of MKI67 and of MALAT1 count.
    assert summary["lateral_genes"] == 7
    assert summary["excluded_genes"] == plain["excluded_genes"] + 4
    assert 30 < seen < 50 and summary["noisy_genes"] == 1 + seen
    assert summary["parameters"]["noisy_genes"] == "noisy.txt"

    # Matched against the var names instead, no list matches
    assert mc2("--adata", workdir / "sym.h5ad", "--prefix", "i", "--gene-names", "index", *SMALL) == 0
    assert outputs("i")[1]["lateral_genes"] == 0


def test_duplicated_names_match_every_copy(tmp_path):
    import scio

    module = script()
    data = ad.AnnData(X=sp.csr_matrix((2, 4), dtype=np.float32))
    data.var = pd.DataFrame({"gene_symbols": ["MKI67", "TOP2A", "mki67", "MKI67"]}, index=list("abcd"))
    data.write_h5ad(tmp_path / "dup.h5ad")
    names, source, copies = module.gene_names(scio.Reader(tmp_path / "dup.h5ad"), "auto")
    assert list(names) == ["MKI67", "TOP2A", "mki67", "MKI67-1"] and source == "var/gene_symbols"
    # MC2 matches "mki67" itself, ignoring case; the renamed copy needs its new name
    assert module.and_copies(["Mki67", "XIST"], copies) == ["Mki67", "XIST", "MKI67-1"]


def test_gene_list_files():
    module = script()
    names, patterns, source = module.gene_list(None, ["XIST", "MT-.*"])
    assert (names, patterns, source) == (["XIST"], ["MT-.*"], "builtin")
    assert module.gene_list(None, module.LATERAL_GENES)[1] == ["RP[LS].*", "MT-.*"]
    assert len(module.CELL_CYCLE_GENES) == 100 == len(set(module.CELL_CYCLE_GENES))


def test_gene_list_from_a_file(tmp_path):
    module = script()
    path = tmp_path / "lateral.txt"
    path.write_text("MKI67\n\n# comment\nAC004556.1  # a name with a dot\nHIST1H.*\n")
    assert module.gene_list(str(path), []) == (["MKI67", "AC004556.1"], ["HIST1H.*"], "lateral.txt")
    path.write_text("RP[LS\n")
    with pytest.raises(Exception, match="unterminated character set"):
        module.gene_list(str(path), [])


def test_numpy_keeps_to_its_avx2_kernels(workdir, monkeypatch):
    # numpy is loaded here before the script, so this checks the setting, not its effect (see the script)
    monkeypatch.delenv("NPY_DISABLE_CPU_FEATURES", raising=False)
    module = script()
    assert module.os.environ["NPY_DISABLE_CPU_FEATURES"] == module.NUMPY_KERNELS == "X86_V4 AVX512_ICL AVX512_SPR"
    mc2("--adata", RNA, "--prefix", "a", *SMALL)
    assert outputs("a")[1]["parameters"]["npy_disable_cpu_features"] == module.NUMPY_KERNELS
    monkeypatch.setenv("NPY_DISABLE_CPU_FEATURES", "")
    script()
    assert module.os.environ["NPY_DISABLE_CPU_FEATURES"] == ""


def test_counts_are_float32_csr():
    import scio

    counts = script().read_counts(scio.Reader(RNA), "X")
    assert sp.issparse(counts) and counts.format == "csr" and counts.dtype == np.float32
