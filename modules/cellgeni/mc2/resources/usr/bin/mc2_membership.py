#!/usr/bin/env python3
"""MC2 (Metacell-2) metacells from a dataset's counts: `<prefix>.membership.csv` (barcode,metacell).

The steps of the metacells 0.9.5 vignette: exclude genes by name (and those MC2 finds bursty or never sampled) and
cells by their total UMIs and the share of them in excluded genes; extract the clean data; mark lateral genes, which
MC2 never selects as features (cell cycle, ribosomal and mitochondrial by default, or --lateral-genes), and noisy
genes, given more leeway before a cell is called an outlier (--noisy-genes); then `divide_and_conquer_pipeline`.
Excluded cells and the cells MC2 calls outliers are left unassigned (an empty metacell); the others belong to
metacells named M<n>. `<prefix>.mc2.json` counts both, with the metacell sizes, parameters and versions.

MC2 reads random_seed 0 as "not reproducible", so it gets --seed + 1: every --seed, 0 included, gives one partition.
"""

import argparse
import json
import logging
import os
import re
import resource
import sys
import time
import warnings
from pathlib import Path

# numpy's AVX-512 kernels, which it picks on the farm's Intel Xeons and not on its AMD EPYCs, round differently from
# its AVX2 ones, and MC2's partition follows the rounding: on PBMC10K, 173 metacells on one and 176 on the other, at an
# ARI of 0.29. Keeping numpy on its AVX2 (x86-64-v3) kernels gives every CPU one partition. Set before numpy loads;
# NPY_DISABLE_CPU_FEATURES="" in the environment lifts it.
NUMPY_KERNELS = "X86_V4 AVX512_ICL AVX512_SPR"
os.environ.setdefault("NPY_DISABLE_CPU_FEATURES", NUMPY_KERNELS)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402

import scio  # noqa: E402

METHOD = "mc2"

# Cell-cycle genes of Tirosh et al. 2016 (S and G2/M phases; Seurat's cc.genes), with the current symbols of the
# three since renamed (MLF1IP -> CENPU, FAM64A -> PIMREG, HN1 -> JPT1)
CELL_CYCLE_GENES = (
    "MCM5 PCNA TYMS FEN1 MCM2 MCM4 RRM1 UNG GINS2 MCM6 CDCA7 DTL PRIM1 UHRF1 MLF1IP HELLS RFC2 RPA2 NASP RAD51AP1 GMNN "
    "WDR76 SLBP CCNE2 UBR7 POLD3 MSH2 ATAD2 RAD51 RRM2 CDC45 CDC6 EXO1 TIPIN DSCC1 BLM CASP8AP2 USP1 CLSPN POLA1 "
    "CHAF1B BRIP1 E2F8 "
    "HMGB2 CDK1 NUSAP1 UBE2C BIRC5 TPX2 TOP2A NDC80 CKS2 NUF2 CKS1B MKI67 TMPO CENPF TACC3 FAM64A SMC4 CCNB2 CKAP2L "
    "CKAP2 AURKB BUB1 KIF11 ANP32E TUBB4B GTSE1 KIF20B HJURP CDCA3 HN1 CDC20 TTK CDC25C KIF2C RANGAP1 NCAPD2 DLGAP5 "
    "CDCA2 CDCA8 ECT2 KIF23 HMMR AURKA PSRC1 ANLN LBR CKAP5 CENPE CTCF NEK2 G2E3 GAS2L3 CBX5 CENPA "
    "CENPU PIMREG JPT1"
).split()
# Lateral by default: cell cycle, ribosomal (the vignette's pattern) and mitochondrial (excluded by default, so it
# applies only when --excluded-genes keeps them)
LATERAL_GENES = [*CELL_CYCLE_GENES, "RP[LS].*", "MT-.*"]
# Excluded by default, as in the vignette: sex- and stress-dominated transcripts, and mitochondrial genes
EXCLUDED_GENES = ["XIST", "MALAT1", "NEAT1", "MT-.*"]
# A line with one of these is a regular expression; any other is a gene name (names such as AC004556.1 hold dots)
PATTERN_CHARS = re.compile(r"[*?+\[\](){}|^$\\]")


def gene_list(path: str | None, default: list[str]) -> tuple[list[str], list[str], str]:
    """(names, patterns, source) from a file of one gene name or regular expression per line ('#' comments)."""
    if path is None:
        entries, source = default, "builtin"
    else:
        lines = (line.split("#", 1)[0].strip() for line in Path(path).read_text().splitlines())
        entries, source = [line for line in lines if line], Path(path).name
    names = [e for e in entries if not PATTERN_CHARS.search(e)]
    patterns = [e for e in entries if PATTERN_CHARS.search(e)]
    for pattern in patterns:
        re.compile(pattern)  # fail here, with the pattern, rather than inside MC2
    return names, patterns, source


def read_counts(reader: scio.Reader, key: str) -> sp.csr_matrix:
    """UMI counts as float32 CSR (what MC2 computes on); refuses values that are not counts."""
    counts = sp.csr_matrix(reader.read(key))  # dense, CSC or sparse arrays alike
    values = counts.data
    if values.size and (values.min() < 0 or not np.array_equal(values, np.round(values))):
        raise SystemExit(f"{key} holds negative or fractional values: MC2 needs UMI counts")
    return counts.astype(np.float32)


def gene_names(reader: scio.Reader, choice: str) -> tuple[pd.Index, str, dict[str, list[str]]]:
    """Names for MC2's gene lists: a var column (default: gene_symbols when var has it) or the var names, made
    unique, with the new names of a duplicated name's later copies (X-1, X-2, ...) under its upper-case form."""
    import anndata as ad

    if choice == "auto":
        choice = "gene_symbols" if reader.has("var/gene_symbols") else "index"
    if choice == "index":
        names, source = pd.Index(reader.var_names.astype(str)), "var_names"
    else:
        names, source = pd.Index(reader.read(f"var/{choice}").astype(str).to_numpy()), f"var/{choice}"
    unique = ad.utils.make_index_unique(names)
    copies: dict[str, list[str]] = {}
    for name, new in zip(names, unique):
        if name != new:
            copies.setdefault(name.upper(), []).append(new)
    return unique, source, copies


def and_copies(listed: list[str], copies: dict[str, list[str]]) -> list[str]:
    """A gene list's names and the later copies of the duplicated ones (MC2 compares names ignoring case)."""
    return [*listed, *(new for name in listed for new in copies.get(name.upper(), []))]


def peak_rss_mb(who: int = resource.RUSAGE_SELF) -> float:
    """Peak resident set in MiB: of this process (what every method's JSON reports as peak_rss_mb), or with
    RUSAGE_CHILDREN of the largest pile worker MC2 forked (not their sum)."""
    return round(resource.getrusage(who).ru_maxrss / 1024, 1)  # Linux reports KiB


def main(argv: list[str] | None = None) -> int:
    started = time.perf_counter()
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--adata", required=True, help="the dataset's counts object (.h5ad or .zarr)")
    parser.add_argument("--prefix", required=True, help="output name prefix, usually the record id")
    parser.add_argument("--counts-key", default="X", help="element key of the UMI counts (X, raw/X or layers/<name>)")
    parser.add_argument("--gene-names", default="auto",
                        help="var column the gene lists match, or 'index' (default: gene_symbols if var has it)")
    parser.add_argument("--metacell-size", type=int, default=48, help="target cells per metacell (MC2's default)")
    parser.add_argument("--target-umis", type=int, default=160000, help="target total UMIs per metacell")
    parser.add_argument("--min-cell-umis", type=int, default=800, help="exclude cells with fewer UMIs")
    parser.add_argument("--max-cell-umis", type=int, default=20000, help="exclude cells with more UMIs")
    parser.add_argument("--max-excluded-fraction", type=float, default=0.25,
                        help="exclude cells with a larger share of their UMIs in excluded genes")
    parser.add_argument("--excluded-genes", help="file of genes to exclude (default: XIST, MALAT1, NEAT1, MT-.*)")
    parser.add_argument("--lateral-genes", help="file of lateral genes (default: cell cycle, RP[LS].*, MT-.*)")
    parser.add_argument("--noisy-genes", help="file of noisy genes (default: none)")
    parser.add_argument("--max-gb", type=float,
                        help="memory the parallel piles may use, in GB (default: 90%% of the machine's)")
    parser.add_argument("--seed", type=int, default=0, help="MC2 gets random_seed = seed + 1")
    args = parser.parse_args(argv)
    scio.setup_logging()
    if args.seed < 0:
        raise SystemExit(f"--seed {args.seed} must be 0 or more")
    if not 0 < args.metacell_size < 1000:
        raise SystemExit(f"--metacell-size {args.metacell_size} is in cells: give 1 to 999")
    random_seed = args.seed + 1

    import anndata as ad
    import metacells as mc

    # MC2 logs every value it sets through a handler of its own: once, with times, rather than again through scio's
    # (its setup refuses a second call, which a second main() in one process would make)
    if not logging.getLogger("metacells").handlers:
        mc.ut.setup_logger(time=True)
    logging.getLogger("metacells").propagate = False
    # numpy 2 warns about np.reciprocal(where=...) in metacells' normalized_variance_per, which fills the masked
    # entries itself on the next line
    warnings.filterwarnings("ignore", message="'where' used without 'out'", category=UserWarning)
    reader = scio.Reader(args.adata)
    names, names_source, copies = gene_names(reader, args.gene_names)
    # Cells are indexed by position, which is how the membership maps back to the barcodes
    full = ad.AnnData(X=read_counts(reader, args.counts_key),
                      obs=pd.DataFrame(index=np.arange(reader.n_obs).astype(str)), var=pd.DataFrame(index=names))
    mc.ut.set_name(full, args.prefix)

    excluded_names, excluded_patterns, excluded_source = gene_list(args.excluded_genes, EXCLUDED_GENES)
    mc.pl.exclude_genes(full, excluded_gene_names=and_copies(excluded_names, copies),
                        excluded_gene_patterns=excluded_patterns,
                        random_seed=random_seed)
    mc.pl.exclude_cells(full, properly_sampled_min_cell_total=args.min_cell_umis,
                        properly_sampled_max_cell_total=args.max_cell_umis,
                        properly_sampled_max_excluded_genes_fraction=args.max_excluded_fraction)
    clean = mc.pl.extract_clean_data(full, name=f"{args.prefix}.clean")
    if clean is None or clean.n_obs == 0:
        raise SystemExit(f"MC2 excluded every cell: check --counts-key {args.counts_key} and --min-cell-umis")

    lateral_names, lateral_patterns, lateral_source = gene_list(args.lateral_genes, LATERAL_GENES)
    mc.pl.mark_lateral_genes(clean, lateral_gene_names=and_copies(lateral_names, copies),
                             lateral_gene_patterns=lateral_patterns)
    noisy_names, noisy_patterns, noisy_source = gene_list(args.noisy_genes, [])
    mc.pl.mark_noisy_genes(clean, noisy_gene_names=and_copies(noisy_names, copies), noisy_gene_patterns=noisy_patterns)
    lateral = int(clean.var["lateral_gene"].sum())
    if lateral == 0:
        scio.log.warning("no gene matched the lateral list in %s: are those gene symbols? (--gene-names)", names_source)

    sizes = {"target_metacell_size": args.metacell_size, "target_metacell_umis": args.target_umis}
    max_gbs = 0.9 * args.max_gb if args.max_gb else -0.1
    max_parallel_piles = mc.pl.guess_max_parallel_piles(clean, max_gbs=max_gbs, **sizes)
    mc.pl.set_max_parallel_piles(max_parallel_piles)
    scio.log.info("MC2 on %s of %s cells and %s of %s genes (%s lateral), at most %s piles at once", clean.n_obs,
                  full.n_obs, clean.n_vars, full.n_vars, lateral, max_parallel_piles)
    mc.pl.divide_and_conquer_pipeline(clean, random_seed=random_seed, **sizes)

    # Back to the input's cells: clean cell i is full cell full_cell_index[i]; -1 is MC2's outlier
    metacell = clean.obs["metacell"].to_numpy()
    labels = np.full(full.n_obs, "", dtype=object)
    assigned = metacell >= 0
    labels[clean.obs["full_cell_index"].to_numpy()[assigned]] = [f"M{m}" for m in metacell[assigned]]
    membership = pd.DataFrame({"barcode": reader.obs_names, "metacell": labels})
    membership.to_csv(f"{args.prefix}.membership.csv", index=False)

    counts = membership.loc[membership["metacell"] != "", "metacell"].value_counts()
    excluded_cells, outliers = int(full.n_obs - clean.n_obs), int((~assigned).sum())
    summary = {
        "method": METHOD,
        "n_cells": int(full.n_obs),
        "n_metacells": int(counts.size),
        "sizes": {"min": int(counts.min()), "median": float(counts.median()), "max": int(counts.max())}
        if counts.size else None,
        "unassigned": excluded_cells + outliers,
        "excluded_cells": excluded_cells,
        "outliers": outliers,
        "rare_cells": int(clean.obs["rare_cell"].sum()) if "rare_cell" in clean.obs else 0,
        "n_genes": int(full.n_vars),
        "excluded_genes": int(full.n_vars - clean.n_vars),
        "lateral_genes": lateral,
        "noisy_genes": int(clean.var["noisy_gene"].sum()),
        "seed": args.seed,
        "random_seed": random_seed,
        "parameters": {
            "counts_key": args.counts_key,
            "gene_names": names_source,
            "metacell_size": args.metacell_size,
            "target_umis": args.target_umis,
            "min_cell_umis": args.min_cell_umis,
            "max_cell_umis": args.max_cell_umis,
            "max_excluded_fraction": args.max_excluded_fraction,
            "excluded_genes": excluded_source,
            "lateral_genes": lateral_source,
            "noisy_genes": noisy_source if args.noisy_genes else None,
            "max_parallel_piles": max_parallel_piles,
            "npy_disable_cpu_features": os.environ.get("NPY_DISABLE_CPU_FEATURES"),
        },
        "versions": scio.versions("anndata", "metacells", "numpy", "scipy"),
        "runtime_s": round(time.perf_counter() - started, 1),
        "peak_rss_mb": peak_rss_mb(),
        # MC2 computes piles in forked workers, which peak_rss_mb does not see
        "peak_rss_workers_mb": peak_rss_mb(resource.RUSAGE_CHILDREN),
    }
    with open(f"{args.prefix}.{METHOD}.json", "w") as out:
        json.dump(summary, out, indent=2, sort_keys=True)

    if excluded_cells:
        scio.log.warning("%s cells excluded by their UMIs are unassigned", excluded_cells)
    scio.log.info("%s metacells for %s cells, %s outliers, in %.0f s", counts.size, full.n_obs, outliers,
                  summary["runtime_s"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
