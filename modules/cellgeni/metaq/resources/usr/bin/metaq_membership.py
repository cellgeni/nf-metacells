#!/usr/bin/env python3
"""MetaQ metacells from raw counts: `<prefix>.membership.csv` (barcode,metacell) and `<prefix>.metaq.json`.

MetaQ (Li et al. 2025, Nat Commun 16:1205) learns metacells as the codebook of a quantised autoencoder trained on the
counts. Its model, training and preprocessing code is vendored next to this script from XLearning-SCU/MetaQ at commit
9289d5d (model.py, engine.py, data_utils.py, streaming_data.py; MIT, see METAQ_LICENSE). This driver replaces
upstream's command line, MetaQ.py, and follows it step for step for one modality with the default random codebook:
the same seeding, preprocessing (data_utils.preprocess: library-size normalisation, log1p, 3,000 highly variable
genes for RNA wider than 5,000 genes or 30,000 peaks for ATAC, scaling), data loaders, optimiser, training loop and
early stop. So at a seed, on the CPU with the same number of threads, it gives upstream's partition. What it does
differently:

- It reads the counts through scio (--counts-key: X, raw/X or layers/<name>) instead of requiring them in X.
- The number of metacells comes from --metacell-size (cells per metacell, rounded) unless --n-metacells is given,
  and is at least 2 (MetaQ's assignment confidence compares the two nearest entries).
- The mini-batch is capped at the number of cells: upstream drops incomplete batches, so it trains on nothing (and
  fails) below 512 cells.
- It skips MetaQ's metacell expression objects, figures and pairwise metrics: the pipeline aggregates and scores
  memberships itself. MetaQ numbers cells 0..n-1; the assignments come back in input order and are written against
  the original barcodes.

Every cell goes to its nearest codebook entry, so none is unassigned; entries no cell uses are not metacells.
--gpu trains on CUDA. A seed fixes a run on one device and, on the CPU, one thread count: the order of sums changes
the partition, and GPU runs differ from the CPU's.
"""

import argparse
import json
import random
import resource
import sys
import time

import numpy as np
import pandas as pd

import scio

METHOD = "metaq"
METAQ_COMMIT = "9289d5d"
DATA_TYPES = ("RNA", "ATAC")


def metacell_count(n_obs: int, metacell_size: float, n_metacells: int | None) -> int:
    """--n-metacells wins; otherwise one metacell per --metacell-size cells. At least 2, at most one per cell."""
    if n_obs < 2:
        raise SystemExit(f"MetaQ needs at least 2 cells, got {n_obs}")
    if n_metacells is None:
        if metacell_size <= 0:
            raise SystemExit("--metacell-size must be positive")
        n_metacells = round(n_obs / metacell_size)
    if n_metacells > n_obs:
        raise SystemExit(f"--n-metacells {n_metacells} is more than the {n_obs} cells")
    if n_metacells < 2:
        scio.log.warning("%s metacells asked for %s cells; MetaQ needs 2 codebook entries, using 2", n_metacells, n_obs)
        n_metacells = 2
    return int(n_metacells)


def batch_size(requested: int, n_metacells: int, n_obs: int) -> int:
    """Upstream's rule (4096 cells per batch for more than 1000 metacells), capped at the number of cells."""
    size = 4096 if n_metacells > 1000 and requested <= 512 else requested
    if size > n_obs:
        scio.log.warning("batch size %s -> %s: only %s cells, and incomplete batches are dropped", size, n_obs, n_obs)
        size = n_obs
    return size


def seed_everything(seed: int, gpu: bool) -> None:
    """MetaQ.py's seeding, in its order."""
    import torch

    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.random.manual_seed(seed)
    if gpu:
        torch.cuda.manual_seed_all(seed)


def read_counts(reader: "scio.Reader", key: str):
    """The counts as an AnnData of the base object's cells and features (MetaQ's preprocessing mutates it)."""
    import anndata as ad
    import scipy.sparse as sp

    counts = reader.read(key)
    if sp.issparse(counts):
        counts = counts.tocsr()
    elif not isinstance(counts, np.ndarray):
        counts = np.asarray(counts)
    return ad.AnnData(
        X=counts,
        obs=pd.DataFrame(index=pd.Index(reader.obs_names, dtype=str)),
        var=pd.DataFrame(index=pd.Index(reader.var_names, dtype=str)),
    )


def train(x, sf, raw, data_type: str, n_metacells: int, args: argparse.Namespace, device) -> dict:
    """MetaQ.py's main() up to the assignments: data loaders, model, training with early stop, inference."""
    import torch
    from torch.utils.data import DataLoader

    from data_utils import MetaQDataset
    from engine import inference, train_one_epoch
    from model import MetaQ

    dataset = MetaQDataset([x], [sf], [raw])
    size = batch_size(args.batch_size, n_metacells, len(dataset))
    loader_train = DataLoader(dataset=dataset, batch_size=size, shuffle=True, drop_last=True,
                              num_workers=args.num_workers, pin_memory=device.type == "cuda")
    loader_eval = DataLoader(dataset=dataset, batch_size=size * 4, shuffle=False, drop_last=False,
                             num_workers=args.num_workers)

    net = MetaQ(input_dims=[x.shape[1]], data_types=[data_type], entry_num=n_metacells).to(device)
    optimizer = torch.optim.AdamW(net.parameters(), lr=1e-3, weight_decay=1e-2)

    # The random codebook has no warm-up: epoch 0 initialises it, the others train (MetaQ.py).
    loss_rec_his = loss_vq_his = 1e7
    loss_rec = loss_vq = None
    stable_epochs = 0
    early_stopped = False
    epochs = 0
    started = time.perf_counter()
    for epoch in range(args.train_epoch):
        epochs = epoch + 1
        if epoch == 0:
            embeds, *_ = inference(model=net, data_types=[data_type], data_loader=loader_eval, device=device)
            net.quantizer.init_codebook(embeds, method="Random")
            net.copy_decoder_q()
            continue
        loss_rec, loss_vq = train_one_epoch(model=net, data_types=[data_type], dataloader=loader_train,
                                            optimizer=optimizer, epoch=epoch, device=device)
        if (epoch + 1) % 20 == 0:
            scio.log.info("epoch %s: %.1f s so far", epoch + 1, time.perf_counter() - started)
        converge = (abs(loss_vq_his - loss_vq) <= 1e-5) and (abs(loss_rec_his - loss_rec) <= 1e-5)
        if converge:
            stable_epochs += 1
            if stable_epochs >= args.converge_threshold:
                early_stopped = True
                scio.log.info("losses stable for %s epochs: early stop at epoch %s", stable_epochs, epoch + 1)
                break
        else:
            stable_epochs = 0
            loss_rec_his = loss_rec
            loss_vq_his = loss_vq
    train_seconds = time.perf_counter() - started

    _, ids, delta_confs, rec_q_percent, loss_codebook = inference(
        model=net, data_types=[data_type], data_loader=loader_eval, device=device
    )
    return {
        "ids": np.asarray(ids, dtype=np.int64),
        "batch_size": size,
        "epochs": epochs,
        "early_stopped": early_stopped,
        "train_seconds": round(train_seconds, 3),
        "loss_rec_q": None if loss_rec is None else float(loss_rec),
        "loss_codebook_train": None if loss_vq is None else float(loss_vq),
        "rec_q_percent": float(rec_q_percent),
        "delta_confidence": float(np.mean(delta_confs)),
        "codebook_loss": float(loss_codebook),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--adata", required=True, help="base AnnData object (.h5ad or .zarr) holding the counts")
    parser.add_argument("--prefix", required=True, help="output name prefix, usually the record id")
    parser.add_argument("--counts-key", default="X", help="element key of the raw counts: X, raw/X or layers/<name>")
    parser.add_argument("--data-type", choices=DATA_TYPES, default="RNA",
                        help="RNA (negative binomial) or ATAC (Poisson, 30,000 peaks)")
    parser.add_argument("--metacell-size", type=float, default=75, help="cells per metacell")
    parser.add_argument("--n-metacells", type=int, help="number of metacells, instead of --metacell-size")
    parser.add_argument("--train-epoch", type=int, default=300, help="maximum training epochs (MetaQ: 300)")
    parser.add_argument("--batch-size", type=int, default=512, help="cells per mini-batch (MetaQ: 512)")
    parser.add_argument("--converge-threshold", type=int, default=10,
                        help="stop after this many epochs of stable losses (MetaQ: 10)")
    parser.add_argument("--num-workers", type=int, default=0, help="data loader worker processes")
    parser.add_argument("--gpu", action="store_true", help="train on CUDA")
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args(argv)
    scio.setup_logging()
    started = time.perf_counter()

    import torch

    if args.gpu and not torch.cuda.is_available():
        raise SystemExit("--gpu: PyTorch sees no CUDA device")
    device = torch.device("cuda" if args.gpu else "cpu")
    seed_everything(args.seed, args.gpu)

    reader = scio.Reader(args.adata)
    adata = read_counts(reader, args.counts_key)
    n_metacells = metacell_count(reader.n_obs, args.metacell_size, args.n_metacells)
    scio.log.info("%s cells x %s features (%s, %s): %s codebook entries on the %s", reader.n_obs, reader.n_vars,
                  args.counts_key, args.data_type, n_metacells, "GPU" if args.gpu else "CPU")

    from data_utils import preprocess

    x, sf, raw, _ = preprocess(adata, args.data_type, source=f"{args.adata}:{args.counts_key}")
    del adata
    scio.log.info("preprocessed: %s features into the model", x.shape[1])
    result = train(x, sf, raw, args.data_type, n_metacells, args, device)

    metacells = np.array([f"MetaQ-{entry}" for entry in result.pop("ids")], dtype=object)
    membership = pd.DataFrame({"barcode": reader.obs_names, "metacell": metacells})
    membership.to_csv(f"{args.prefix}.membership.csv", index=False)

    sizes = membership["metacell"].value_counts()
    summary = {
        "method": METHOD,
        "n_cells": int(len(membership)),
        "n_metacells": int(sizes.size),
        "requested_metacells": n_metacells,
        "unassigned": 0,
        "metacell_size": {"min": int(sizes.min()), "median": float(sizes.median()), "max": int(sizes.max())},
        "counts_key": args.counts_key,
        "data_type": args.data_type,
        "n_features": int(x.shape[1]),
        "target_size": None if args.n_metacells is not None else args.metacell_size,
        "train_epoch": args.train_epoch,
        "converge_threshold": args.converge_threshold,
        "codebook_init": "Random",
        **result,
        "gpu": bool(args.gpu),
        "device": torch.cuda.get_device_name(0) if args.gpu else "cpu",
        "seed": args.seed,
        "versions": {"MetaQ": METAQ_COMMIT, **scio.versions("torch", "anndata", "scanpy", "einops")},
        # The run's own wall time, reading and writing included, and its peak memory (ru_maxrss is in KiB on Linux)
        "runtime_s": round(time.perf_counter() - started, 3),
        "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1),
        "peak_gpu_mb": round(torch.cuda.max_memory_allocated() / 2**20, 1) if args.gpu else None,
    }
    with open(f"{args.prefix}.metaq.json", "w") as out:
        json.dump(summary, out, indent=2, sort_keys=True)

    scio.log.info("%s metacells (%s entries) for %s cells after %s epochs%s, in %.1f s", sizes.size, n_metacells,
                  len(membership), result["epochs"], " (early stop)" if result["early_stopped"] else "",
                  summary["runtime_s"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
