#!/bin/bash
# SEACells on the samples in samplesheet.csv (nf-sc-embedding's: id,dataset,gex,atac,metadata,split_by), on the
# embeddings runs.yml asks for, with cell-type purity reported. Add -r <release> to pin a version.

nextflow run cellgeni/nf-metacells -profile sanger \
  --input samplesheet.csv \
  --runs runs.yml \
  --methods seacells \
  --metacell_size 75 \
  --label_key celltype \
  --seacells_convergence_epsilon 0.00001 \
  --seacells_min_iter 10 \
  --seacells_max_iter 50 \
  --outdir results \
  -resume
