# Design-informed Size Factor Estimation (disize)

This repo contains the source code to generate the paper for the `disize` package.

## Figures

The scripts to generate the figures are found in `/figures` and take in data found in `/benchmarks`.

## Benchmarks

The scripts to generate the benchmarking data can be found in `/benchmarks`. 
I have been told it is generally bad form to keep datasets in github repos so there is a `.gitignore` file that prevents the raw benchmarks from being tracked, but I have done my best to make it easy to run the exact same benchmarks and generate the same data (although R doesn't guarantee identical RNG sequences so there may be small differences but imo if that's a concern in a benchmark you need to run more simulations).

# Paper Structure

## Introduction
- State of RNA-seq DE analysis and normalization (MoR, TMM).
- Related design-aware methods (RUVSeq, ANCOM-BC2) and what disize adds (R2.1)
- Overview of benchmarks

## Materials and Methods
- Detail the DGP assumed.
- Detail disize and the assumptions the model is based from. In particular, mention the fact that capturing efficiency is not an interaction between gene and sample, and the implicit assumption of symmetry from the horseshoe assumption.
- Detail the "batched" versions of MoR and TMM.
- Detail the model used for DEA (nebula?).
- Detail fake-data simulations, with different count-generating mechanisms + asymmetry in differential expression.
- Detail pseudo-bulk benchmark, how the dataset is partitioned and batch effects are imposed.
- Pseudo-bulk benchmark: partitions, replicates, contrasts, reference estimates (R1.2, R2.4)
- Define all metric used, in particular the relative error and the calibrated T1/2 errors.

## Results
### Size factor accuracy
- Simulations, incl. asymmetric and misspecified settings
- Pseudo-bulk

### Downstream inference
- Simulations: Type I/II, calibrated Type II, variability (R2.3)
- Pseudo-bulk: agreement with full-data reference, several contrasts (R2.4)

### SEQC validation (R1.1.2, R2.5)
- Overlap size, qRT-PCR DEG definition
- Precision, recall, log2FC agreement, method-unique discoveries
- Standard errors and dispersions (R2.6)

### Case study
- DE results, standard errors, dispersions (R2.6)
- Replication in an independent dataset (R1.1.2)
- Leave-one-donor-out, cell subsampling, technical perturbations (R1.1.1)
- Permutation negative control (R1.1.1)

## Discussion
- What the evidence does and doesn't show about sensitivity (R1.1.3)
- Limitations: non-separable technical effects, sparsity assumptions,
  reference estimates are not ground truth

## Supplement
- Full results across all settings; extra contrasts and diagnostics