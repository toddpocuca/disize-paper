# Design-informed Size Factor Estimation (disize)

This repo contains the source code to generate the paper for the `disize` package.

## Figures

The scripts to generate the figures are found in `/figures` and take in data found in `/benchmarks`.

## Benchmarks

The scripts to generate the benchmarking data can be found in `/benchmarks`. 
I have been told it is generally bad form to keep datasets in github repos so there is a `.gitignore` file that prevents the raw benchmarks from being tracked, but I have done my best to make it easy to run the exact same benchmarks and generate the same data (although R doesn't guarantee identical RNG sequences so there may be small differences but imo if that's a concern in a benchmark you need to run more simulations).

# Paper Structure

## Introduction

- talk about the state of RNAseq differential expression analysis (DEA).
- talk about the state of normalization in the context of RNAseq DEA.
- briefly the rest of the paper (explicit DGP, `disize`, and the many benchmarks)

## Materials and Methods

- outline explicit DGP.
- outline implementation of `disize`.
- outline simulation framework for fake data.
- outline generation of semi-ground-truth data by pseudo-bulking a scRNA-seq dataset.


## Results

### Size Factor Accuracy 

- simulate fake data with some specified design + ground truth size factors 
    -> estimate size factors 
    -> compute error
- get scRNA-seq data with a single sample (no batch effect) 
    -> partition observations (cells) into fake batches
    -> impose ground truth size factors by binomial thinning
    -> pseudo-bulk 
    -> compute normalization methods

### Impact on Downstream Analysis

- simulate fake data with some specified design + ground truth size factors 
    -> estimate size factors
    -> perform differential expression analysis
    -> compare simulated effects to estimated effects (compute T1/2 error + calibrated T1/2 error).

- get scRNA-seq data with a single sample (no batch effect) 
    -> perform differential expression analysis on the full dataset
    -> partition observations (cells) into fake batches
    -> impose ground truth size factors by binomial thinning
    -> pseudo-bulk 
    -> perform differential expression analysis on the artifically batched dataset
    -> compare DE estimates on the full vs artificially batched datasets.


### Validation with SEQC Data

- get SEQC RNAseq + qRT-PCR data
    -> given a sample, a "batch" is defined as replicate x flow cell, so lanes are multiple observations with constant batch effect
    -> perform normalization
    -> i need something that allows random effects i don't care, i might switch from deseq2.


### Case Study

- perform analysis

- do the leave-one-out thing

- do the negative control thing maybe.