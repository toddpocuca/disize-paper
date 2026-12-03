# TODO

- [ ] Separate the original `figures/main.R` script into separate files.
- [ ] Read about RUVSeq and ANCOM-BC2, however I'm pretty sure only RUVSeq can only be applied to RNAseq counts.
- [ ] Include "batched" MoR and TMM, manually partioning observations by the design matrix (group observations by experimental unit, then perform SF estimation, and then average across experimental units to get per-batch estimates).
- [ ] Maybe reword paper so that they don't think I'm uniquely coming up with the negative binomial + binomial thinning DGP, just that I'm being explicit that this 1) explains the data well and 2) implies the model used in `disize`. Like I'm not 