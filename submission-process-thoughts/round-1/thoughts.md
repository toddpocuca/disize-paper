# Thoughts

- Read about RUVSeq and ANCOM-BC2, however I'm pretty sure only RUVSeq can only be applied to RNAseq counts.
- Include "batched" MoR and TMM, manually partioning observations by the design matrix (group observations by experimental unit, then perform SF estimation, and then average across experimental units to get per-batch estimates).
- Maybe reword paper so it doesn't read like I'm uniquely coming up with the negative binomial + binomial thinning DGP, just that I'm being explicit about my assumptions and that this 1) this DGP explains the data well and 2) implies the model used in `disize` and other common DE tools.
- For the simulations that generate fake RNA-seq data, include a new parameter that shifts the distribution of effects so that they're not always centred at 0.
- Clearly define error metrics, switch to error relative to ground-truth for size factor estimation. But still display relative to disize as there is a dataset-dependent correlation that I want to highlight (if one method does bad, the other ones are also likely to do worse but the degree changes, which is why we compute these errors relative to disize per-dataset).
- Do the conditional calibration procedure (find cut-off c such that type 1 error is actually alpha, examine type 2 error and vice versa) to supplement the error rate section.
- More information for the pseudo-bulk section.
- More pseudo-bulk contrasts, also do cell-type annotation to figure out what they are.
- For the SEQC data, use the qRT-PCR data to get ground-truths and see if the discoveries of each normalization method get them.
- In the SEQC section, ensure that the definition of an observation lines up with the definition of a batch (sum up counts from lane x flowcell?) as this is likely why the p-values are so low. Maybe instead switch to glmmTMB?
- Make it more clear that the size factors are inserted into DESeq2's workflow by exponentiating them and then inserting them into the object.
- Include new real dataset, and perform leave-one-out analysis to compare the stability of estimates (of size factors, differential expression, etc) between normalization methods.
- Also for the real dataset, do a negative control by perturbing the dataset such that the true effect between two covariates is 0 (due to the shuffling), and then see what happens between each normalization method.
- for the section on the case-study, i lowkey do agree that it's not necessarily guaranteed to be increased sensitivity (although it is probably increased sensitivity). So I may constrain the wording, maybe looking at all of the uniquely identified genes to ensure that they are biologically plausible and then say that it suggested increased sensitivity.
- include different distributions for the generaton of counts (poisson-lognormal?)
- clarify that for the pseudo-bulk section, differential expression "ground truths" are estimates on the full original dataset, which are then down-sampled.
- mention a limitation that we aren't doing gene x sample-specific overdispersion estimates.
- also it seems like i should include way more from the source code into the actual paper, so like just specify as much as i can i guess.
