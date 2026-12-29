box::use(
    dplyr,
    tidyr,
    utils
)

# Ground-truth qRT-PCR data ----
# Read SEQC ground-truth qRT-PCR data
utils$data("taqman", package = "seqc", envir = environment())
utils$data("ILM_refseq_gene_BGI", package = "seqc", envir = environment())

# Grab log2 gene expression for each sample
diffexp_data <- taqman |>
    tidyr$pivot_longer(
        -c(EntrezID, Symbol),
        names_to = c("sample", ".value"),
        names_pattern = "([A-D][0-9])_(value|detection)"
    ) |>
    # remove measurements with absent detection calls
    dplyr$filter(!is.na(EntrezID), detection != "A") |>
    dplyr$mutate(
        sample_type = substr(sample, 1, 1),
        EntrezID = as.character(EntrezID),
        Symbol = as.character(Symbol)
    ) |>
    dplyr$rename(entrez_id = EntrezID, gene_symbol = Symbol) |>
    dplyr$group_by(entrez_id, gene_symbol, sample_type) |>
    dplyr$summarise(log_value = mean(log2(value)), .groups = "drop") |>
    tidyr$pivot_wider(names_from = sample_type, values_from = log_value)

# Compute the relevant contrast
contr_data <- diffexp_data |>
    dplyr$mutate(diff = A - B) |>
    dplyr$filter(!is.na(diff)) |>
    dplyr$select(entrez_id, gene_symbol, diff)


# Extract and format RNA-seq counts ----
# Extract gene-level metadata
feat_md <- ILM_refseq_gene_BGI[, 1:4]

# Extract count matrix (observations x genes)
counts <- t(as.matrix(ILM_refseq_gene_BGI[, -(1:4)]))
colnames(counts) <- ILM_refseq_gene_BGI$EntrezID

# Extract observation-level metadata
obs_md <- data.frame(obs_id = rownames(counts)) |>
    tidyr$extract(
        obs_id,
        into = c("sample_type", "replicate_id", "lane_id", "flowcell_id"),
        regex = "^([A-F])_([0-9]+)_L([0-9]+)_FlowCell([A-Z])$",
        remove = FALSE
    )

# Subset observations from samples A and B
subset_obs <- obs_md$sample_type %in% c("A", "B")
obs_md <- obs_md[subset_obs, ] |>
    dplyr$mutate(
        sample_type = factor(sample_type),
        batch_id = interaction(
            sample_type,
            replicate_id,
            flowcell_id,
            drop = TRUE
        )
    )
counts <- counts[subset_obs, ]

# Split into ERCC spike-ins and endogenous genes
ercc_counts <- counts[, feat_md$IsERCC]
endo_counts <- counts[, !feat_md$IsERCC]

endo_dataset <- list(
    counts = endo_counts,
    metadata = obs_md
)
