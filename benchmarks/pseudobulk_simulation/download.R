box::use(
    utils
)

base_path <- "benchmarks/pseudobulk_simulation/data"
pbmc_path <- file.path(base_path, "pbmc")
dir.create(base_path, recursive = TRUE, showWarnings = FALSE)

url_prefix <- "https://cf.10xgenomics.com/samples/cell-exp/4.0.0/SC3_v3_NextGem_SI_PBMC_10K/SC3_v3_NextGem_SI_PBMC_10K_"


# Extracting count matrix ----
dest <- file.path(base_path, "pbmc_data.tar.gz")
utils$download.file(
    paste0(url_prefix, "filtered_feature_bc_matrix.tar.gz"),
    destfile = dest,
    mode = "wb"
)

temp_dir <- file.path(base_path, "temp_pbmc")
utils$untar(dest, exdir = temp_dir)
file.rename(file.path(temp_dir, "filtered_feature_bc_matrix"), pbmc_path)

unlink(temp_dir, recursive = TRUE)
unlink(dest)


# Clustering analysis ----
dest <- file.path(pbmc_path, "analysis.tar.gz")
utils$download.file(
    paste0(url_prefix, "analysis.tar.gz"),
    destfile = dest,
    mode = "wb"
)

temp_dir <- file.path(pbmc_path, "temp_analysis")
utils$untar(dest, exdir = temp_dir)
file.rename(
    file.path(temp_dir, "analysis/clustering/graphclust/clusters.csv"),
    file.path(pbmc_path, "clusters.csv")
)

unlink(temp_dir, recursive = TRUE)
unlink(dest)


# Cell type annotation ----

# Assigned by hand by inspection
cell_types <- data.frame(
    cluster_id = 1:14,
    cell_type = c(
        "Naive T cells", # 1
        "Memory T cells", # 2
        "CD14+ monocytes", # 3
        "CD14+ monocytes/T-cell doublets", # 4
        "Low quality", # 5
        "Intermediate monocytes", # 6
        "Naive T cells", # 7
        "Cytotoxic T cells", # 8
        "CD14+ monocytes", # 9
        "B cells", # 10
        "CD16+ monocytes", # 11
        "NK cells", # 12
        "B cells", # 13
        "Dendritic cells" # 14
    )
)

utils$write.table(
    cell_types,
    file = file.path(pbmc_path, "cell_types.tsv"),
    row.names = FALSE,
    sep = "\t"
)
