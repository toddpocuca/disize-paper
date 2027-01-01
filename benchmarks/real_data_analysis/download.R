box::use(
    data.table,
    Matrix,
    muscData,
    rhdf5,
    SummarizedExperiment
)

base_path <- "benchmarks/real_data_analysis/data"
counts_name <- "counts.csv.gz"
kang_path <- file.path(base_path, "kang")
parse_path <- file.path(base_path, "parse")
dir.create(kang_path, recursive = TRUE, showWarnings = FALSE)
dir.create(parse_path, recursive = TRUE, showWarnings = FALSE)

parse_url <- paste0(
    "https://parse-wget.s3.us-west-2.amazonaws.com/10m/",
    "10M_PBMC_12donor_90cytokines_h5ad_20260203.zip"
)
parse_zip_size <- 44367603521
parse_h5ad_name <- "20260203_Parse_10M_PBMC_cytokines.h5ad"
parse_h5ad_size <- 44367582146


# Functions ----

#' Write a data frame to a CSV file.
write_csv <- function(x, ...) {
    data.table$fwrite(x, file.path(...))
}


#' Download Kang et al. 2018 (8 donors, control vs IFN-beta).
download_kang <- function() {
    sce <- muscData$Kang18_8vs8()
    cells <- as.data.frame(SummarizedExperiment$colData(sce))
    cells$cell_id <- colnames(sce)

    # Drop doublets/ambiguous cells and cells without an annotation
    keep <- cells$multiplets == "singlet" & !is.na(cells$cell)

    counts <- SummarizedExperiment$assay(sce, "counts")[, keep]
    cells <- cells[keep, ]

    metadata <- data.frame(
        cell_id = cells$cell_id,
        donor_id = factor(cells$ind),
        condition = factor(
            cells$stim,
            levels = c("ctrl", "stim"),
            labels = c("control", "IFN-beta")
        ),
        cell_type = factor(cells$cell),
        row.names = cells$cell_id
    )

    genes <- as.data.frame(SummarizedExperiment$rowData(sce))
    names(genes) <- tolower(names(genes))

    # Non-zero entries of the genes x cells matrix
    entries <- Matrix$summary(counts)
    write_csv(
        data.frame(
            cell = entries$j,
            gene = entries$i,
            count = as.integer(entries$x)
        ),
        kang_path,
        counts_name
    )
    write_csv(genes, kang_path, "feat_md.csv")
    write_csv(metadata, kang_path, "obs_md.csv")
}


#' Download and unzip the Parse h5ad file, returning its path.
fetch_parse_h5ad <- function() {
    zip_file <- file.path(parse_path, "parse_10m.zip")
    h5ad <- file.path(parse_path, parse_h5ad_name)

    if (isTRUE(file.size(h5ad) == parse_h5ad_size)) {
        return(h5ad)
    }

    if (!isTRUE(file.size(zip_file) == parse_zip_size)) {
        # curl resumes a partial download if the script is run again
        status <- system2(
            "curl",
            c(
                "-L",
                "--fail",
                "--retry",
                "10",
                "-C",
                "-",
                "-o",
                shQuote(zip_file),
                shQuote(parse_url)
            )
        )
        if (status != 0 || !isTRUE(file.size(zip_file) == parse_zip_size)) {
            stop("Parse download is incomplete, run the script again")
        }
    }

    # Use the system unzip
    status <- system2(
        "unzip",
        c(
            "-o",
            shQuote(zip_file),
            parse_h5ad_name,
            "-d",
            shQuote(parse_path)
        )
    )
    if (status != 0 || !isTRUE(file.size(h5ad) == parse_h5ad_size)) {
        stop("Could not extract the h5ad file")
    }
    unlink(zip_file)

    h5ad
}

#' The sample of each cell: donor and condition.
sample_id <- function(donor_id, condition) {
    paste(donor_id, condition, sep = "_")
}

#' Write all donors into one counts file, one donor at a time.
#'
#' @param metadata `data.frame`: One row per cell, sorted by donor.
#' @param donor_counts `function(donor)`: Non-zero counts of one donor, with
#'  `cell` numbered from 1 within the donor.
write_parse <- function(metadata, donor_counts) {
    counts_file <- file.path(parse_path, counts_name)
    unlink(counts_file)

    donors <- unique(as.character(metadata$donor_id))
    offset <- 0L
    for (donor in donors) {
        message("Writing ", donor)
        entries <- donor_counts(donor)
        entries$cell <- as.integer(entries$cell) + offset
        data.table$fwrite(entries, counts_file, append = donor != donors[1L])
        offset <- offset + sum(metadata$donor_id == donor)
        rm(entries)
        invisible(gc())
    }

    write_csv(metadata, parse_path, "obs_md.csv")
}

#' Combine the per-donor folders written by an earlier version of this script.
combine_parse <- function() {
    donors <- list.files(parse_path, pattern = "^Donor[0-9]+$")
    donors <- donors[order(as.integer(sub("Donor", "", donors)))]

    metadata <- do.call(
        rbind,
        lapply(donors, function(donor) {
            data.table$fread(
                file.path(parse_path, donor, "obs_md.csv"),
                data.table = FALSE
            )
        })
    )
    metadata <- data.frame(
        metadata[c("cell_id", "donor_id")],
        batch_id = sample_id(metadata$donor_id, metadata$condition),
        metadata[setdiff(names(metadata), c("cell_id", "donor_id"))]
    )

    write_parse(metadata, function(donor) {
        data.table$fread(
            file.path(parse_path, donor, counts_name),
            data.table = FALSE
        )
    })
}

#' Keep the PBS and IFN-beta cells of the Parse h5ad file (12 donors).
extract_parse <- function(h5ad) {
    fid <- rhdf5$H5Fopen(h5ad, flags = "H5F_ACC_RDONLY")
    on.exit(rhdf5$H5Fclose(fid))

    read <- function(name, ...) {
        as.vector(rhdf5$h5read(fid, name, ...))
    }
    read_factor <- function(column) {
        x <- rhdf5$h5read(fid, paste0("obs/", column))
        codes <- as.integer(x$codes)
        categories <- as.vector(x$categories)
        factor(categories[codes + 1L], levels = categories)
    }

    cytokine <- read_factor("cytokine")
    keep <- which(cytokine %in% c("PBS", "IFN-beta"))

    cell_id <- read("obs/_index")[keep]
    donor_id <- droplevels(read_factor("donor")[keep])
    condition <- factor(
        as.character(cytokine[keep]),
        levels = c("PBS", "IFN-beta"),
        labels = c("control", "IFN-beta")
    )
    metadata <- data.frame(
        cell_id = cell_id,
        donor_id = donor_id,
        batch_id = sample_id(donor_id, condition),
        condition = condition,
        cell_type = droplevels(read_factor("cell_type")[keep]),
        well = droplevels(read_factor("bc1_well")[keep]),
        sublibrary = factor(sub(".*__", "", cell_id)),
        tscp_count = read("obs/tscp_count")[keep],
        row.names = cell_id
    )
    # Cells of a donor are spread over the file, so sort them together
    by_donor <- order(metadata$donor_id)
    keep_sorted <- keep[by_donor]
    metadata <- metadata[by_donor, ]

    genes <- read("var/_index")
    write_csv(data.frame(symbol = genes), parse_path, "feat_md.csv")

    # X is stored row by row (CSR): row i holds entries indptr[i] to
    # indptr[i + 1] - 1 of X/data and X/indices (0-based)
    indptr <- read("X/indptr", bit64conversion = "double")

    donor_counts <- function(donor) {
        is_donor <- metadata$donor_id == donor
        rows <- keep_sorted[is_donor]

        # Read each run of consecutive cells in one go
        runs <- split(rows, cumsum(c(TRUE, diff(rows) > 1L)))
        data <- vector("list", length(runs))
        indices <- vector("list", length(runs))
        for (i in seq_along(runs)) {
            start <- indptr[runs[[i]][1L]]
            end <- indptr[runs[[i]][length(runs[[i]])] + 1L]
            if (end > start) {
                data[[i]] <- read(
                    "X/data",
                    start = start + 1,
                    count = end - start
                )
                indices[[i]] <- as.integer(read(
                    "X/indices",
                    start = start + 1,
                    count = end - start
                ))
            }
        }
        data <- as.numeric(unlist(data))
        indices <- as.integer(unlist(indices))

        # Entries per cell, and the cell each entry belongs to
        n_entries <- indptr[rows + 1L] - indptr[rows]
        cell <- rep.int(seq_along(rows), n_entries)

        data.frame(cell = cell, gene = indices + 1L, count = as.integer(data))
    }

    write_parse(metadata, donor_counts)
}


# Download data ----

if (!file.exists(file.path(kang_path, "obs_md.csv"))) {
    download_kang()
}

if (!file.exists(file.path(parse_path, "obs_md.csv"))) {
    # cell_counts.csv marks a finished set of per-donor folders
    if (file.exists(file.path(parse_path, "cell_counts.csv"))) {
        combine_parse()
    } else {
        h5ad <- fetch_parse_h5ad()
        extract_parse(h5ad)
        unlink(h5ad)
    }
}
