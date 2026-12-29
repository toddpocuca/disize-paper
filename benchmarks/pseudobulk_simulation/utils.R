box::use(
    Matrix,
    stats,
    utils
)


#' Thin each count with a probability that depends on its row.
#'
#' @param counts `matrix`: Observations x genes count matrix.
#' @param probs `numeric`: One retention probability per observation.
#'
#' @return `matrix`: The thinned counts.
thin_counts <- function(counts, probs) {
    matrix(
        stats$rbinom(
            n = length(counts),
            size = as.numeric(counts),
            prob = probs[row(counts)]
        ),
        nrow = nrow(counts),
        dimnames = dimnames(counts)
    )
}


#' Build the pseudo-bulk dataset from single cells.
#'
#' Cells of each cluster are randomly split into batches, summed, and then
#' thinned so that every observation corresponds to the same number of cells.
#'
#' @param data_path `character`: Folder written by `download.R`.
#' @param n_batches `integer`: Number of simulated batches.
#'
#' @return `list[counts: 'matrix', metadata: 'data.frame']`
#'
#' @export
load_pseudobulk <- function(data_path, n_batches = 5L) {
    box::use(Seurat)

    cell_counts <- Seurat$Read10X(data.dir = data_path)

    # Match clusters to cells by barcode
    clusters <- utils$read.csv(file.path(data_path, "clusters.csv"))
    cluster_id <- factor(
        clusters$Cluster[match(colnames(cell_counts), clusters$Barcode)]
    )

    # Partition the cells of each cluster into batches
    batch_id <- stats$ave(
        seq_along(cluster_id),
        cluster_id,
        FUN = function(i) sample(rep_len(seq_len(n_batches), length(i)))
    )

    # Sum cells into observations
    sample_id <- interaction(cluster_id, batch_id, drop = TRUE, sep = "_")
    bulk <- cell_counts %*% Matrix$t(Matrix$fac2sparse(sample_id))
    bulk_counts <- t(as.matrix(bulk))

    parts <- do.call(rbind, strsplit(rownames(bulk_counts), "_"))
    metadata <- data.frame(
        cluster_id = factor(parts[, 1], levels = levels(cluster_id)),
        batch_id = factor(parts[, 2]),
        n_cells = as.vector(table(sample_id)[rownames(bulk_counts)]),
        row.names = rownames(bulk_counts)
    )

    cell_type_path <- file.path(data_path, "cell_types.tsv")
    if (file.exists(cell_type_path)) {
        cell_types <- utils$read.delim(cell_type_path)
        metadata$cell_type <- cell_types$cell_type[
            match(metadata$cluster_id, cell_types$cluster_id)
        ]
    }

    # Equalize the number of cells behind each observation
    list(
        counts = thin_counts(
            bulk_counts,
            min(metadata$n_cells) / metadata$n_cells
        ),
        metadata = metadata
    )
}


#' Simulate batch effects by thinning the pseudo-bulk counts.
#'
#' @param dataset `list`: Output of `load_pseudobulk()`.
#'
#' @return `list[counts: 'matrix', metadata: 'data.frame',
#'  size_factors: 'numeric']`: The thinned dataset, with the true log size
#'  factor of each batch.
#'
#' @export
simulate_dataset <- function(dataset) {
    batch_id <- dataset$metadata$batch_id

    size_factors <- stats$setNames(
        stats$runif(nlevels(batch_id), 0.1, 1.0),
        levels(batch_id)
    )

    list(
        counts = thin_counts(
            dataset$counts,
            (size_factors / max(size_factors))[batch_id]
        ),
        metadata = dataset$metadata,
        size_factors = log(size_factors / mean(size_factors))
    )
}


#' Run DESeq2 for one contrast, using the given size factors.
#'
#' @param dataset `list[counts: 'matrix', metadata: 'data.frame']`
#' @param design_formula `formula`: The experimental design formula.
#' @param sf `numeric`: Log size factor of each observation.
#' @param contrast `character`: DESeq2 contrast.
#'
#' @return `data.frame`: DESeq2 results.
#'
#' @export
run_de <- function(dataset, design_formula, sf, contrast) {
    # Attached by name, as `DESeq2$sizeFactors(dds) <- ...` is not valid R
    box::use(
        DESeq2[DESeq, DESeqDataSetFromMatrix, results, `sizeFactors<-`]
    )

    dds <- DESeqDataSetFromMatrix(
        countData = t(dataset$counts),
        colData = dataset$metadata,
        design = design_formula
    )
    sizeFactors(dds) <- exp(unname(sf))
    dds <- DESeq(dds, quiet = TRUE, fitType = "mean")

    as.data.frame(results(dds, contrast = contrast))
}


#' Genes called differentially expressed.
#'
#' @param results `data.frame`: DESeq2 results.
#'
#' @return `logical`: One value per gene.
#'
#' @export
is_de <- function(results) {
    !is.na(results$padj) &
        results$padj < 0.05 &
        abs(results$log2FoldChange) > 1
}
