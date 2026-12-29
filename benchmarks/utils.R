box::use(
    stats,
    magrittr[`%>%`]
)


#' Split a formula into fixed- and random-effects formulas.
#'
#' @param design_formula `formula`: Input design formula.
#'
#' @return `list[
#'      formula: 'formula',
#'      fixed: 'formula | NULL',
#'      random: 'formula | NULL'
#'  ]`:
#'  Named list with the original formula ("formula": `formula`), the extracted
#'  fixed-effects terms ("fixed": `formula | NULL`, and the extracted
#'  random-effects terms ("random": `formula | NULL`).
#'
#' @export
split_formula <- function(design_formula) {
    # Extract terms
    terms <- attr(stats$terms(design_formula), "term.labels")

    # Identify fixed/random effects
    effect_type <- ifelse(
        grepl("\\|", terms),
        "random",
        "fixed"
    )

    # Separate fixed- and random-effects terms
    fixed <- if ("fixed" %in% effect_type) {
        paste(terms[effect_type == "fixed"], collapse = " + ") %>%
            paste0("~ ", .) %>%
            stats$formula(.)
    } else {
        NULL
    }

    random <- if ("random" %in% effect_type) {
        paste0("(", terms[effect_type == "random"], ")") %>%
            paste(collapse = " + ") %>%
            paste0("~ 0 + ", .) %>%
            stats$formula(.)
    } else {
        NULL
    }

    list(
        formula = design_formula,
        fixed = fixed,
        random = random
    )
}


# Normalize size factors
normalize_sf <- function(sf) {
    log(sf / sum(sf) * length(sf))
}


#' Compute disize size factor estimates.
#'
#' @param dataset `list[counts: 'matrix', metadata: 'data.frame']`:
#'  The dataset containing the count matrix and associated metadata.
#' @param design_formula `formula`: The experimental design formula.
#' @param n_threads `integer`: Number of threads to use.
#' @param n_feats `integer`: Maximum number of features to use.
#' @param verbose `integer`: Verbosity level.
#'
#' @return `numeric`: The estimated disize size factors.
#'
#' @export
get_disize <- function(
    dataset,
    design_formula,
    n_feats = 10000L,
    n_threads = 1L,
    verbose = 1L
) {
    disize_sf <- disize::disize(
        design_formula,
        dataset$counts,
        dataset$metadata,
        "batch_id",
        n_feats = n_feats,
        n_threads = n_threads,
        n_tries = 6L,
        verbose = verbose
    )

    disize_sf
}

#' Compute median-of-ratios (MoR) size factor estimates.
#'
#' @param dataset `list[counts: 'matrix', metadata: 'data.frame']`:
#'  The dataset containing the count matrix and associated metadata.
#'
#' @return `numeric`: The normalized DESeq2 size factors.
#'
#' @export
get_mor <- function(dataset) {
    dds <- DESeq2::DESeqDataSetFromMatrix(
        countData = t(dataset$counts),
        colData = dataset$metadata,
        design = ~1
    )
    dds <- DESeq2::estimateSizeFactors(dds)

    # Extract size factors
    deseq2_sf <- DESeq2::sizeFactors(dds)

    # Put on common scale
    deseq2_sf <- normalize_sf(deseq2_sf)

    deseq2_sf
}

#' Compute trimmed mean of M values (TMM) size factor estimates.
#'
#' @param dataset `list[counts: 'matrix', metadata: 'data.frame']`:
#'  The dataset containing the count matrix and associated metadata.
#'
#' @return `numeric`
#'  The normalized edgeR size factors.
#'
#' @export
get_tmm <- function(dataset) {
    dds <- edgeR::DGEList(counts = t(dataset$counts))
    dds <- edgeR::calcNormFactors(dds, method = "TMM")

    # Extract size factors
    edger_sf <- dds$samples$norm.factors * Matrix::rowSums(dataset$counts)

    # Put on common scale
    edger_sf <- normalize_sf(edger_sf)

    edger_sf
}

#' Estimate size factors within design groups, then combine them by batch.
get_batched <- function(dataset, covariates, estimator) {
    metadata <- dataset$metadata
    batches <- levels(droplevels(metadata$batch_id))
    groups <- interaction(metadata[covariates], drop = TRUE)

    unit_sf <- lapply(split(seq_len(nrow(metadata)), groups), function(idx) {
        # Sum observations belonging to the same batch
        counts <- rowsum(
            dataset$counts[idx, , drop = FALSE],
            as.character(metadata$batch_id[idx])
        )

        if (nrow(counts) < 2L) {
            stop("Each design group needs at least two batches")
        }

        sf <- estimator(list(
            counts = counts,
            metadata = data.frame(row.names = rownames(counts))
        ))

        stats$setNames(sf, rownames(counts))
    })
    unit_sf <- unlist(unname(unit_sf))

    # Average each batch over the groups it appears in
    combined <- vapply(
        batches,
        function(b) mean(unit_sf[names(unit_sf) == b]),
        numeric(1)
    )

    normalize_sf(exp(combined))
}

#' Compute "batched" median-of-ratios (MoR) size factor estimates.
#'
#' @param dataset `list[counts: 'matrix', metadata: 'data.frame']`:
#'  The dataset containing the count matrix and associated metadata.
#'
#' @return `numeric`
#'  The normalized DESeq2 size factors.
#'
#' @export
get_batched_mor <- function(dataset, covariates) {
    get_batched(dataset, covariates, get_mor)
}

#' Compute "batched" trimmed mean of M values (TMM) size factor estimates.
#'
#' @param dataset `list[counts: 'matrix', metadata: 'data.frame']`:
#'  The dataset containing the count matrix and associated metadata.
#'
#' @return `numeric`
#'  The normalized edgeR size factors.
#'
#' @export
get_batched_tmm <- function(dataset, covariates) {
    get_batched(dataset, covariates, get_tmm)
}
