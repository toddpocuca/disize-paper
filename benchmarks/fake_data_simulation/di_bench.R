box::use(
    dplyr,
    parallel,
    stats,
    tidyr,
    utils
)

# Functions ----

#' Test for a condition effect with DESeq2, using the given size factors.
#'
#' @param dataset `list`: Output of `simulate_fakedata()`.
#' @param design_formula `formula`: The experimental design formula.
#' @param sf `numeric`: Log size factors.
#'
#' @return `data.frame`: DESeq2 results for the condition effect.
run_de <- function(dataset, design_formula, sf) {
    box::use(
        DESeq2[
            DESeq,
            DESeqDataSetFromMatrix,
            results,
            resultsNames,
            `sizeFactors<-`
        ]
    )

    dds <- DESeqDataSetFromMatrix(
        countData = t(dataset$counts),
        colData = dataset$metadata,
        design = design_formula
    )
    sizeFactors(dds) <- exp(unname(sf))
    dds <- DESeq(dds, quiet = TRUE, fitType = "mean")

    as.data.frame(results(dds, name = resultsNames(dds)[2]))
}


#' Compute error rates for one set of results.
#'
#' @param results `data.frame`: DESeq2 results.
#' @param null `logical`: Whether each gene truly has no effect.
#' @param alpha `numeric`: Nominal significance level, and the Type I error
#'  targeted by calibration.
#' @param beta `numeric`: Type II error targeted by the reverse calibration.
#'
#' @return `tibble`: One row of error rates.
de_metrics <- function(results, null, alpha, beta) {
    box::use(stats, tibble)

    # Genes without a p-value are never rejected
    p <- ifelse(is.na(results$pvalue), 1, results$pvalue)
    discovery <- !is.na(results$padj) & results$padj < alpha

    # Cut-off giving a true Type I error of alpha
    cut_t1 <- unname(stats$quantile(p[null], alpha, type = 1))
    # Cut-off giving a true Type II error of (at most) beta
    cut_t2 <- unname(stats$quantile(p[!null], 1 - beta, type = 1))

    tibble$tibble(
        # At the nominal level
        type_1 = mean(p[null] < alpha),
        type_2 = mean(p[!null] >= alpha),
        fdr = sum(discovery & null) / max(1, sum(discovery)),
        # Calibrated to the Type I error
        cutoff_at_type_1 = cut_t1,
        calibrated_type_2 = mean(p[!null] > cut_t1),
        # Calibrated to the Type II error
        cutoff_at_type_2 = cut_t2,
        calibrated_type_1 = mean(p[null] <= cut_t2)
    )
}


#' Simulate one dataset and compute each method's error rates.
#'
#' @param sim_id `integer`: Replicate number.
#' @param setting `data.frame`: A single row of simulation settings.
#' @param design_formula `formula`: The experimental design formula.
#' @param metadata `data.frame`: Observation metadata.
#' @param disize_threads `integer`: Number of threads used by disize.
#' @param alpha `numeric`: Nominal significance level, and the Type I error
#'  targeted by calibration.
#' @param beta `numeric`: Type II error targeted by the reverse calibration.
#'
#' @return `tibble`: One row of error rates per method.
run_replicate <- function(
    sim_id,
    setting,
    design_formula,
    metadata,
    disize_threads,
    alpha,
    beta
) {
    box::use(
        dplyr,
        bench_utils = benchmarks / utils,
        sim_utils = benchmarks / fake_data_simulation / utils
    )

    mechanism <- switch(
        setting$mechanism,
        nb = sim_utils$NBMechanism$new(),
        pln = sim_utils$PLNMechanism$new()
    )

    # Simulate dataset
    dataset <- sim_utils$simulate_fakedata(
        design_formula,
        metadata,
        n_genes = setting$n_genes,
        sparsity = setting$sparsity,
        mgt = setting$mgt,
        avg = setting$avg,
        mechanism = mechanism,
        shift = setting$shift,
        capt_sd = setting$capt_sd
    )

    # Estimate size factors, using NA for a failed disize fit
    estimates <- list(
        disize = tryCatch(
            bench_utils$get_disize(
                dataset,
                design_formula,
                n_threads = disize_threads
            ),
            error = function(e) rep(NA_real_, length(dataset$size_factors))
        ),
        mor = bench_utils$get_mor(dataset),
        tmm = bench_utils$get_tmm(dataset)
    )

    estimates$batched_mor <- bench_utils$get_batched_mor(dataset, "cond_id")
    estimates$batched_tmm <- bench_utils$get_batched_tmm(dataset, "cond_id")

    # The true size factors are included as a reference
    estimates <- c(list(ground_truth = dataset$size_factors), estimates)

    dplyr$bind_rows(lapply(names(estimates), function(method) {
        sf <- estimates[[method]]
        if (anyNA(sf)) {
            return(NULL)
        }

        cbind(
            sim_id = sim_id,
            method = method,
            de_metrics(
                run_de(dataset, design_formula, sf),
                null = dataset$effects[1, ] == 0,
                alpha = alpha,
                beta = beta
            )
        )
    }))
}


#' Summarize error rates for each setting, and method.
#'
#' @param de `data.frame`: Per-replicate error rates.
#'
#' @return `tibble`: Mean and quantiles of every error rate and cut-off.
summarize_de <- function(de) {
    de |>
        tidyr$pivot_longer(
            cols = c(
                type_1,
                type_2,
                fdr,
                cutoff_at_type_1,
                calibrated_type_2,
                cutoff_at_type_2,
                calibrated_type_1
            ),
            names_to = "metric",
            values_to = "value"
        ) |>
        dplyr$group_by(
            mechanism,
            shift,
            capt_sd,
            n_genes,
            sparsity,
            mgt,
            avg,
            setting_id,
            method,
            metric
        ) |>
        dplyr$summarise(
            mean = base::mean(value, na.rm = TRUE),
            q95 = stats$quantile(value, 0.95, na.rm = TRUE),
            q75 = stats$quantile(value, 0.75, na.rm = TRUE),
            q50 = stats$quantile(value, 0.50, na.rm = TRUE),
            q25 = stats$quantile(value, 0.25, na.rm = TRUE),
            q5 = stats$quantile(value, 0.05, na.rm = TRUE),
            n_sims = dplyr$n(),
            .groups = "drop"
        )
}


#' Path of one of a scenario's result files.
#'
#' @param name `character`: Scenario name.
#' @param suffix `character`: Text following the name.
result_path <- function(name, suffix = "") {
    out_dir <- "benchmarks/fake_data_simulation/data/downstream_impact"
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    file.path(out_dir, paste0(name, suffix, ".tsv"))
}


#' Append one setting's error rates, then update the summaries.
#'
#' @param rows `data.frame`: Per-replicate error rates for one setting.
#' @param name `character`: Scenario name.
write_results <- function(rows, name) {
    path <- result_path(name, "-replicates")

    # The header is only written when the file is created
    utils$write.table(
        rows,
        file = path,
        append = file.exists(path),
        col.names = !file.exists(path),
        row.names = FALSE,
        sep = "\t"
    )

    # Summarize every setting saved so far, including those of earlier runs
    utils$write.table(
        summarize_de(utils$read.delim(path)),
        file = result_path(name),
        row.names = FALSE,
        sep = "\t"
    )
}


#' Run the benchmark for one experimental design, writing the results after
#' every simulation setting.
#'
#' @param cl `cluster`: The worker processes.
#' @param name `character`: Scenario name.
#' @param n_sims `integer`: Number of replicates per setting.
#' @param sim_pars `data.frame`: Simulation settings, one per row.
#' @param metadata `data.frame`: Observation metadata.
#' @param disize_threads `integer`: Number of threads used by disize.
#' @param alpha `numeric`: Nominal significance level, and the Type I error
#'  targeted by calibration.
#' @param beta `numeric`: Type II error targeted by the reverse calibration.
run_benchmark <- function(
    cl,
    name,
    n_sims,
    sim_pars,
    design_formula,
    metadata,
    disize_threads = 1L,
    alpha = 0.05,
    beta = 0.2
) {
    # Settings already saved by an earlier run are skipped
    path <- result_path(name, "-replicates")
    done <- if (file.exists(path)) utils$read.delim(path)$setting_id

    for (i in seq_len(nrow(sim_pars))) {
        setting <- sim_pars[i, ]
        if (setting$setting_id %in% done) {
            next
        }
        message("Setting ", i, " of ", nrow(sim_pars))

        # Seeded per setting, so that resuming gives the same datasets
        parallel$clusterSetRNGStream(cl, 67 + setting$setting_id)
        replicates <- parallel$parLapply(
            cl,
            seq_len(n_sims),
            run_replicate,
            setting,
            design_formula,
            metadata,
            disize_threads,
            alpha,
            beta
        )

        rows <- cbind(setting, dplyr$bind_rows(replicates), row.names = NULL)
        write_results(rows, name)
    }
}


# Settings ----

# Number of threads used by disize
disize_threads <- 2L

# Half of the logical cores, shared between workers
n_workers <- max(1L, parallel$detectCores() %/% 2L %/% disize_threads)
cl <- parallel$makeCluster(n_workers)

# Give the workers the same library paths (rv) and functions
invisible(parallel$clusterCall(cl, .libPaths, .libPaths()))
parallel$clusterExport(cl, c("run_de", "de_metrics"))

# Number of simulations per setting
n_sims <- 50L

# Simulation settings
sim_pars <- expand.grid(
    n_genes = 10000L,
    sparsity = c(0.15, 0.2, 0.25),
    mgt = 2,
    avg = c(10, 100, 1000),
    mechanism = c("nb", "pln"),
    shift = c(0, 0.5, 1),
    capt_sd = c(0, 0.5),
    stringsAsFactors = FALSE
)
sim_pars$setting_id <- seq_len(nrow(sim_pars))


# Comparing Two Conditions ----
design_formula <- ~cond_id

n_donors <- 10L
metadata <- data.frame(
    donor_id = factor(1:n_donors),
    cond_id = cut(1:n_donors, 2L),
    batch_id = factor(1:n_donors)
)
levels(metadata$cond_id) <- letters[1:2]


# Run benchmark
run_benchmark(
    cl,
    "scenario-1",
    n_sims,
    sim_pars,
    design_formula,
    metadata,
    disize_threads = disize_threads
)

parallel$stopCluster(cl)
message("All Benchmarks Completed!")
