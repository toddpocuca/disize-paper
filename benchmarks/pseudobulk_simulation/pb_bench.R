box::use(
    dplyr,
    parallel,
    stats,
    tidyr,
    utils,
    pb_utils = benchmarks / pseudobulk_simulation / utils
)

# Functions ----

#' Thin the data once, and compute each method's errors.
#'
#' @param sim_id `integer`: Replicate number.
#' @param dataset `list`: Output of `load_pseudobulk()`.
#' @param reference `data.frame`: DESeq2 results before thinning.
#' @param design_formula `formula`: The experimental design formula.
#' @param contrast `character`: DESeq2 contrast.
#' @param disize_threads `integer`: Number of threads used by disize.
#'
#' @return `tibble`: One row of errors per method.
run_replicate <- function(
    sim_id,
    dataset,
    reference,
    design_formula,
    contrast,
    disize_threads
) {
    box::use(
        dplyr,
        bench_utils = benchmarks / utils,
        pb_utils = benchmarks / pseudobulk_simulation / utils
    )

    sim <- pb_utils$simulate_dataset(dataset)
    batch_id <- sim$metadata$batch_id

    # Every estimate is expanded to one log size factor per observation. A
    # failed disize fit gives NA so that it does not stop the benchmark
    estimates <- list(
        # True size factors, the best any method can be expected to do
        ground_truth = sim$size_factors[batch_id],
        disize = tryCatch(
            bench_utils$get_disize(
                sim,
                design_formula,
                n_threads = disize_threads
            )[batch_id],
            error = function(e) rep(NA_real_, nrow(sim$metadata))
        ),
        mor = bench_utils$get_mor(sim),
        tmm = bench_utils$get_tmm(sim),
        batched_mor = bench_utils$get_batched_mor(sim, "cluster_id")[batch_id],
        batched_tmm = bench_utils$get_batched_tmm(sim, "cluster_id")[batch_id]
    )

    reference_de <- pb_utils$is_de(reference)

    dplyr$bind_rows(lapply(names(estimates), function(method) {
        sf <- estimates[[method]]
        if (anyNA(sf)) {
            return(NULL)
        }

        # DESeq2 is run on the thinned counts
        results <- pb_utils$run_de(sim, design_formula, sf, contrast)
        de <- pb_utils$is_de(results)
        lfc_diff <- results$log2FoldChange - reference$log2FoldChange

        data.frame(
            sim_id = sim_id,
            method = method,
            # L2 distance to the true log size factors
            size_factor = sqrt(sum((sim$size_factors[batch_id] - sf)^2)),
            # RMSE of the log2 fold changes
            expr_est = sqrt(mean(lfc_diff^2, na.rm = TRUE)),
            # Reference DE genes that were missed
            type_2 = sum(reference_de & !de) / sum(reference_de)
        )
    }))
}


#' Summarize each metric by method, in absolute terms and relative to disize.
#'
#' @param replicates `data.frame`: Per-replicate errors.
#'
#' @return `tibble`: Mean and quantiles of every metric.
summarize_errors <- function(replicates) {
    long <- replicates |>
        tidyr$pivot_longer(
            cols = c(size_factor, expr_est, type_2),
            names_to = "metric",
            values_to = "error"
        )

    # Relative to disize within each simulated dataset
    relative <- long |>
        dplyr$group_by(sim_id, metric) |>
        dplyr$filter(any(method == "disize")) |>
        dplyr$mutate(error = error / error[method == "disize"]) |>
        dplyr$ungroup()

    dplyr$bind_rows(absolute = long, relative = relative, .id = "type") |>
        dplyr$group_by(type, metric, method) |>
        dplyr$summarise(
            mean = base::mean(error),
            q95 = stats$quantile(error, 0.95, na.rm = TRUE),
            q75 = stats$quantile(error, 0.75, na.rm = TRUE),
            q50 = stats$quantile(error, 0.50, na.rm = TRUE),
            q25 = stats$quantile(error, 0.25, na.rm = TRUE),
            q5 = stats$quantile(error, 0.05, na.rm = TRUE),
            n_sims = dplyr$n(),
            .groups = "drop"
        )
}


#' Run the benchmark for one contrast, and write the results.
#'
#' @param cl `cluster`: The worker processes.
#' @param name `character`: Name of the result files.
#' @param n_sims `integer`: Number of replicates.
#' @inheritParams run_replicate
run_benchmark <- function(
    cl,
    name,
    n_sims,
    dataset,
    design_formula,
    contrast,
    disize_threads = 1L
) {
    out_dir <- "benchmarks/pseudobulk_simulation/data/results"
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    replicates_path <- file.path(out_dir, paste0(name, "-replicates.tsv"))

    # Contrasts already saved by an earlier run are skipped
    if (file.exists(replicates_path)) {
        message("Skipping ", name)
        return(invisible())
    }
    message("Running ", name)

    # Reference results, on the full data before any batch effect is imposed
    reference <- pb_utils$run_de(
        dataset,
        design_formula,
        rep(0, nrow(dataset$metadata)),
        contrast
    )

    parallel$clusterSetRNGStream(cl, 67)
    replicates <- dplyr$bind_rows(parallel$parLapply(
        cl,
        seq_len(n_sims),
        run_replicate,
        dataset,
        reference,
        design_formula,
        contrast,
        disize_threads
    ))

    utils$write.table(
        replicates,
        file = replicates_path,
        row.names = FALSE,
        sep = "\t"
    )
    utils$write.table(
        summarize_errors(replicates),
        file = file.path(out_dir, paste0(name, ".tsv")),
        row.names = FALSE,
        sep = "\t"
    )
}


# Settings ----
set.seed(67)

# Number of threads used by disize
disize_threads <- 2L

# Half of the logical cores, shared between workers
n_workers <- max(1L, parallel$detectCores() %/% 2L %/% disize_threads)
cl <- parallel$makeCluster(n_workers)

# Give the workers the same library paths (rv)
invisible(parallel$clusterCall(cl, .libPaths, .libPaths()))

# Number of simulations
n_sims <- 50L

dataset <- pb_utils$load_pseudobulk(
    "benchmarks/pseudobulk_simulation/data/pbmc"
)


# Contrasts ----
# Subtle: naive vs memory T cells
run_benchmark(
    cl,
    "clusters-1-2",
    n_sims,
    dataset,
    ~cluster_id,
    contrast = c("cluster_id", "1", "2"),
    disize_threads = disize_threads
)

# Moderate: CD14+ vs CD16+ monocytes
run_benchmark(
    cl,
    "clusters-3-11",
    n_sims,
    dataset,
    ~cluster_id,
    contrast = c("cluster_id", "3", "11"),
    disize_threads = disize_threads
)

# Large: B cells vs naive T cells
run_benchmark(
    cl,
    "clusters-10-1",
    n_sims,
    dataset,
    ~cluster_id,
    contrast = c("cluster_id", "10", "1"),
    disize_threads = disize_threads
)

parallel$stopCluster(cl)
message("All Benchmarks Completed!")
