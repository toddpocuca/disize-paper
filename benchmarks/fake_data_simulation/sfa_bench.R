box::use(
    dplyr,
    parallel,
    stats,
    tibble,
    tidyr,
    utils
)

# Functions ----

#' Simulate one dataset and compute each method's size factor error.
#'
#' @param setting `data.frame`: A single row of simulation settings.
#' @param design_formula `formula`: The experimental design formula.
#' @param metadata `data.frame`: Observation metadata.
#' @param covariates `character | NULL`: Design columns for the batched methods.
#' @param disize_threads `integer`: Number of threads used by disize.
#'
#' @return `tibble`: One column of errors per method.
run_replicate <- function(
    setting,
    design_formula,
    metadata,
    covariates,
    disize_threads
) {
    box::use(
        tibble,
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

    # Estimate size factors, using NA for a failed fit so that it does not stop
    # the benchmark
    disize_sf <- tryCatch(
        bench_utils$get_disize(
            dataset,
            design_formula,
            n_threads = disize_threads
        ),
        error = function(e) rep(NA_real_, length(dataset$size_factors))
    )

    estimates <- list(
        disize = disize_sf,
        mor = bench_utils$get_mor(dataset),
        tmm = bench_utils$get_tmm(dataset)
    )

    if (!is.null(covariates)) {
        estimates$batched_mor <- bench_utils$get_batched_mor(
            dataset,
            covariates
        )
        estimates$batched_tmm <- bench_utils$get_batched_tmm(
            dataset,
            covariates
        )
    }

    # L2 distance to the true log size factors
    errors <- lapply(estimates, function(sf) {
        sqrt(sum((dataset$size_factors - sf)^2))
    })

    tibble$as_tibble(errors)
}


#' Summarize errors into quantiles for each setting and method.
#'
#' @param errors `data.frame`: Per-replicate errors, one column per method.
#' @param methods `character`: Names of the method columns.
#' @param type `character`: Label for the kind of error.
#'
#' @return `tibble`: Error quantiles.
summarize_errors <- function(errors, methods, type) {
    errors |>
        tidyr$pivot_longer(
            cols = dplyr$all_of(methods),
            names_to = "method",
            values_to = "error"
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
            method
        ) |>
        dplyr$summarise(
            q95 = stats$quantile(error, 0.95, na.rm = TRUE),
            q75 = stats$quantile(error, 0.75, na.rm = TRUE),
            q60 = stats$quantile(error, 0.60, na.rm = TRUE),
            q50 = stats$quantile(error, 0.50, na.rm = TRUE),
            q40 = stats$quantile(error, 0.40, na.rm = TRUE),
            q25 = stats$quantile(error, 0.25, na.rm = TRUE),
            q5 = stats$quantile(error, 0.05, na.rm = TRUE),
            n_failed = sum(is.na(error)),
            type = type,
            .groups = "drop"
        )
}


#' Path of one of a scenario's result files.
#'
#' @param name `character`: Scenario name.
#' @param suffix `character`: Text following the name.
result_path <- function(name, suffix = "") {
    out_dir <- "benchmarks/fake_data_simulation/data/size_factor_accuracy"
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    file.path(out_dir, paste0(name, suffix, ".tsv"))
}


#' Append one setting's replicate errors, then update the quantile summaries.
#'
#' @param rows `data.frame`: Per-replicate errors for one setting.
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
    replicates <- utils$read.delim(path)
    methods <- intersect(
        c("disize", "mor", "tmm", "batched_mor", "batched_tmm"),
        names(replicates)
    )

    # Error relative to disize within each simulated dataset
    relative <- replicates
    relative[methods] <- replicates[methods] / replicates$disize

    utils$write.table(
        dplyr$bind_rows(
            summarize_errors(replicates, methods, "absolute"),
            summarize_errors(relative, methods, "relative")
        ),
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
#' @inheritParams run_replicate
run_benchmark <- function(
    cl,
    name,
    n_sims,
    sim_pars,
    design_formula,
    metadata,
    covariates = NULL,
    disize_threads = 1L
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

        errors <- parallel$parLapply(
            cl,
            seq_len(n_sims),
            function(sim_id, ...) run_replicate(...),
            setting,
            design_formula,
            metadata,
            covariates,
            disize_threads
        )

        errors <- dplyr$bind_rows(errors) |>
            tibble$rowid_to_column("sim_id")

        write_results(cbind(setting, errors, row.names = NULL), name)
    }
}


# Settings ----
set.seed(67)

# Number of threads used by disize
disize_threads <- 2L

# Half of the logical cores, shared between workers
n_workers <- max(1L, parallel$detectCores() %/% 2L %/% disize_threads)
cl <- parallel$makeCluster(n_workers)

# Give the workers the same library paths (rv) and the replicate function
invisible(parallel$clusterCall(cl, .libPaths, .libPaths()))
parallel$clusterExport(cl, "run_replicate")

# Number of simulations per setting
n_sims <- 50L

# Simulation settings
sim_pars <- expand.grid(
    n_genes = 10000L,
    sparsity = c(0.2, 0.8),
    mgt = c(0.5, 2.0),
    avg = c(10, 100, 1000),
    mechanism = c("nb", "pln"),
    shift = c(0, 0.5, 1),
    capt_sd = c(0, 0.5),
    stringsAsFactors = FALSE
)
sim_pars$setting_id <- seq_len(nrow(sim_pars))


# A Trivial Case ----
message("A Trivial Case")
design_formula <- ~ (1 | donor_id)

n_donors <- 8L
metadata <- data.frame(
    donor_id = factor(1:n_donors),
    batch_id = factor(1:n_donors)
)

# No fixed effects to shift, and no groups for the batched methods
run_benchmark(
    cl,
    "scenario-1",
    n_sims,
    subset(sim_pars, shift == 0),
    design_formula,
    metadata,
    disize_threads = disize_threads
)
message("Done!\n")

# Comparing Two Conditions ----
message("Comparing Two Conditions")
design_formula <- ~cond_id

n_donors <- 10L
metadata <- data.frame(
    donor_id = factor(1:n_donors),
    cond_id = cut(1:n_donors, 2L),
    batch_id = factor(1:n_donors)
)
levels(metadata$cond_id) <- letters[1:2]

run_benchmark(
    cl,
    "scenario-2",
    n_sims,
    sim_pars,
    design_formula,
    metadata,
    covariates = "cond_id",
    disize_threads = disize_threads
)
message("Done!\n")

# Multiple Factors ----
message("Multiple Factors")
design_formula <- ~ cond_id * sex_id

n_donors <- 12L
metadata <- data.frame(
    donor_id = factor(1:n_donors),
    cond_id = cut(1:n_donors, 2L),
    sex_id = rep(cut(1:(n_donors / 2L), 2L), 2L),
    batch_id = factor(1:n_donors)
)
levels(metadata$cond_id) <- letters[1L:2L]
levels(metadata$sex_id) <- c("female", "male")

run_benchmark(
    cl,
    "scenario-3",
    n_sims,
    sim_pars,
    design_formula,
    metadata,
    covariates = c("cond_id", "sex_id"),
    disize_threads = disize_threads
)
message("Done!\n")

parallel$stopCluster(cl)
message("All Benchmarks Completed!")
