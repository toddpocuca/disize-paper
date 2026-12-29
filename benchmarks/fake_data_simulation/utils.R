box::use(
    R6,
    stats,
    Matrix,
    reformulas,
    bench_utils = benchmarks / utils
)


#' Parent class for count-generating mechanisms.
#'
#' Subtypes implement `generate()` such that each count has expectation `mean`
#' and variance `mean + odisp * mean^2`.
#'
#' @export
Mechanism <- R6$R6Class(
    "Mechanism",
    public = list(
        #' Generate counts.
        #'
        #' @param n_counts `integer`: Number of counts to generate.
        #' @param mean `numeric`: Expected counts, of length 1 or `n_counts`.
        #' @param odisp `numeric`: Overdispersion factors, of length 1
        #'  or `n_counts`.
        #'
        #' @return `integer`: The generated counts.
        generate = function(n_counts, mean, odisp) {
            stop("generate() is not implemented for this mechanism")
        }
    )
)


#' Negative binomial (gamma-Poisson) count-generating mechanism.
#'
#' @export
NBMechanism <- R6$R6Class(
    "NBMechanism",
    inherit = Mechanism,
    public = list(
        #' Generate negative binomial counts.
        #'
        #' @param n_counts `integer`: Number of counts to generate.
        #' @param mean `numeric`: Expected counts, of length 1 or `n_counts`.
        #' @param odisp `numeric`: Overdispersion factors, of length 1
        #'  or `n_counts`.
        #'
        #' @return `integer`: The generated counts.
        generate = function(n_counts, mean, odisp) {
            stats$rnbinom(n_counts, mu = mean, size = 1 / odisp)
        }
    )
)


#' Poisson-lognormal count-generating mechanism.
#'
#' @export
PLNMechanism <- R6$R6Class(
    "PLNMechanism",
    inherit = Mechanism,
    public = list(
        #' Generate Poisson-lognormal counts.
        #'
        #' @param n_counts `integer`: Number of counts to generate.
        #' @param mean `numeric`: Expected counts, of length 1 or `n_counts`.
        #' @param odisp `numeric`: Overdispersion factors, of length 1
        #'  or `n_counts`. Sets the variance of the log rate to
        #'  `log(1 + odisp)`.
        #'
        #' @return `integer`: The generated counts.
        generate = function(n_counts, mean, odisp) {
            # Convert to the mean and variance of the log rate
            log_var <- log1p(odisp)
            log_mean <- log(mean) - log_var / 2

            rate <- stats$rlnorm(
                n_counts,
                meanlog = log_mean,
                sdlog = sqrt(log_var)
            )

            stats$rpois(n_counts, rate)
        }
    )
)


#' Simulate a count dataset according to an experimental design.
#'
#' @param design_formula `formula`: The experimental design formula.
#' @param metadata `data.frame`:
#'  Observation metadata, containing a `batch_id` factor and every variable in
#'  `design_formula`.
#' @param n_genes `integer`: Number of genes to simulate.
#' @param sparsity `numeric`: Probability that an effect is zero.
#' @param mgt `numeric`: Standard deviation of the non-zero effects.
#' @param avg `numeric`: Median baseline expression across genes.
#' @param mechanism `Mechanism`: The count-generating mechanism.
#' @param shift `numeric`: Mean of the non-zero fixed effects (natural log
#'  scale). Zero gives symmetric effects.
#' @param capt_sd `numeric`: Standard deviation of the gene-by-batch
#'  technical noise (natural log scale). Zero gives no noise.
#'
#' @return `list[
#'      counts: 'matrix',
#'      metadata: 'data.frame',
#'      size_factors: 'numeric',
#'      effects: 'matrix'
#'  ]`:
#'  Named list with the count matrix (observations x genes), the associated
#'  metadata, the true normalized log size factors, and the true fixed-effects
#'  (coefficients x genes, natural log scale; zero for null genes).
#'
#' @export
simulate_fakedata <- function(
    design_formula,
    metadata,
    n_genes,
    sparsity,
    mgt,
    avg,
    mechanism,
    shift = 0,
    capt_sd = 0
) {
    stopifnot(
        is.factor(metadata$batch_id),
        inherits(mechanism, "Mechanism")
    )

    n_obs <- nrow(metadata)

    # Simulate overdispersion factors
    odisps <- stats$rlnorm(n_genes, log(0.1), 0.5)

    # Split design formula
    design <- bench_utils$split_formula(design_formula)

    # Construct fixed-effects model matrix
    if (!is.null(design$fixed)) {
        # Drop the intercept, which is covered by the gene baseline
        fe_design <- stats$model.matrix(design$fixed, metadata)[,
            -1,
            drop = FALSE
        ]
    } else {
        fe_design <- matrix(nrow = n_obs, ncol = 0L)
    }

    # Construct random-effects model matrix
    if (!is.null(design$random)) {
        remm <- reformulas$mkReTrms(
            bars = reformulas$findbars(design$random),
            fr = metadata,
            calc.lambdat = FALSE,
            sparse = TRUE
        )
        re_design <- Matrix$t(remm$Zt)
    } else {
        remm <- list(
            Ztlist = list(matrix(nrow = 0L, ncol = n_obs))
        )
        re_design <- matrix(nrow = n_obs, ncol = 0L)
    }

    # Simulate size factors
    batches <- levels(metadata$batch_id)
    size_factors <- stats$setNames(
        stats$runif(length(batches), 0.1, 1.0),
        batches
    )

    # Simulate each gene's counts, keeping its true fixed-effects
    genes <- lapply(seq_len(n_genes), function(g_i) {
        # Simulate fixed-effects
        sparse <- stats$runif(ncol(fe_design)) < sparsity
        fe_coefs <- ifelse(
            sparse,
            0.0,
            stats$rnorm(ncol(fe_design), shift, mgt)
        )

        # Simulate random-effects
        re_coefs <- lapply(lapply(remm$Ztlist, nrow), function(n_coefs) {
            sparse <- rep(stats$runif(1) < sparsity, n_coefs)

            ifelse(sparse, 0.0, stats$rnorm(n_coefs, sd = mgt))
        }) |>
            unlist()

        # Gene-specific technical noise, shared within a batch
        tech_noise <- stats$rnorm(length(batches), 0, capt_sd)

        # Compute realized magnitude
        log_mu <- stats$rnorm(1, log(avg)) +
            as.vector(fe_design %*% fe_coefs) +
            as.vector(Matrix$as.matrix(re_design %*% re_coefs)) +
            tech_noise[as.integer(metadata$batch_id)] +
            log(size_factors[metadata$batch_id])

        # Draw counts from the chosen mechanism
        counts <- mechanism$generate(
            n_obs,
            mean = exp(unname(log_mu)),
            odisp = odisps[g_i]
        )

        list(counts = counts, effects = fe_coefs)
    })

    counts <- vapply(genes, function(g) g$counts, numeric(n_obs))
    effects <- matrix(
        unlist(lapply(genes, function(g) g$effects)),
        nrow = ncol(fe_design),
        ncol = n_genes,
        dimnames = list(colnames(fe_design), NULL)
    )

    # Cast to integers
    mode(counts) <- "integer"

    list(
        counts = counts,
        metadata = metadata,
        size_factors = log(
            size_factors / sum(size_factors) * length(size_factors)
        ),
        effects = effects
    )
}
