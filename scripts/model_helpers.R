# Shared functions for longitudinal beta-binomial mixed-effects modeling

source("scripts/common.R")

suppressPackageStartupMessages(library(glmmTMB))

# Prepare longitudinal observations for a single candidate triplet
prepare_model_data <- function(d, with_tf = TRUE) {
    d <- copy(d)

    covariates <- unlist(config$model$covariates)

    required <- c(
        "alt_hap_reads", "ref_hap_reads",
        "day", "donor_id", covariates
    )

    if (with_tf)
        required <- c(required, "delta_tf", "baseline_tf")

    require_columns(d, required)

    # Retain complete observations
    d <- d[complete.cases(d[, ..required])]

    if (nrow(d) == 0L)
        stop("No complete observations")

    # Retain donors with baseline and sufficient longitudinal coverage
    d <- d[
        ,
        if (0L %in% day && uniqueN(day) >= qc$min_timepoints)
            .SD,
        by = donor_id
    ]

    if (uniqueN(d$donor_id) < qc$min_het_donors)
        stop("Too few informative donors")

    # Validate haplotype-oriented allele counts
    stopifnot(
        !anyDuplicated(d[, .(donor_id, day)]),
        all(is.finite(d$alt_hap_reads)),
        all(is.finite(d$ref_hap_reads)),
        all(d$alt_hap_reads >= 0),
        all(d$ref_hap_reads >= 0),
        all(d$alt_hap_reads == floor(d$alt_hap_reads)),
        all(d$ref_hap_reads == floor(d$ref_hap_reads)),
        all(d$alt_hap_reads + d$ref_hap_reads >= qc$min_depth)
    )

    # Treat differentiation stage as a categorical fixed effect
    d[, `:=`(
        day_f = factor(day),
        donor_id = factor(donor_id)
    )]

    if (with_tf) {
        stopifnot(
            all(is.finite(d$baseline_tf)),
            all(is.finite(d$delta_tf)),
            all(d[day == 0]$delta_tf == 0)
        )

        # Remove the average TF expression change at each stage
        d[, delta_center :=
            delta_tf - mean(delta_tf),
            by = day]

        # Estimate between-donor differences in centered TF changes
        d[, delta_mean :=
            mean(delta_center),
            by = donor_id]

        # Isolate within-donor variation in centered TF changes
        d[, delta_within :=
            delta_center - delta_mean]

        stopifnot(
            all(is.finite(d$delta_center)),
            all(is.finite(d$delta_mean)),
            all(is.finite(d$delta_within))
        )

        # Verify within-donor centering
        centered_means <- d[, .(
            mean_within = mean(delta_within)
        ), by = donor_id]

        stopifnot(
            all(abs(centered_means$mean_within) < 1e-10)
        )

        # Exclude triplets with insufficient predictor variability
        predictor_sd <- sd(d$delta_within)

        if (!is.finite(predictor_sd) ||
            predictor_sd < qc$min_tf_sd)
            stop("Insufficient within-donor TF variability")
    }

    d
}

# Construct model formulas and validate fixed-effect estimability
build_model_formula <- function(
    d,
    fixed,
    random = "(1 | donor_id)",
    include_covariates = TRUE
) {
    covariates <- if (include_covariates)
        unlist(config$model$covariates)
    else
        character()

    if (length(covariates) > 0L)
        require_columns(d, covariates)

    # Constant covariates cannot contribute to model estimation
    covariates <- covariates[vapply(
        covariates,
        function(x) uniqueN(d[[x]]) > 1L,
        logical(1)
    )]

    terms <- unique(c(fixed, covariates))

    rhs <- if (length(terms))
        paste(terms, collapse = " + ")
    else
        "1"

    fixed_formula <- as.formula(paste("~", rhs))
    design <- model.matrix(fixed_formula, data = d)

    # Reject rank-deficient fixed effects
    if (qr(design)$rank < ncol(design))
        stop("Rank-deficient fixed effects")

    random_rhs <- if (nzchar(random))
        paste("+", random)
    else
        ""

    as.formula(paste(
        "cbind(alt_hap_reads, ref_hap_reads) ~",
        rhs,
        random_rhs
    ))
}

# Fit a beta-binomial GLMM by maximum likelihood
fit_beta_binomial <- function(d, formula) {
    glmmTMB(
        formula,
        data = d,
        family = betabinomial(link = "logit"),
        REML = FALSE,
        na.action = na.fail,
        control = glmmTMBControl(
            rank_check = "stop",
            optCtrl = list(
                iter.max = 1000,
                eval.max = 1000
            )
        )
    )
}

# Check numerical validity of a fitted model
is_valid_fit <- function(fit) {
    isTRUE(fit$fit$convergence == 0) &&
        isTRUE(fit$sdr$pdHess) &&
        is.finite(as.numeric(logLik(fit)))
}

# Compare nested models using a likelihood ratio test
likelihood_ratio_test <- function(null, full) {
    if (!is_valid_fit(null))
        stop("Invalid null model fit")

    if (!is_valid_fit(full))
        stop("Invalid full model fit")

    if (nobs(null) != nobs(full))
        stop("Models fitted to different numbers of observations")

    ll_null <- logLik(null)
    ll_full <- logLik(full)

    statistic <- 2 * (
        as.numeric(ll_full) - as.numeric(ll_null)
    )

    df <- attr(ll_full, "df") - attr(ll_null, "df")

    if (!is.finite(statistic) ||
        statistic < -1e-5 ||
        !is.finite(df) ||
        df != 1L)
        stop("Invalid likelihood ratio comparison")

    # Allow negligible negative values caused by numerical precision
    statistic <- max(statistic, 0)

    c(
        statistic = statistic,
        df = df,
        pvalue = pchisq(statistic, df, lower.tail = FALSE)
    )
}

# Define the null and full models for the primary hypothesis
primary_formulas <- function(
    d,
    random = "(1 | donor_id)"
) {
    adjustment <- c("baseline_tf", "delta_mean")

    # Constant TF predictors cannot contribute to estimation
    adjustment <- adjustment[vapply(
        adjustment,
        function(x) uniqueN(d[[x]]) > 1L,
        logical(1)
    )]

    adjustment <- c("day_f", adjustment)

    list(
        null = build_model_formula(
            d, adjustment, random
        ),
        full = build_model_formula(
            d, c(adjustment, "delta_within"), random
        )
    )
}

# Fit the primary models and extract statistical results
fit_primary_model <- function(d) {
    d <- prepare_model_data(d)

    formulas <- primary_formulas(d)

    null <- fit_beta_binomial(d, formulas$null)

    if (!is_valid_fit(null))
        stop("Invalid null model fit")

    full <- fit_beta_binomial(d, formulas$full)

    test <- likelihood_ratio_test(null, full)

    # Extract the within-donor TF expression coefficient
    coefficients <- summary(full)$coefficients$cond

    if (!"delta_within" %in% rownames(coefficients))
        stop("Missing within-donor TF coefficient")

    beta <- unname(coefficients["delta_within", "Estimate"])
    se <- unname(coefficients["delta_within", "Std. Error"])

    if (!is.finite(beta) || !is.finite(se) || se <= 0)
        stop("Invalid TF coefficient or standard error")

    # Extract random intercept variance and dispersion
    random_variance <- as.numeric(
        VarCorr(full)$cond$donor_id[1, 1]
    )

    dispersion <- sigma(full)

    if (!is.finite(random_variance) ||
        random_variance < 0 ||
        !is.finite(dispersion) ||
        dispersion <= 0)
        stop("Invalid variance or dispersion estimate")

    # Summarize longitudinal coverage
    trajectories <- d[, .(
        n_days = uniqueN(day)
    ), by = donor_id]

    result <- data.table(
        n_donors = uniqueN(d$donor_id),
        n_observations = nrow(d),
        n_complete_trajectories = sum(trajectories$n_days == 4L),
        mean_depth = mean(d$alt_hap_reads + d$ref_hap_reads),
        sd_delta_within = sd(d$delta_within),
        beta_tf = beta,
        beta_log2 = beta / log(2),
        odds_ratio = exp(beta),
        se = se,
        ci_lower = beta - 1.96 * se,
        ci_upper = beta + 1.96 * se,
        lrt_statistic = unname(test["statistic"]),
        pvalue = unname(test["pvalue"]),
        random_intercept_var = random_variance,
        dispersion = dispersion,
        status = "ok"
    )

    list(
        fit = full,
        null = null,
        data = d,
        result = result
    )
}

# Simulate beta-binomial allele counts for sensitivity analyses
simulate_counts <- function(fit, d, beta_shift = 0) {
    if (!is_valid_fit(fit))
        stop("Cannot simulate from an invalid model")

    # Predict fixed effects without fitted donor-specific intercepts
    eta <- predict(
        fit,
        newdata = d,
        type = "link",
        re.form = NA
    )

    # Draw new donor-specific random intercepts
    variance <- as.numeric(
        VarCorr(fit)$cond$donor_id[1, 1]
    )

    donors <- unique(as.character(d$donor_id))

    random_effects <- setNames(
        rnorm(length(donors), 0, sqrt(variance)),
        donors
    )

    eta <- eta + random_effects[as.character(d$donor_id)]

    # Optionally introduce an additional TF expression effect
    if (beta_shift != 0) {
        require_columns(d, "delta_within")

        eta <- eta + beta_shift * d$delta_within
    }

    probability <- plogis(eta)
    probability <- pmax(1e-8, pmin(1 - 1e-8, probability))

    dispersion <- sigma(fit)

    # Preserve the observed total allele-specific read depth
    depth <- d$alt_hap_reads + d$ref_hap_reads

    beta_probability <- rbeta(
        nrow(d),
        probability * dispersion,
        (1 - probability) * dispersion
    )

    alt <- rbinom(nrow(d), depth, beta_probability)

    simulated <- copy(d)

    simulated[, `:=`(
        alt_hap_reads = alt,
        ref_hap_reads = depth - alt
    )]

    simulated
}