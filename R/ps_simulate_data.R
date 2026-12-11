#' Set Up a Principal Stratification Simulation
#'
#' Choose the settings and coefficients of a simulated instrumental variable
#' study, then pass the result to [ps_sim_data()] to generate data. Coefficients
#' are fixed when the setup is created, so one setup can generate many datasets
#' from the same model.
#'
#' @param n Number of subjects.
#' @param nx1,nx2 Number of continuous (`x1`) and binary (`x2`) covariates.
#'   Either can be 0.
#' @param w_levels Number of uptake levels: 2 for binary uptake (0/1), or more
#'   for ordinal uptake (0, 1, ..., `w_levels - 1`).
#' @param x1_transform Function applied to the continuous covariates before they
#'   enter the models, such as `sin`. It is called on one value at a time and
#'   must return one finite number, so it cannot use summaries like `mean(x)`.
#' @param y_type Outcome type, `"binary"` or `"continuous"`. Note that
#'   [prince_BART()] only fits binary outcomes.
#' @param sigma_y Residual standard deviation of a continuous outcome. Not used
#'   for binary outcomes.
#' @param x1_mean,x1_sd Mean and standard deviation of the continuous covariates.
#'   Give one value for all of them, or a vector of length `nx1`.
#' @param x2_p Probability that a binary covariate equals 1. Give one value for
#'   all of them, or a vector of length `nx2`.
#' @param coefficients One of:
#'   * `"random"` (default): draw every coefficient from N(0, 1).
#'   * A single number: use it for every coefficient.
#'   * A named list of the blocks described under **Coefficients**. Blocks left
#'     out are drawn from N(0, 1), with a warning.
#' @param seed Seed for generating data, or `NULL` to use the current random
#'   number stream. It does not affect random coefficients: to reproduce those,
#'   call [set.seed()] before `ps_sim_setup()`.
#' @param stratum_weights `"default"`, or a `w_levels` by `w_levels` matrix of
#'   nonnegative weights with W(0) in rows and W(1) in columns. A zero removes
#'   that stratum. The default gives weight 1 to every stratum that satisfies the
#'   monotonicity assumed by [prince_BART()]: W(1) >= W(0) for binary uptake and
#'   W(1) <= W(0) for ordinal uptake.
#'
#' @section Model:
#' Each subject is generated independently in five steps. Below,
#' \eqn{\mathbf{x}}{x} is the vector of an intercept, the transformed `x1`, and
#' `x2`, and \eqn{\mathrm{expit}(t) = 1 / (1 + e^{-t})}{expit(t) = 1 / (1 + exp(-t))}.
#'
#' 1. **Covariates.** Draw `x1` from normal distributions, `x2` from Bernoulli
#'    distributions, and an unobserved confounder \eqn{U \sim N(0, 1)}{U ~ N(0, 1)},
#'    all independent.
#' 2. **Principal stratum.** Draw \eqn{G = (W(0), W(1))}, the uptake under
#'    \eqn{Z = 0} and \eqn{Z = 1}. Stratum \eqn{g} has weight \eqn{s_g} from
#'    `stratum_weights`:
#'    \deqn{P(G = g \mid \mathbf{x}, U) \propto s_g \exp(\mathbf{x}^\top \alpha_g + \gamma_g U)}{P(G = g | x, U) is proportional to s_g * exp(x'alpha_g + gamma_g * U)}
#' 3. **Instrument.** Draw \eqn{Z} from the observed covariates only:
#'    \deqn{P(Z = 1 \mid \mathbf{x}) = \mathrm{expit}(\mathbf{x}^\top \beta)}{P(Z = 1 | x) = expit(x'beta)}
#' 4. **Uptake.** Set the observed uptake to the potential uptake under the
#'    assigned instrument:
#'    \deqn{W = W(Z) = (1 - Z) W(0) + Z W(1)}{W = W(Z) = (1 - Z) * W(0) + Z * W(1)}
#' 5. **Outcome.** Compute the score
#'    \deqn{\eta = \mathbf{x}^\top \theta_G + \delta_G U + \tau_G W}{eta = x'theta_G + delta_G * U + tau_G * W}
#'    and draw \eqn{Y} from \eqn{\mathrm{Bernoulli}(\mathrm{expit}(\eta))}{Bernoulli(expit(eta))}
#'    if binary, or from \eqn{N(\eta, \sigma_y^2)}{N(eta, sigma_y^2)} if continuous.
#'
#' The instrument affects the outcome only through uptake, so the exclusion
#' restriction always holds.
#'
#' @section Coefficients:
#' Names start with the model they belong to: `g_` for the stratum, `z_` for the
#' instrument, and `y_` for the outcome. With K = `w_levels`, the blocks are:
#'
#' | **Block** | **Symbol** | **Dimensions** |
#' |:--|:--|:--|
#' | `g_intercept`, `g_x1`, `g_x2` | \eqn{\alpha_g}{alpha_g} | K x K, `nx1` x K x K, `nx2` x K x K |
#' | `g_u` | \eqn{\gamma_g}{gamma_g} | K x K |
#' | `z_intercept`, `z_x1`, `z_x2` | \eqn{\beta}{beta} | 1, `nx1`, `nx2` |
#' | `y_intercept`, `y_x1`, `y_x2` | \eqn{\theta_g}{theta_g} | K x K, `nx1` x K x K, `nx2` x K x K |
#' | `y_u` | \eqn{\delta_g}{delta_g} | K x K |
#' | `y_w` | \eqn{\tau_g}{tau_g} | K x K |
#'
#' The K x K part is indexed by W(0), then W(1), both starting at 0. For binary
#' uptake, `y_w[1, 2]` is therefore the uptake effect for compliers (W(0) = 0,
#' W(1) = 1). `y_w` is the change per unit of uptake, in log-odds for binary
#' outcomes and in the mean for continuous outcomes.
#'
#' @return A list with one element per argument, with `coefficients` and
#'   `stratum_weights` filled in. You can edit elements such as `n`, `seed`, or
#'   `x1_mean` before passing the list to [ps_sim_data()]. To change `nx1`,
#'   `nx2`, or `w_levels`, create a new setup, because the coefficient dimensions
#'   depend on them.
#'
#' @seealso [ps_sim_data()]
#' @examples
#' set.seed(10) # Fixes the random coefficients.
#' setup <- ps_sim_setup(n = 200, seed = 1)
#'
#' # Set the complier effect to 1 on the log-odds scale.
#' setup$coefficients$y_w[1, 2] <- 1
#' sim <- ps_sim_data(setup)
#'
#' # Draw new data from the same model.
#' setup$seed <- 2
#' sim2 <- ps_sim_data(setup)
#' @export
ps_sim_setup <- function(n = 100L, nx1 = 1L, nx2 = 1L, w_levels = 2L,
                         x1_transform = identity, y_type = "binary",
                         sigma_y = 1, x1_mean = 0, x1_sd = 1, x2_p = 0.5,
                         coefficients = "random", seed = NULL,
                         stratum_weights = "default") {
  setup <- list(n = n, nx1 = nx1, nx2 = nx2, w_levels = w_levels,
    x1_transform = x1_transform, y_type = y_type, sigma_y = sigma_y,
    x1_mean = x1_mean, x1_sd = x1_sd, x2_p = x2_p,
    coefficients = coefficients, seed = seed, stratum_weights = stratum_weights)
  .ps_sim_validate_setup(setup, initialize = TRUE)
}

#' Simulate Principal Stratification Data
#'
#' Generate one dataset from a [ps_sim_setup()]. The output includes the latent
#' variables that a real study would not observe, such as the principal stratum.
#'
#' @param setup A setup from [ps_sim_setup()], which also describes the model. If
#'   `NULL`, a setup is created from `...`.
#' @param ... Arguments passed to [ps_sim_setup()]. Only allowed when `setup` is
#'   `NULL`.
#'
#' @return A list with three elements:
#'   * `data`: the observed data, with covariates `x1_1`, ..., `x2_1`, ...,
#'     instrument `Z`, uptake `W`, and outcome `Y`. The `x1` columns are not
#'     transformed.
#'   * `alldata`: the columns of `data`, plus
#'       * `x1_t_1`, ...: transformed continuous covariates.
#'       * `G`: principal stratum, labelled `"(W0,W1)"`. For binary uptake,
#'         `"(0,1)"` is a complier.
#'       * `U`: unobserved confounder.
#'       * `W0`, `W1`: uptake under Z = 0 and Z = 1.
#'       * `propensity`: P(Z = 1 | X).
#'       * `mean_y0`, `mean_y1`: expected outcome under Z = 0 and Z = 1, given the
#'         subject's covariates, stratum, and `U`.
#'   * `setup`: the setup used, which can be edited and reused.
#'
#' @seealso [ps_sim_setup()]
#' @examples
#' set.seed(10) # Fixes the random coefficients.
#' sim <- ps_sim_data(n = 200, seed = 1)
#' head(sim$data)
#'
#' # True average effect among the compliers in this sample.
#' compliers <- subset(sim$alldata, G == "(0,1)")
#' mean(compliers$mean_y1 - compliers$mean_y0)
#' @export
ps_sim_data <- function(setup = NULL, ...) {
  if (is.null(setup)) {
    setup <- ps_sim_setup(...)
  } else {
    if (length(list(...))) {
      stop("Supply either setup or setup arguments, not both.", call. = FALSE)
    }
    setup <- .ps_sim_validate_setup(setup)
  }
  n <- setup$n
  nx1 <- setup$nx1
  nx2 <- setup$nx2
  w_levels <- setup$w_levels
  y_type <- setup$y_type
  sigma_y <- setup$sigma_y
  coefficients <- setup$coefficients
  stratum_weights <- setup$stratum_weights

  .ps_sim_with_seed(setup$seed, {
    x1 <- matrix(stats::rnorm(n * nx1,
      mean = rep(setup$x1_mean, each = n),
      sd = rep(setup$x1_sd, each = n)), nrow = n, ncol = nx1)
    x2 <- matrix(stats::rbinom(n * nx2, 1L,
      prob = rep(setup$x2_p, each = n)), nrow = n, ncol = nx2)
    u <- stats::rnorm(n)
    h <- matrix(vapply(as.vector(x1), function(x) {
      value <- setup$x1_transform(x)
      if (!is.numeric(value) || length(value) != 1L || !is.finite(value)) {
        stop("x1_transform must return one finite number per value.", call. = FALSE)
      }
      as.numeric(value)
    }, numeric(1L)), nrow = n, ncol = nx1)

    # Array flattening follows R's column order: W(0) varies fastest.
    score <- .ps_sim_predictor(h, x2, u, coefficients, "g", w_levels)
    allowed <- which(as.vector(stratum_weights) > 0)
    log_score <- sweep(score[, allowed, drop = FALSE], 2L,
                       log(stratum_weights[allowed]), "+")
    mass <- exp(log_score - apply(log_score, 1L, max))
    probability <- mass / rowSums(mass)
    g <- allowed[vapply(seq_len(n), function(i) {
      sample.int(length(allowed), size = 1L, prob = probability[i, ])
    }, integer(1L))]
    w0 <- (g - 1L) %% w_levels
    w1 <- (g - 1L) %/% w_levels

    z_score <- as.vector(coefficients$z_intercept + h %*% coefficients$z_x1 +
                         x2 %*% coefficients$z_x2)
    if (any(!is.finite(z_score))) {
      stop("Instrument predictors are nonfinite; reduce coefficient magnitudes.",
           call. = FALSE)
    }
    propensity <- stats::plogis(z_score)
    z <- stats::rbinom(n, 1L, propensity)
    w <- ifelse(z == 0L, w0, w1)

    baseline <- .ps_sim_predictor(h, x2, u, coefficients, "y", w_levels)
    baseline <- baseline[cbind(seq_len(n), g)]
    mean_y0 <- baseline + coefficients$y_w[g] * w0
    mean_y1 <- baseline + coefficients$y_w[g] * w1
    if (any(!is.finite(c(mean_y0, mean_y1)))) {
      stop("Outcome predictors are nonfinite; reduce coefficient magnitudes.",
           call. = FALSE)
    }
    if (y_type == "binary") {
      mean_y0 <- stats::plogis(mean_y0)
      mean_y1 <- stats::plogis(mean_y1)
    }
    observed_mean <- ifelse(z == 0L, mean_y0, mean_y1)
    y <- if (y_type == "binary") {
      stats::rbinom(n, 1L, observed_mean)
    } else {
      stats::rnorm(n, observed_mean, sigma_y)
    }
    data <- as.data.frame(cbind(x1, x2))
    names(data) <- c(if (nx1 > 0L) paste0("x1_", seq_len(nx1)),
                     if (nx2 > 0L) paste0("x2_", seq_len(nx2)))
    data$Z <- z
    data$W <- w
    data$Y <- y
    labels <- paste0("(", (allowed - 1L) %% w_levels, ",",
                     (allowed - 1L) %/% w_levels, ")")
    alldata <- data
    for (j in seq_len(nx1)) alldata[[paste0("x1_t_", j)]] <- h[, j]
    alldata$G <- factor(g, levels = allowed, labels = labels)
    alldata$U <- u
    alldata$W0 <- w0
    alldata$W1 <- w1
    alldata$propensity <- propensity
    alldata$mean_y0 <- mean_y0
    alldata$mean_y1 <- mean_y1
    list(data = data, alldata = alldata, setup = setup)
  })
}

.ps_sim_validate_setup <- function(setup, initialize = FALSE) {
  required <- names(formals(ps_sim_setup))
  # `setup$seed <- NULL` drops the element, so restore it as an unset seed.
  if (is.list(setup) && !"seed" %in% names(setup)) setup["seed"] <- list(NULL)
  nm <- names(setup)
  if (!is.list(setup) || is.data.frame(setup) || is.null(nm) ||
      anyNA(nm) || anyDuplicated(nm) || !setequal(nm, required)) {
    stop("setup must contain exactly the named settings returned by ps_sim_setup().",
         call. = FALSE)
  }
  setup$n <- .ps_sim_integer(setup$n, "n", 1)
  setup$nx1 <- .ps_sim_integer(setup$nx1, "nx1", 0)
  setup$nx2 <- .ps_sim_integer(setup$nx2, "nx2", 0)
  setup$w_levels <- .ps_sim_integer(setup$w_levels, "w_levels", 2)
  if (!is.function(setup$x1_transform)) {
    stop("x1_transform must be a function.", call. = FALSE)
  }
  setup$y_type <- match.arg(setup$y_type, c("binary", "continuous"))
  if (!is.numeric(setup$sigma_y) || length(setup$sigma_y) != 1L ||
      !is.finite(setup$sigma_y) || setup$sigma_y <= 0) {
    stop("sigma_y must be a positive finite number.", call. = FALSE)
  }
  setup$x1_mean <- .ps_sim_parameter(setup$x1_mean, "x1_mean", setup$nx1)
  setup$x1_sd <- .ps_sim_parameter(setup$x1_sd, "x1_sd", setup$nx1, lower = 0)
  setup$x2_p <- .ps_sim_parameter(setup$x2_p, "x2_p", setup$nx2, lower = 0, upper = 1)
  if (!is.null(setup$seed)) setup$seed <- .ps_sim_integer(setup$seed, "seed", 0)
  setup$stratum_weights <- .ps_sim_support(setup$stratum_weights, setup$w_levels)
  setup$coefficients <- .ps_sim_coefficients(setup$nx1, setup$nx2, setup$w_levels,
    setup$coefficients, initialize = initialize)
  setup
}

.ps_sim_parameter <- function(value, name, count, lower = -Inf, upper = Inf) {
  if (!is.numeric(value) || !is.null(dim(value)) ||
      !length(value) %in% c(1L, count) || any(!is.finite(value)) ||
      any(value < lower | value > upper)) {
    stop(name, " must be finite numeric of length 1 or ", count,
         " with values in [", lower, ", ", upper, "].", call. = FALSE)
  }
  rep(as.numeric(value), length.out = count)
}

.ps_sim_integer <- function(x, name, lower) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < lower || x > .Machine$integer.max || x != floor(x)) {
    stop(name, " must be an integer >= ", lower,
         " and <= .Machine$integer.max.", call. = FALSE)
  }
  as.integer(x)
}

.ps_sim_with_seed <- function(seed, expr) {
  if (!is.null(seed)) {
    seed <- .ps_sim_integer(seed, "seed", 0)
    had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    if (had_seed) old_seed <- get(".Random.seed", envir = globalenv())
    on.exit({
      if (had_seed) {
        assign(".Random.seed", old_seed, envir = globalenv())
      } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
        rm(list = ".Random.seed", envir = globalenv())
      }
    }, add = TRUE)
    set.seed(seed)
  }
  force(expr)
}

.ps_sim_coefficients <- function(nx1, nx2, k, coefficients, initialize) {
  shapes <- list(
    g_intercept = c(k, k), g_x1 = c(nx1, k, k),
    g_x2 = c(nx2, k, k), g_u = c(k, k),
    z_intercept = 1L, z_x1 = nx1, z_x2 = nx2,
    y_intercept = c(k, k), y_x1 = c(nx1, k, k),
    y_x2 = c(nx2, k, k), y_u = c(k, k), y_w = c(k, k)
  )
  supplied <- is.list(coefficients) && !is.data.frame(coefficients)
  random <- identical(coefficients, "random")
  constant <- is.numeric(coefficients) && length(coefficients) == 1L &&
    is.null(dim(coefficients)) && is.finite(coefficients)
  if (!initialize && !supplied) {
    stop("setup$coefficients must be a complete named list.", call. = FALSE)
  }
  if (!supplied && !random && !constant) {
    stop("coefficients must be 'random', a finite numeric scalar, or a named list.",
         call. = FALSE)
  }
  if (supplied) {
    nm <- names(coefficients)
    if (length(coefficients) && (is.null(nm) || anyNA(nm) || any(nm == "") ||
                            anyDuplicated(nm) || any(!nm %in% names(shapes)))) {
      stop("coefficients must have unique names from the documented coefficient blocks.",
           call. = FALSE)
    }
    for (name in nm) {
      value <- coefficients[[name]]
      shape <- shapes[[name]]
      valid_shape <- if (length(shape) == 1L) {
        is.null(dim(value)) && length(value) == shape
      } else {
        identical(dim(value), as.integer(shape))
      }
      if (!is.numeric(value) || any(!is.finite(value)) || !valid_shape) {
        stop("coefficients$", name, " must be finite numeric with ",
             if (length(shape) == 1L) "length " else "dimensions ",
             paste(shape, collapse = " x "), ".", call. = FALSE)
      }
    }
    missing <- setdiff(names(shapes), nm)
    if (length(missing)) {
      if (!initialize) {
        stop("Missing coefficient blocks in setup: ", paste(missing, collapse = ", "),
             call. = FALSE)
      }
      warning("Missing coefficient blocks: ", paste(missing, collapse = ", "),
              ". Drawing them from N(0, 1).", call. = FALSE)
    }
  }
  out <- lapply(names(shapes), function(name) {
    if (supplied && name %in% names(coefficients)) return(coefficients[[name]])
    shape <- shapes[[name]]
    value <- if (constant) rep(as.numeric(coefficients), prod(shape)) else
      stats::rnorm(prod(shape))
    if (length(shape) == 1L) return(value)
    levels <- as.character(seq_len(k) - 1L)
    axes <- list(W0 = levels, W1 = levels)
    if (length(shape) == 3L) axes <- c(list(covariate = NULL), axes)
    array(value, dim = shape, dimnames = axes)
  })
  stats::setNames(out, names(shapes))
}

.ps_sim_support <- function(stratum_weights, k) {
  if (identical(stratum_weights, "default")) {
    support <- matrix(1, k, k)
    support <- if (k == 2L) 1 * (row(support) <= col(support)) else
      1 * (row(support) >= col(support))
    return(support)
  }
  if (!is.matrix(stratum_weights) || !is.numeric(stratum_weights) ||
      !identical(dim(stratum_weights), c(k, k)) ||
      any(!is.finite(stratum_weights)) || any(stratum_weights < 0) ||
      !any(stratum_weights > 0)) {
    stop("stratum_weights must be 'default' or a finite nonnegative ",
         k, " x ", k, " matrix with at least one positive entry.", call. = FALSE)
  }
  stratum_weights
}

.ps_sim_predictor <- function(h, x2, u, coefficients, prefix, k) {
  block <- function(suffix) coefficients[[paste0(prefix, "_", suffix)]]
  score <- h %*% matrix(block("x1"), nrow = ncol(h), ncol = k * k) +
    x2 %*% matrix(block("x2"), nrow = ncol(x2), ncol = k * k) +
    outer(u, as.vector(block("u")))
  score <- sweep(score, 2L, as.vector(block("intercept")), "+")
  if (any(!is.finite(score))) {
    stop("Simulation predictors are nonfinite; reduce coefficient magnitudes.",
         call. = FALSE)
  }
  score
}
