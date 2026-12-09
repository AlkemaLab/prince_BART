#' Impute Potential Outcomes for Compliers
#'
#' Imputes potential outcomes Y(0) and Y(1) for compliers based on
#' posterior samples from a fitted prince_bart model. Used internally
#' by sample-based estimand functions.
#'
#' @param prince_bart_fit A fitted object from \code{prince_BART}.
#'
#' @return A list of chains, each containing iteration-by-unit matrices:
#'   \item{y0}{Imputed Y(0) for compliers}
#'   \item{y1}{Imputed Y(1) for compliers}
#'   \item{cy0}{Imputed Y(0) with induced correlation}
#'   \item{cy1}{Imputed Y(1) with induced correlation}
#'
#' @keywords internal
imput_potentialoutcomes_c <- function(prince_bart_fit) {
  Y <- prince_bart_fit$data$Y
  Z <- prince_bart_fit$data$Z
  lapply(prince_bart_fit$chains, function(chain) {
    my0 <- chain$m_y0c
    my1 <- chain$m_y1c
    n_iter <- nrow(my0)
    y_observed <- matrix(rep(Y, each = n_iter), nrow = n_iter)

    draw_binary <- function(prob) {
      matrix(stats::rbinom(length(prob), 1, as.vector(prob)),
        nrow = n_iter, ncol = length(Y))
    }
    y0 <- draw_binary(my0)
    y1 <- draw_binary(my1)
    y0[, Z == 0] <- y_observed[, Z == 0, drop = FALSE]
    y1[, Z == 1] <- y_observed[, Z == 1, drop = FALSE]

    k0 <- (my0 / (my1 + .0001)) * (my0 < my1) +
      ((1 - my0) / (1 - my1 + .0001)) * (my0 > my1)
    k1 <- (my1 / (my0 + .0001)) * (my1 < my0) +
      ((1 - my1) / (1 - my0 + .0001)) * (my1 > my0)
    mu0cc <- my0 + (y_observed - my1) * k0
    mu1cc <- my1 + (y_observed - my0) * k1
    cy0 <- draw_binary(mu0cc)
    cy1 <- draw_binary(mu1cc)
    cy0[, Z == 0] <- y_observed[, Z == 0, drop = FALSE]
    cy1[, Z == 1] <- y_observed[, Z == 1, drop = FALSE]

    list(y0 = y0, y1 = y1, cy0 = cy0, cy1 = cy1)
  })
}
