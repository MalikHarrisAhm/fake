#' Simulation of mediation
#'
#' Simulates data where an exposure acts on an outcome both directly and
#' through one or more mediators, with the direct and indirect effects known.
#' Each person gets their mediators and outcome with the exposure at 0 and at 1
#' (one unit more, for a dose or levels), sharing the same noise, so the
#' natural direct and indirect effects are known exactly. With many mediators,
#' of which only a few truly mediate, it mimics high-dimensional mediation, as
#' in omics data.
#'
#' @inheritParams SimulateTreatmentEffect
#' @param ev_xy expected proportion of variance in the outcome explained by
#'   the exposure, the mediators and the predictors.
#' @param exposure_type type of exposure: \code{"binary"} (exposed or not),
#'   \code{"continuous"} (a dose, centred at 0) or \code{"levels"}
#'   (\code{n_levels} ordered levels, 0 to \code{n_levels - 1}).
#' @param treat_p expected proportion of exposed people (binary exposure
#'   only).
#' @param n_levels number of ordered levels, for \code{exposure_type =
#'   "levels"}.
#' @param theta_t binary vector indicating the predictors of the exposure. If
#'   \code{NULL}, it is built from \code{nu_conf}.
#' @param nu_conf proportion of the outcome's predictors that also drive the
#'   exposure, making them confounders.
#' @param gamma_abs range of the exposure model's coefficients, in absolute
#'   value.
#' @param gamma_sign vector of possible signs for the exposure model's
#'   coefficients.
#' @param pm number of mediators.
#' @param theta_m binary vector indicating the true mediators. If
#'   \code{NULL}, each mediator is a true mediator with probability
#'   \code{nu_m}.
#' @param nu_m expected proportion of mediators that are true mediators.
#' @param a_abs range of the exposure's effects on the true mediators, in
#'   absolute value.
#' @param a_sign vector of possible signs for those effects.
#' @param b_abs range of the true mediators' effects on the outcome, in
#'   absolute value.
#' @param b_sign vector of possible signs for those effects.
#' @param direct direct effect of the exposure on the outcome, per unit of
#'   exposure.
#'
#' @details The exposure \eqn{A} depends on the confounders: a logistic model
#'   whose intercept gives a mean probability of \code{treat_p} for a binary
#'   exposure, the same score plus \eqn{N(0, 1)} noise for a dose, and that
#'   score with logistic noise cut at its quantiles into groups of about equal
#'   size for levels. Each mediator is \eqn{M_j = a_j A + e_j}, with \eqn{e_j
#'   \sim N(0, 1)}, and the outcome is \eqn{Y = d A + \sum_j b_j M_j + x \beta
#'   + \epsilon}, where \eqn{d} is \code{direct} and the noise
#'   \eqn{\epsilon} is sized so that the exposure, mediators and predictors
#'   explain a proportion \code{ev_xy} of the outcome's variance. The
#'   effects \eqn{a_j} and \eqn{b_j} are non-zero only for the true
#'   mediators.
#'
#'   Every person's mediators and outcome are also computed with the exposure
#'   at 0 and at 1, with the same \eqn{e_j} and \eqn{\epsilon}. As there are
#'   no interactions, the natural direct effect is \eqn{d}, the natural
#'   indirect effect is \eqn{\sum_j a_j b_j}, and the total effect is their
#'   sum, for every person (VanderWeele, 2015). For a dose or levels, these
#'   are effects per unit of exposure. In linear models, the indirect effect
#'   is also the product of coefficients of Baron and Kenny (1986).
#'
#' @return A list with: \item{xdata}{input or simulated predictors.}
#'   \item{exposure}{the exposure: 0 or 1, a dose, or a level.}
#'   \item{mdata}{the mediators, one column each.} \item{ydata}{observed
#'   outcome.} \item{truth}{the true average effects per unit of exposure:
#'   \code{total}, \code{direct} and \code{indirect}.}
#'   \item{indirect_by}{each mediator's indirect effect, \eqn{a_j b_j}.}
#'   \item{a, b}{effects of the exposure on the mediators, and of the
#'   mediators on the outcome.} \item{theta_m}{indicators of the true
#'   mediators.} \item{beta, theta}{coefficients and indicators of the
#'   outcome's predictors.} \item{gamma, theta_t}{the exposure model.}
#'   \item{confounders}{names of the predictors in both models.}
#'   \item{propensity}{true probability of exposure (binary exposure only).}
#'   \item{y00, y10, y11}{each person's outcome with the exposure and the
#'   mediators at (0, 0), (1, 0) and (1, 1): \code{y10 - y00} is the direct
#'   effect and \code{y11 - y10} the indirect effect.}
#'   \item{exposure_type}{the type of exposure.}
#'
#' @family simulation functions
#'
#' @references \insertRef{vanderweele2015}{fake}
#'
#'   \insertRef{baron1986}{fake}
#'
#'   \insertRef{zhang2016}{fake}
#'
#' @examples
#' # One mediator: the direct and indirect effects are known
#' set.seed(1)
#' simul <- SimulateMediation(n = 1000, pk = 10, direct = 0.5)
#' simul$truth
#'
#' # The product of coefficients estimates the indirect effect
#' a_hat <- coef(lm(simul$mdata[, 1] ~ simul$exposure + simul$xdata))[2]
#' fit <- lm(simul$ydata ~ simul$exposure + simul$mdata + simul$xdata)
#' c(direct = unname(coef(fit)[2]), indirect = unname(a_hat * coef(fit)[3]))
#'
#' # Many mediators, a few of them true: like omics data
#' set.seed(1)
#' simul <- SimulateMediation(n = 500, pk = 10, pm = 100, nu_m = 0.05, exposure_type = "continuous")
#' simul$truth
#' which(simul$theta_m[, 1] == 1)
#' @export
SimulateMediation <- function(n = 100, pk = 10, xdata = NULL,
                              theta = NULL, nu_xy = 0.2,
                              beta_abs = c(0.1, 1), beta_sign = c(-1, 1), continuous = TRUE,
                              ev_xy = 0.5,
                              exposure_type = c("binary", "continuous", "levels"), treat_p = 0.5, n_levels = 3,
                              theta_t = NULL, nu_conf = 0, gamma_abs = c(0.1, 1), gamma_sign = c(-1, 1),
                              pm = 1, theta_m = NULL, nu_m = 1,
                              a_abs = c(0.5, 1), a_sign = c(-1, 1),
                              b_abs = c(0.5, 1), b_sign = c(-1, 1),
                              direct = 0.5) {
  exposure_type <- match.arg(exposure_type)

  # Checking that either n and pk or xdata are provided
  if (is.null(xdata)) {
    if (is.null(pk) | is.null(n)) {
      stop("Argument 'xdata' must be provided if 'pk' and 'n' are not provided.")
    }
  }

  # Checking other inputs
  if (!is.numeric(treat_p) || length(treat_p) != 1 || treat_p <= 0 || treat_p >= 1) {
    stop("Argument 'treat_p' must be a single proportion strictly between 0 and 1.")
  }
  if (!is.numeric(ev_xy) || length(ev_xy) != 1 || ev_xy <= 0 || ev_xy > 1) {
    stop("Argument 'ev_xy' must be a single proportion of explained variance, above 0 and at most 1.")
  }
  for (arg in c("nu_conf", "nu_m")) {
    value <- get(arg)
    if (!is.numeric(value) || length(value) != 1 || value < 0 || value > 1) {
      stop("Argument '", arg, "' must be a single proportion between 0 and 1.")
    }
  }
  if (!is.numeric(pm) || length(pm) != 1 || pm < 1 || pm != round(pm)) {
    stop("Argument 'pm' must be a whole number of mediators, at least 1.")
  }
  if (!is.numeric(n_levels) || length(n_levels) != 1 || n_levels < 2 || n_levels != round(n_levels)) {
    stop("Argument 'n_levels' must be a whole number of at least 2.")
  }
  if (!is.numeric(direct) || length(direct) != 1) {
    stop("Argument 'direct' must be a single value.")
  }

  # Creating the predictors if not provided as input
  if (!is.null(xdata)) {
    xdata <- as.matrix(xdata)
    n <- nrow(xdata)
    p <- ncol(xdata)
    if (is.null(colnames(xdata))) {
      colnames(xdata) <- paste0("var", 1:p)
    }
  } else {
    p <- sum(pk)
    xsimul <- SimulateGraphical(
      n = n, pk = pk, theta = NULL,
      implementation = HugeAdjacency, topology = "random",
      nu_within = 0, nu_between = 0, nu_mat = NULL,
      v_within = 0, v_between = 0,
      v_sign = c(-1, 1), continuous = TRUE,
      pd_strategy = "diagonally_dominant", ev_xx = NULL, scale_ev = TRUE,
      u_list = c(1e-10, 1), tol = .Machine$double.eps^0.25,
      scale = TRUE, output_matrices = FALSE
    )
    xdata <- xsimul$data
  }

  # Outcome predictors and coefficients, as in SimulateRegression()
  theta <- CheckIndicator(theta, p = p, name = "theta")
  if (is.null(theta)) {
    theta <- SamplePredictors(pk = p, q = 1, nu = nu_xy, orthogonal = FALSE)
  }
  beta <- SampleCoefficients(theta = theta, beta_abs = beta_abs, beta_sign = beta_sign, continuous = continuous)

  # Exposure predictors: the confounders are outcome predictors that also drive the exposure
  theta_t <- CheckIndicator(theta_t, p = p, name = "theta_t")
  if (is.null(theta_t)) {
    theta_t <- matrix(0, nrow = p, ncol = 1)
    outcome_ids <- which(theta[, 1] == 1)
    if (nu_conf > 0 && length(outcome_ids) > 0) {
      theta_t[SampleSome(outcome_ids, ceiling(length(outcome_ids) * nu_conf)), 1] <- 1
    }
  }
  gamma <- SampleCoefficients(theta = theta_t, beta_abs = gamma_abs, beta_sign = gamma_sign, continuous = continuous)
  rownames(beta) <- rownames(theta) <- rownames(gamma) <- rownames(theta_t) <- colnames(xdata)
  colnames(beta) <- colnames(theta) <- "outcome"
  colnames(gamma) <- colnames(theta_t) <- "exposure"
  confounders <- colnames(xdata)[theta[, 1] == 1 & theta_t[, 1] == 1]

  # The exposure: exposed or not, a dose, or ordered levels
  exposure_lp <- as.vector(xdata %*% gamma)
  propensity <- NULL
  if (exposure_type == "binary") {
    alpha_t <- SolveIntercept(lp = exposure_lp, target = treat_p)
    propensity <- stats::plogis(alpha_t + exposure_lp)
    exposure <- as.numeric(stats::runif(n) < propensity)
  } else if (exposure_type == "continuous") {
    exposure <- exposure_lp + stats::rnorm(n)
  } else {
    latent <- exposure_lp + stats::rlogis(n)
    cuts <- stats::quantile(latent, probs = seq_len(n_levels - 1) / n_levels, names = FALSE)
    exposure <- findInterval(latent, cuts)
  }

  # Mediators: the true ones are moved by the exposure and move the outcome
  theta_m <- CheckIndicator(theta_m, p = pm, name = "theta_m")
  if (is.null(theta_m)) {
    theta_m <- cbind(stats::rbinom(pm, size = 1, prob = nu_m))
  }
  a <- SampleCoefficients(theta = theta_m, beta_abs = a_abs, beta_sign = a_sign, continuous = continuous)
  b <- SampleCoefficients(theta = theta_m, beta_abs = b_abs, beta_sign = b_sign, continuous = continuous)
  mediator_names <- paste0("med", seq_len(pm))
  rownames(a) <- rownames(b) <- rownames(theta_m) <- mediator_names
  colnames(a) <- "a"
  colnames(b) <- "b"
  colnames(theta_m) <- "mediator"
  e <- matrix(stats::rnorm(n * pm), nrow = n, ncol = pm)
  m0 <- e
  m1 <- e + matrix(a[, 1], nrow = n, ncol = pm, byrow = TRUE)
  mdata <- e + outer(exposure, a[, 1])
  dimnames(mdata) <- list(rownames(xdata), mediator_names)

  # Outcome: direct effect, mediators and predictors, with the noise sized to the target explained variance
  signal_x <- as.vector(xdata %*% beta)
  signal <- direct * exposure + as.vector(mdata %*% b) + signal_x
  sigma <- ifelse(stats::var(signal) > 0, sqrt((1 - ev_xy) / ev_xy * stats::var(signal)), 1)
  epsilon <- stats::rnorm(n, mean = 0, sd = sigma)
  ydata <- cbind(signal + epsilon)
  rownames(ydata) <- rownames(xdata)
  colnames(ydata) <- "outcome"

  # Both worlds share the noise, so every person's direct and indirect effects are exact
  y00 <- as.vector(m0 %*% b) + signal_x + epsilon
  y10 <- direct + y00
  y11 <- direct + as.vector(m1 %*% b) + signal_x + epsilon
  truth <- c(total = mean(y11 - y00), direct = mean(y10 - y00), indirect = mean(y11 - y10))
  indirect_by <- a[, 1] * b[, 1]

  # Preparing the output
  out <- list(
    xdata = xdata, exposure = exposure, mdata = mdata, ydata = ydata, truth = truth, indirect_by = indirect_by,
    a = a, b = b, theta_m = theta_m, beta = beta, theta = theta, gamma = gamma, theta_t = theta_t,
    confounders = confounders, propensity = propensity, y00 = y00, y10 = y10, y11 = y11,
    exposure_type = exposure_type
  )

  # Defining the class
  class(out) <- "simulation_mediation"

  return(out)
}
