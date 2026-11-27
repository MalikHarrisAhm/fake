#' Simulation of treatment effects
#'
#' Simulates data for causal inference with known truth. Every person gets both
#' potential outcomes, \eqn{Y(0)} without treatment and \eqn{Y(1)} with it, and
#' the treatment then reveals one of them. The true average treatment effects
#' (ATE, ATT, ATC and, with an instrument, the LATE) are returned with the
#' data, so any estimator can be scored against them. Options add effects that
#' vary between people (CATE), confounding through a propensity model with a
#' target overlap, non-linear confounding, an unmeasured confounder and an
#' instrument.
#'
#' @inheritParams SimulateRegression
#' @param theta binary vector or one-column matrix indicating the predictors
#'   of the untreated outcome.
#' @param family type of outcome: \code{"gaussian"} (continuous) or
#'   \code{"binomial"} (yes or no).
#' @param ev_xy for a continuous outcome, the expected proportion of variance
#'   in the untreated outcome explained by the predictors. For a binary
#'   outcome, the expected concordance (AUC) of the untreated outcome's true
#'   probabilities.
#' @param treat_beta average treatment effect: the effect for a person whose
#'   effect modifiers are at their average (zero for simulated predictors). On
#'   the log-odds scale for a binary outcome.
#' @param theta_cate binary vector indicating the predictors that modify the
#'   treatment effect. If \code{NULL}, each predictor is a modifier with
#'   probability \code{nu_cate}.
#' @param nu_cate expected proportion of predictors that modify the treatment
#'   effect.
#' @param cate_abs range of the modifiers' coefficients, in absolute value.
#' @param treat_p expected proportion of treated people (binary treatment
#'   only).
#' @param theta_t binary vector indicating the predictors of treatment. If
#'   \code{NULL}, it is built from \code{nu_conf} and \code{nu_treat}.
#' @param nu_conf proportion of the outcome's predictors that also drive
#'   treatment, making them confounders.
#' @param nu_treat proportion of the other variables (not predictors of the
#'   outcome) that drive treatment only.
#' @param gamma_abs range of the propensity model's coefficients, in absolute
#'   value.
#' @param gamma_sign vector of possible signs for the propensity model's
#'   coefficients: -1 for negative, 1 for positive, or \code{c(-1, 1)} for
#'   both. With \code{beta_sign = 1} and \code{gamma_sign = 1}, every
#'   confounder pushes treatment and outcome the same way.
#' @param ev_t optional target for the overlap between the treated and the
#'   untreated: the expected concordance (AUC) of the true propensity's
#'   measured part, strictly between 0.5 (a randomised trial) and 1 (no
#'   overlap).
#' @param complexity form of the confounders' effects: \code{"linear"},
#'   \code{"sq"} (squared) or \code{"sin"} (sine), in both the treatment and
#'   the outcome models.
#' @param u_strength strength of an unmeasured confounder \eqn{U \sim N(0,
#'   1)}, added to both the treatment log-odds and the untreated outcome.
#'   \eqn{U} is returned, but not in \code{xdata}.
#' @param z_strength strength of a binary instrument \eqn{Z \sim
#'   Bernoulli(0.5)}, added to the treatment log-odds only.
#' @param treat_type type of treatment: \code{"binary"} (treated or not),
#'   \code{"continuous"} (a dose, centred at 0) or \code{"levels"}
#'   (\code{n_levels} ordered levels, 0 to \code{n_levels - 1}, such as
#'   dose groups). A dose or levels need \code{family = "gaussian"}.
#' @param n_levels number of ordered levels, for \code{treat_type =
#'   "levels"}.
#'
#' @details The untreated outcome is \eqn{Y(0) = g(x) \beta + u_s U +
#'   \epsilon}, where \eqn{g} applies \code{complexity} to the confounders. The
#'   individual effect is \eqn{\tau = } \code{treat_beta} \eqn{+ x \delta},
#'   with \eqn{\delta} non-zero for the modifiers, and \eqn{Y(1) = Y(0) +
#'   \tau}, so both worlds share the same noise and \eqn{\tau} is each
#'   person's exact effect. For a binary outcome, \eqn{\tau} acts on the
#'   log-odds and the effects in \code{truth} are risk differences.
#'
#'   Treatment follows a logistic propensity model, \eqn{e(x) =
#'   \mathrm{plogis}(\alpha + g(x) \gamma + u_s U + z_s Z)}, where the
#'   intercept \eqn{\alpha} is chosen so that the mean propensity is
#'   \code{treat_p}. A predictor in both the outcome and the treatment models
#'   is a confounder. With \code{ev_t}, \eqn{\gamma} is multiplied by one
#'   scaling factor so that the expected AUC of the measured part of the
#'   propensity equals the target, as \code{\link{SimulateRegression}} does for
#'   a binary outcome.
#'
#'   Treatment is drawn from potential treatments that share one uniform
#'   \eqn{V} per person: \eqn{T(z) = 1[V < e(x, u, z)]}. The instrument can
#'   only switch people on, so there are no defiers, and the compliers are the
#'   people with \eqn{T(1) > T(0)}.
#'
#'   With a dose (\code{treat_type = "continuous"}), the treatment is
#'   \eqn{g(x) \gamma + u_s U + z_s Z + \nu}, with \eqn{\nu \sim N(0, 1)}.
#'   With levels, the same score with logistic noise is cut at its quantiles
#'   into \code{n_levels} groups of about equal size. In both cases the
#'   outcome rises by \eqn{\tau} for each unit (or level) of treatment,
#'   \eqn{Y(d) = Y(0) + \tau d}, so \code{y1} is one unit above \code{y0} and
#'   the true effects are per unit: \code{ate} is the mean of \eqn{\tau},
#'   and \code{att} and \code{atc} are \code{NA}.
#'
#' @return A list with: \item{xdata}{input or simulated predictors.}
#'   \item{t}{treatment received: 0 or 1, a dose, or a level.} \item{ydata}{observed outcome: the
#'   potential outcome that matches the treatment.} \item{y0, y1}{both
#'   potential outcomes: without treatment and with it (for a dose or levels,
#'   at 0 and one unit higher).} \item{tau}{each person's treatment effect (on the
#'   log-odds scale for a binary outcome).} \item{propensity}{true probability
#'   of treatment, given everything that drives it.} \item{beta,
#'   theta}{coefficients and indicators of the outcome's predictors.}
#'   \item{delta, theta_cate}{coefficients and indicators of the effect
#'   modifiers.} \item{gamma, theta_t, alpha_t}{the propensity model.}
#'   \item{confounders}{names of the predictors in both models.}
#'   \item{t0, t1}{potential treatments without and with the instrument.}
#'   \item{truth}{the true average effects: \code{ate} (everyone),
#'   \code{att} (the treated), \code{atc} (the untreated) and \code{late}
#'   (the compliers, \code{NA} without an instrument).} \item{treat_type}{the
#'   type of treatment.} With a binary outcome:
#'   \item{p0, p1}{true outcome probabilities without and with treatment.}
#'   With \code{u_strength} or \code{z_strength}: \item{u}{the unmeasured
#'   confounder.} \item{zdata}{the instrument.}
#'
#' @family simulation functions
#'
#' @references \insertRef{dorie2019}{fake}
#'
#' @examples
#' # A randomised trial: the difference in means estimates the ATE
#' set.seed(1)
#' simul <- SimulateTreatmentEffect(n = 1000, pk = 10, treat_beta = 1)
#' simul$truth
#' mean(simul$ydata[simul$t == 1]) - mean(simul$ydata[simul$t == 0])
#'
#' # Confounding: half the outcome's predictors also drive treatment
#' set.seed(1)
#' simul <- SimulateTreatmentEffect(n = 1000, pk = 10, nu_xy = 0.4, nu_conf = 0.5, ev_t = 0.75)
#' simul$truth
#'
#' # Effects that vary between people: the ATT differs from the ATE
#' set.seed(1)
#' simul <- SimulateTreatmentEffect(n = 1000, pk = 10, nu_conf = 0.5, nu_cate = 0.3, ev_t = 0.8)
#' simul$truth
#'
#' # An unmeasured confounder and an instrument
#' set.seed(1)
#' simul <- SimulateTreatmentEffect(n = 2000, pk = 10, u_strength = 1, z_strength = 2)
#' with(simul, (mean(ydata[zdata == 1]) - mean(ydata[zdata == 0])) /
#'   (mean(t[zdata == 1]) - mean(t[zdata == 0])))
#'
#' # A dose instead of treated or not: the slope of the outcome on the dose
#' set.seed(1)
#' simul <- SimulateTreatmentEffect(n = 1000, pk = 10, treat_type = "continuous", treat_beta = 2)
#' simul$truth
#' coef(lm(simul$ydata ~ simul$t))[2]
#' @export
SimulateTreatmentEffect <- function(n = 100, pk = 10, xdata = NULL,
                                    theta = NULL, nu_xy = 0.2,
                                    beta_abs = c(0.1, 1), beta_sign = c(-1, 1), continuous = TRUE,
                                    family = c("gaussian", "binomial"), ev_xy = 0.5,
                                    treat_beta = 1,
                                    theta_cate = NULL, nu_cate = 0, cate_abs = c(0.1, 0.5),
                                    treat_p = 0.5,
                                    theta_t = NULL, nu_conf = 0, nu_treat = 0,
                                    gamma_abs = c(0.1, 1), gamma_sign = c(-1, 1), ev_t = NULL,
                                    complexity = c("linear", "sq", "sin"),
                                    u_strength = 0, z_strength = 0,
                                    treat_type = c("binary", "continuous", "levels"), n_levels = 3) {
  family <- match.arg(family)
  complexity <- match.arg(complexity)
  treat_type <- match.arg(treat_type)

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
  if (family == "gaussian" && (!is.numeric(ev_xy) || length(ev_xy) != 1 || ev_xy <= 0 || ev_xy > 1)) {
    stop("Argument 'ev_xy' must be a single proportion of explained variance, above 0 and at most 1.")
  }
  if (family == "binomial" && (!is.numeric(ev_xy) || length(ev_xy) != 1 || ev_xy <= 0.5 || ev_xy >= 1)) {
    stop("Argument 'ev_xy' must be a single concordance (AUC) strictly between 0.5 and 1 for a binary outcome.")
  }
  if (!is.null(ev_t)) {
    if (!is.numeric(ev_t) || length(ev_t) != 1 || ev_t <= 0.5 || ev_t >= 1) {
      stop("Argument 'ev_t' must be a single concordance (AUC) strictly between 0.5 and 1.")
    }
  }
  for (arg in c("nu_conf", "nu_treat", "nu_cate")) {
    value <- get(arg)
    if (!is.numeric(value) || length(value) != 1 || value < 0 || value > 1) {
      stop("Argument '", arg, "' must be a single proportion between 0 and 1.")
    }
  }
  if (!is.numeric(z_strength) || length(z_strength) != 1 || z_strength < 0) {
    stop("Argument 'z_strength' must be a single value of at least 0: the instrument can only raise the chance of treatment.")
  }
  if (!is.numeric(u_strength) || length(u_strength) != 1) {
    stop("Argument 'u_strength' must be a single value.")
  }
  if (!is.numeric(n_levels) || length(n_levels) != 1 || n_levels < 2 || n_levels != round(n_levels)) {
    stop("Argument 'n_levels' must be a whole number of at least 2.")
  }
  if (treat_type != "binary" && family != "gaussian") {
    stop("A dose or levels of treatment (treat_type) need family = \"gaussian\".")
  }
  if (treat_type != "binary" && !is.null(ev_t)) {
    stop("Argument 'ev_t' (the overlap target) is only for a binary treatment.")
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

  # Effect modifiers: tau = treat_beta + x delta
  theta_cate <- CheckIndicator(theta_cate, p = p, name = "theta_cate")
  if (is.null(theta_cate)) {
    theta_cate <- cbind(stats::rbinom(p, size = 1, prob = nu_cate))
  }
  delta <- SampleCoefficients(theta = theta_cate, beta_abs = cate_abs, beta_sign = c(-1, 1), continuous = continuous)

  # Treatment predictors: confounders (outcome predictors that also drive treatment) and treatment-only variables
  theta_t <- CheckIndicator(theta_t, p = p, name = "theta_t")
  if (is.null(theta_t)) {
    theta_t <- matrix(0, nrow = p, ncol = 1)
    outcome_ids <- which(theta[, 1] == 1)
    other_ids <- which(theta[, 1] == 0)
    if (nu_conf > 0 && length(outcome_ids) > 0) {
      theta_t[SampleSome(outcome_ids, ceiling(length(outcome_ids) * nu_conf)), 1] <- 1
    }
    if (nu_treat > 0 && length(other_ids) > 0) {
      theta_t[SampleSome(other_ids, ceiling(length(other_ids) * nu_treat)), 1] <- 1
    }
  }
  if (!is.null(ev_t) && sum(theta_t) == 0) {
    stop("Argument 'ev_t' needs at least one predictor of treatment: provide 'theta_t', or set 'nu_conf' or 'nu_treat' above 0.")
  }
  gamma <- SampleCoefficients(theta = theta_t, beta_abs = gamma_abs, beta_sign = gamma_sign, continuous = continuous)
  rownames(beta) <- rownames(theta) <- rownames(delta) <- rownames(theta_cate) <- rownames(gamma) <- rownames(theta_t) <- colnames(xdata)
  colnames(beta) <- colnames(theta) <- "outcome"
  colnames(delta) <- colnames(theta_cate) <- "modifier"
  colnames(gamma) <- colnames(theta_t) <- "treatment"
  confounders <- colnames(xdata)[theta[, 1] == 1 & theta_t[, 1] == 1]

  # Non-linear effects of the confounders, in both models
  xdata_g <- xdata
  conf_ids <- which(theta[, 1] == 1 & theta_t[, 1] == 1)
  if (complexity == "sq") {
    xdata_g[, conf_ids] <- xdata[, conf_ids]^2
  }
  if (complexity == "sin") {
    xdata_g[, conf_ids] <- sin(xdata[, conf_ids])
  }

  # Unmeasured confounder and instrument
  u <- if (u_strength != 0) stats::rnorm(n) else rep(0, n)
  zdata <- if (z_strength > 0) stats::rbinom(n, size = 1, prob = 0.5) else rep(0, n)

  # Propensity model: scaling gamma to the target overlap, then the intercept to the target share treated
  treatment_lp <- as.vector(xdata_g %*% gamma)
  if (!is.null(ev_t)) {
    scaling_factor <- TuneOverlap(treatment_lp = treatment_lp, treat_p = treat_p, ev_t = ev_t)
    gamma <- gamma * scaling_factor
    treatment_lp <- treatment_lp * scaling_factor
  }
  other_lp <- u_strength * u
  if (treat_type == "binary") {
    alpha_t <- SolveIntercept(lp = treatment_lp + other_lp + z_strength * zdata, target = treat_p)
    e0 <- stats::plogis(alpha_t + treatment_lp + other_lp)
    e1 <- stats::plogis(alpha_t + treatment_lp + other_lp + z_strength)

    # Potential treatments from one shared uniform: the instrument can only switch people on
    shared_uniform <- stats::runif(n)
    t0 <- as.numeric(shared_uniform < e0)
    t1 <- as.numeric(shared_uniform < e1)
    propensity <- ifelse(zdata == 1, e1, e0)
  } else {
    # A dose or ordered levels: the same drivers plus noise; the instrument raises the dose or score, so it only moves people up
    alpha_t <- NA
    propensity <- NULL
    if (treat_type == "continuous") {
      t0 <- treatment_lp + other_lp + stats::rnorm(n)
      t1 <- t0 + z_strength
    } else {
      latent <- treatment_lp + other_lp + stats::rlogis(n)
      cuts <- stats::quantile(latent + z_strength * zdata, probs = seq_len(n_levels - 1) / n_levels, names = FALSE)
      t0 <- findInterval(latent, cuts)
      t1 <- findInterval(latent + z_strength, cuts)
    }
  }
  t <- ifelse(zdata == 1, t1, t0)

  # Potential outcomes: both worlds share the same noise, so tau is each person's exact effect
  tau <- as.vector(treat_beta + xdata %*% delta)
  signal <- as.vector(xdata_g %*% beta)
  p0 <- p1 <- NULL
  if (family == "gaussian") {
    sigma <- ifelse(stats::var(signal) > 0, sqrt((1 - ev_xy) / ev_xy * stats::var(signal)), 1)
    y0 <- signal + u_strength * u + stats::rnorm(n, mean = 0, sd = sigma)
    y1 <- y0 + tau
    individual_effect <- tau
  } else {
    # Scaling the untreated log-odds to the target concordance, as SimulateRegression() does
    if (stats::var(signal) > 0) {
      # the expected concordance only rises with the scaling factor, so a root search on its log finds it
      auc_at <- function(log_s) ExpectedConcordance(probabilities = stats::plogis(exp(log_s) * signal))
      scaling_factor <- exp(stats::uniroot(
        f = function(x) auc_at(x) - ev_xy,
        interval = c(-5, 1), extendInt = "upX", tol = 1e-10
      )$root)
      beta <- beta * scaling_factor
      signal <- signal * scaling_factor
    }
    p0 <- stats::plogis(signal + u_strength * u)
    p1 <- stats::plogis(signal + u_strength * u + tau)
    shared_outcome_uniform <- stats::runif(n)
    y0 <- as.numeric(shared_outcome_uniform < p0)
    y1 <- as.numeric(shared_outcome_uniform < p1)
    individual_effect <- p1 - p0
  }
  ydata <- if (treat_type == "binary") ifelse(t == 1, y1, y0) else y0 + tau * t

  # The true average effects, over everyone, the treated, the untreated and the compliers
  compliers <- t1 > t0
  binary <- treat_type == "binary"
  truth <- c(
    ate = mean(individual_effect),
    att = if (binary && any(t == 1)) mean(individual_effect[t == 1]) else NA,
    atc = if (binary && any(t == 0)) mean(individual_effect[t == 0]) else NA,
    late = if (any(compliers)) mean(individual_effect[compliers]) else NA
  )

  # Preparing the output
  ydata <- cbind(ydata)
  rownames(ydata) <- rownames(xdata)
  colnames(ydata) <- "outcome"
  out <- list(
    xdata = xdata, t = t, ydata = ydata, y0 = y0, y1 = y1, tau = tau, propensity = propensity,
    beta = beta, theta = theta, delta = delta, theta_cate = theta_cate,
    gamma = gamma, theta_t = theta_t, alpha_t = alpha_t, confounders = confounders,
    t0 = t0, t1 = t1, truth = truth, family = family, complexity = complexity, treat_type = treat_type
  )
  if (treat_type == "levels") {
    out$n_levels <- n_levels
  }
  if (family == "binomial") {
    out$p0 <- p0
    out$p1 <- p1
  }
  if (u_strength != 0) {
    out$u <- u
  }
  if (z_strength > 0) {
    out$zdata <- zdata
  }

  # Defining the class
  class(out) <- "simulation_treatment"

  return(out)
}


#' Checking a binary indicator
#'
#' @param indicator \code{NULL}, or a binary vector or one-column matrix.
#' @param p number of predictors.
#' @param name name of the argument, for the error message.
#'
#' @return \code{NULL}, or a one-column binary matrix.
#'
#' @keywords internal
CheckIndicator <- function(indicator, p, name) {
  if (is.null(indicator)) {
    return(NULL)
  }
  indicator <- as.matrix(indicator)
  if (ncol(indicator) != 1 || nrow(indicator) != p) {
    stop("Argument '", name, "' must have one entry per predictor (", p, ").")
  }
  return(ifelse(indicator != 0, yes = 1, no = 0))
}


#' Sampling some elements of a vector
#'
#' Unlike \code{sample(x, size)}, this treats a single element as a vector of
#' length one.
#'
#' @param x vector of elements.
#' @param size number of elements to keep.
#'
#' @return A vector of \code{min(size, length(x))} elements.
#'
#' @keywords internal
SampleSome <- function(x, size) {
  x[sample.int(length(x), size = min(size, length(x)))]
}


#' Intercept giving a target mean probability
#'
#' @param lp vector of linear predictors, without the intercept.
#' @param target target mean of \code{plogis(intercept + lp)}.
#'
#' @return The intercept.
#'
#' @keywords internal
SolveIntercept <- function(lp, target) {
  stats::uniroot(
    f = function(a) mean(stats::plogis(a + lp)) - target,
    interval = stats::qlogis(target) + c(-1, 1), extendInt = "yes", tol = 1e-10
  )$root
}


#' Scaling factor for a target overlap
#'
#' Finds the factor \eqn{s} such that the propensity
#' \eqn{\mathrm{plogis}(\alpha(s) + s \times lp)}, with its intercept
#' \eqn{\alpha(s)} giving a mean of \code{treat_p}, has an expected
#' concordance (AUC) of \code{ev_t}.
#'
#' @param treatment_lp vector of linear predictors of treatment.
#' @param treat_p target proportion of treated people.
#' @param ev_t target expected concordance.
#'
#' @return The scaling factor.
#'
#' @keywords internal
TuneOverlap <- function(treatment_lp, treat_p, ev_t) {
  auc_at <- function(log_s) {
    s <- exp(log_s)
    a <- SolveIntercept(lp = s * treatment_lp, target = treat_p)
    ExpectedConcordance(probabilities = stats::plogis(a + s * treatment_lp))
  }
  log_s <- stats::uniroot(
    f = function(x) auc_at(x) - ev_t,
    interval = c(-5, 1), extendInt = "upX", tol = 1e-10
  )$root
  return(exp(log_s))
}
