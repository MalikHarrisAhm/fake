#' Simulation of survival data
#'
#' Simulates time-to-event data with known truth: predictors, the regression
#' coefficients of a Cox proportional hazards model, event times drawn by
#' inverting the cumulative hazard, and censoring. Options give a target
#' censored share, an administrative end of follow-up, interval censoring and a
#' target incidence.
#'
#' @inheritParams SimulateRegression
#' @param theta binary vector or one-column matrix with one entry per
#'   predictor. A nonzero entry indicates that the predictor acts on the
#'   hazard.
#' @param nu_xy expected proportion of predictors acting on the hazard.
#' @param baseline shape of the baseline hazard: \code{"exponential"}
#'   (constant), \code{"weibull"} (rising if \code{rho > 1}, falling if
#'   \code{rho < 1}) or \code{"gompertz"} (rising exponentially with time, at
#'   rate \code{alpha}).
#' @param lambda baseline rate.
#' @param rho Weibull shape. Ignored by the other baselines.
#' @param alpha Gompertz rate of increase. Ignored by the other baselines.
#' @param incidence optional target share of people having the event by the
#'   end of follow-up. If provided, \code{lambda} is replaced by the baseline
#'   rate that gives this expected incidence, given the simulated predictors.
#'   Requires a finite \code{follow_up}.
#' @param censoring optional target for the overall share of censored people,
#'   from 0 up to (not including) 1. Random censoring times are drawn from an
#'   exponential distribution whose rate is chosen so the censored share hits
#'   the target, together with any administrative censoring at
#'   \code{follow_up}.
#' @param follow_up administrative end of follow-up: anyone still event-free
#'   at that time is censored there. A single value, or one value per person.
#' @param visits optional time between check-up visits. If provided, the
#'   output also gives interval-censored data: the event is only known to lie
#'   between the last visit without it (\code{left}) and the first visit that
#'   found it (\code{right}).
#'
#' @details The hazard for a person with predictors \eqn{x} is \eqn{h(t | x)
#'   = h_0(t) \exp(x \beta)}, where the baseline cumulative hazard
#'   \eqn{H_0(t)} is \eqn{\lambda t} (exponential), \eqn{\lambda t^\rho}
#'   (Weibull) or \eqn{(\lambda / \alpha)(e^{\alpha t} - 1)} (Gompertz).
#'
#'   Event times are drawn by inversion (Bender, Augustin and Blettner, 2005):
#'   \eqn{-\log U} for a uniform \eqn{U} is the cumulative hazard at which the
#'   event happens, so \eqn{T = H_0^{-1}(-\log U / \exp(x \beta))}.
#'
#'   To hit a target censored share, the censoring draws are fixed first and
#'   \code{\link[stats]{uniroot}} then searches for the rate, so the share is
#'   hit to within one person.
#'
#' @return A list with: \item{xdata}{input or simulated predictor data.}
#'   \item{time}{observed times: the event time, or the censoring time for
#'   censored people.} \item{status}{0 for censored, 1 for an event.}
#'   \item{beta}{matrix of true log hazard ratios.} \item{theta}{binary matrix
#'   of true predictors.} \item{lp}{matrix of true linear predictors.}
#'   \item{event_time}{true event times, before censoring.}
#'   \item{censor_time}{censoring times (\code{Inf} if never censored).}
#'   \item{baseline, lambda, rho, alpha}{the baseline hazard and its
#'   parameters.} \item{censoring_rate}{rate of the random censoring found to
#'   hit \code{censoring} (0 if none).} With \code{visits}: \item{left,
#'   right}{bounds of the interval-censored event times (\code{right} is
#'   \code{Inf} if the event was never found).}
#'
#' @family simulation functions
#'
#' @references \insertRef{bender2005}{fake}
#'
#' @examples
#' # Weibull baseline, 30% censored
#' set.seed(1)
#' simul <- SimulateSurvival(n = 300, pk = 10, baseline = "weibull", rho = 1.5, censoring = 0.3)
#' head(cbind(time = simul$time, status = simul$status))
#' mean(simul$status == 0)
#'
#' # The Cox model recovers the true log hazard ratios
#' library(survival)
#' fit <- coxph(Surv(simul$time, simul$status) ~ simul$xdata)
#' cbind(true = simul$beta[, 1], estimate = coef(fit))
#'
#' # A target incidence of 10% over 5 years of follow-up
#' set.seed(1)
#' simul <- SimulateSurvival(n = 1000, pk = 10, incidence = 0.1, follow_up = 5)
#' mean(simul$status)
#' @export
SimulateSurvival <- function(n = 100, pk = 10, xdata = NULL,
                             theta = NULL, nu_xy = 0.2,
                             beta_abs = c(0.1, 1), beta_sign = c(-1, 1), continuous = TRUE,
                             baseline = c("exponential", "weibull", "gompertz"),
                             lambda = 0.1, rho = 1, alpha = 0.1,
                             incidence = NULL,
                             censoring = NULL, follow_up = Inf, visits = NULL) {
  baseline <- match.arg(baseline)

  # Checking that either n and pk or xdata are provided
  if (is.null(xdata)) {
    if (is.null(pk) | is.null(n)) {
      stop("Argument 'xdata' must be provided if 'pk' and 'n' are not provided.")
    }
  }

  # Checking the baseline hazard
  if (!is.numeric(lambda) || length(lambda) != 1 || lambda <= 0) {
    stop("Argument 'lambda' must be a single positive baseline rate.")
  }
  if (!is.numeric(rho) || length(rho) != 1 || rho <= 0) {
    stop("Argument 'rho' must be positive.")
  }
  if (!is.numeric(alpha) || length(alpha) != 1 || alpha <= 0) {
    stop("Argument 'alpha' must be positive.")
  }

  # Checking the censoring
  if (!is.null(censoring)) {
    if (!is.numeric(censoring) || length(censoring) != 1 || censoring < 0 || censoring >= 1) {
      stop("Argument 'censoring' must be a single proportion, at least 0 and below 1.")
    }
  }
  if (!is.numeric(follow_up) || any(follow_up <= 0)) {
    stop("Argument 'follow_up' must be positive.")
  }
  if (!is.null(visits)) {
    if (!is.numeric(visits) || length(visits) != 1 || visits <= 0) {
      stop("Argument 'visits' must be a single positive time between visits.")
    }
  }

  # Checking the target incidence
  if (!is.null(incidence)) {
    if (!is.numeric(incidence) || length(incidence) != 1 || incidence <= 0 || incidence >= 1) {
      stop("Argument 'incidence' must be a single proportion strictly between 0 and 1.")
    }
    if (any(!is.finite(follow_up))) {
      stop("Argument 'incidence' needs a finite 'follow_up': the share of events is measured by the end of follow-up.")
    }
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
  if (!length(follow_up) %in% c(1, n)) {
    stop("Argument 'follow_up' must have length 1 or one value per person.")
  }
  follow_up <- rep_len(follow_up, n)

  # Checking theta if provided
  if (!is.null(theta)) {
    if (is.vector(theta)) {
      theta <- cbind(theta)
    }
    theta <- as.matrix(theta)
    if (ncol(theta) != 1) {
      stop("Argument 'theta' must have one column.")
    }
    if (nrow(theta) != p) {
      stop("Argument 'theta' must have one row per predictor.")
    }
    theta <- ifelse(theta != 0, yes = 1, no = 0)
  }

  # Sampling the true predictors, as SimulateRegression() does
  if (is.null(theta)) {
    theta <- SamplePredictors(pk = p, q = 1, nu = nu_xy, orthogonal = FALSE)
  }

  # Sampling the log hazard ratios, as SimulateRegression() samples regression coefficients
  beta <- SampleCoefficients(theta = theta, beta_abs = beta_abs, beta_sign = beta_sign, continuous = continuous)
  rownames(beta) <- rownames(theta) <- colnames(xdata)
  colnames(beta) <- colnames(theta) <- "cause1"

  # True linear predictor
  lp <- LinearPredictor(xdata = xdata, beta = beta)

  # Baseline cumulative hazard and its inverse
  H0 <- function(t) {
    switch(baseline,
      exponential = lambda * t,
      weibull = lambda * t^rho,
      gompertz = lambda / alpha * (exp(alpha * t) - 1)
    )
  }
  H0inv <- function(h) {
    switch(baseline,
      exponential = h / lambda,
      weibull = (h / lambda)^(1 / rho),
      gompertz = log(1 + alpha * h / lambda) / alpha
    )
  }

  # Choosing the baseline rate that gives the target incidence by the end of follow-up
  if (!is.null(incidence)) {
    # every baseline is proportional to lambda, so the expected incidence rises with log(lambda)
    expected_incidence <- function(log_rate) {
      mean(1 - exp(-exp(log_rate) * H0(follow_up) / lambda * exp(lp[, 1])))
    }
    log_rate <- stats::uniroot(
      f = function(x) expected_incidence(x) - incidence,
      interval = c(-10, 0), extendInt = "upX", tol = 1e-10
    )$root
    lambda <- exp(log_rate)
  }

  # Drawing the cumulative hazard at which each event happens: -log(U) is exponential with rate 1
  Hstar <- -log(stats::runif(n))

  # Event times by inversion
  event_time <- as.numeric(H0inv(Hstar / exp(lp[, 1])))

  # Censoring: administrative at follow_up, and random to hit the target share
  censor_time <- follow_up
  censoring_rate <- 0
  if (!is.null(censoring)) {
    share_at_cut <- mean(event_time > follow_up)
    if (share_at_cut > censoring) {
      stop(
        "Arguments 'censoring' and 'follow_up' are not compatible: 'follow_up' alone already censors ",
        round(100 * share_at_cut, 1), "% of people, more than the target 'censoring' (", round(100 * censoring, 1), "%)."
      )
    }
    if (censoring > share_at_cut) {
      # Fixing the censoring draws first, so the censored share is a fixed (step) function of the rate
      unit_draws <- stats::rexp(n)
      censored_share <- function(log_rate) mean(event_time > pmin(unit_draws / exp(log_rate), follow_up))
      typical <- log(1 / stats::median(event_time))
      log_rate <- stats::uniroot(
        f = function(x) censored_share(x) - censoring,
        interval = c(typical - 15, typical), extendInt = "upX", tol = 1e-12
      )$root
      censoring_rate <- exp(log_rate)
      censor_time <- pmin(unit_draws / censoring_rate, follow_up)
    }
  }
  time <- pmin(event_time, censor_time)
  status <- ifelse(event_time <= censor_time, 1, 0)

  # Preparing the output
  rownames(lp) <- rownames(xdata)
  colnames(lp) <- colnames(beta)
  out <- list(
    xdata = xdata, time = time, status = status, beta = beta, theta = theta, lp = lp,
    event_time = event_time, censor_time = censor_time,
    baseline = baseline, lambda = lambda, rho = rho, alpha = alpha,
    censoring_rate = censoring_rate
  )

  # Interval censoring: the event is only found at the next visit
  if (!is.null(visits)) {
    found_at <- ceiling(event_time / visits) * visits
    found <- (status > 0) & (found_at <= censor_time)
    out$left <- ifelse(found, found_at - visits, floor(time / visits) * visits)
    out$right <- ifelse(found, found_at, Inf)
  }

  # Defining the class
  class(out) <- "simulation_survival"

  return(out)
}


#' True linear predictors
#'
#' Computes \eqn{x \beta} for each column of \code{beta}.
#'
#' @param xdata matrix of predictors.
#' @param beta matrix of coefficients.
#'
#' @return A matrix with one row per person and one column per column of
#'   \code{beta}.
#'
#' @keywords internal
LinearPredictor <- function(xdata, beta) {
  xdata %*% beta
}
