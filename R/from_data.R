#' Simulation of data mimicking a real dataset
#'
#' Simulates synthetic data that looks like a real dataset: each variable keeps
#' its distribution (its margin), and pairs of variables keep approximately
#' their rank correlations. It uses a Gaussian copula: correlated normal data
#' are turned into uniforms, then into each variable's own values. Continuous,
#' binary, ordered and unordered categorical variables are handled, missing
#' values are kept at their observed rate, and no real row is copied.
#'
#' @param data data frame (or matrix) to mimic. Columns can be numeric,
#'   integer, logical, factor (ordered or not) or character.
#' @param n number of synthetic rows. By default, the number of rows of
#'   \code{data}.
#' @param smooth logical indicating whether continuous variables take new
#'   values interpolated between the observed ones (\code{smooth=TRUE}) or
#'   only values that were observed (\code{smooth=FALSE}).
#' @param max_discrete numeric variables with at most this many distinct
#'   values are treated as discrete, so their exact values and proportions
#'   are kept.
#' @param n_draws number of draws used to find the latent correlation behind
#'   each pair that involves a discrete variable.
#'
#' @details For each pair of variables, the latent normal correlation
#'   \eqn{\rho} is chosen so that the synthetic rank (Spearman) correlation
#'   matches the real one: \eqn{\rho = 2 \sin(\pi \rho_S / 6)} for two
#'   continuous variables, and a root search for pairs involving a discrete
#'   variable, where cutting into categories shrinks the correlation (the
#'   NORTA approach of Cario and Nelson, 1997). The matrix of these
#'   correlations is repaired if it isn't positive definite, which shrinks
#'   them a little. Discrete variables are thresholds on their latent normal:
#'   a binary variable is one threshold, and a variable with \eqn{K} ordered
#'   categories is \eqn{K - 1} thresholds at the normal quantiles of the
#'   cumulative proportions. Unordered categories are ordered by decreasing
#'   frequency, so their associations with other variables are only roughly
#'   kept.
#'
#'   A Gaussian copula keeps only pairwise, monotone dependence: it has no
#'   tail dependence (joint extremes are rarer than in many real data), and a
#'   U-shaped relationship, whose correlation is near zero, disappears.
#'
#' @return A list with: \item{data}{the synthetic data, with the same columns
#'   and types as \code{data}.} \item{real}{the real data.} \item{R}{the
#'   latent correlation matrix used to simulate (the ground truth of the
#'   synthetic data).} \item{types}{the type of each variable:
#'   \code{"continuous"}, \code{"binary"}, \code{"ordinal"} or
#'   \code{"nominal"}.} \item{target_cor}{the real data's rank correlations.}
#'
#' @family simulation functions
#'
#' @references \insertRef{sklar1959}{fake}
#'
#'   \insertRef{cario1997}{fake}
#'
#' @examples
#' # Mimicking a dataset with continuous, binary and categorical columns
#' set.seed(1)
#' real <- data.frame(
#'   age = round(rnorm(200, 60, 10)),
#'   bmi = rlnorm(200, log(27), 0.15),
#'   smoker = rbinom(200, 1, 0.3) == 1,
#'   stage = factor(sample(c("I", "II", "III"), 200, replace = TRUE), ordered = TRUE)
#' )
#' simul <- SimulateFromData(real)
#' head(simul$data)
#' # The latent correlations behind the synthetic data
#' round(simul$R, 2)
#' @export
SimulateFromData <- function(data, n = NULL, smooth = TRUE, max_discrete = 10, n_draws = 10000) {
  # Checking the inputs
  if (is.matrix(data)) {
    data <- as.data.frame(data)
  }
  if (!is.data.frame(data) || nrow(data) < 3 || ncol(data) < 1) {
    stop("Argument 'data' must be a data frame (or matrix) with at least 3 rows.")
  }
  if (is.null(colnames(data))) {
    colnames(data) <- paste0("var", 1:ncol(data))
  }
  if (is.null(n)) {
    n <- nrow(data)
  }
  if (!is.numeric(n) || length(n) != 1 || n < 1) {
    stop("Argument 'n' must be a positive number of rows.")
  }
  supported <- vapply(data, function(x) is.numeric(x) || is.logical(x) || is.factor(x) || is.character(x), logical(1))
  if (!all(supported)) {
    stop("Argument 'data' has columns of a type that isn't supported (", paste(names(data)[!supported], collapse = ", "), "): use numeric, logical, factor or character columns.")
  }
  p <- ncol(data)

  # Describing each margin: its type, and its values (continuous) or levels and proportions (discrete)
  margins <- lapply(data, DescribeMargin, max_discrete = max_discrete)
  types <- vapply(margins, function(m) m$type, character(1))

  # Each variable as numeric codes, in the order used on the latent scale
  codes <- vapply(seq_len(p), function(j) MarginCodes(data[[j]], margins[[j]]), numeric(nrow(data)))
  colnames(codes) <- colnames(data)

  # Target rank correlations, from pairwise complete observations
  target_cor <- suppressWarnings(stats::cor(codes, method = "spearman", use = "pairwise.complete.obs"))
  target_cor[is.na(target_cor)] <- 0
  diag(target_cor) <- 1

  # Latent correlations: a formula for two continuous variables, a root search otherwise (NORTA)
  R <- diag(p)
  dimnames(R) <- list(colnames(data), colnames(data))
  if (p > 1) {
    z1 <- stats::rnorm(n_draws)
    z2 <- stats::rnorm(n_draws)
    for (j in 1:(p - 1)) {
      for (k in (j + 1):p) {
        R[j, k] <- R[k, j] <- LatentCorrelation(
          target = target_cor[j, k], margin_j = margins[[j]], margin_k = margins[[k]], z1 = z1, z2 = z2
        )
      }
    }
  }

  # Repairing the matrix if it isn't positive definite
  eig <- eigen(R, symmetric = TRUE)
  if (min(eig$values) < 1e-6) {
    R <- eig$vectors %*% diag(pmax(eig$values, 1e-6)) %*% t(eig$vectors)
    R <- stats::cov2cor(R)
    dimnames(R) <- list(colnames(data), colnames(data))
  }

  # Correlated normals, turned into uniforms, then into each variable's own values
  latent <- MASS::mvrnorm(n = n, mu = rep(0, p), Sigma = R)
  latent <- matrix(latent, nrow = n, ncol = p)
  uniforms <- stats::pnorm(latent)
  synthetic <- data.frame(lapply(seq_len(p), function(j) {
    FromUniform(u = uniforms[, j], margin = margins[[j]], smooth = smooth)
  }), stringsAsFactors = FALSE)
  colnames(synthetic) <- colnames(data)

  # Missing values, at each variable's observed rate
  for (j in seq_len(p)) {
    rate <- mean(is.na(data[[j]]))
    if (rate > 0) {
      synthetic[[j]][stats::runif(n) < rate] <- NA
    }
  }

  # Preparing the output
  out <- list(data = synthetic, real = data, R = R, types = types, target_cor = target_cor)

  # Defining the class
  class(out) <- "simulation_from_data"

  return(out)
}


#' Describing one margin
#'
#' @param x a column of the data.
#' @param max_discrete numeric variables with at most this many distinct
#'   values are discrete.
#'
#' @return A list with \code{type}, and either the sorted observed
#'   \code{values} (continuous) or the \code{levels} and their cumulative
#'   proportions \code{cumprob} (discrete), plus \code{class} and, for
#'   factors, \code{ordered}.
#'
#' @keywords internal
DescribeMargin <- function(x, max_discrete = 10) {
  observed <- x[!is.na(x)]
  out <- list(class = class(x)[1], ordered = is.ordered(x))
  if (is.numeric(x) && length(unique(observed)) > max_discrete) {
    out$type <- "continuous"
    out$values <- sort(observed)
    out$integer <- is.integer(x) || all(observed == round(observed))
    return(out)
  }
  if (is.factor(x)) {
    tab <- table(factor(observed, levels = levels(x)))
    if (!is.ordered(x)) {
      tab <- sort(tab, decreasing = TRUE)
    }
  } else if (is.character(x)) {
    tab <- sort(table(observed), decreasing = TRUE)
  } else {
    tab <- table(observed)
  }
  tab <- tab[tab > 0]
  out$levels <- names(tab)
  out$cumprob <- cumsum(as.numeric(tab)) / sum(tab)
  out$type <- if (length(tab) <= 2) "binary" else if (is.numeric(x) || is.ordered(x)) "ordinal" else "nominal"
  if (is.factor(x)) {
    out$factor_levels <- levels(x)
  }
  return(out)
}


#' Numeric codes for one margin
#'
#' @param x a column of the data.
#' @param margin output of \code{\link{DescribeMargin}}.
#'
#' @return A numeric vector: the values themselves for a continuous variable,
#'   or the position of each level in the latent order for a discrete one.
#'
#' @keywords internal
MarginCodes <- function(x, margin) {
  if (margin$type == "continuous") {
    return(as.numeric(x))
  }
  as.numeric(match(as.character(x), margin$levels))
}


#' Turning uniforms into a variable's values
#'
#' @param u vector of uniforms.
#' @param margin output of \code{\link{DescribeMargin}}.
#' @param smooth logical: interpolated or observed values for a continuous
#'   variable.
#'
#' @return A vector of the variable's type.
#'
#' @keywords internal
FromUniform <- function(u, margin, smooth = TRUE) {
  if (margin$type == "continuous") {
    values <- stats::quantile(margin$values, probs = u, type = ifelse(smooth, 7, 1), names = FALSE)
    if (margin$integer && !smooth) {
      values <- round(values)
    }
    return(values)
  }
  # discrete: the category whose cumulative proportion first reaches u
  index <- findInterval(u, c(0, margin$cumprob), rightmost.closed = TRUE, left.open = TRUE)
  index <- pmin(pmax(index, 1), length(margin$levels))
  values <- margin$levels[index]
  if (margin$class == "logical") {
    return(as.logical(values))
  }
  if (margin$class == "integer") {
    return(as.integer(values))
  }
  if (margin$class == "numeric") {
    return(as.numeric(values))
  }
  if (margin$class %in% c("factor", "ordered")) {
    return(factor(values, levels = margin$factor_levels, ordered = margin$ordered))
  }
  return(values)
}


#' Latent correlation behind a pair of variables
#'
#' Finds the correlation of two latent normals that gives the target rank
#' correlation once each is turned into its own margin.
#'
#' @param target target rank (Spearman) correlation.
#' @param margin_j,margin_k outputs of \code{\link{DescribeMargin}}.
#' @param z1,z2 fixed standard normal draws, so the search is deterministic.
#'
#' @return The latent correlation.
#'
#' @keywords internal
LatentCorrelation <- function(target, margin_j, margin_k, z1, z2) {
  if (target == 0) {
    return(0)
  }
  if (margin_j$type == "continuous" && margin_k$type == "continuous") {
    return(2 * sin(pi * target / 6))
  }
  # Rank correlation once the latent pair is cut into each margin
  cut_latent <- function(z, margin) {
    if (margin$type == "continuous") {
      return(z)
    }
    findInterval(stats::pnorm(z), c(0, margin$cumprob), rightmost.closed = TRUE, left.open = TRUE)
  }
  x1 <- cut_latent(z1, margin_j)
  rank_cor <- function(rho) {
    x2 <- cut_latent(rho * z1 + sqrt(1 - rho^2) * z2, margin_k)
    stats::cor(x1, x2, method = "spearman")
  }
  # The achievable range can be narrower than [-1, 1] for discrete margins
  bounds <- c(-0.999, 0.999)
  reachable <- c(rank_cor(bounds[1]), rank_cor(bounds[2]))
  if (target <= reachable[1]) {
    return(bounds[1])
  }
  if (target >= reachable[2]) {
    return(bounds[2])
  }
  stats::uniroot(function(rho) rank_cor(rho) - target, interval = bounds, tol = 1e-6)$root
}
