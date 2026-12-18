#' @title Maximum a posteriori parameter estimate
#' @description Find the parameter estimate with the highest posterior
#' probability density given a vector of samples.
#' @param x Numeric vector.
#' @param dens Optional object of class `density`. Defaults to `NULL`.
#' @param ... Arguments passed to \code{\link[stats]{density}}
#' @return Atomic numeric vector with the maximum a-posteriori estimate of
#' vector `x`.
#' @examples
#' maxap(c(1,2,3,4,5))
#' @export
#' @importFrom stats density
maxap <- function(x, dens = NULL, ...) {
  rangex <- range(x)
  if(is.null(dens)) dens <- density(x, bw = "SJ", from = rangex[1], to = rangex[2], ...)
  dens$x[which.max(dens$y)]
}

#' Highest density interval from posterior draws
#'
#' Find the shortest interval containing at least the requested proportion of
#' the supplied draws. This sample-based interval is computed from order
#' statistics; it does not estimate a density. If several intervals have the
#' same minimum width, the first (leftmost) interval is returned.
#'
#' @param x A numeric vector of at least two finite draws.
#' @param p A single number strictly between zero and one giving the target
#' proportion of draws. The interval contains at least `ceiling(p * length(x))`
#' observations.
#' @return A named numeric vector of length two, with elements `lower` and
#' `upper` giving the interval endpoints.
#' @examples
#' hdi(rnorm(1000))
#' @export
hdi <- function(x, p = 0.95) {
  if (!is.numeric(x) || is.complex(x) || length(x) < 2L ||
      any(!is.finite(x))) {
    stop("'x' must be a finite numeric vector with at least two values.",
         call. = FALSE)
  }
  if (!is.numeric(p) || is.complex(p) || length(p) != 1L ||
      !is.finite(p) || p <= 0 || p >= 1) {
    stop("'p' must be a single finite number strictly between 0 and 1.",
         call. = FALSE)
  }

  x <- sort(x)
  n <- length(x)
  k <- min(n - 1L, ceiling(p * n) - 1L)

  widths <- x[(k + 1):n] - x[1:(n - k)]
  i <- which.min(widths)

  c(lower = x[i], upper = x[i + k])
}
