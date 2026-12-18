## simple data generator for the tests (a mixture of Gaussian components
## with optional outliers; the attribute id has the component, 0 = outlier)
create_mixture_data <- function(n = 1000,
  k = 3,
  size = NULL,
  sd = 1,
  spacing = 10,
  dim = 2,
  outliers = 0,
  outlier_margin = 2) {
  if (length(n) != 1L || n < 1 || length(k) != 1L || k < 1)
    stop("n and k need to be single numbers >= 1.")
  if (length(outliers) != 1L || outliers < 0 || outliers >= n)
    stop("outliers needs to be a single number between 0 and n - 1.")
  if (dim < 2)
    stop("dim needs to be at least 2.")
  if (k > n - outliers)
    stop("k needs to be at most the number of non-outlier points.")

  ## size of the components
  if (is.null(size))
    size <- rep(1, k)
  else if (length(size) != k)
    stop("length of size vector and k do not agree!")
  n_mix <- n - outliers
  size <- pmax(1L, round(size / sum(size) * n_mix))
  size[which.max(size)] <- size[which.max(size)] + (n_mix - sum(size))
  if (any(size < 1L))
    stop("n is too small for the sizes of the components.")

  if (length(sd) == 1L)
    sd <- rep(sd, k)
  if (length(sd) != k)
    stop("sd needs to be a single value or a value for each component.")

  ## component centers on a circle in the first 2 dimensions
  centers <- matrix(0, nrow = k, ncol = dim)
  if (k > 1L) {
    theta <- 2 * pi * (seq_len(k) - 1L) / k
    centers[, 1L] <- spacing * cos(theta)
    centers[, 2L] <- spacing * sin(theta)
  }

  ids <- rep(seq_len(k), times = size)
  x <- centers[ids, , drop = FALSE] +
    matrix(rnorm(n_mix * dim), ncol = dim) * sd[ids]

  ## outliers: uniform in the expanded bounding box, away from the components
  if (outliers > 0L) {
    lo <- apply(centers, 2L, min) - outlier_margin * spacing
    hi <- apply(centers, 2L, max) + outlier_margin * spacing
    min_dist <- 4 * max(sd)
    out <- matrix(NA_real_, nrow = 0L, ncol = dim)
    for (i in seq_len(1000L)) {
      cand <- sapply(seq_len(dim), function(j) runif(outliers, lo[j], hi[j]))
      cand <- matrix(cand, ncol = dim)
      d <- apply(cand, 1L, function(p) min(sqrt(colSums((t(centers) - p)^2))))
      out <- rbind(out, cand[d > min_dist, , drop = FALSE])
      if (nrow(out) >= outliers)
        break
    }
    if (nrow(out) < outliers)
      stop("Could not place the outliers. Increase outlier_margin.")
    x <- rbind(x, out[seq_len(outliers), , drop = FALSE])
    ids <- c(ids, rep(0L, outliers))
  }

  x <- as.data.frame(x)
  colnames(x) <- if (dim == 2L) c("x", "y") else paste0("x", seq_len(dim))

  ## randomize order
  o <- sample(nrow(x))
  x <- x[o, , drop = FALSE]
  rownames(x) <- seq_len(nrow(x))
  attr(x, "id") <- ids[o]

  x
}
