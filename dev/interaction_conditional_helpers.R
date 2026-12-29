# Helpers of the conditional statistic for blocks of cells and person groups,
# moved here from R/interaction_statistic.R on 2026-12-27, when
# interaction = "item_group" was removed from the package. Used by the dev
# scripts of the interaction studies, which source this file after
# devtools::load_all(). .interaction_draw() replaces the package's simpler
# function of the same name in those scripts.

# Person to group mapping for interaction_statistic(). Returns
# list(index = 1/2 per person in `persons` order, levels).
.interaction_person_groups <- function(model, data, persons, person_name,
                                       group_name, fun) {
  src <- if (is.null(data)) model$data else as.data.frame(data)
  for (v in c(person_name, group_name)) {
    if (!v %in% names(src)) {
      stop("`", fun, "()`: variable '", v, "' not found in ",
           if (is.null(data)) "the model data" else "`data`", ".",
           if (is.null(data) && v == group_name)
             " Variables not in the model formula are dropped by brms, so pass the original data via `data`.",
           call. = FALSE)
    }
  }
  g <- src[[group_name]]
  if (!is.factor(g)) g <- factor(g)
  g <- droplevels(g)
  pid <- as.character(src[[person_name]])
  ok <- !is.na(g)
  pairs <- unique(data.frame(p = pid[ok], g = as.character(g[ok]),
                             stringsAsFactors = FALSE))
  if (anyDuplicated(pairs$p)) {
    stop("`", fun, "()`: '", group_name, "' must have one value per ",
         person_name, ", but some persons have several.", call. = FALSE)
  }
  pg <- pairs$g[match(as.character(persons), pairs$p)]
  if (anyNA(pg)) {
    stop("`", fun, "()`: ", sum(is.na(pg)), " ", person_name,
         "(s) in the model have no value of '", group_name, "'.",
         call. = FALSE)
  }
  lev <- intersect(levels(g), unique(pg))
  if (length(lev) != 2L) {
    stop("`", fun, "()`: '", group_name, "' must have exactly 2 levels ",
         "among the persons in the model. Found: ", length(lev), ".",
         call. = FALSE)
  }
  list(index = match(pg, lev), levels = lev)
}

# Score distribution of a set of items: the convolution of their weight
# rows (n x C), scaled to a maximum of 1.
.esf_vector <- function(W) {
  out <- 1
  for (i in seq_len(nrow(W))) {
    out <- .conv_full(out, W[i, ])
    out <- out / max(out)
  }
  out
}

# Full (open) convolution of two non-negative vectors.
.conv_full <- function(a, b) {
  la <- length(a)
  out <- numeric(la + length(b) - 1L)
  for (j in seq_along(b)) {
    if (b[j] == 0) next
    idx <- j:(j + la - 1L)
    out[idx] <- out[idx] + b[j] * a
  }
  out
}

# Conditional mean and variance of each person's summed score in each
# block of items, given the person's total score. block maps the k item
# columns to 1..n_block. Returns list(E, V), n_persons x n_block, NA where
# a person has no items in a block.
.cond_block_moments <- function(st, block, n_block) {
  n_persons <- length(st$r)
  E <- V <- matrix(NA_real_, nrow = n_persons, ncol = n_block)
  for (u in seq_along(st$groups)) {
    g <- st$groups[[u]]
    na <- sum(g$answered)
    if (na == 0L) next
    pos_items <- st$pos_item[u, seq_len(na)]
    Wu <- matrix(st$W[u, seq_len(na), ], nrow = na)
    b_u <- block[pos_items]
    ub <- unique(b_u)
    gam <- lapply(ub, function(b) .esf_vector(Wu[b_u == b, , drop = FALSE]))
    idx <- match(st$r[g$members], g$r_vals)
    for (j in seq_along(ub)) {
      rest <- 1
      for (j2 in seq_along(ub)[-j]) {
        rest <- .conv_full(rest, gam[[j2]])
        rest <- rest / max(rest)
      }
      s <- seq_along(gam[[j]]) - 1L
      nr <- length(rest)
      P <- matrix(0, nrow = length(g$r_vals), ncol = length(s))
      for (si in seq_along(s)) {
        t <- g$r_vals - s[si]
        ok <- t >= 0L & t < nr
        P[ok, si] <- gam[[j]][si] * rest[t[ok] + 1L]
      }
      tot <- rowSums(P)
      if (any(!is.finite(tot) | tot <= 0)) {
        stop("Conditional probabilities underflowed. The test may have ",
             "too many items or too extreme thresholds for this method.",
             call. = FALSE)
      }
      P <- P / tot
      e <- as.vector(P %*% s)
      v <- as.vector(P %*% s^2) - e^2
      E[g$members, ub[j]] <- e[idx]
      V[g$members, ub[j]] <- pmax(v[idx], 0)
    }
  }
  list(E = E, V = V)
}

# Summed scores per person and block (n_persons x n_block), NA where a
# person has no items in the block.
.block_sums <- function(x, block, n_block) {
  B <- matrix(0, nrow = length(block), ncol = n_block)
  B[cbind(seq_along(block), block)] <- 1
  has <- (!is.na(x)) %*% B > 0
  x0 <- x
  x0[is.na(x0)] <- 0
  S <- x0 %*% B
  S[!has] <- NA
  S
}

# One draw of interaction_statistic(). For each layer (a partition of the
# item columns into blocks, optionally split by person group) returns
# obs and rep (T / I per element, higher-than-expected positive) and n
# (persons with information per element).
.interaction_draw <- function(prob, person_idx, item_idx, x_obs, layers,
                              gi = NULL) {
  k <- ncol(x_obs)
  st <- .cond_draw_setup(prob, person_idx, item_idx, x_obs)
  x_rep <- .cond_replicate(st)
  x_rep[is.na(x_obs)] <- NA
  mo <- NULL
  out <- lapply(layers, function(L) {
    if (is.null(L$block)) {
      if (is.null(mo)) mo <<- .cond_moments(st, k)
      E <- mo$E
      V <- mo$V
      S_obs <- x_obs
      S_rep <- x_rep
    } else {
      bm <- .cond_block_moments(st, L$block, L$n_block)
      E <- bm$E
      V <- bm$V
      S_obs <- .block_sums(x_obs, L$block, L$n_block)
      S_rep <- .block_sums(x_rep, L$block, L$n_block)
    }
    nb <- L$n_block
    n_elem <- if (L$split) 2L * nb else nb
    elem <- col(E)
    if (L$split) elem <- elem + (gi - 1L) * nb
    use <- which(!is.na(V) & V > 1e-12)
    e <- elem[use]
    sum_by <- function(v) {
      res <- numeric(n_elem)
      s <- rowsum(v, e)
      res[as.integer(rownames(s))] <- s[, 1L]
      res
    }
    info <- sum_by(V[use])
    n <- sum_by(rep(1, length(use)))
    info[info <= 0] <- NA
    list(obs = sum_by(S_obs[use] - E[use]) / info,
         rep = sum_by(S_rep[use] - E[use]) / info,
         n = as.integer(n))
  })
  names(out) <- names(layers)
  out
}
