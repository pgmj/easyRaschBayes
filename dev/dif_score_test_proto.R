# Score-based test of each item's location along a continuous covariate, as a
# check of dev/dif_continuous_proto.R. Idea: Wang et al. (2018, Psychometrika);
# here with conditional ML, as Strobl et al. (2015) did for the Rasch model.
# In the PCM the score for a uniform shift of item i is -(x - E[x | sum score]).
# Its cumulative sum over the covariate, divided by sqrt(n) * SD, behaves as a
# Brownian bridge without DIF. Statistic: largest absolute value, evaluated at
# the distinct covariate values. p values Holm-adjusted over items.
#   Rscript dev/dif_score_test_proto.R sim SIMFIT | phq9
suppressMessages(pkgload::load_all(".", quiet = TRUE))
a <- commandArgs(TRUE)
if (a[1] == "sim") {
  s <- readRDS(a[2]); d <- s$fit$data[c("response", "item", "id")]; d$age <- s$age
} else {
  d <- readRDS("vignettes/fits/fit_pcm_phq9.rds")$data[c("response", "item", "id")]
  d$age <- phq9$age[as.integer(as.character(d$id))]
}
ids <- unique(as.character(d$id)); items <- unique(as.character(d$item))
X <- matrix(NA_integer_, length(ids), length(items), dimnames = list(NULL, items))
X[cbind(match(d$id, ids), match(d$item, items))] <- as.integer(d$response)
X <- X - min(X); age <- d$age[match(ids, d$id)]
stopifnot(!anyNA(X), !anyNA(age))
m <- psychotools::pcmodel(X)
# cumulative thresholds per item -> category weights exp(-cumulative)
w <- lapply(psychotools::threshpar(m, type = "mode"), function(t) c(1, exp(-cumsum(t))))
conv <- function(l) Reduce(function(p, q) {
  r <- numeric(length(p) + length(q) - 1)
  for (j in seq_along(q)) { k <- seq_along(p) + j - 1; r[k] <- r[k] + p * q[j] }
  r }, l)
tot <- rowSums(X); all_g <- conv(w)
E <- sapply(seq_along(w), function(i) {
  g <- conv(w[-i]); j <- seq_along(w[[i]]) - 1
  vapply(tot, function(r) {
    ok <- r - j >= 0 & r - j < length(g)
    sum(j[ok] * w[[i]][ok + 0 > 0] * g[r - j[ok] + 1]) / all_g[r + 1] }, 0) })
R <- X - E
cat("checks: max |row sum|", signif(max(abs(rowSums(R))), 2),
    " max |item mean|", signif(max(abs(colMeans(R))), 2), "\n")
o <- order(age); last <- !duplicated(age[o], fromLast = TRUE)
bb <- function(x) if (x < .3) 1 else min(1, 2 * sum((-1)^(0:99) * exp(-2 * (1:100)^2 * x^2)))
res <- t(apply(R, 2, function(r) {
  W <- cumsum(r[o]) / (sqrt(length(r)) * sd(r)); W[!last] <- 0
  c(stat = max(abs(W)), age_at_max = age[o][which.max(abs(W))], p = bb(max(abs(W)))) }))
res <- data.frame(item = items, round(res[, 1:2], 2), p = round(res[, 3], 4),
                  p_holm = round(p.adjust(res[, 3], "holm"), 4))
cat("==", a[1], "\n"); print(res, row.names = FALSE)
