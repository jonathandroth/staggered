# Event-study coefficients must average only over the cohorts that are observed
# at that event time.
old_threads <- data.table::setDTthreads(1L)

d <- expand.grid(i = seq_len(60L), t = seq_len(8L))
d$g <- rep(c(3, 5, 7, Inf), times = c(10L, 15L, 15L, 20L))[d$i]
level <- c(5, 1, 2, 0)[match(d$g, c(3, 5, 7, Inf))]
d$y <- level + d$i / 100 + sin(d$t)   # exact parallel trends, no effect

for (method in list(staggered::staggered_cs, staggered::staggered_sa)) {
  # the variances are zero up to rounding, which staggered() warns about
  res <- suppressWarnings(method(d, estimand = "eventstudy", eventTime = -6:3))
  stopifnot(identical(as.integer(res$eventTime), -6:3),
            all(abs(res$estimate) < 1e-10))
}

# Hand calculation with noise at event time -3: only g = 5 and g = 7 are observed
d$y <- d$y + cos(d$i * d$t / 11)
did <- function(g) {
  ybar <- function(units, t) mean(d$y[units & d$t == t])
  (ybar(d$g == g, g - 3) - ybar(d$g == g, g - 1)) -
    (ybar(d$g > g, g - 3) - ybar(d$g > g, g - 1))
}
res <- staggered::staggered_cs(d, estimand = "eventstudy", eventTime = -3)
stopifnot(isTRUE(all.equal(res$estimate, (15 * did(5) + 15 * did(7)) / 30)))

# A cohort treated before the first period is not observed at event times 0 to 2
# and must not dilute the effect of the other cohorts.
e <- expand.grid(i = seq_len(80L), t = seq_len(8L))
e$g <- rep(c(-2, 3, 5, Inf), each = 20L)[e$i]
e$y <- 5 * (e$t >= e$g) + cos(e$i * e$t / 11) / 10
res <- staggered::staggered(e, estimand = "eventstudy", eventTime = 0:3)
stopifnot(all(abs(res$estimate - 5) < 0.1))

# balance_checks() still works if no cohort is observed at an event time
bc <- staggered::balance_checks(d, estimand = "eventstudy", eventTime = c(-7, 0))
stopifnot(nrow(bc$resultsDF) == 2, all(is.finite(bc$resultsDF$Xhat)))

data.table::setDTthreads(old_threads)
