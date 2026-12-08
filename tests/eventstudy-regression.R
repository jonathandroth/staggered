# Preserve scalar results and vector labels when invalid event times are skipped.
(function() {
  old_threads <- data.table::setDTthreads(1L)
  on.exit(data.table::setDTthreads(old_threads), add = TRUE)
  d <- expand.grid(i = seq_len(60L), t = seq_len(6L))
  d$g <- rep(c(3, 5, Inf), each = 20L)[d$i]
  d$y <- sin(0.37 * d$i + d$t) + cos(d$i * d$t / 11) + 0.5 * (d$t >= d$g)
  fields <- c("estimate", "se", "se_neyman")
  equal <- function(x, y) isTRUE(all.equal(x, y, tolerance = 1e-11,
                                         check.attributes = FALSE))
  result_df <- function(x, full) if (full) x$resultsDF else x
  fit <- function(method, times, full) {
    warnings <- character()
    value <- withCallingHandlers(
      method(d, estimand = "eventstudy", eventTime = times, return_full_vcv = full),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    list(value = value, warnings = warnings)
  }

  for (method in list(staggered::staggered, staggered::staggered_cs,
                      staggered::staggered_sa)) {
    for (full in c(FALSE, TRUE)) {
      scalar <- fit(method, 0, full)
      scalar_df <- result_df(scalar$value, full)
      stopifnot(!length(scalar$warnings), is.data.frame(scalar_df),
                nrow(scalar_df) == 1L, !"eventTime" %in% names(scalar_df),
                all(is.finite(as.matrix(scalar_df[fields]))))
      for (times in list(c(0, 99), c(99, 0))) {
        filtered <- fit(method, times, full)
        actual <- result_df(filtered$value, full)
        stopifnot(length(filtered$warnings) == 1L,
                  grepl("99", filtered$warnings, fixed = TRUE),
                  identical(as.numeric(actual$eventTime), 0),
                  equal(actual[fields], scalar_df[fields]))
        if (full) for (field in c("vcv", "vcv_neyman")) {
          stopifnot(identical(dim(filtered$value[[field]]), c(1L, 1L)),
                    equal(filtered$value[[field]], scalar$value[[field]]))
        }
      }

      # Valid order and repeated times must survive both clean and filtered calls.
      clean <- fit(method, c(1, 0, 1), full)
      filtered <- fit(method, c(1, 99, 0, 1), full)
      clean_df <- result_df(clean$value, full)
      filtered_df <- result_df(filtered$value, full)
      one_df <- result_df(fit(method, 1, full)$value, full)
      stopifnot(!length(clean$warnings), length(filtered$warnings) == 1L,
                identical(as.numeric(clean_df$eventTime), c(1, 0, 1)),
                identical(as.numeric(filtered_df$eventTime), c(1, 0, 1)),
                equal(clean_df[fields], rbind(one_df[fields], scalar_df[fields],
                                             one_df[fields])),
                equal(filtered_df, clean_df))
      if (full) for (field in c("vcv", "vcv_neyman")) {
        v <- filtered$value[[field]]
        stopifnot(identical(dim(v), c(3L, 3L)), all(is.finite(v)), equal(v, t(v)),
                  equal(v, clean$value[[field]]), equal(v[1L, ], v[3L, ]))
      }

      invalid <- tryCatch(fit(method, c(99, 100), full), error = identity)
      stopifnot(inherits(invalid, "error"),
                grepl("eventTime", conditionMessage(invalid), fixed = TRUE))
    }
  }
})()
