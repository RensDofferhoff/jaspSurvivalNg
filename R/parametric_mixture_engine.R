# Pure-R Finite Mixture Parametric Survival Engine for `jaspSurvivalNg`.
# Implements 1..K component finite mixtures for all 10 `flexsurv` parametric
# families using stick-breaking logit weights, multi-start initialization
# (k-means, quantiles, tail partitions, split of simpler model, random starts),
# generalized EM refinement + direct BFGS / constrained L-BFGS-B optimization,
# minimum log-time SD spread constraints (relative/absolute), degeneracy and
# singularity screening, delta-method mixing probability & component mean/median
# inference, and classification / estimation diagnostics.

# ---- Component Families & Custom Mixture `flexsurv` Distribution ------------

.sapm_dweibull <- function(x, shape, scale = 1, log = FALSE) {
  if (length(x) == 0L || length(shape) == 0L || length(scale) == 0L) return(numeric(0))
  n <- max(length(x), length(shape), length(scale))
  x <- rep_len(x, n)
  shape <- rep_len(shape, n)
  scale <- rep_len(scale, n)
  valid <- is.finite(x) & x > 0 & is.finite(shape) & shape > 0 & is.finite(scale) & scale > 0
  log_ratio <- rep(0, n)
  log_ratio[valid] <- log(x[valid]) - log(scale[valid])
  log_pow <- shape * log_ratio
  log_max <- log(.Machine$double.xmax)
  log_min <- log(.Machine$double.xmin)
  log_pref <- (shape[valid] - 1) * log_ratio[valid]
  log_lead <- log(shape[valid]) - log(scale[valid]) + log_pref
  tail_m <- rep(FALSE, n)
  tail_m[valid] <- log_ratio[valid] < log_min | log_ratio[valid] > log_max |
    log_pow[valid] < log_min | log_pow[valid] > log_max |
    log_pref < log_min | log_pref > log_max |
    log_lead < log_min | log_lead > log_max
  out <- rep(NA_real_, n)
  out[!tail_m] <- stats::dweibull(x[!tail_m], shape[!tail_m], scale[!tail_m], log = log)
  if (any(tail_m)) {
    ld <- log(shape[tail_m]) - log(scale[tail_m]) + (shape[tail_m] - 1) * log_ratio[tail_m] - exp(log_pow[tail_m])
    ld[is.infinite(log_pow[tail_m]) & log_pow[tail_m] > 0] <- -Inf
    out[tail_m] <- if (log) ld else exp(ld)
  }
  out
}

.sap_mean_gompertz <- function(shape, rate = 1) {
  sz <- max(length(shape), length(rate))
  shape <- rep_len(shape, sz)
  rate <- rep_len(rate, sz)
  inf_m <- !is.na(shape) & shape < 0 & !is.na(rate) & rate > 0
  val <- rep(Inf, sz)
  if (any(!inf_m)) val[!inf_m] <- flexsurv::mean_gompertz(shape[!inf_m], rate[!inf_m])
  val
}

.sapm_family <- function(distribution) {
  spec <- flexsurv::flexsurv.dists[[distribution]]
  fns <- switch(
    distribution,
    "exp" = list(d = stats::dexp, p = stats::pexp, q = stats::qexp, h = flexsurv::hexp,
                 rmst = flexsurv::rmst_exp, mean = flexsurv::mean_exp),
    "gamma" = list(d = stats::dgamma, p = stats::pgamma, q = stats::qgamma, h = flexsurv::hgamma,
                   rmst = flexsurv::rmst_gamma, mean = flexsurv::mean_gamma),
    "genf" = list(d = flexsurv::dgenf, p = flexsurv::pgenf, q = flexsurv::qgenf, h = flexsurv::hgenf,
                  rmst = flexsurv::rmst_genf, mean = flexsurv::mean_genf),
    "gengamma" = list(d = flexsurv::dgengamma, p = flexsurv::pgengamma, q = flexsurv::qgengamma, h = flexsurv::hgengamma,
                      rmst = flexsurv::rmst_gengamma, mean = flexsurv::mean_gengamma),
    "gompertz" = list(d = flexsurv::dgompertz, p = flexsurv::pgompertz, q = flexsurv::qgompertz, h = flexsurv::hgompertz,
                      rmst = flexsurv::rmst_gompertz, mean = .sap_mean_gompertz),
    "llogis" = list(d = flexsurv::dllogis, p = flexsurv::pllogis, q = flexsurv::qllogis, h = flexsurv::hllogis,
                    rmst = flexsurv::rmst_llogis, mean = flexsurv::mean_llogis),
    "lnorm" = list(d = stats::dlnorm, p = stats::plnorm, q = stats::qlnorm, h = flexsurv::hlnorm,
                   rmst = flexsurv::rmst_lnorm, mean = flexsurv::mean_lnorm),
    "weibull" = list(d = .sapm_dweibull, p = stats::pweibull, q = stats::qweibull, h = flexsurv::hweibull,
                     rmst = flexsurv::rmst_weibull, mean = flexsurv::mean_weibull),
    "gengamma.orig" = list(d = flexsurv::dgengamma.orig, p = flexsurv::pgengamma.orig, q = flexsurv::qgengamma.orig,
                           h = flexsurv::hgengamma.orig, rmst = flexsurv::rmst_gengamma.orig, mean = flexsurv::mean_gengamma.orig),
    "genf.orig" = list(d = flexsurv::dgenf.orig, p = flexsurv::pgenf.orig, q = flexsurv::qgenf.orig,
                       h = flexsurv::hgenf.orig, rmst = flexsurv::rmst_genf.orig, mean = flexsurv::mean_genf.orig)
  )
  c(
    list(
      family         = distribution,
      pars           = spec[["pars"]],
      location       = spec[["location"]],
      transforms     = spec[["transforms"]],
      inv.transforms = spec[["inv.transforms"]],
      survreg        = switch(
        distribution,
        "exp"     = "exponential",
        "lnorm"   = "lognormal",
        "llogis"  = "loglogistic",
        "weibull" = "weibull",
        NULL
      )
    ),
    fns
  )
}

.sapm_parameter_names <- function(family, components) {
  list(
    componentPars = as.vector(outer(family[["pars"]], seq_len(components), paste0)),
    weightPars    = if (components > 1L) paste0("v", seq_len(components - 1L)) else character(0)
  )
}

.sapm_fixed_native_parameters <- function(fixed) {
  unlist(lapply(seq_along(fixed), function(k) {
    if (length(fixed[[k]]) == 0L) return(numeric(0))
    stats::setNames(fixed[[k]], paste0(names(fixed[[k]]), k))
  }), use.names = TRUE)
}

.sapm_stick_breaking <- function(weights, n_obs) {
  if (is.matrix(weights) && nrow(weights) == 0L) {
    return(matrix(numeric(0), nrow = 0L, ncol = ncol(weights) + 1L))
  }
  if (is.null(weights) || length(weights) == 0L) {
    return(matrix(1, n_obs, 1L))
  }
  weights <- as.matrix(weights)
  probs <- matrix(NA_real_, nrow(weights), ncol(weights) + 1L)
  rem <- rep(1, nrow(weights))
  for (k in seq_len(ncol(weights))) {
    probs[, k] <- rem * weights[, k]
    rem <- rem - probs[, k]
  }
  probs[, ncol(weights) + 1L] <- rem
  probs
}

.sapm_reordered_weights <- function(estimates, ord) {
  rem <- c(0, cumsum(stats::plogis(estimates, lower.tail = FALSE, log.p = TRUE)))
  probs <- (c(stats::plogis(estimates, log.p = TRUE), 0) + rem)[ord]
  vapply(seq_along(estimates), function(k) {
    probs[k] - .surv_log_sum_exp(matrix(probs[seq.int(k + 1L, length(probs))], nrow = 1L))
  }, numeric(1L))
}

.sapm_component_median <- function(family, base) {
  do.call(family[["q"]], c(list(0.5), as.list(base)))
}

.sapm_component_order <- function(family, base) {
  meds <- vapply(base, function(x) .sapm_component_median(family, x), numeric(1L))
  ties <- lapply(seq_along(family[["pars"]]), function(i) vapply(base, function(x) x[[i]], numeric(1L)))
  do.call(order, c(list(meds), ties))
}

.sapm_base_parameters <- function(estimates, family, components) {
  base <- lapply(seq_len(components), function(k) {
    stats::setNames(vapply(seq_along(family[["pars"]]), function(i) {
      family[["inv.transforms"]][[i]](estimates[[paste0(family[["pars"]][i], k)]])
    }, numeric(1L)), family[["pars"]])
  })
  w_pars <- .sapm_parameter_names(family, components)[["weightPars"]]
  probs <- as.vector(.sapm_stick_breaking(
    if (length(w_pars) > 0L) matrix(stats::plogis(estimates[w_pars]), nrow = 1L) else NULL, 1L
  ))
  list(base = base, probabilities = probs)
}

.sapm_parameters <- function(family, base, beta, covariates, link_baseline = NULL) {
  pars <- as.list(base)
  if (is.list(beta)) {
    for (p_nm in names(beta)) {
      if (length(beta[[p_nm]]) == 0L) next
      idx <- match(p_nm, family[["pars"]])
      bl <- if (is.null(link_baseline)) family[["transforms"]][[idx]](base[[p_nm]]) else link_baseline[[p_nm]]
      pars[[p_nm]] <- family[["inv.transforms"]][[idx]](bl + as.vector(covariates[[p_nm]] %*% beta[[p_nm]]))
    }
    return(pars)
  }
  if (length(beta) > 0L) {
    loc <- match(family[["location"]], family[["pars"]])
    bl <- if (is.null(link_baseline)) family[["transforms"]][[loc]](base[[loc]]) else link_baseline[[loc]]
    pars[[loc]] <- family[["inv.transforms"]][[loc]](bl + as.vector(covariates %*% beta))
  }
  pars
}

.sapm_observation_parameters <- function(fit, family, components) {
  base <- .sapm_base_parameters(fit[["res.t"]][, "est"], family, components)[["base"]]
  lapply(seq_len(components), function(k) {
    bl <- stats::setNames(fit[["res.t"]][paste0(family[["pars"]], k), "est"], family[["pars"]])
    .sapm_parameters(
      family, base[[k]],
      .sap_equation_betas(fit, family, k, components),
      .sap_equation_matrices(fit, family, k, components),
      bl
    )
  })
}

.sapm_conditional_magnitude <- function(fit, family, components) {
  pars <- .sapm_observation_parameters(fit, family, components)
  sel <- family[["pars"]][vapply(family[["transforms"]], function(lk) identical(lk, log), logical(1L)) &
                            family[["pars"]] != family[["location"]]]
  vapply(pars, function(p) {
    any(vapply(p[sel], function(v) any(!is.finite(log(v)) | abs(log(v)) > 15), logical(1L)))
  }, logical(1L))
}

.sapm_diverging_effects <- function(fit, family, components) {
  sel <- family[["pars"]][family[["pars"]] == family[["location"]] |
                            vapply(family[["transforms"]], function(lk) identical(lk, log), logical(1L))]
  vapply(seq_len(components), function(k) {
    beta <- .sap_equation_betas(fit, family, k, components)
    mats <- .sap_equation_matrices(fit, family, k, components)
    any(vapply(sel, function(p_nm) {
      if (length(beta[[p_nm]]) == 0L) return(FALSE)
      val <- as.vector(mats[[p_nm]] %*% beta[[p_nm]])
      any(!is.finite(val)) || max(abs(val - mean(val))) > 15
    }, logical(1L)))
  }, logical(1L))
}

.sapm_component_estimates <- function(fit, family, components) {
  est <- fit[["res.t"]][, "est"]
  pars <- .sapm_base_parameters(est, family, components)
  list(
    base          = pars[["base"]],
    probabilities = pars[["probabilities"]],
    beta          = lapply(seq_len(components), function(k) {
      idx <- fit[["mx"]][[paste0(family[["location"]], k)]]
      if (length(idx) == 0L) return(numeric(0))
      est[fit[["covpars"]][idx]]
    }),
    collapsed     = .sapm_conditional_magnitude(fit, family, components)
  )
}

.sapm_ordered_inits <- function(fit, family, components, link = FALSE) {
  inits <- fit[[if (link) "res.t" else "res"]][, "est"]
  if (length(setdiff(fit[["fixedpars"]], match(names(attr(fit, "structuralParameters")), rownames(fit[["res"]])))) > 0L) {
    return(unname(inits))
  }
  est <- .sapm_component_estimates(fit, family, components)
  ord <- .sapm_component_order(family, est[["base"]])
  if (components == 1L || identical(ord, seq_len(components))) return(unname(inits))
  orig <- inits
  for (k in seq_len(components)) {
    for (p_nm in family[["pars"]]) {
      nat <- paste0(p_nm, k)
      src <- paste0(p_nm, ord[k])
      inits[nat] <- orig[src]
      t_idx <- fit[["covpars"]][fit[["mx"]][[nat]]]
      s_idx <- fit[["covpars"]][fit[["mx"]][[src]]]
      if (length(t_idx) != length(s_idx)) stop("Component equation designs differ during component reordering.", call. = FALSE)
      inits[t_idx] <- orig[s_idx]
    }
  }
  w_idx <- match(.sapm_parameter_names(family, components)[["weightPars"]], names(inits))
  reord <- .sapm_reordered_weights(fit[["res.t"]][w_idx, "est"], ord)
  inits[w_idx] <- if (link) reord else stats::plogis(reord)
  unname(inits)
}

.sapm_inits <- function(mixture, base, beta, probabilities, specification = NULL) {
  components <- length(base)
  weights <- numeric(0)
  rem <- 1
  for (k in seq_len(components - 1L)) {
    weights <- c(weights, min(max(probabilities[k] / rem, 1e-6), 1 - 1e-6))
    rem <- rem - probabilities[k]
  }
  inits <- c(
    stats::setNames(unlist(base, use.names = FALSE), mixture[["componentPars"]]),
    stats::setNames(weights, mixture[["weightPars"]]),
    unlist(beta, use.names = FALSE)
  )
  if (!is.null(specification)) {
    slopes <- numeric(0)
    for (nat in names(specification[["equations"]])) {
      eq <- specification[["equations"]][[nat]]
      vals <- beta[[eq[["component"]]]]
      if (length(eq[["slopeNames"]]) == 0L) {
        vals <- numeric(0)
      } else if (is.list(vals)) {
        vals <- vals[[eq[["parameter"]]]]
      }
      if (length(vals) != length(eq[["slopeNames"]])) {
        stop("Component starting coefficients differ from the native equation design.", call. = FALSE)
      }
      slopes <- c(slopes, stats::setNames(as.numeric(vals), eq[["slopeNames"]]))
    }
    inits <- c(inits[mixture[["dlist"]][["pars"]]], slopes)
    inits <- inits[specification[["parameterNames"]]]
  }
  inits
}

.sapm_mixture_distribution <- function(family, components) {
  nms <- .sapm_parameter_names(family, components)
  component_pars <- nms[["componentPars"]]
  weight_pars <- nms[["weightPars"]]

  split_args <- function(args, n) {
    n <- max(n, lengths(args))
    args <- lapply(args, rep_len, length.out = n)
    list(
      n             = n,
      components    = lapply(seq_len(components), function(k) stats::setNames(args[paste0(family[["pars"]], k)], family[["pars"]])),
      probabilities = .sapm_stick_breaking(if (components > 1L) do.call(cbind, args[weight_pars]) else NULL, n)
    )
  }

  d_mix <- function(x, ..., log = FALSE) {
    a <- split_args(list(...), length(x))
    x <- rep_len(x, a[["n"]])
    logs <- vapply(seq_len(components), function(k) {
      c_val <- log(a[["probabilities"]][, k]) + do.call(family[["d"]], c(list(x), a[["components"]][[k]], list(log = TRUE)))
      c_val[a[["probabilities"]][, k] == 0] <- -Inf
      c_val
    }, numeric(a[["n"]]))
    out <- .surv_log_sum_exp(matrix(logs, nrow = a[["n"]]))
    if (log) out else exp(out)
  }

  p_mix <- function(q, ..., lower.tail = TRUE, log.p = FALSE) {
    a <- split_args(list(...), length(q))
    q <- rep_len(q, a[["n"]])
    if (!log.p) {
      return(Reduce(`+`, lapply(seq_len(components), function(k) {
        a[["probabilities"]][, k] * do.call(family[["p"]], c(list(q), a[["components"]][[k]], list(lower.tail = lower.tail)))
      })))
    }
    logs <- vapply(seq_len(components), function(k) {
      log(a[["probabilities"]][, k]) + do.call(family[["p"]], c(list(q), a[["components"]][[k]], list(lower.tail = lower.tail, log.p = TRUE)))
    }, numeric(a[["n"]]))
    .surv_log_sum_exp(matrix(logs, nrow = a[["n"]]))
  }

  h_mix <- function(x, ...) {
    pars <- list(...)
    a <- split_args(pars, length(x))
    n <- a[["n"]]
    x <- rep_len(x, n)
    if (n == 0L) return(numeric(0))
    log_surv <- matrix(vapply(seq_len(components), function(k) {
      do.call(family[["p"]], c(list(x), a[["components"]][[k]], list(lower.tail = FALSE, log.p = TRUE)))
    }, numeric(n)), nrow = n)
    act_surv <- log_surv
    act_surv[a[["probabilities"]] == 0] <- -Inf
    mx <- Reduce(pmax, lapply(seq_len(components), function(k) act_surv[, k]))
    rows <- which(is.finite(x) & is.finite(mx) & rowSums(is.na(log_surv)) == 0L)
    out <- rep(NA_real_, n)
    other <- setdiff(seq_len(n), rows)
    if (length(other) > 0L) {
      p_sub <- lapply(pars, function(v) rep_len(v, n)[other])
      out[other] <- exp(do.call(d_mix, c(list(x[other]), p_sub, list(log = TRUE))) -
                          do.call(p_mix, c(list(x[other]), p_sub, list(lower.tail = FALSE, log.p = TRUE))))
    }
    if (length(rows) > 0L) {
      log_h <- matrix(vapply(seq_len(components), function(k) {
        pk <- lapply(a[["components"]][[k]], function(v) v[rows])
        if (!("log" %in% names(formals(family[["h"]])))) {
          return(do.call(family[["d"]], c(list(x[rows]), pk, list(log = TRUE))) - log_surv[rows, k])
        }
        val <- do.call(family[["h"]], c(list(x[rows]), pk, list(log = TRUE)))
        miss <- which(!is.finite(val))
        if (length(miss) > 0L) {
          dif <- do.call(family[["d"]], c(list(x[rows[miss]]), lapply(pk, function(v) v[miss]), list(log = TRUE))) -
            log_surv[rows[miss], k]
          fin <- is.finite(dif)
          val[miss[fin]] <- dif[fin]
        }
        val
      }, numeric(length(rows))), nrow = length(rows))
      mass <- log(a[["probabilities"]][rows, , drop = FALSE]) + (log_surv[rows, , drop = FALSE] - mx[rows])
      num <- mass + log_h
      num[mass == -Inf & !is.na(mass)] <- -Inf
      out[rows] <- exp(.surv_log_sum_exp(num) - .surv_log_sum_exp(mass))
    }
    out
  }

  H_mix <- function(x, ...) {
    out <- -p_mix(x, ..., lower.tail = FALSE, log.p = TRUE)
    out[which(rep_len(x, length(out)) <= 0 & is.finite(out))] <- 0
    out
  }

  q_mix <- function(p, ..., lower.tail = TRUE, log.p = FALSE) {
    if (length(p) == 0L) return(numeric(0))
    log_lo <- if (log.p) { if (lower.tail) p else log(-expm1(p)) } else { if (lower.tail) log(p) else log1p(-p) }
    log_hi <- if (log.p) { if (lower.tail) log(-expm1(p)) else p } else { if (lower.tail) log1p(-p) else log(p) }
    args <- list(...)
    n <- max(length(p), lengths(args))
    args <- lapply(args, rep_len, length.out = n)
    log_lo <- rep_len(log_lo, n)
    log_hi <- rep_len(log_hi, n)
    out <- rep(NA_real_, n)
    out[which(log_lo == -Inf)] <- 0
    out[which(log_hi == -Inf)] <- Inf

    log_cure <- do.call(p_mix, c(list(q = Inf, lower.tail = FALSE, log.p = TRUE), args))
    interior <- is.finite(log_lo) & is.finite(log_hi) & log_lo <= 0 & log_hi <= 0 & !is.na(log_cure)
    out[which(interior & log_hi <= log_cure)] <- Inf
    idx <- which(interior & log_hi > log_cure)
    log_surv <- do.call(p_mix, c(list(q = .Machine$double.xmax, lower.tail = FALSE, log.p = TRUE), args))
    ovf <- which(interior & log_hi > log_cure & log_surv > log_hi)
    out[ovf] <- Inf
    idx <- setdiff(idx, ovf)
    if (length(idx) == 0L) return(out)

    pars <- lapply(args, function(x) x[idx])
    ut <- log_lo[idx] > log(0.5)
    target <- ifelse(ut, log_hi[idx], log_lo[idx])

    log_time_cdf <- function(q, targetLog, upperTail, ...) {
      lo <- p_mix(exp(q), ..., log.p = TRUE)
      hi <- p_mix(exp(q), ..., lower.tail = FALSE, log.p = TRUE)
      val <- ifelse(upperTail, hi, lo) / -targetLog
      ifelse(upperTail, -expm1(val), exp(val))
    }

    solve_q <- function(rows) {
      vals <- rep(NA_real_, length(rows))
      ps <- lapply(pars, function(x) x[rows])
      qs <- try(do.call(flexsurv::qgeneric, c(
        list(pdist = log_time_cdf, p = ifelse(ut[rows], -expm1(-1), exp(-1)),
             targetLog = target[rows], upperTail = ut[rows]),
        ps
      )), silent = TRUE)
      if (inherits(qs, "try-error")) return(vals)
      qs <- exp(qs)
      pr <- do.call(p_mix, c(list(q = qs, log.p = TRUE), ps))
      if (any(ut[rows])) {
        sv <- do.call(p_mix, c(list(q = qs, lower.tail = FALSE, log.p = TRUE), ps))
        pr[ut[rows]] <- sv[ut[rows]]
      }
      acc <- is.finite(qs) & qs > 0 & is.finite(pr) & abs(pr - target[rows]) <= 1e-7
      vals[acc] <- qs[acc]
      vals
    }

    qs <- solve_q(seq_along(idx))
    if (length(idx) > 1L) {
      for (i in which(is.na(qs))) qs[i] <- solve_q(i)
    }
    out[idx] <- qs
    if (anyNA(out[idx])) {
      warning("Some mixture quantiles could not be evaluated accurately and are shown as missing.", call. = FALSE)
    }
    out
  }

  rmst_mix <- function(t, ..., start = 0) {
    if (any(start > 0)) return(flexsurv::rmst_generic(p_mix, t = t, start = start, ...))
    a <- split_args(list(...), length(t))
    t <- rep_len(t, a[["n"]])
    Reduce(`+`, lapply(seq_len(components), function(k) {
      c_val <- a[["probabilities"]][, k] * do.call(family[["rmst"]], c(list(t), a[["components"]][[k]]))
      c_val[a[["probabilities"]][, k] == 0] <- 0
      c_val
    }))
  }

  mean_mix <- function(..., start = 0) {
    if (any(start > 0)) return(flexsurv::rmst_generic(p_mix, t = Inf, start = start, ...))
    a <- split_args(list(...), 1L)
    Reduce(`+`, lapply(seq_len(components), function(k) {
      c_val <- a[["probabilities"]][, k] * do.call(family[["mean"]], a[["components"]][[k]])
      c_val[a[["probabilities"]][, k] == 0] <- 0
      c_val
    }))
  }

  r_mix <- function(n, ...) {
    a <- split_args(list(...), n)
    mem <- vapply(seq_len(n), function(i) sample.int(components, 1L, prob = a[["probabilities"]][i, ]), integer(1L))
    u <- stats::runif(n)
    out <- numeric(n)
    for (k in seq_len(components)) {
      ix <- mem == k
      if (any(ix)) {
        out[ix] <- do.call(family[["q"]], c(list(u[ix]), lapply(a[["components"]][[k]], function(x) x[ix])))
      }
    }
    out
  }

  list(
    dlist = list(
      name           = paste0("mixture.", family[["family"]], ".", components),
      pars           = c(component_pars, weight_pars),
      location       = paste0(family[["location"]], 1L),
      transforms     = c(rep(family[["transforms"]], components), rep(list(stats::qlogis), components - 1L)),
      inv.transforms = c(rep(family[["inv.transforms"]], components), rep(list(stats::plogis), components - 1L))
    ),
    dfns          = list(d = d_mix, p = p_mix, h = h_mix, H = H_mix, q = q_mix, r = r_mix, rmst = rmst_mix, mean = mean_mix),
    componentPars = component_pars,
    weightPars    = weight_pars
  )
}

# ---- Minimum Log-Time SD Spread Constraints ---------------------------------

.sapm_gamma_shape_bound <- function(epsilon) {
  a <- -2 * log(epsilon)
  b <- -log(epsilon)
  lo <- max(a, b)
  hi <- lo + log1p(exp(-abs(a - b)))
  if (lo == hi) return(exp(lo))
  exp(stats::uniroot(function(x) log(trigamma(exp(x))) - 2 * log(epsilon),
                     lower = lo, upper = hi, tol = .Machine$double.eps)$root)
}

.sapm_reference_log_time_sd <- function(dataset, options, distribution, model_terms) {
  ref <- try(suppressWarnings(.sap_fit_single(dataset, options, distribution, model_terms, hessian = FALSE)), silent = TRUE)
  if (.sap_is_try_error(ref)) {
    stop("The one-component reference model could not be fitted. Try a different distribution or use an absolute minimum log-time standard deviation.", call. = FALSE)
  }
  est <- ref[["res"]][, "est"]
  sd_ref <- switch(
    distribution,
    "lnorm"   = est[["sdlog"]],
    "weibull" = pi / (sqrt(6) * est[["shape"]]),
    "llogis"  = pi / (sqrt(3) * est[["shape"]]),
    "gamma"   = sqrt(trigamma(est[["shape"]]))
  )
  if (ref[["opt"]][["convergence"]] != 0 || !is.finite(ref[["loglik"]]) || !is.finite(sd_ref) || sd_ref <= 0) {
    stop("The one-component reference model did not yield a converged, positive log-time standard deviation.", call. = FALSE)
  }
  unname(sd_ref)
}

.sapm_constraint_spec <- function(options, distribution, dataset, model_terms) {
  if (!isTRUE(options[["mixtureConstrainMinimumSpread"]])) return(NULL)
  if (!(distribution %in% c("lnorm", "weibull", "llogis", "gamma"))) {
    stop(sprintf(
      "A minimum log-time standard deviation is not available for %s. Select log-normal, Weibull, log-logistic, or gamma.",
      .sap_dist_display_name(distribution)
    ), call. = FALSE)
  }
  ref_sd <- NULL
  if (identical(options[["mixtureConstrainMinimumSpreadType"]], "relative")) {
    ref_sd <- .sapm_reference_log_time_sd(dataset, options, distribution, model_terms)
    eps <- options[["mixtureMinimumLogTimeSdRelative"]] * ref_sd
  } else {
    eps <- options[["mixtureMinimumLogTimeSd"]]
  }
  bound <- switch(
    distribution,
    "lnorm"   = eps,
    "weibull" = pi / (sqrt(6) * eps),
    "llogis"  = pi / (sqrt(3) * eps),
    "gamma"   = .sapm_gamma_shape_bound(eps)
  )
  list(
    family             = distribution,
    spreadType         = options[["mixtureConstrainMinimumSpreadType"]],
    relativePercent    = if (identical(options[["mixtureConstrainMinimumSpreadType"]], "relative")) 100 * options[["mixtureMinimumLogTimeSdRelative"]] else NULL,
    referenceLogTimeSd = ref_sd,
    minimumLogTimeSd   = eps,
    parameter          = if (identical(distribution, "lnorm")) "sdlog" else "shape",
    direction          = if (identical(distribution, "lnorm")) "lower" else "upper",
    naturalBound       = bound
  )
}

.sapm_constraint_bounds <- function(constraint, family, components, par_count) {
  idx <- (seq_len(components) - 1L) * length(family[["pars"]]) + match(constraint[["parameter"]], family[["pars"]])
  val <- family[["transforms"]][[match(constraint[["parameter"]], family[["pars"]])]](constraint[["naturalBound"]])
  lo <- rep(-Inf, par_count)
  hi <- rep(Inf, par_count)
  if (identical(constraint[["direction"]], "lower")) lo[idx] <- val else hi[idx] <- val
  list(lower = lo, upper = hi, index = idx, value = val)
}

.sapm_feasible_inits <- function(inits, constraint, family, components) {
  if (is.null(constraint)) return(inits)
  idx <- .sapm_constraint_bounds(constraint, family, components, length(inits))[["index"]]
  if (identical(constraint[["direction"]], "lower")) {
    inits[idx] <- pmax(inits[idx], constraint[["naturalBound"]])
  } else {
    inits[idx] <- pmin(inits[idx], constraint[["naturalBound"]])
  }
  inits
}

.sapm_constraint_point <- function(inits, constraint, family, components) {
  bnds <- .sapm_constraint_bounds(constraint, family, components, length(inits))
  vals <- family[["transforms"]][[match(constraint[["parameter"]], family[["pars"]])]](inits[bnds[["index"]]])
  tol <- 64 * .Machine$double.eps * max(1, abs(bnds[["value"]]))
  feas <- all(is.finite(vals)) && if (identical(constraint[["direction"]], "lower")) {
    all(vals >= bnds[["value"]] - tol)
  } else {
    all(vals <= bnds[["value"]] + tol)
  }
  list(feasible = feas, active = is.finite(vals) & abs(vals - bnds[["value"]]) <= 1e-6, index = bnds[["index"]])
}

.sapm_constraint_info <- function(fit, constraint, family, components) {
  if (is.null(constraint)) return(NULL)
  pt <- .sapm_constraint_point(fit[["res"]][, "est"], constraint, family, components)
  if (!pt[["feasible"]]) {
    stop("The fitted parameters do not satisfy the minimum log-time standard deviation.", call. = FALSE)
  }
  pars <- rownames(fit[["res"]])[pt[["index"]]]
  act <- pt[["active"]] & !(pt[["index"]] %in% fit[["fixedpars"]])
  c(constraint, list(boundedParameters = pars, boundaryParameters = pars[act], active = any(act)))
}

.sapm_apply_constraint_inference <- function(fit, info) {
  attr(fit, "constraints") <- info
  if (is.null(info)) return(fit)
  pars <- rownames(fit[["res.t"]])[setdiff(seq_len(nrow(fit[["res.t"]])), fit[["fixedpars"]])]
  miss_cov <- !is.matrix(fit[["cov"]]) || !identical(dim(fit[["cov"]]), rep(length(pars), 2L))
  if (isTRUE(info[["active"]]) || miss_cov) {
    fit[["cov"]] <- matrix(NA_real_, length(pars), length(pars), dimnames = list(pars, pars))
    fit[["res"]][, colnames(fit[["res"]]) != "est"]     <- NA_real_
    fit[["res.t"]][, colnames(fit[["res.t"]]) != "est"] <- NA_real_
    if (!is.null(fit[["opt"]][["hessian"]])) fit[["opt"]][["hessian"]][] <- NA_real_
  }
  fit
}

.sapm_constraint_distribution <- function(distribution, constraint, family) {
  dlist <- flexsurv::flexsurv.dists[[distribution]]
  nat_inits <- dlist[["inits"]]
  dlist[["inits"]] <- function(t, mf, mml, aux) {
    args <- list(t = t, mf = mf, mml = mml, aux = aux)
    repair <- function(inits) {
      feas <- .sapm_feasible_inits(inits, constraint, family, 1L)
      if (identical(distribution, "gamma")) {
        mt <- if (all(is.finite(inits[1:2]))) inits[1L] / inits[2L] else mean(t)
        feas[2L] <- feas[1L] / mt
      }
      feas
    }
    inits <- try(repair(do.call(nat_inits, args[intersect(names(args), names(formals(nat_inits)))])), silent = TRUE)
    if (inherits(inits, "try-error") || any(!is.finite(inits))) {
      med_t <- stats::median(t[is.finite(t) & t > 0])
      bnd <- constraint[["naturalBound"]]
      inits <- switch(
        distribution,
        "lnorm"   = c(log(med_t), bnd),
        "weibull" = c(bnd, med_t / stats::qweibull(0.5, shape = bnd, scale = 1)),
        "llogis"  = c(bnd, med_t),
        "gamma"   = c(bnd, bnd / med_t)
      )
    }
    inits
  }
  dlist
}

# ---- Multi-Start Initializations --------------------------------------------

.sapm_start_membership_probs <- function(options) {
  probs <- .sap_clean_custom_numbers(
    options[["mixtureStartMembershipProbabilities"]],
    "Membership probabilities were specified in an incorrect format. Try '0.95, 0.99'."
  )
  if (any(probs <= 0.5 | probs >= 1)) {
    jaspNg::jasp_validation_error("Membership probabilities must be greater than 0.5 and less than 1.")
  }
  if (anyDuplicated(probs)) {
    jaspNg::jasp_validation_error("Membership probabilities must be distinct.")
  }
  probs
}

.sapm_check_dataset <- function(dataset, options) {
  has_mix <- any(.sap_components(options) > 1L)
  if (!has_mix && !isTRUE(options[["mixtureConstrainMinimumSpread"]])) return(invisible(NULL))
  if (has_mix &&
      !isTRUE(options[["mixtureStartingValuesKMeans"]]) &&
      !isTRUE(options[["mixtureStartingValuesQuantiles"]]) &&
      !isTRUE(options[["mixtureStartTails"]]) &&
      !isTRUE(options[["mixtureStartingValuesSplitOfThePreviousSolution"]]) &&
      !isTRUE(options[["mixtureStartingValuesRandom"]])) {
    jaspNg::jasp_validation_error("At least one starting value method must be selected.")
  }
  if (has_mix) .sapm_start_membership_probs(options)
  if (identical(options[["censoringType"]], "interval")) {
    t1 <- dataset[[options[["intervalStart"]]]]
    t2 <- dataset[[options[["intervalEnd"]]]]
    exact <- !is.na(t1) & !is.na(t2) & (t1 == t2)
    time <- t1[exact]
  } else {
    tcol <- if (identical(options[["censoringType"]], "counting")) options[["intervalEnd"]] else options[["timeToEvent"]]
    time <- dataset[[tcol]][as.logical(dataset[[options[["eventStatus"]]]])]
  }
  if (any(time <= 0, na.rm = TRUE)) {
    jaspNg::jasp_validation_error("The mixture model requires all event times to be positive.")
  }
  invisible(NULL)
}

.sapm_observed_times <- function(surv_obj) {
  tp <- attr(surv_obj, "type")
  if (identical(tp, "right") || identical(tp, "left")) {
    return(surv_obj[, "time"])
  }
  if (identical(tp, "counting")) {
    return(surv_obj[, "stop"])
  }
  st <- surv_obj[, "status"]
  tm <- surv_obj[, "time1"]
  tm[st == 3] <- (surv_obj[st == 3, "time1"] + surv_obj[st == 3, "time2"]) / 2
  tm[st == 2] <- surv_obj[st == 2, "time1"] / 2
  tm
}

.sapm_log_times <- function(surv_obj) {
  tm <- .sapm_observed_times(surv_obj)
  log(pmax(tm, min(tm[tm > 0])))
}

.sapm_event_indicator <- function(surv_obj) {
  tp <- attr(surv_obj, "type")
  if (tp %in% c("right", "left", "counting")) return(surv_obj[, "status"] == 1)
  surv_obj[, "status"] %in% c(1, 2, 3)
}

.sapm_soft_posterior <- function(membership, components, softness = 0.05) {
  n <- length(membership)
  post <- matrix(softness / (components - 1L), n, components)
  post[cbind(seq_len(n), membership)] <- 1 - softness
  post
}

.sapm_quantile_membership <- function(log_time, components) {
  as.integer(cut(rank(log_time, ties.method = "first"), components, labels = FALSE))
}

.sapm_kmeans_membership <- function(log_time, components) {
  if (length(unique(log_time)) <= components) return(.sapm_quantile_membership(log_time, components))
  cl <- stats::kmeans(log_time, centers = components, nstart = 20L)
  match(cl[["cluster"]], order(cl[["centers"]][, 1L]))
}

.sapm_tail_shares <- function(components) {
  switch(
    as.character(components),
    "2" = list(c(0.15, 0.85), c(0.85, 0.15)),
    "3" = list(c(0.15, 0.70, 0.15)),
    "4" = list(c(0.10, 0.40, 0.40, 0.10)),
    list()
  )
}

.sapm_tail_membership <- function(log_time, shares, components) {
  n <- length(log_time)
  brks <- unique(c(0, round(cumsum(shares) * n)))
  brks[length(brks)] <- n
  mem <- as.integer(cut(rank(log_time, ties.method = "first"), breaks = brks, labels = FALSE))
  mem[is.na(mem)] <- 1L
  pmin(pmax(mem, 1L), components)
}

.sapm_random_membership <- function(log_time, events, components) {
  if (length(unique(log_time)) < components) return(.sapm_quantile_membership(log_time, components))
  pool <- unique(log_time[events])
  if (length(pool) < components + 1L) pool <- unique(log_time)
  centers <- sort(sample(pool, components))
  apply(abs(outer(log_time, centers, "-")), 1L, which.min)
}

.sapm_split_posterior <- function(family, surv_obj, previous, j, softness = 0.05) {
  pars <- previous[["parameters"]][[j]]
  n <- nrow(surv_obj)
  tp <- attr(surv_obj, "type")
  expand <- function() lapply(pars, function(x) if (length(x) > 1L) x else rep(x, n))
  q_at <- function(p) do.call(family[["q"]], c(list(rep(p, n)), expand()))
  s_at <- function(q) do.call(family[["p"]], c(list(q), expand(), list(lower.tail = FALSE)))
  f_at <- function(q) do.call(family[["p"]], c(list(q), expand(), list(lower.tail = TRUE)))

  lo <- ifelse(.sapm_observed_times(surv_obj) <= q_at(0.5), 1 - softness, softness)
  if (tp %in% c("right", "counting")) {
    cens <- surv_obj[, "status"] != 1
    sv <- s_at(surv_obj[, if (identical(tp, "right")) "time" else "stop"])
    lo[cens] <- pmin(pmax(pmax(0, (sv - 0.5) / sv), softness), 1 - softness)[cens]
  } else if (identical(tp, "left")) {
    cens <- surv_obj[, "status"] != 1
    fl <- f_at(surv_obj[, "time"])
    lo[cens] <- pmin(pmax(pmin(1, 0.5 / fl), softness), 1 - softness)[cens]
  } else {
    st <- surv_obj[, "status"]
    sv <- s_at(surv_obj[, "time1"])
    fl <- f_at(surv_obj[, "time1"])
    lo[st == 0] <- pmin(pmax(pmax(0, (sv - 0.5) / sv), softness), 1 - softness)[st == 0]
    lo[st == 2] <- pmin(pmax(pmin(1, 0.5 / fl), softness), 1 - softness)[st == 2]
  }
  lo[!is.finite(lo)] <- 0.5

  parent <- previous[["posterior"]]
  post <- cbind(
    parent[, seq_len(j - 1L), drop = FALSE],
    parent[, j] * lo,
    parent[, j] * (1 - lo),
    parent[, -seq_len(j), drop = FALSE]
  )
  post <- pmax(post, 1e-12)
  post / rowSums(post)
}

.sapm_starts <- function(options, family, surv_obj, em_surv_obj, components, previous,
                         case_weights = rep(1.0, nrow(surv_obj))) {
  log_t <- .sapm_log_times(em_surv_obj)
  rows <- if (any(case_weights != 1)) rep(seq_along(log_t), as.integer(round(case_weights))) else seq_along(log_t)
  log_t <- log_t[rows]
  probs <- .sapm_start_membership_probs(options)
  softness <- signif(1 - probs, 15)
  starts <- list()

  add_one <- function(name, posterior, p_idx) {
    if (p_idx > 1L) name <- paste0(name, "Probability", p_idx)
    starts[[length(starts) + 1L]] <<- list(name = name, posterior = try(posterior, silent = TRUE))
  }
  add_part <- function(name, mem) {
    mem <- try(mem, silent = TRUE)
    for (i in seq_along(probs)) {
      post <- if (.sap_is_try_error(mem)) mem else .sapm_soft_posterior(mem, components, softness = softness[i])
      if (!.sap_is_try_error(post) && any(case_weights != 1)) {
        post <- rowsum(post, rows, reorder = FALSE) / case_weights
      }
      add_one(name, post, i)
    }
  }

  if (isTRUE(options[["mixtureStartingValuesKMeans"]])) {
    .sap_set_seed(options)
    add_part("kmeans", .sapm_kmeans_membership(log_t, components))
  }
  if (isTRUE(options[["mixtureStartingValuesQuantiles"]])) {
    add_part("quantiles", .sapm_quantile_membership(log_t, components))
  }
  if (isTRUE(options[["mixtureStartTails"]])) {
    shares <- .sapm_tail_shares(components)
    for (i in seq_along(shares)) {
      add_part(paste0("tails", i), .sapm_tail_membership(log_t, shares[[i]], components))
    }
  }
  if (isTRUE(options[["mixtureStartingValuesSplitOfThePreviousSolution"]]) && !is.null(previous)) {
    for (j in seq_len(components - 1L)) {
      for (i in seq_along(probs)) {
        add_one(paste0("split", j), .sapm_split_posterior(family, surv_obj, previous, j, softness[i]), i)
      }
    }
  }
  if (isTRUE(options[["mixtureStartingValuesRandom"]])) {
    .sap_set_seed(options)
    ev <- .sapm_event_indicator(em_surv_obj)[rows]
    for (i in seq_len(as.integer(options[["mixtureStartingValuesRandomCount"]]))) {
      add_part(paste0("random", i), .sapm_random_membership(log_t, ev, components))
    }
  }
  starts
}

# ---- Mixture Likelihood, EM, Direct Native Optimization & Screening ---------

.sapm_component_loglik <- function(family, surv_obj, parameters) {
  sub_p <- function(idx) lapply(parameters, function(x) if (length(x) > 1L) x[idx] else x)
  dens <- function(x, idx) do.call(family[["d"]], c(list(x), sub_p(idx), list(log = TRUE)))
  dist_p <- function(x, idx, lt = TRUE, lp = TRUE) {
    do.call(family[["p"]], c(list(x), sub_p(idx), list(lower.tail = lt, log.p = lp)))
  }
  tp <- attr(surv_obj, "type")
  out <- numeric(nrow(surv_obj))

  if (tp %in% c("right", "counting")) {
    tm <- surv_obj[, if (identical(tp, "right")) "time" else "stop"]
    ev <- surv_obj[, "status"] == 1
    if (any(ev)) out[ev] <- dens(tm[ev], ev)
    if (any(!ev)) out[!ev] <- dist_p(tm[!ev], !ev, lt = FALSE)
  } else if (identical(tp, "left")) {
    tm <- surv_obj[, "time"]
    ev <- surv_obj[, "status"] == 1
    if (any(ev)) out[ev] <- dens(tm[ev], ev)
    if (any(!ev)) out[!ev] <- dist_p(tm[!ev], !ev, lt = TRUE)
  } else if (identical(tp, "interval")) {
    st <- surv_obj[, "status"]
    t1 <- surv_obj[, "time1"]
    t2 <- surv_obj[, "time2"]
    for (s in 0:3) {
      idx <- st == s
      if (!any(idx)) next
      out[idx] <- switch(
        as.character(s),
        "0" = dist_p(t1[idx], idx, lt = FALSE),
        "1" = dens(t1[idx], idx),
        "2" = dist_p(t1[idx], idx, lt = TRUE),
        "3" = log(dist_p(t2[idx], idx, lp = FALSE) - dist_p(t1[idx], idx, lp = FALSE))
      )
    }
  } else {
    stop(sprintf("Censoring type '%s' is not supported by the mixture model.", tp), call. = FALSE)
  }
  out
}

.sapm_loglik_matrix <- function(family, surv_obj, parameters) {
  matrix(
    vapply(parameters, function(x) .sapm_component_loglik(family, surv_obj, x), numeric(nrow(surv_obj))),
    nrow = nrow(surv_obj)
  )
}

.sapm_posterior_probs <- function(family, surv_obj, parameters, probabilities) {
  ll <- .sapm_loglik_matrix(family, surv_obj, parameters)
  joint <- sweep(ll, 2L, log(probabilities), "+")
  post <- exp(joint - .surv_log_sum_exp(joint))
  if (any(!is.finite(post))) {
    stop("The component probabilities could not be evaluated accurately. Try a different distribution or fewer components.", call. = FALSE)
  }
  post
}

.sapm_posterior <- function(fit, family, components, surv_obj) {
  .sapm_posterior_probs(
    family, surv_obj,
    .sapm_observation_parameters(fit, family, components),
    .sapm_component_estimates(fit, family, components)[["probabilities"]]
  )
}

.sapm_effective_sizes <- function(posterior, case_weights, events) {
  list(
    ess    = colSums(posterior * case_weights),
    events = colSums(posterior[events, , drop = FALSE] * case_weights[events])
  )
}

.sapm_informative_rows <- function(response) {
  inf_r <- rep(TRUE, nrow(response))
  if (attr(response, "type") %in% c("right", "interval")) {
    inf_r <- !(response[, 1L] == 0 & response[, ncol(response)] == 0)
  }
  if (!any(inf_r)) {
    stop("The mixture model requires events or positive censoring times.", call. = FALSE)
  }
  inf_r
}

.sapm_complete_mstep <- function(dataset, options, family, model_terms, component, weights,
                                 previous, constraint, fixed, specification) {
  s2d <- options[["safeToDisplay"]] %||% list()
  sel_comp <- function(eq) {
    eq[["parameterRestrictions"]] <- eq[["parameterRestrictions"]][component]
    eq[["ancillaryEquations"]] <- lapply(eq[["ancillaryEquations"]], sel_comp)
    eq
  }
  cur <- .sap_compile_equations(dataset, options, family, sel_comp(model_terms))
  fixed <- c(fixed, cur[["fixed"]])
  dlist <- flexsurv::flexsurv.dists[[family[["family"]]]]
  if (!is.null(constraint)) dlist <- .sapm_constraint_distribution(family[["family"]], constraint, family)

  f_eval <- cur[["formula"]]
  environment(f_eval) <- asNamespace("survival")
  resp <- stats::model.response(stats::model.frame(f_eval, dataset))
  inf_r <- .sapm_informative_rows(resp)
  poly_f <- any(vapply(cur[["equations"]], function(eq) {
    any(vapply(eq[["equation"]][["transformations"]], function(tr) identical(tr[["transformation"]], "polynomial"), logical(1L)))
  }, logical(1L)))
  full_poly <- poly_f && any(!inf_r)
  nat_rows <- if (full_poly) rep(TRUE, nrow(dataset)) else inf_r
  nat_w <- as.double(pmax(weights[nat_rows], 1e-10))
  fit_call <- list(formula = cur[["formula"]], anc = cur[["anc"]], data = dataset[nat_rows, , drop = FALSE],
                   weights = nat_w, dist = dlist, hessian = FALSE)
  if (!is.null(previous)) {
    fit_call[["inits"]] <- c(previous[["base"]], unlist(previous[["beta"]], use.names = FALSE))
  }
  if (full_poly && is.null(fit_call[["inits"]])) {
    seed <- fit_call
    seed[["formula"]][[3L]] <- 1L
    seed[["anc"]] <- NULL
    seed[["data"]] <- dataset[inf_r, , drop = FALSE]
    seed[["weights"]] <- as.double(pmax(weights[inf_r], 1e-10))
    seed[["method"]] <- "BFGS"
    seed[["control"]] <- list(maxit = 0)
    fit_call[["inits"]] <- .sap_baseline_initials(seed, cur)
  }

  schema <- .sap_native_schema(fit_call, cur, fixed, s2d)
  if (!full_poly && (is.null(fit_call[["inits"]]) || length(cur[["structuralFixed"]]) == 0L)) {
    fit_call[["inits"]] <- unname(schema[["fit"]][["res"]][, "est"])
  }
  if (!is.null(constraint)) {
    bnds <- .sapm_constraint_bounds(constraint, family, 1L, length(cur[["parameterNames"]]))
    fit_call[["method"]]  <- "L-BFGS-B"
    fit_call[["lower"]]   <- bnds[["lower"]]
    fit_call[["upper"]]   <- bnds[["upper"]]
    fit_call[["control"]] <- list(maxit = 1000, factr = 1e5, fnscale = sum(weights[inf_r]), pgtol = 1e-6)
    fit_call[["inits"]]   <- .sapm_feasible_inits(fit_call[["inits"]], constraint, family, 1L)
  }
  fit_call <- .sap_eyring_initials(fit_call, schema, fixed)
  fit_call <- .sap_fixed_fit_call(fit_call, fixed, cur[["parameterNames"]])
  fit_call <- .sap_eyring_controls(fit_call, schema)
  fit <- suppressWarnings(suppressMessages(.sap_compressed_fit(fit_call, function(...) {
    nc <- list(...)
    attr(nc, "nativeFixedValues") <- attr(fit_call, "nativeFixedValues")
    .sap_native_fit(nc, schema, options[["censoringType"]])
  })))
  .sap_verify_native_schema(fit, cur)

  base <- fit[["res"]][family[["pars"]], "est"]
  beta <- .sap_equation_betas(fit, family)
  beta <- beta[c(family[["location"]], setdiff(family[["pars"]], family[["location"]]))]
  mats <- stats::setNames(lapply(family[["pars"]], function(p_nm) {
    nat <- specification[["equations"]][[p_nm]]
    if (is.null(nat)) return(matrix(numeric(0), nrow(dataset), 0L))
    nat[["matrix"]][, -1L, drop = FALSE]
  }), family[["pars"]])
  link_bl <- fit[["res.t"]][family[["pars"]], "est"]
  list(
    base         = base,
    beta         = beta,
    linkBaseline = link_bl,
    parameters   = .sapm_parameters(family, base, beta, mats, link_bl)
  )
}

.sapm_fixed_mstep <- function(formula, dataset, covariates, family, weights, previous, constraint, fixed) {
  dlist <- flexsurv::flexsurv.dists[[family[["family"]]]]
  if (!is.null(constraint)) dlist <- .sapm_constraint_distribution(family[["family"]], constraint, family)
  fit_call <- list(formula = formula, data = dataset, weights = as.double(weights), dist = dlist, hessian = FALSE)
  if (!is.null(previous)) fit_call[["inits"]] <- c(previous[["base"]], previous[["beta"]])
  if (!is.null(constraint)) {
    bnds <- .sapm_constraint_bounds(constraint, family, 1L, length(family[["pars"]]) + ncol(covariates))
    fit_call[["method"]]  <- "L-BFGS-B"
    fit_call[["lower"]]   <- bnds[["lower"]]
    fit_call[["upper"]]   <- bnds[["upper"]]
    fit_call[["control"]] <- list(maxit = 1000, factr = 1e5, fnscale = sum(weights), pgtol = 1e-6)
  }
  par_nms <- c(family[["pars"]], colnames(covariates))
  fit_call <- .sap_fixed_fit_call(fit_call, fixed, par_nms)
  suppressWarnings(suppressMessages(.sap_compressed_fit(fit_call)))
}

.sapm_mstep <- function(em_formula, dataset, covariates, family, weights, previous,
                        constraint = NULL, fixed = numeric(0)) {
  f_eval <- em_formula
  environment(f_eval) <- asNamespace("survival")
  resp <- stats::model.response(stats::model.frame(f_eval, dataset))
  inf_r <- .sapm_informative_rows(resp)
  dataset <- dataset[inf_r, , drop = FALSE]
  weights <- as.double(pmax(weights[inf_r], 1e-10))

  if (length(fixed) > 0L) {
    fit <- .sapm_fixed_mstep(f_eval, dataset, covariates, family, weights, previous, constraint, fixed)
    base <- fit[["res"]][family[["pars"]], "est"]
    beta <- fit[["res"]][fit[["covpars"]], "est"]
  } else if (!is.null(constraint) && is.null(family[["survreg"]])) {
    bnds <- .sapm_constraint_bounds(constraint, family, 1L, length(family[["pars"]]) + ncol(covariates))
    fit_call <- list(
      formula = f_eval, data = dataset, weights = weights,
      dist = .sapm_constraint_distribution(family[["family"]], constraint, family),
      method = "L-BFGS-B", lower = bnds[["lower"]], upper = bnds[["upper"]], hessian = FALSE,
      control = list(maxit = 1000, factr = 1e5, ndeps = rep(1e-6, length(bnds[["lower"]])), fnscale = sum(weights), pgtol = 1e-6)
    )
    if (!is.null(previous)) {
      fit_call[["inits"]] <- .sapm_feasible_inits(c(previous[["base"]], previous[["beta"]]), constraint, family, 1L)
    } else {
      tms <- .sapm_observed_times(stats::model.response(stats::model.frame(f_eval, dataset)))
      init_v <- fit_call[["dist"]][["inits"]](t = tms, mf = NULL, mml = NULL, aux = NULL)
      fit_call[["inits"]] <- c(init_v, rep(0, ncol(covariates)))
    }
    fit <- try(suppressWarnings(suppressMessages(.sap_compressed_fit(fit_call))), silent = TRUE)
    if (.sap_is_try_error(fit)) {
      fit_call[["method"]]  <- "BFGS"
      fit_call[["lower"]]   <- fit_call[["upper"]] <- NULL
      fit_call[["control"]] <- list(maxit = 1000, reltol = 1e-10, ndeps = rep(1e-6, length(bnds[["lower"]])), fnscale = sum(weights))
      fit <- suppressWarnings(suppressMessages(.sap_compressed_fit(fit_call)))
    }
    base <- fit[["res"]][family[["pars"]], "est"]
    beta <- fit[["res"]][fit[["covpars"]], "est"]
    proj <- .sapm_feasible_inits(base, constraint, family, 1L)
    if (identical(family[["family"]], "gamma")) proj[["rate"]] <- base[["rate"]] * (proj[["shape"]] / base[["shape"]])
    base <- proj
  } else if (!is.null(family[["survreg"]])) {
    fit_call <- list(formula = f_eval, data = dataset, weights = weights, dist = family[["survreg"]])
    if (is.null(constraint)) {
      fit <- suppressWarnings(.sap_compressed_fit(fit_call, survival::survreg))
    } else {
      fit <- try(suppressWarnings(.sap_compressed_fit(fit_call, survival::survreg)), silent = TRUE)
      min_sc <- if (identical(family[["family"]], "lnorm")) constraint[["naturalBound"]] else 1 / constraint[["naturalBound"]]
      if (.sap_is_try_error(fit) || any(!is.finite(stats::coef(fit))) || !is.finite(fit[["scale"]]) || fit[["scale"]] < min_sc) {
        fit_call[["scale"]] <- min_sc
        fit <- suppressWarnings(.sap_compressed_fit(fit_call, survival::survreg))
      }
    }
    coefs <- stats::coef(fit)
    base <- switch(
      family[["family"]],
      "exp"     = c(rate = exp(-coefs[[1L]])),
      "lnorm"   = c(meanlog = coefs[[1L]], sdlog = fit[["scale"]]),
      "llogis"  = c(shape = 1 / fit[["scale"]], scale = exp(coefs[[1L]])),
      "weibull" = c(shape = 1 / fit[["scale"]], scale = exp(coefs[[1L]]))
    )
    beta <- coefs[-1L] * if (identical(family[["family"]], "exp")) -1 else 1
  } else {
    fit_call <- list(formula = f_eval, data = dataset, weights = weights, dist = family[["family"]])
    if (!is.null(previous)) fit_call[["inits"]] <- c(previous[["base"]], previous[["beta"]])
    fit <- suppressWarnings(suppressMessages(.sap_compressed_fit(fit_call)))
    base <- fit[["res"]][family[["pars"]], "est"]
    beta <- fit[["res"]][fit[["covpars"]], "est"]
  }

  if (any(!is.finite(base)) || any(!is.finite(beta))) {
    stop("A mixture component degenerated during the estimation. Consider fewer components.", call. = FALSE)
  }

  link_bl <- if (inherits(fit, "flexsurvreg")) {
    lb <- fit[["res.t"]][family[["pars"]], "est"]
    for (i in seq_along(base)) {
      if (!identical(unname(base[i]), unname(fit[["res"]][family[["pars"]][i], "est"]))) {
        lb[i] <- family[["transforms"]][[i]](base[i])
      }
    }
    lb
  } else {
    loc_v <- stats::coef(fit)[[1L]]
    switch(
      family[["family"]],
      exp     = c(rate = -loc_v),
      lnorm   = c(meanlog = loc_v, sdlog = log(fit[["scale"]])),
      weibull = c(shape = -log(fit[["scale"]]), scale = loc_v),
      llogis  = c(shape = -log(fit[["scale"]]), scale = loc_v)
    )
  }
  list(base = base, beta = beta, linkBaseline = link_bl,
       parameters = .sapm_parameters(family, base, beta, covariates, link_bl))
}

.sapm_em <- function(em_formula, dataset, surv_obj, covariates, family, components, case_weights,
                     posterior, iterations, constraint = NULL,
                     fixed = rep(list(numeric(0)), components),
                     regression = rep(list(numeric(0)), components),
                     specification = NULL, model_terms = NULL, options = NULL) {
  probs <- colSums(posterior * case_weights) / sum(case_weights)
  m_steps <- NULL
  likelihood <- NULL
  ll <- -Inf
  states <- list()

  for (iter in seq_len(iterations)) {
    jaspNg::jasp_check_cancelled()
    new_m <- try(lapply(seq_len(components), function(k) {
      if (!is.null(specification)) {
        return(.sapm_complete_mstep(dataset, options, family, model_terms, k, posterior[, k] * case_weights,
                                    m_steps[[k]], constraint, fixed[[k]], specification))
      }
      .sapm_mstep(em_formula, dataset, covariates, family, posterior[, k] * case_weights,
                  m_steps[[k]], constraint, c(fixed[[k]], regression[[k]]))
    }), silent = TRUE)

    if (!.sap_is_try_error(new_m)) {
      new_ll_mat <- .sapm_loglik_matrix(family, surv_obj, lapply(new_m, function(ms) ms[["parameters"]]))
      if (!is.null(m_steps)) {
        for (k in seq_len(components)) {
          rel <- posterior[, k] > 0
          nc <- sum(posterior[rel, k] * case_weights[rel] * new_ll_mat[rel, k])
          oc <- sum(posterior[rel, k] * case_weights[rel] * likelihood[rel, k])
          if (!is.na(nc) && is.finite(oc) && nc < oc) {
            new_m[[k]] <- m_steps[[k]]
            new_ll_mat[, k] <- likelihood[, k]
          }
        }
      }
      joint <- sweep(new_ll_mat, 2L, log(probs), "+")
      marg <- .surv_log_sum_exp(joint)
      new_ll <- sum(case_weights * marg)
    }

    if (.sap_is_try_error(new_m) || !is.finite(new_ll)) {
      if (is.null(m_steps)) {
        stop(if (.sap_is_try_error(new_m)) .sap_error_message(new_m) else "The log-likelihood is not finite.", call. = FALSE)
      }
      break
    }
    if (iter > 1L && new_ll < ll - 1e-6 * abs(ll)) break

    m_steps <- new_m
    likelihood <- new_ll_mat
    posterior <- exp(joint - marg)
    probs <- colSums(posterior * case_weights) / sum(case_weights)

    st <- list(
      iteration     = iter,
      base          = lapply(m_steps, function(ms) ms[["base"]]),
      beta          = lapply(m_steps, function(ms) ms[["beta"]]),
      linkBaseline  = lapply(m_steps, function(ms) ms[["linkBaseline"]]),
      probabilities = probs
    )
    if (iter == 1L) states[["first"]] <- st
    states[["last"]] <- st

    if (is.finite(ll) && abs(new_ll - ll) < 1e-8 * abs(new_ll)) {
      ll <- new_ll
      break
    }
    ll <- new_ll
  }

  if (length(states) == 0L) stop("The EM algorithm produced no valid state.", call. = FALSE)
  if (states[["last"]][["iteration"]] == states[["first"]][["iteration"]]) states <- states["first"]
  unname(states)
}

.sapm_check_final_point <- function(fit, expected, loglik, link = FALSE) {
  actual <- unname(fit[[if (link) "res.t" else "res"]][, "est"])
  tol <- sqrt(.Machine$double.eps) * pmax(abs(expected), if (link) 1 else .Machine$double.xmin)
  if (length(actual) != length(expected) || any(!is.finite(actual)) || any(abs(actual - expected) > tol) ||
      !is.finite(fit[["loglik"]]) || abs(fit[["loglik"]] - loglik) > sqrt(.Machine$double.eps) * max(1, abs(loglik))) {
    stop("The selected solution could not be retained while computing its covariance. Try a different distribution or fewer components.", call. = FALSE)
  }
  invisible(NULL)
}

.sapm_check_precision <- function(fit, family, components, surv_obj) {
  if (!is.finite(fit[["loglik"]])) stop("The log-likelihood of the mixture model is not finite.", call. = FALSE)
  pars <- .sapm_observation_parameters(fit, family, components)
  args <- list()
  for (k in seq_len(components)) args[paste0(family[["pars"]], k)] <- pars[[k]]
  w_pars <- .sapm_parameter_names(family, components)[["weightPars"]]
  args[w_pars] <- as.list(fit[["res"]][w_pars, "est"])
  dist_f <- function(q) do.call(fit[["dfns"]][["p"]], c(list(q = q), args))
  loses <- function(hi, lo) {
    d <- hi - lo
    any(!is.finite(d) | d <= 0 | d <= sqrt(.Machine$double.eps) * pmax(abs(hi), abs(lo)))
  }
  tp <- attr(surv_obj, "type")
  cens <- surv_obj[, "status"] != 1
  risk <- FALSE
  if (any(cens)) {
    lo <- rep(0, nrow(surv_obj))
    hi <- rep(Inf, nrow(surv_obj))
    if (tp %in% c("right", "counting")) {
      lo[cens] <- surv_obj[cens, if (identical(tp, "right")) "time" else "stop"]
    } else if (identical(tp, "left")) {
      hi[cens] <- surv_obj[cens, "time"]
    } else {
      st <- surv_obj[, "status"]
      lo[st %in% c(0, 3)] <- surv_obj[st %in% c(0, 3), "time1"]
      hi[st == 2]         <- surv_obj[st == 2, "time1"]
      hi[st == 3]         <- surv_obj[st == 3, "time2"]
    }
    p_lo <- dist_f(lo)
    p_hi <- dist_f(hi)
    p_hi[hi == Inf] <- 1
    risk <- loses(p_hi[cens], p_lo[cens])
  }
  if (identical(tp, "counting")) {
    risk <- risk || loses(rep(1, nrow(surv_obj)), dist_f(surv_obj[, "start"]))
  }
  if (risk) {
    stop("The likelihood may lose numerical precision at these censoring or entry times. Results cannot be reported reliably.", call. = FALSE)
  }
  invisible(NULL)
}

.sapm_native_fit <- function(formula, dataset, options, family, components, mixture, inits,
                             case_weights, hessian = FALSE, constraint = NULL, fixed = numeric(0),
                             parameter_names = NULL, specification = NULL,
                             search_prov = NULL, selected_point = NULL) {
  s2d <- options[["safeToDisplay"]] %||% list()
  hess_warn <- FALSE
  warns <- character(0)
  if (!isTRUE(hessian)) inits <- .sapm_feasible_inits(inits, constraint, family, components)
  f_eval <- formula
  environment(f_eval) <- asNamespace("survival")
  fit_call <- list(
    formula = f_eval,
    data    = dataset,
    dist    = mixture[["dlist"]],
    dfns    = mixture[["dfns"]],
    inits   = inits,
    method  = "BFGS",
    control = if (isTRUE(hessian)) list(maxit = 0) else list(maxit = 1000, reltol = 1e-10),
    hessian = isTRUE(hessian),
    cl      = options[["coefficientsConfidenceIntervalsLevel"]]
  )
  if (!is.null(specification)) {
    fit_call[["anc"]] <- specification[["anc"]]
  } else if (components > 1L && length(inits) > length(mixture[["dlist"]][["pars"]])) {
    fit_call[["anc"]] <- stats::setNames(rep(list(f_eval[-2L]), components - 1L), paste0(family[["location"]], 2:components))
  }
  if (nzchar(options[["weights"]])) fit_call[["weights"]] <- as.double(case_weights)

  schema <- if (!is.null(specification)) .sap_native_schema(fit_call, specification, fixed, s2d) else NULL

  if (!is.null(constraint)) {
    c_inits <- inits
    if (!is.null(selected_point)) {
      idxs <- .sapm_constraint_bounds(constraint, family, components, length(inits))[["index"]]
      inv_lk <- family[["inv.transforms"]][[match(constraint[["parameter"]], family[["pars"]])]]
      c_inits[idxs] <- inv_lk(selected_point[idxs])
    }
    pt <- .sapm_constraint_point(c_inits, constraint, family, components)
    if (!pt[["feasible"]]) {
      return(list(
        fit = try(stop("The initial parameters do not satisfy the minimum log-time standard deviation.", call. = FALSE), silent = TRUE),
        hessianWarning = FALSE, warnings = warns
      ))
    }
    if (isTRUE(hessian)) {
      fix_i <- match(names(fixed), mixture[["dlist"]][["pars"]])
      fit_call[["hessian"]] <- !any(pt[["active"]] & !(pt[["index"]] %in% fix_i))
    } else {
      bnds <- .sapm_constraint_bounds(constraint, family, components, length(inits))
      fit_call[["method"]]  <- "L-BFGS-B"
      fit_call[["lower"]]   <- bnds[["lower"]]
      fit_call[["upper"]]   <- bnds[["upper"]]
      fit_call[["control"]] <- list(maxit = 1000, factr = 1e5, ndeps = rep(1e-6, length(inits)), fnscale = sum(case_weights), pgtol = 1e-6)
    }
  }

  if (!is.null(schema)) fit_call <- .sap_eyring_initials(fit_call, schema, fixed)
  fit_call <- .sap_fixed_fit_call(fit_call, fixed, parameter_names)
  if (!is.null(schema)) fit_call <- .sap_eyring_controls(fit_call, schema)

  fit <- try(withCallingHandlers(
    suppressMessages(.sap_compressed_fit(fit_call, function(...) {
      nc <- list(...)
      attr(nc, "nativeFixedValues") <- attr(fit_call, "nativeFixedValues")
      .sap_native_fit(nc, schema, options[["censoringType"]], search_prov, selected_point)
    })),
    warning = function(w) {
      msg <- conditionMessage(w)
      if (grepl("hessian|covariance", msg, ignore.case = TRUE)) {
        hess_warn <<- TRUE
      } else {
        warns <<- unique(c(warns, msg))
      }
      invokeRestart("muffleWarning")
    }
  ), silent = TRUE)

  fit <- .sap_complete_fixed_fit(
    fit, fixed, options[["coefficientsConfidenceIntervalsLevel"]],
    if (is.null(specification)) numeric(0) else specification[["structuralFixed"]]
  )
  if (!.sap_is_try_error(fit)) {
    attr(fit, "structuralInitialAdjustment") <- attr(fit_call, "structuralInitialAdjustment")
    if (!is.null(specification)) attr(fit, "equations") <- .sap_verify_native_schema(fit, schema[["specification"]])
    if (!is.null(attr(fit, "inferenceUnavailable", exact = TRUE)) || isTRUE(attr(fit, "nativeHessianWarning", exact = TRUE))) {
      hess_warn <- TRUE
    }
  }
  list(fit = fit, hessianWarning = hess_warn, warnings = warns)
}

.sapm_candidate_diagnostics <- function(fit, family, components, surv_obj, case_weights) {
  parts <- .sapm_component_estimates(fit, family, components)
  theta <- fit[["res.t"]][, "est"]
  post <- suppressWarnings(.sapm_posterior(fit, family, components, surv_obj))
  ess <- colSums(post * case_weights)

  vary_anc <- any(vapply(attr(fit, "equations")[["equations"]], function(eq) {
    !identical(eq[["parameter"]], family[["location"]]) && .sap_equation_varies(fit, eq)
  }, logical(1L)))
  if (vary_anc) {
    pars <- .sapm_observation_parameters(fit, family, components)
    log_iqr <- vapply(pars, function(p) {
      lo <- try(suppressWarnings(do.call(family[["q"]], c(list(0.25), p))), silent = TRUE)
      hi <- try(suppressWarnings(do.call(family[["q"]], c(list(0.75), p))), silent = TRUE)
      if (.sap_is_try_error(lo) || .sap_is_try_error(hi)) return(rep(NA_real_, nrow(surv_obj)))
      val <- rep_len(log(hi) - log(lo), nrow(surv_obj))
      val[!is.finite(val)] <- NA_real_
      val
    }, numeric(nrow(surv_obj)))
    ratios <- apply(log_iqr, 1L, function(r) {
      r <- r[is.finite(r)]
      if (length(r) > 1L && max(r) > 0) min(r) / max(r) else NA_real_
    })
    iqr_ratio <- if (any(is.finite(ratios))) min(ratios[is.finite(ratios)]) else NA_real_
  } else {
    log_iqr <- vapply(parts[["base"]], function(b) {
      qs <- try(suppressWarnings(do.call(family[["q"]], c(list(c(0.25, 0.75)), as.list(b)))), silent = TRUE)
      if (.sap_is_try_error(qs) || any(!is.finite(qs)) || any(qs <= 0)) return(NA_real_)
      log(qs[2L]) - log(qs[1L])
    }, numeric(1L))
    fin_iqr <- log_iqr[is.finite(log_iqr)]
    iqr_ratio <- if (length(fin_iqr) > 1L && max(fin_iqr) > 0) min(fin_iqr) / max(fin_iqr) else NA_real_
  }
  mag <- .sapm_conditional_magnitude(fit, family, components)
  degen <- any(!is.finite(theta)) || any(!is.finite(ess)) || min(ess) < 3 ||
    (is.finite(iqr_ratio) && iqr_ratio < 0.01) || any(mag) || (fit[["opt"]][["convergence"]] != 0)
  list(degenerate = degen)
}

.sapm_singular_candidate <- function(fit) {
  if (fit[["npars"]] == 0L) return(FALSE)
  H <- .sap_native_diagnostic_hessian(fit)
  if (!is.matrix(H) || !identical(dim(H), rep(as.integer(fit[["npars"]]), 2L)) || any(!is.finite(H))) return(NA)
  H <- (H + t(H)) / 2
  if (any(diag(H) <= 0)) return(TRUE)
  sc <- sqrt(diag(H))
  nrm <- H / outer(sc, sc)
  if (any(!is.finite(nrm))) return(NA)
  eigs <- tryCatch(eigen(nrm, symmetric = TRUE, only.values = TRUE)[["values"]], error = function(e) NULL)
  if (is.null(eigs) || any(!is.finite(eigs))) return(NA)
  min(eigs) <= nrow(H) * .Machine$double.eps * max(abs(eigs))
}

.sapm_select_candidate <- function(candidates, constrained = FALSE) {
  ll <- vapply(candidates, function(x) x[["logLik"]], numeric(1L))
  degen <- vapply(candidates, function(x) x[["degenerate"]], logical(1L))
  start <- vapply(candidates, function(x) x[["start"]], character(1L))
  conv <- vapply(candidates, function(x) x[["converged"]], logical(1L))

  if (isTRUE(constrained) && !any(conv)) {
    stop("No constrained candidate converged. Try more starting values, a different distribution, or fewer components.", call. = FALSE)
  }
  elig <- if (isTRUE(constrained)) conv else if (any(!degen)) !degen else rep(TRUE, length(candidates))
  sel <- which(elig)[which.max(ll[elig])]
  comp <- if (isTRUE(constrained)) conv else !degen
  reached <- comp & (ll > ll[sel] - 0.01)
  distinct <- comp & (ll <= ll[sel] - 0.01)
  list(
    selected      = sel,
    starts        = length(unique(start)),
    replication   = length(unique(start[reached])),
    nextBest      = if (any(distinct)) max(ll[distinct]) else NA_real_,
    degenerate    = sum(degen),
    allDegenerate = all(degen),
    candidates    = data.frame(
      start      = start,
      iteration  = vapply(candidates, function(x) x[["iteration"]], numeric(1L)),
      logLik     = ll,
      degenerate = degen,
      converged  = conv,
      selected   = seq_along(candidates) == sel,
      stringsAsFactors = FALSE
    )
  )
}

.sapm_finalize_candidates <- function(candidates, finalize, constrained = FALSE) {
  fin_list <- vector("list", length(candidates))
  repeat {
    sel <- .sapm_select_candidate(candidates, constrained)
    idx <- sel[["selected"]]
    cand <- candidates[[idx]]
    if (is.null(fin_list[[idx]])) fin_list[[idx]] <- finalize(cand)
    nat <- fin_list[[idx]]
    if (.sap_is_try_error(nat[["fit"]])) {
      stop(sprintf("The mixture model could not be finalized: %s", .sap_error_message(nat[["fit"]])), call. = FALSE)
    }
    if (isTRUE(constrained) || isTRUE(cand[["degenerate"]]) || !isTRUE(.sapm_singular_candidate(nat[["fit"]]))) {
      return(list(selection = sel, candidate = cand, native = nat))
    }
    candidates[[idx]][["degenerate"]] <- TRUE
  }
}

.sapm_hessian_pd <- function(fit) {
  H <- .sap_native_diagnostic_hessian(fit)
  if (fit[["npars"]] == 0L) return(TRUE)
  if (is.null(H) || any(!is.finite(H))) return(NA)
  H <- (H + t(H)) / 2
  ev <- try(eigen(H, symmetric = TRUE, only.values = TRUE)[["values"]], silent = TRUE)
  if (.sap_is_try_error(ev) || any(!is.finite(ev))) return(NA)
  min(ev) > 0
}

.sapm_duplicated_components <- function(fit, family, components, surv_obj) {
  if (components == 1L) return(matrix(integer(0), ncol = 2L))
  tm <- .sapm_observed_times(surv_obj)
  pars <- .sapm_observation_parameters(fit, family, components)
  dist_m <- matrix(vapply(pars, function(x) do.call(family[["p"]], c(list(tm), x)), numeric(length(tm))), nrow = length(tm))
  pairs <- t(utils::combn(components, 2L))
  keep <- apply(pairs, 1L, function(pr) {
    d <- abs(dist_m[, pr[1L]] - dist_m[, pr[2L]])
    d <- d[is.finite(d)]
    length(d) > 0L && max(d) < 0.01
  })
  pairs[keep, , drop = FALSE]
}

.sapm_extract_previous_solution <- function(previous_fit, family, components, surv_obj) {
  if (is.null(previous_fit) || .sap_is_try_error(previous_fit)) return(NULL)
  if (components == 2L) {
    base <- stats::setNames(previous_fit[["res"]][family[["pars"]], "est"], family[["pars"]])
    beta <- .sap_equation_betas(previous_fit, family)
    return(list(
      parameters = list(.sapm_parameters(family, base, beta, .sap_equation_matrices(previous_fit, family),
                                         previous_fit[["res.t"]][family[["pars"]], "est"])),
      posterior  = matrix(1, nrow(surv_obj), 1L)
    ))
  }
  list(
    parameters = .sapm_observation_parameters(previous_fit, family, components - 1L),
    posterior  = .sapm_posterior(previous_fit, family, components - 1L, surv_obj)
  )
}

.sapm_fit_single <- function(dataset, options, distribution, model_terms) {
  s2d <- options[["safeToDisplay"]] %||% list()
  constraint <- .sapm_constraint_spec(options, distribution, dataset, model_terms)
  family <- .sapm_family(distribution)
  fixed <- .sap_fixed_parameters(options, distribution)
  .sap_check_fixed_constraint(fixed, constraint)
  fixed <- fixed[[1L]]
  spec <- .sap_compile_equations(dataset, options, family, model_terms)
  formula <- spec[["formula"]]
  fixed <- c(fixed, spec[["fixed"]])
  par_nms <- spec[["parameterNames"]]
  weights <- .sap_case_weights(dataset, options)
  dlist <- .sapm_constraint_distribution(distribution, constraint, family)

  pilot_call <- list(formula = formula, anc = spec[["anc"]], data = dataset, dist = dlist,
                     method = "BFGS", hessian = FALSE, control = list(maxit = 0))
  if (nzchar(options[["weights"]])) pilot_call[["weights"]] <- weights
  schema <- .sap_native_schema(pilot_call, spec, fixed, s2d)
  pilot <- schema[["fit"]]
  desc <- list(dlist = flexsurv::flexsurv.dists[[distribution]], dfns = NULL)
  init_seed <- unname(pilot[["res"]][, "est"])

  nat <- .sapm_native_fit(formula, dataset, options, family, 1L, desc, init_seed, weights,
                          constraint = constraint, fixed = fixed, parameter_names = par_nms, specification = spec)
  if (.sap_is_try_error(nat[["fit"]])) stop(.sap_error_message(nat[["fit"]]), call. = FALSE)
  cand <- nat[["fit"]]
  sel_warns <- nat[["warnings"]]
  if (cand[["opt"]][["convergence"]] != 0) {
    stop("The constrained optimizer did not converge. Try a different distribution or a simpler model.", call. = FALSE)
  }

  sel_pt <- unname(cand[["res.t"]][, "est"])
  nat <- .sapm_native_fit(formula, dataset, options, family, 1L, desc, init_seed, weights,
                          hessian = TRUE, constraint = constraint, fixed = fixed, parameter_names = par_nms,
                          specification = spec, search_prov = attr(cand, "searchProvenance"), selected_point = sel_pt)
  if (.sap_is_try_error(nat[["fit"]])) stop(.sap_error_message(nat[["fit"]]), call. = FALSE)
  fit <- nat[["fit"]]
  .sapm_check_final_point(fit, sel_pt, cand[["loglik"]], link = TRUE)
  info <- .sapm_constraint_info(fit, constraint, family, 1L)
  fit <- .sapm_apply_constraint_inference(fit, info)
  attr(fit, "nativeWarnings") <- unique(c(sel_warns, nat[["warnings"]]))
  attr(fit, "nativeHessianWarning") <- !isTRUE(info[["active"]]) &&
    (nat[["hessianWarning"]] || !isTRUE(.sapm_hessian_pd(fit)) || any(!is.finite(fit[["cov"]])))
  fit
}

.sapm_fit_mixture <- function(dataset, options, distribution, model_terms, components, previous_solution = NULL) {
  .sap_set_seed(options)
  s2d <- options[["safeToDisplay"]] %||% list()
  family <- .sapm_family(distribution)
  constraint <- .sapm_constraint_spec(options, distribution, dataset, model_terms)
  fixed <- .sap_fixed_parameters(options, distribution, components)
  .sap_check_fixed_constraint(fixed, constraint)
  formula <- .sap_get_formula(options, model_terms, dataset)
  spec <- .sap_compile_equations(dataset, options, family, model_terms, components)
  nat_fixed <- c(.sapm_fixed_native_parameters(fixed), spec[["fixed"]])
  reg_fixed <- lapply(seq_len(components), function(k) {
    .sap_regression_fixed(dataset, model_terms, formula, k, .sap_case_weights(dataset, options), s2d)
  })
  surv_obj <- .sap_get_surv_object(options, dataset)
  case_w <- .sap_case_weights(dataset, options)
  truncated <- identical(options[["censoringType"]], "counting")

  em_opts <- options
  if (truncated) {
    em_opts[["censoringType"]] <- "right"
    em_opts[["timeToEvent"]]   <- options[["intervalEnd"]]
  }
  em_surv <- .sap_get_surv_object(em_opts, dataset)
  term_lbls <- attr(stats::terms(formula), "term.labels")
  em_f <- stats::reformulate(
    if (length(term_lbls) > 0L) term_lbls else "1",
    response = .sap_get_formula(em_opts, model_terms, dataset)[[2L]]
  )
  environment(em_f) <- asNamespace("survival")
  covs <- stats::model.matrix(em_f, stats::model.frame(em_f, dataset))[, -1L, drop = FALSE]
  em_spec <- .sap_compile_equations(dataset, em_opts, family, model_terms)
  poly_eq <- any(vapply(em_spec[["equations"]], function(eq) {
    any(vapply(eq[["equation"]][["transformations"]], function(tr) identical(tr[["transformation"]], "polynomial"), logical(1L)))
  }, logical(1L)))
  full_poly <- poly_eq && (attr(em_surv, "type") %in% c("right", "interval")) &&
    any(em_surv[, 1L] == 0 & em_surv[, ncol(em_surv)] == 0)
  complete_eqs <- any(vapply(
    em_spec[["equations"]][setdiff(names(em_spec[["equations"]]), family[["location"]])],
    function(eq) length(eq[["slopeNames"]]) > 0L, logical(1L)
  )) || length(em_spec[["structuralFixed"]]) > 0L || .sap_check_model_rank(spec, nat_fixed, s2d) || full_poly
  mixture <- .sapm_mixture_distribution(family, components)
  par_nms <- spec[["parameterNames"]]

  prev_sol <- previous_solution
  if (isTRUE(options[["mixtureStartingValuesSplitOfThePreviousSolution"]]) && is.null(prev_sol)) {
    prev_fit <- .sap_fit_model_cell(dataset, options, distribution, model_terms, components - 1L,
                                    previous_solution = NULL, silent = TRUE)
    prev_sol <- .sapm_extract_previous_solution(prev_fit, family, components, surv_obj)
  }

  starts <- .sapm_starts(options, family, surv_obj, em_surv, components, prev_sol, case_w)
  if (length(starts) == 0L) stop("No starting values could be constructed for the mixture model.", call. = FALSE)

  candidates <- list()
  fit_err <- NULL
  prec_rej <- 0L
  failures <- list()
  rec_fail <- function(st_nm, iter, stage, err) {
    fit_err <<- .sap_error_message(err)
    failures[[length(failures) + 1L]] <<- data.frame(
      start = st_nm, iteration = iter, stage = stage, message = fit_err, stringsAsFactors = FALSE
    )
  }

  for (start in starts) {
    jaspNg::jasp_check_cancelled()
    if (.sap_is_try_error(start[["posterior"]])) {
      rec_fail(start[["name"]], NA_real_, "initialization", start[["posterior"]])
      next
    }
    states <- try(.sapm_em(
      em_formula    = em_f,
      dataset       = dataset,
      surv_obj      = em_surv,
      covariates    = covs,
      family        = family,
      components    = components,
      case_weights  = case_w,
      posterior     = start[["posterior"]],
      iterations    = as.integer(options[["mixtureEmIterations"]]),
      constraint    = constraint,
      fixed         = fixed,
      regression    = reg_fixed,
      specification = if (complete_eqs) em_spec else NULL,
      model_terms   = model_terms,
      options       = em_opts
    ), silent = TRUE)
    if (.sap_is_try_error(states)) {
      rec_fail(start[["name"]], NA_real_, "EM", states)
      next
    }

    for (state in states) {
      jaspNg::jasp_check_cancelled()
      inits <- try({
        ord <- if (length(setdiff(names(nat_fixed), names(spec[["structuralFixed"]]))) > 0L) {
          seq_len(components)
        } else {
          .sapm_component_order(family, state[["base"]])
        }
        .sapm_inits(mixture, state[["base"]][ord], state[["beta"]][ord], state[["probabilities"]][ord], spec)
      }, silent = TRUE)
      if (.sap_is_try_error(inits)) {
        rec_fail(start[["name"]], state[["iteration"]], "initialization", inits)
        next
      }
      nat <- try(.sapm_native_fit(
        formula, dataset, options, family, components, mixture, inits, case_w,
        constraint = constraint, fixed = nat_fixed, parameter_names = par_nms, specification = spec
      ), silent = TRUE)
      err <- if (inherits(nat, "try-error")) nat else nat[["fit"]]
      if (.sap_is_try_error(err)) {
        rec_fail(start[["name"]], state[["iteration"]], "optimization", err)
        next
      }
      fit <- nat[["fit"]]
      prec <- try(.sapm_check_precision(fit, family, components, surv_obj), silent = TRUE)
      if (.sap_is_try_error(prec)) {
        prec_rej <- prec_rej + 1L
        rec_fail(start[["name"]], state[["iteration"]], "precision", prec)
        next
      }
      diag <- try(.sapm_candidate_diagnostics(fit, family, components, surv_obj, case_w), silent = TRUE)
      if (.sap_is_try_error(diag)) {
        rec_fail(start[["name"]], state[["iteration"]], "diagnostics", diag)
        next
      }
      ord_inits <- try(list(
        natural = .sapm_ordered_inits(fit, family, components),
        link    = .sapm_ordered_inits(fit, family, components, link = TRUE)
      ), silent = TRUE)
      if (.sap_is_try_error(ord_inits)) {
        rec_fail(start[["name"]], state[["iteration"]], "ordering", ord_inits)
        next
      }
      candidates[[length(candidates) + 1L]] <- c(
        list(
          start            = start[["name"]],
          iteration        = state[["iteration"]],
          logLik           = fit[["loglik"]],
          converged        = fit[["opt"]][["convergence"]] == 0,
          inits            = ord_inits[["natural"]],
          initialSeed      = inits,
          selectedPoint    = ord_inits[["link"]],
          warnings         = nat[["warnings"]],
          searchProvenance = attr(fit, "searchProvenance")
        ),
        diag
      )
    }
  }

  fail_df <- if (length(failures) > 0L) do.call(rbind, failures) else
    data.frame(start = character(0), iteration = numeric(0), stage = character(0), message = character(0), stringsAsFactors = FALSE)
  if (length(candidates) == 0L) {
    e <- simpleError(sprintf(
      "The mixture model could not be estimated from any starting value: %s",
      if (is.null(fit_err)) "the optimizer failed." else fit_err
    ))
    e[["mixture"]] <- list(starts = length(starts), failedStarts = length(starts), failures = fail_df)
    stop(e)
  }

  finalized <- .sapm_finalize_candidates(candidates, function(cand) {
    nat <- .sapm_native_fit(
      formula, dataset, options, family, components, mixture, cand[["initialSeed"]], case_w,
      hessian = TRUE, constraint = constraint, fixed = nat_fixed, parameter_names = par_nms,
      specification = spec, search_prov = cand[["searchProvenance"]], selected_point = cand[["selectedPoint"]]
    )
    if (!.sap_is_try_error(nat[["fit"]])) {
      .sapm_check_precision(nat[["fit"]], family, components, surv_obj)
      .sapm_check_final_point(nat[["fit"]], cand[["selectedPoint"]], cand[["logLik"]], link = TRUE)
    }
    nat
  }, constrained = !is.null(constraint))

  sel <- finalized[["selection"]]
  best <- finalized[["candidate"]]
  nat <- finalized[["native"]]
  fit <- nat[["fit"]]
  con_info <- .sapm_constraint_info(fit, constraint, family, components)
  fit <- .sapm_apply_constraint_inference(fit, con_info)
  fit[["call"]] <- NULL

  est <- .sapm_component_estimates(fit, family, components)
  post <- .sapm_posterior(fit, family, components, surv_obj)
  sizes <- .sapm_effective_sizes(post, case_w, .sapm_event_indicator(surv_obj))
  hess_pd <- .sapm_hessian_pd(fit)
  div_eff <- .sapm_diverging_effects(fit, family, components)

  attr(fit, "mixture") <- list(
    family                  = family[["family"]],
    components              = as.integer(components),
    truncated               = truncated,
    candidates              = sel[["candidates"]],
    starts                  = length(starts),
    failedStarts            = length(setdiff(vapply(starts, function(s) s[["name"]], character(1L)), sel[["candidates"]][["start"]])),
    failures                = fail_df,
    replication             = sel[["replication"]],
    nextBest                = sel[["nextBest"]],
    degenerate              = sel[["degenerate"]],
    allDegenerate           = sel[["allDegenerate"]],
    selectedDegenerate      = best[["degenerate"]],
    precisionRejected       = prec_rej,
    converged               = best[["converged"]],
    minEss                  = min(sizes[["ess"]]),
    minEvents               = min(sizes[["events"]]),
    hessianPositiveDefinite = hess_pd,
    hessianWarning          = if (!is.null(con_info) && isTRUE(con_info[["active"]])) FALSE else nat[["hessianWarning"]] || !isTRUE(hess_pd) || any(!is.finite(fit[["cov"]])),
    warnings                = unique(c(best[["warnings"]], nat[["warnings"]])),
    collapsed               = which(est[["probabilities"]] < 1e-3 | est[["collapsed"]] | div_eff),
    duplicated              = .sapm_duplicated_components(fit, family, components, surv_obj),
    posterior               = post
  )
  fit
}

# ---- Mixture Component Statistics, Diagnostics & Messages -------------------

.sapm_components_table_data <- function(fit, level, kinds, direction = "twoSided") {
  mix <- attr(fit, "mixture")
  family <- .sapm_family(mix[["family"]])
  components <- mix[["components"]]
  est_t <- fit[["res.t"]][, "est"]

  quantities <- function(theta) {
    pars <- .sapm_base_parameters(theta, family, components)
    unlist(lapply(seq_len(components), function(k) {
      vapply(kinds, function(kind) switch(
        kind,
        "probability" = pars[["probabilities"]][k],
        "mean" = {
          m <- try(do.call(family[["mean"]], as.list(pars[["base"]][[k]])), silent = TRUE)
          if (.sap_is_try_error(m)) NA_real_ else m
        },
        "median" = .sapm_component_median(family, pars[["base"]][[k]])
      ), numeric(1L))
    }), use.names = FALSE)
  }

  estimate <- quantities(est_t)
  se <- rep(NA_real_, length(estimate))
  if (!.sap_constraint_active(fit) && (fit[["npars"]] == 0L || .sap_usable_covariance(fit))) {
    jac <- matrix(0, length(estimate), length(est_t))
    base_i <- setdiff(seq_along(est_t), c(fit[["covpars"]], fit[["fixedpars"]]))
    for (i in base_i) {
      step <- 1e-5 * max(abs(est_t[i]), 1)
      hi <- lo <- est_t
      hi[i] <- hi[i] + step
      lo[i] <- lo[i] - step
      jac[, i] <- (quantities(hi) - quantities(lo)) / (2 * step)
    }
    se <- sqrt(pmax(diag(jac %*% .sap_parameter_covariance(fit) %*% t(jac)), 0))
  }

  estimate[!is.finite(estimate)] <- NA_real_
  se[!is.finite(se)] <- NA_real_
  links <- rep(ifelse(kinds == "probability", "logit", "log"), components)
  z <- .sap_bound_critical(level, direction)
  lower <- upper <- rep(NA_real_, length(estimate))
  lg_m <- links == "logit" & !is.na(se) & estimate > 0 & estimate < 1
  ln_m <- links == "log" & !is.na(se) & estimate > 0
  lower[lg_m] <- stats::plogis(stats::qlogis(estimate[lg_m]) - z * se[lg_m] / (estimate[lg_m] * (1 - estimate[lg_m])))
  upper[lg_m] <- stats::plogis(stats::qlogis(estimate[lg_m]) + z * se[lg_m] / (estimate[lg_m] * (1 - estimate[lg_m])))
  lower[ln_m] <- exp(log(estimate[ln_m]) - z * se[ln_m] / estimate[ln_m])
  upper[ln_m] <- exp(log(estimate[ln_m]) + z * se[ln_m] / estimate[ln_m])
  if (identical(direction, "lower")) upper[] <- NA_real_
  if (identical(direction, "upper")) lower[] <- NA_real_
  lower[!is.finite(lower)] <- NA_real_
  upper[!is.finite(upper)] <- NA_real_

  labels <- c(probability = "Mixing probability", mean = "Mean", median = "Median")
  nq <- length(kinds)
  comp_col <- rep(NA_character_, length(estimate))
  comp_col[seq(1L, length(estimate), by = nq)] <- sprintf("Component %d", seq_len(components))

  data.frame(
    component = comp_col,
    quantity  = rep(unname(labels[kinds]), components),
    est       = estimate,
    se        = se,
    lower     = lower,
    upper     = upper,
    stringsAsFactors = FALSE
  )
}

.sapm_mixing_probabilities <- function(fit, level, direction = "twoSided") {
  data <- .sapm_components_table_data(fit, level, kinds = "probability", direction = direction)
  w_idx <- match(paste0("v", seq_len(attr(fit, "components") - 1L)), rownames(fit[["res.t"]]))
  for (k in seq_len(nrow(data))) {
    if (all(w_idx[seq_len(min(k, length(w_idx)))] %in% fit[["fixedpars"]])) {
      data[k, c("se", "lower", "upper")] <- NA_real_
    }
  }
  data[c("est", "se", "lower", "upper")]
}

.sapm_coefficients_names <- function(coeff_df, fit, options) {
  mix <- attr(fit, "mixture")
  family <- .sapm_family(mix[["family"]])
  components <- mix[["components"]]
  nms <- rownames(fit[["res"]])
  coeff_df[["mixtureComponent"]] <- NA_integer_

  for (k in seq_len(components)) {
    for (p_nm in family[["pars"]]) {
      coeff_df[["coefficient"]][nms == paste0(p_nm, k)] <- p_nm
      coeff_df[["mixtureComponent"]][nms == paste0(p_nm, k)] <- k
      idx <- fit[["covpars"]][fit[["mx"]][[paste0(p_nm, k)]]]
      coeff_df[["mixtureComponent"]][idx] <- k
    }
  }

  w_idx <- which(nms %in% paste0("v", seq_len(components - 1L)))
  if (length(w_idx) > 0L) {
    probs <- .sapm_mixing_probabilities(fit, options[["coefficientsConfidenceIntervalsLevel"]], options[["confidenceIntervalBounds"]])
    repl <- coeff_df[rep(w_idx[1L], components), , drop = FALSE]
    repl[["coefficient"]]             <- "mixing probability"
    repl[["est"]]                     <- probs[["est"]]
    repl[["se"]]                      <- probs[["se"]]
    repl[["lower"]]                   <- probs[["lower"]]
    repl[["upper"]]                   <- probs[["upper"]]
    repl[["isRegressionCoefficient"]] <- FALSE
    repl[["mixtureComponent"]]        <- seq_len(components)
    coeff_df <- rbind(
      coeff_df[seq_len(min(w_idx) - 1L), , drop = FALSE],
      repl,
      coeff_df[-seq_len(max(w_idx)), , drop = FALSE]
    )
    rownames(coeff_df) <- NULL
  }
  coeff_df <- coeff_df[order(coeff_df[["mixtureComponent"]], coeff_df[["coefficient"]] != "mixing probability"), , drop = FALSE]
  rownames(coeff_df) <- NULL
  coeff_df
}

.sapm_list_label <- function(x) {
  if (length(x) == 1L) return(as.character(x))
  sprintf("%s and %s", paste(x[-length(x)], collapse = ", "), x[length(x)])
}

.sapm_coinciding_sets <- function(duplicated_mat, components) {
  s <- seq_len(components)
  for (i in seq_len(nrow(duplicated_mat))) {
    s[s == s[duplicated_mat[i, 2L]]] <- s[duplicated_mat[i, 1L]]
  }
  Filter(function(x) length(x) > 1L, unname(split(seq_len(components), s)))
}

.sapm_cell_label <- function(fit, options, components = attr(fit, "components")) {
  comp_str <- if (length(components) == 1L) {
    .sap_components_label(components)
  } else {
    sprintf("%s components", .sapm_list_label(components))
  }
  sg_str <- if (.sap_has_subgroups(options)) paste0(" (", attr(fit, "subgroupLabel"), ")") else ""
  sprintf("%s model %s with %s%s", attr(fit, "distribution"), attr(fit, "modelTitle"), comp_str, sg_str)
}

.sap_constraint_note <- function(fit) {
  con <- attr(fit, "constraints", exact = TRUE)
  if (is.null(con)) return(NULL)
  if (identical(con[["spreadType"]], "relative")) {
    return(sprintf(
      "The baseline standard deviation of the natural logarithm of survival time was constrained to be at least %g in each component (%g%% of the unconstrained one-component model's baseline log-time standard deviation, %g).",
      con[["minimumLogTimeSd"]], con[["relativePercent"]], con[["referenceLogTimeSd"]]
    ))
  }
  sprintf("The baseline standard deviation of the natural logarithm of survival time was constrained to be at least %g in each component.",
          con[["minimumLogTimeSd"]])
}

.sap_constraint_warning <- function(fit) {
  if (!.sap_constraint_active(fit)) return(NULL)
  sprintf(
    "The minimum log-time standard deviation bound (%g) is active. Standard errors, confidence intervals, covariance estimates, Wald tests, and likelihood-ratio tests involving this fit are unavailable.",
    attr(fit, "constraints")[["minimumLogTimeSd"]]
  )
}

.sap_native_fit_warnings <- function(fit) {
  msgs <- character(0)
  unavail <- attr(fit, "inferenceUnavailable", exact = TRUE)
  if (!is.null(unavail)) msgs <- sprintf("Inference unavailable: %s", unavail)
  for (m in attr(fit, "nativeWarnings", exact = TRUE)) {
    if (is.null(unavail) || !grepl("hessian|covariance|positive definite|eigen|standard error", m, ignore.case = TRUE)) {
      msgs <- c(msgs, sprintf("Estimation warning: %s", m))
    }
  }
  hw <- attr(fit, "nativeHessianWarning", exact = TRUE)
  if (is.null(unavail) && isTRUE(hw)) {
    msgs <- c(msgs, "The Hessian or parameter covariance could not be used reliably; standard errors and confidence intervals may be unavailable or unreliable.")
  }
  msgs
}

.sapm_fit_messages <- function(fit) {
  mix <- attr(fit, "mixture", exact = TRUE)
  msgs <- c(.sap_constraint_warning(fit), .sap_native_fit_warnings(fit))
  if (is.null(mix)) return(msgs)
  if (mix[["precisionRejected"]] > 0L) {
    msgs <- c(msgs, sprintf(
      "%d candidate fit(s) omitted because likelihood could not be evaluated reliably at the available numerical precision.",
      mix[["precisionRejected"]]
    ))
  }
  if (nrow(mix[["failures"]]) > 0L) {
    msgs <- c(msgs, sprintf(
      "%d starting-value or candidate attempt(s) failed and were omitted; %d of %d starts produced no usable candidate.",
      nrow(mix[["failures"]]), mix[["failedStarts"]], mix[["starts"]]
    ))
  }
  for (m in mix[["warnings"]]) msgs <- c(msgs, sprintf("Estimation warning: %s", m))
  if (!isTRUE(mix[["allDegenerate"]]) && mix[["replication"]] <= 1L && mix[["starts"]] >= 2L) {
    msgs <- c(msgs, sprintf(
      "The reported solution was reached by only %d of %d starts; the estimates might be a local optimum. Consider more random starts.",
      mix[["replication"]], mix[["starts"]]
    ))
  }
  if (isTRUE(mix[["allDegenerate"]])) {
    msgs <- c(msgs, "All candidate solutions were flagged as degenerate or failed to converge; the reported estimates may be unreliable.")
  } else if (!is.null(attr(fit, "constraints", exact = TRUE)) && isTRUE(mix[["selectedDegenerate"]])) {
    msgs <- c(msgs, "The selected solution triggered component diagnostics despite satisfying the spread bound.")
  }
  if (!isTRUE(mix[["allDegenerate"]]) && is.finite(mix[["minEvents"]]) && mix[["minEvents"]] < 5) {
    msgs <- c(msgs, sprintf(
      "The smallest component is supported by %.1f effective events; such a component is weakly identified. Consider fewer components.",
      mix[["minEvents"]]
    ))
  }
  if (length(mix[["collapsed"]]) > 0L) {
    msgs <- c(msgs, sprintf(
      "Component(s) %s have a negligible weight or diverging parameters; consider fewer components.",
      paste(mix[["collapsed"]], collapse = ", ")
    ))
  }
  coinc <- .sapm_coinciding_sets(mix[["duplicated"]], mix[["components"]])
  if (length(coinc) == 1L && length(coinc[[1L]]) == mix[["components"]]) {
    msgs <- c(msgs, "All components coincide; the mixture is not identified and its standard errors are unreliable.")
  } else {
    for (s in coinc) {
      msgs <- c(msgs, sprintf(
        "Components %s coincide; the mixture is not identified and its standard errors are unreliable.",
        .sapm_list_label(s)
      ))
    }
  }
  if (isTRUE(mix[["hessianWarning"]]) && nrow(mix[["duplicated"]]) == 0L) {
    msgs <- c(msgs, "The Hessian or parameter covariance could not be used reliably; standard errors and confidence intervals may be unavailable or unreliable.")
  }
  msgs
}

.sapm_local_optimum_messages <- function(fits) {
  msgs <- rep("", length(fits))
  cells <- vapply(fits, function(x) paste(attr(x, "family"), attr(x, "modelId"), attr(x, "subgroupLabel"), sep = "\n"), character(1L))
  comps <- vapply(fits, function(x) as.integer(attr(x, "components")), integer(1L))
  lls <- vapply(fits, function(x) x[["loglik"]], numeric(1L))
  for (cell in unique(cells)) {
    idx <- which(cells == cell)
    idx <- idx[order(comps[idx])]
    if (length(idx) < 2L) next
    for (i in seq.int(2L, length(idx))) {
      best <- idx[which.max(lls[idx[seq_len(i - 1L)]])]
      if (is.finite(lls[idx[i]]) && is.finite(lls[best]) && lls[idx[i]] < lls[best] - 1e-6) {
        msgs[idx[i]] <- sprintf(
          "The log-likelihood is lower than that of the nested model with %s; the reported estimates are a local optimum.",
          .sap_components_label(comps[best])
        )
      }
    }
  }
  msgs
}

.sapm_summary_messages <- function(fits, options) {
  msgs <- list(notes = character(0), warnings = character(0))
  ok_fits <- Filter(function(x) !.sap_is_try_error(x), fits)
  if (length(ok_fits) == 0L) return(msgs)
  is_mix <- vapply(ok_fits, function(x) !is.null(attr(x, "mixture", exact = TRUE)), logical(1L))
  mixes <- ok_fits[is_mix]

  msgs[["notes"]] <- unique(c(
    unlist(lapply(ok_fits, .sap_constraint_note), use.names = FALSE),
    unlist(lapply(ok_fits, .sap_info_note), use.names = FALSE)
  ))
  for (m in ok_fits[!is_mix]) {
    ms <- paste(.sapm_fit_messages(m), collapse = " ")
    if (nzchar(ms)) msgs[["warnings"]] <- c(msgs[["warnings"]], paste0(.sapm_cell_label(m, options), ": ", ms))
  }
  if (length(mixes) == 0L) return(msgs)

  if ((options[["censoringType"]] %in% c("counting", "interval")) &&
      any(vapply(mixes, function(m) attr(m, "components") > 1L, logical(1L)))) {
    msgs[["warnings"]] <- c(
      msgs[["warnings"]],
      "Each row is treated as an independent observation. Repeated intervals from the same subject are not linked to a common mixture component."
    )
  }
  fit_ms <- vapply(mixes, function(x) paste(.sapm_fit_messages(x), collapse = " "), character(1L))
  loc_ms <- .sapm_local_optimum_messages(ok_fits)[is_mix]
  fit_ms <- trimws(paste(fit_ms, loc_ms))
  cells <- vapply(seq_along(mixes), function(i) {
    paste(attr(mixes[[i]], "distribution"), attr(mixes[[i]], "modelTitle"), attr(mixes[[i]], "subgroupLabel"), fit_ms[i], sep = "\n")
  }, character(1L))
  for (cell in unique(cells[nzchar(fit_ms)])) {
    idx <- which(cells == cell)
    cs <- vapply(mixes[idx], function(x) as.integer(attr(x, "components")), integer(1L))
    msgs[["warnings"]] <- c(msgs[["warnings"]], paste0(.sapm_cell_label(mixes[[idx[1L]]], options, cs), ": ", fit_ms[idx[1L]]))
  }
  msgs
}
