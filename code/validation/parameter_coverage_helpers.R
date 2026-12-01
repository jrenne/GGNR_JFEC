# Five-parameter nominal/real model: simulation, optimization and inference.
source("code/inference/sandwich_helpers.R")

coverage_key <- function(x) paste(x$case, x$rep, sep = ":")

coverage_design <- function(replications = 500L, case = "all") {
  stopifnot(length(replications)==1L,is.finite(replications),replications>=1L)
  d <- rbind(data.frame(case="reference_15",target=.15,generator="approximate",rep=seq_len(replications)),
    data.frame(case="higher_zlb_50",target=.5,generator="approximate",rep=seq_len(replications)),
    data.frame(case="benchmark_reference",target=.15,generator="benchmark",rep=seq_len(replications)))
  if(case %in% c("reference_pair","reference_15","benchmark_reference")) d<-d[d$target==.15,]
  else if(case=="higher_zlb_50") d<-d[d$case==case,]
  else if(case!="all") stop("Choose all, reference_pair or higher_zlb_50.")
  d
}

load_small_calibration <- function() {
  readRDS(Sys.getenv("GGNR_MC_CALIBRATION_FILE",
    "outputs/diagnostics/parameter_coverage/calibration.rds"))
}

small_benchmark_cache <- new.env(parent=emptyenv())
load_small_benchmark <- function() {
  path<-Sys.getenv("GGNR_MC_GRID_FILE","outputs/diagnostics/parameter_coverage/benchmark_grid.rds")
  if(!identical(small_benchmark_cache$path,path)) {
    small_benchmark_cache$grid<-readRDS(path);small_benchmark_cache$path<-path
  }
  small_benchmark_cache$grid
}

simulate_small_panel <- function(job, calibration=load_small_calibration()) {
  months<-calibration$months;seed<-as.integer(Sys.getenv("GGNR_MC_SEED_BASE","20310100"))+job$rep
  set.seed(seed)
  nominal_error<-calibration$nominal_error
  multipliers<-c(1,.10/nominal_error,1,.10/nominal_error,calibration$inflation_error/nominal_error)
  truth<-c(logit_rho_r=qlogis(calibration$rho[1]),logit_rho_pi=qlogis(calibration$rho[2]),
    log_sd_r=log(calibration$sig[1]),log_sd_pi=log(calibration$sig[2]),log_measurement=log(nominal_error))
  means<-c(sqrt(sum(calibration$sig^2/(1-calibration$rho^2)))*qnorm(1-job$target)-2,2)
  rho<-plogis(truth[1:2]);sigma<-exp(truth[3:4]);states<-matrix(0,months,2)
  states[1,]<-rnorm(2,sd=sigma/sqrt(1-rho^2))
  for(t in 2:months) states[t,]<-rho*states[t-1,]+rnorm(2,sd=sigma)
  signal<-if(job$generator=="approximate")small_measure(states,truth,means) else
    small_benchmark_measure(states,load_small_benchmark(),means[2])
  observations<-signal+sweep(matrix(rnorm(months*5),months,5),2,exp(truth[5])*multipliers,"*")
  initial<-truth+rnorm(5,sd=.10)
  list(case=job$case,binding=job$target,generator=job$generator,rep=job$rep,seed=seed,
    truth=truth,means=means,multipliers=multipliers,observations=observations,initial=initial,
    observed_binding=mean(rowSums(states)+sum(means)<0))
}

infer_small_fit <- function(panel, fit, evaluations=0L, started=proc.time()["elapsed"]) {
  observations<-panel$observations;truth<-panel$truth;means<-panel$means
  months<-nrow(observations);multipliers<-panel$multipliers
  evaluate<-function(theta)small_filter(observations,theta,means,noise_multipliers=multipliers)
  branches <- attr(evaluate(fit$par), "branches")
  local_evaluate <- function(theta) small_filter(observations, theta, means,
    fixed_branches = branches, noise_multipliers = multipliers)
  # The five-coordinate experiment uses the same central-difference formula as
  # the empirical exercise, with an absolute 2e-4 step in each log/logit coordinate.
  base <- local_evaluate(fit$par)
  H <- matrix(0, 5, 5)
  scores <- matrix(0, months, 5)
  step <- 2e-4
  for (i in 1:5) {
    plus <- minus <- fit$par
    plus[i] <- plus[i] + step; minus[i] <- minus[i] - step
    fp <- local_evaluate(plus); fm <- local_evaluate(minus)
    scores[, i] <- (fp - fm) / (2 * step)
    H[i, i] <- -sum(fp - 2 * base + fm) / step^2
    if (i > 1) for (j in seq_len(i - 1)) {
      pp <- pm <- mp <- mm <- fit$par
      pp[i] <- pm[i] <- fit$par[i] + step
      mp[i] <- mm[i] <- fit$par[i] - step
      pp[j] <- mp[j] <- fit$par[j] + step
      pm[j] <- mm[j] <- fit$par[j] - step
      H[i, j] <- H[j, i] <- -sum(local_evaluate(pp) - local_evaluate(pm) -
        local_evaluate(mp) + local_evaluate(mm)) / (4 * step^2)
    }
  }
  eigenvalues <- if (all(is.finite(H))) eigen(H, symmetric = TRUE)$values else NA_real_
  invertible <- all(is.finite(eigenvalues)) && min(abs(eigenvalues)) > 1e-7
  white_se <- hac_se <- rep(NA_real_, 5)
  if (invertible && all(is.finite(scores))) {
    inverse <- solve(H)
    white_variance <- diag(inverse %*% crossprod(scores) %*% t(inverse))
    hac_variance <- diag(inverse %*% bartlett_score_covariance(scores, 12) %*% t(inverse))
    if (any(white_variance < 0) || any(hac_variance < 0)) {
      invertible <- FALSE
    } else {
      white_se <- sqrt(white_variance); hac_se <- sqrt(hac_variance)
    }
  }
  valid <- invertible && all(eigenvalues > 1e-7) && fit$convergence == 0L && all(is.finite(hac_se))
  result <- data.frame(
    case = panel$case, target_binding = panel$binding, rep = panel$rep, seed = panel$seed, method = "IEKF",
    generator = panel$generator, parameter = names(truth), true = truth, estimate = fit$par,
    se = white_se, hac_se = hac_se,
    coverage_white = abs(fit$par - truth) <= 1.96 * white_se,
    coverage_hac = abs(fit$par - truth) <= 1.96 * hac_se,
    length_hac = 2 * 1.96 * hac_se, convergence = fit$convergence,
    invertible = invertible, positive = all(eigenvalues > 1e-7), valid = valid,
    observed_binding = panel$observed_binding,
    objective = fit$value, evaluations = evaluations, seconds = unname(proc.time()["elapsed"] - started))
  result$initial_optimizer_failure <- fit$convergence != 0L
  result$optimizer_retry <- FALSE
  result
}


fit_small_panel <- function(panel,start=NULL,method="BFGS",strict=FALSE,
                            evaluation_limit=2400L,max_iterations=300L) {
  if(is.null(start))start<-panel$initial
  best<-Inf;best_theta<-start;evaluations<-0L;started<-proc.time()["elapsed"]
  objective<-function(theta) {
    evaluations<<-evaluations+1L
    if(evaluations>evaluation_limit)stop("Evaluation limit reached.")
    if(any(!is.finite(theta))||any(abs(theta)>12))return(1e12)
    values<-small_filter(panel$observations,theta,panel$means,noise_multipliers=panel$multipliers)
    if(any(!is.finite(values)))return(1e12)
    value<--sum(values)
    if(value<best){best<<-value;best_theta<<-theta}
    value
  }
  control<-if(strict)list(maxit=max_iterations,reltol=1e-12,ndeps=rep(1e-5,5)) else
    list(maxit=max_iterations,reltol=1e-9)
  fit<-tryCatch(optim(start,objective,method=method,control=control),
    error=function(e)list(par=best_theta,value=best,convergence=98L))
  infer_small_fit(panel,fit,evaluations,started)
}

small_natural <- function(value,parameter) ifelse(grepl("logit",parameter),plogis(value),exp(value))

summarize_paired_prices <- function(results) {
  a<-results[results$case=="reference_15",];b<-results[results$case=="benchmark_reference",]
  pair<-merge(a,b,by=c("rep","parameter"),suffixes=c("_approximate","_benchmark"))
  if(!nrow(pair))return(data.frame())
  pair$natural_approximate<-small_natural(pair$estimate_approximate,pair$parameter)
  pair$natural_benchmark<-small_natural(pair$estimate_benchmark,pair$parameter)
  pair$delta<-pair$natural_benchmark-pair$natural_approximate
  do.call(rbind,lapply(split(pair,pair$parameter),function(x){
    valid<-x$valid_approximate&x$valid_benchmark
    dc<-as.numeric(x$coverage_hac_benchmark)-as.numeric(x$coverage_hac_approximate)
    data.frame(parameter=x$parameter[1],pairs=nrow(x),valid_pairs=sum(valid),
      true=small_natural(x$true_approximate[1],x$parameter[1]),
      mean_estimate_approximate=mean(x$natural_approximate),mean_estimate_benchmark=mean(x$natural_benchmark),
      mean_change=mean(x$delta),mean_change_mc_se=sd(x$delta)/sqrt(nrow(x)),
      median_absolute_change=median(abs(x$delta)),rms_change=sqrt(mean(x$delta^2)),
      empirical_sd_approximate=sd(x$natural_approximate),
      rms_change_in_sampling_sd=sqrt(mean(x$delta^2))/sd(x$natural_approximate),
      coverage_approximate=mean(x$coverage_hac_approximate[valid]),coverage_benchmark=mean(x$coverage_hac_benchmark[valid]),
      coverage_change=mean(dc[valid]),coverage_change_mc_se=sd(dc[valid])/sqrt(sum(valid)))
  }))
}

summarize_parameter_coverage <- function(results) {
  groups <- split(results, list(results$case, results$parameter), drop = TRUE)
  do.call(rbind, lapply(groups, function(x) {
    valid <- x$valid
    coverage <- if (any(valid)) mean(x$coverage_hac[valid]) else NA_real_
    data.frame(case = x$case[1], parameter = x$parameter[1], replications = nrow(x),
      valid_intervals = sum(valid), optimizer_failures = sum(x$convergence != 0),
      noninvertible = sum(!x$invertible), positive_hessians = sum(x$positive),
      observed_binding = mean(x$observed_binding), bias = mean(x$estimate - x$true),
      empirical_sd = sd(x$estimate), rmse = sqrt(mean((x$estimate - x$true)^2)),
      mean_se_hac = mean(x$hac_se[valid]), coverage_white = mean(x$coverage_white[valid]),
      coverage_hac = coverage, mean_length_hac = mean(x$length_hac[valid]),
      mc_se_hac = sqrt(coverage * (1 - coverage) / sum(valid)),
      coverage_all_failures_miss = mean(valid & !is.na(x$coverage_hac) & x$coverage_hac),
      initial_optimizer_failures = sum(x$initial_optimizer_failure),
      optimizer_retries = sum(x$optimizer_retry))
  }))
}
