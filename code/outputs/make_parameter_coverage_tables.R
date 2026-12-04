# OA.3.2 reference table and OA.3.3 higher-ZLB-frequency sensitivity table.
source("code/validation/parameter_coverage_helpers.R")
directory <- Sys.getenv("GGNR_MC_DIR", "outputs/diagnostics/parameter_coverage")
results <- read.csv(file.path(directory, "replications.csv"))
# Robust dispersion supplements the usual empirical standard deviation.
dispersion <- do.call(rbind, lapply(split(results,
  list(results$case, results$parameter), drop = TRUE), function(x) {
  data.frame(case = x$case[1], parameter = x$parameter[1],
    empirical_sd = sd(x$estimate), iqr_scaled = IQR(x$estimate) / 1.349,
    mad_scaled = mad(x$estimate), mean_se = mean(x$hac_se),
    median_se = median(x$hac_se), bias = mean(x$estimate - x$true),
    coverage = mean(x$coverage_hac))
}))
write.csv(dispersion, file.path(directory, "dispersion_summary.csv"), row.names = FALSE)
summary <- summarize_parameter_coverage(results)
stopifnot(nrow(summary) == 15L, all(summary$replications == 500L))
write.csv(summary, file.path(directory, "summary.csv"), row.names = FALSE)
output_directory <- "outputs/tables"
dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
parameters <- c("logit_rho_r", "logit_rho_pi", "log_sd_r", "log_sd_pi", "log_measurement")
labels <- c("$\\operatorname{logit}\\rho_r$", "$\\operatorname{logit}\\rho_\\pi$",
            "$\\log\\sigma_r$", "$\\log\\sigma_\\pi$", "$\\log\\sigma_{me}$")
for (case in c("reference_15", "higher_zlb_50")) {
  suffix <- if (case == "reference_15") "reference" else "sensitivity"
  title <- if (case == "reference_15") "Finite-sample parameter estimation: reference design" else
    "Sensitivity to a higher frequency of the zero lower bound"
  selected <- summary[summary$case == case, ]
  selected <- selected[match(parameters, selected$parameter), ]
  lines <- c("\\begin{table}[!htbp]", "\\centering", paste0("\\caption{", title, "}"),
    paste0("\\label{oa:tab_parameter_mc_", suffix, "}"), "\\begin{threeparttable}",
    "\\small", "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}lrrrrr}", "\\toprule",
    "Parameter & Bias & Empirical SD & RMSE & Mean SE & Coverage (\\%) \\\\", "\\midrule")
  for (i in seq_along(parameters)) {
    row <- selected[i, ]
    values <- sprintf("%.4f", unlist(row[c("bias", "empirical_sd", "rmse", "mean_se_hac")]))
    lines <- c(lines, paste0(labels[i], " & ", paste(values, collapse = " & "),
                            " & ", sprintf("%.1f", 100 * row$coverage_hac), " \\\\"))
  }
  lines <- c(lines, "\\bottomrule", "\\end{tabular*}",
    "\\begin{tablenotes}[flushleft]", "\\footnotesize",
    paste0("\\item Notes: 500 replications of 415 months. All diagnostics are in logit/log estimation coordinates. ",
      "Mean SE and coverage use the local Hessian--HAC sandwich with 12 Bartlett lags. ",
      "Coverage is for nominal 95\\% Wald intervals; monotone transformation to economic coordinates preserves it. ",
      "$\\sigma_{me}$ is the common measurement-error scale, with generating value 0.02056 annualized percentage point; ",
      "relative errors are fixed as described in the text. ",
      "All 500 intervals are computable for each parameter; no sample is omitted."),
    "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
  writeLines(lines, file.path(output_directory, paste0("table_parameter_mc_", suffix, ".tex")))
}

paired<-summarize_paired_prices(results)
paired<-paired[match(parameters,paired$parameter),]
labels<-c("$\\rho_r$","$\\rho_\\pi$","$\\sigma_r$","$\\sigma_\\pi$","$\\sigma_{me}$")
lines<-c("\\begin{table}[!htbp]","\\centering",
 "\\caption{Effect of benchmark generating prices on parameter estimates}",
 "\\label{oa:tab_parameter_mc_pricing}","\\begin{threeparttable}","\\small",
 "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}lrrrr}","\\toprule",
 "Parameter & Mean change & RMS change & RMS / empirical SD & Coverage change (pp) \\\\","\\midrule")
for(i in seq_along(parameters))lines<-c(lines,paste0(labels[i]," & ",
 sprintf("%.6f & %.6f & %.3f & %.1f",paired$mean_change[i],paired$rms_change[i],
 paired$rms_change_in_sampling_sd[i],100*paired$coverage_change[i])," \\\\"))
lines<-c(lines,"\\bottomrule","\\end{tabular*}","\\begin{tablenotes}[flushleft]","\\footnotesize",
 "\\item Notes: 500 paired samples of 415 months. Changes are benchmark-price generation minus analytical-price generation, with the analytical-price IEKF used for estimation in both cases. Persistences are dimensionless; scales are annualized percentage points. RMS is the square root of the mean squared paired change. Empirical SD is the sampling standard deviation under analytical-price generation. Coverage change is the difference in nominal 95\\% Hessian--HAC coverage, in percentage points. All 500 local negative Hessians are positive definite in both designs; no sample is omitted.",
 "\\end{tablenotes}","\\end{threeparttable}","\\end{table}")
writeLines(lines,file.path(output_directory,"table_parameter_mc_pricing.tex"))
