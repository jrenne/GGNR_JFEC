# Full re-estimation of the two robustness specifications
#
# Open this file in RStudio and click Source. Each specification starts from
# the baseline estimate, then uses a short local refinement of its own result.

saved_environment_names <- c("GGNR_START_FILE", "GGNR_EVAL_BUDGET", "GGNR_OUTPUT_FILE",
  "GGNR_OPTIMIZER", "GGNR_OMIT_START", "GGNR_OMIT_END", "GGNR_LIQUID_TIPS_ONLY")
saved_environment <- Sys.getenv(saved_environment_names, unset = NA_character_)
baseline_input <- Sys.getenv("GGNR_START_FILE", "estimates/baseline.rds")
estimate_robustness <- function(output_file, omit_2020, liquid_tips_only) {
  rounds <- data.frame(
    optimizer = c("bobyqa", "nlminb", "bobyqa"),
    evaluations = c(1000L, 500L, 1000L)
  )
  for (round in seq_len(nrow(rounds))) {
    Sys.setenv(
      GGNR_START_FILE = if (round == 1L) baseline_input else output_file,
      GGNR_OUTPUT_FILE = output_file,
      GGNR_EVAL_BUDGET = as.character(rounds$evaluations[round]),
      GGNR_OPTIMIZER = rounds$optimizer[round],
      GGNR_OMIT_START = if (omit_2020) "2020-01-01" else "",
      GGNR_OMIT_END = if (omit_2020) "2020-12-31" else "",
      GGNR_LIQUID_TIPS_ONLY = if (liquid_tips_only) "true" else "false"
    )
    source("code/estimation/estimate_baseline.R", local = new.env())
  }
  # Allow one additional refinement if the final round exhausted its budget.
  if (readRDS(output_file)$optimizer$convergence %in% c(5L, 98L)) {
    Sys.setenv(GGNR_START_FILE = output_file, GGNR_EVAL_BUDGET = "1500",
               GGNR_OPTIMIZER = "bobyqa")
    source("code/estimation/estimate_baseline.R", local = new.env())
  }
}

robustness_directory<-Sys.getenv("GGNR_ROBUSTNESS_DIR","outputs/estimation/robustness")
dir.create(robustness_directory,recursive=TRUE,showWarnings=FALSE)
omit_output<-file.path(robustness_directory,"omit_2020.rds")
liquid_output<-file.path(robustness_directory,"liquid_tips_only.rds")
estimate_robustness(omit_output, TRUE, FALSE)
# Refine the omitted-sample criterion at any natural lower-bound boundaries.
source("code/estimation/piecewise_refinement.R")
data_omit<-load_paper_data();short_omit<-data_omit$effective_federal_funds_rate
omit<-format(data_omit$dates,"%Y")=="2020"
for(name in c("macro","yields_n","yields_r","surv_infexp","surv_gdpexp","surv_tbexp"))data_omit[[name]][omit,]<-NaN
data_omit$core_inflation[omit]<-NaN;short_omit[omit]<-NaN
data_omit$any_survey_release[omit]<-data_omit$any_nonmonthly_release[omit]<-FALSE
problem_omit<-make_inference_problem(omit_output,data_omit,short_omit)
saveRDS(refine_piecewise_criterion(problem_omit),omit_output)
estimate_robustness(liquid_output, FALSE, TRUE)

Sys.unsetenv(saved_environment_names)
restore <- !is.na(saved_environment)
if (any(restore)) do.call(Sys.setenv, as.list(saved_environment[restore]))

Sys.setenv(GGNR_COVID_ESTIMATE=omit_output,GGNR_ROBUSTNESS_FILE=liquid_output)
