baseline.rds: published empirical estimate, February 1992–August 2026;
30 free coordinates, PTR measurement-error SD fixed at 20 annualized bp.
start_values.rds: the same estimate, a warm start for optional estimation.
omit_2020.rds: re-estimation after removing all calendar-2020 observations
and recalculating the four empirical moment targets.
liquid_tips_only.rds: separate liquid-TIPS sensitivity estimate.

Default replication preserves these estimates. estimate_model.R writes
reestimated.rds; refine_model.R writes refined.rds. Optional robustness
estimation writes to outputs/estimation/robustness/.
