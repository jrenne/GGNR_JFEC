# Check the three complete designs and their published summaries.
source("code/validation/parameter_coverage_helpers.R")
directory<-Sys.getenv("GGNR_MC_DIR","outputs/diagnostics/parameter_coverage")
x<-read.csv(file.path(directory,"replications.csv"));design<-coverage_design()
key<-function(x)paste(coverage_key(x),x$parameter,sep=":")
stopifnot(nrow(x)==7500L,!anyDuplicated(key(x)),
 setequal(unique(coverage_key(x)),coverage_key(design)),all(table(coverage_key(x))==5L),
 all(x$seed==20310100L+x$rep),all(x$target_binding==ifelse(x$case=="higher_zlb_50",.5,.15)),
 all(x$valid),all(x$positive),all(x$convergence==0L),
 all(x$coverage_hac==(abs(x$estimate-x$true)<=1.96*x$hac_se)))
summary<-summarize_parameter_coverage(x);saved<-read.csv(file.path(directory,"summary.csv"))
stopifnot(isTRUE(all.equal(summary,saved,check.attributes=FALSE,tolerance=1e-10)),
 isTRUE(all.equal(summarize_paired_prices(x),read.csv(file.path(directory,"pricing_parameter_comparison.csv")),check.attributes=FALSE,tolerance=1e-10)))
message("Verified: 500 reference, 500 higher-ZLB and 500 matched numerical-price samples; no omitted sample.")
