# Resumable parameter Monte Carlo, including the paired numerical-price design.
source("code/validation/parameter_coverage_helpers.R")
Rcpp::sourceCpp("code/validation/small_parameter_model.cpp")
Rcpp::sourceCpp("code/validation/small_pricing_benchmark.cpp")
output_directory<-Sys.getenv("GGNR_MC_DIR","outputs/diagnostics/parameter_coverage")
dir.create(output_directory,recursive=TRUE,showWarnings=FALSE)
replications<-as.integer(Sys.getenv("GGNR_MC_REPS","500"))
cores<-as.integer(Sys.getenv("GGNR_MC_CORES","4"));stopifnot(is.finite(cores),cores>=1)
design<-coverage_design(replications,Sys.getenv("GGNR_MC_CASE","all"))
ids<-Sys.getenv("GGNR_MC_IDS","")
if(nzchar(ids))design<-design[design$rep %in% as.integer(strsplit(ids,",")[[1]]),]
archive<-file.path(output_directory,"replications.csv")
checkpoint<-file.path(output_directory,"simulation_checkpoint.rds")
# A completed archive is immutable unless the caller selects a new directory.
if(file.exists(archive)) {
  results<-read.csv(archive)
  stopifnot(all(coverage_key(design) %in% coverage_key(results)))
} else {
  state<-if(file.exists(checkpoint))readRDS(checkpoint) else list(phase=0L,rows=list())
  if(!is.null(state$design))stopifnot(identical(state$design,design))
  state$design<-design
  workers<-function(jobs,fun) {
    if(!length(jobs))return(list())
    ans<-if(.Platform$OS.type=="unix"&&cores>1L)parallel::mclapply(jobs,fun,mc.cores=cores) else lapply(jobs,fun)
    if(any(vapply(ans,inherits,logical(1),"try-error")))stop("A simulation worker failed; inspect checkpoint.")
    ans
  }
  replace_if_better<-function(old,fresh,tolerance) {
    choose<-fresh$objective[1]<old$objective[1]-tolerance
    best<-if(choose)fresh else old
    best$initial_optimizer_failure<-old$initial_optimizer_failure
    best$optimizer_retry<-TRUE;best
  }
  if(state$phase==0L) {
    pending<-which(!coverage_key(design) %in% names(state$rows))
    if(length(pending))for(first in seq.int(1L,length(pending),by=40L)) {
      batch<-pending[first:min(first+39L,length(pending))]
      rows<-workers(batch,function(i){
        panel<-simulate_small_panel(design[i,]);x<-fit_small_panel(panel)
        failed<-x$convergence[1]!=0L
        if(failed)x<-fit_small_panel(panel,evaluation_limit=10000L,max_iterations=1200L)
        x$initial_optimizer_failure<-failed;x$optimizer_retry<-failed;x
      })
      names(rows)<-coverage_key(design[batch,]);state$rows[names(rows)]<-rows
      saveRDS(state,checkpoint)
      message("Initial fits: ",length(state$rows)," / ",nrow(design))
    }
    state$phase<-1L;saveRDS(state,checkpoint)
  }
  refine_invalid<-function(rows) {
    bad<-names(rows)[!vapply(rows,function(x)all(x$valid),logical(1))]
    bad_reps<-unique(vapply(rows[bad],function(x)x$rep[1],integer(1)))
    jobs<-which(design$rep %in% bad_reps & (design$target==.15 | coverage_key(design) %in% bad))
    fresh<-workers(jobs,function(i){
      panel<-simulate_small_panel(design[i,]);best<-rows[[coverage_key(design[i,])]]
      for(method in c("Nelder-Mead","BFGS")) {
        trial<-fit_small_panel(panel,setNames(best$estimate,best$parameter),method,TRUE,20000L,4000L)
        best<-replace_if_better(best,trial,1e-7)
      }
      best
    })
    names(fresh)<-coverage_key(design[jobs,]);rows[names(fresh)]<-fresh;rows
  }
  if(state$phase==1L){state$rows<-refine_invalid(state$rows);state$phase<-2L;saveRDS(state,checkpoint)}
  if(state$phase==2L) {
    snapshot<-state$rows
    fresh<-workers(seq_len(nrow(design)),function(i){
      job<-design[i,];key<-coverage_key(job);old<-snapshot[[key]]
      other<-if(job$target==.5)old else snapshot[[paste(if(job$generator=="approximate")"benchmark_reference" else "reference_15",job$rep,sep=":")]]
      trial<-fit_small_panel(simulate_small_panel(job),setNames(other$estimate,other$parameter),"BFGS",TRUE,6000L,700L)
      replace_if_better(old,trial,1e-8)
    })
    names(fresh)<-coverage_key(design);state$rows<-fresh;state$phase<-3L;saveRDS(state,checkpoint)
  }
  if(state$phase==3L){state$rows<-refine_invalid(state$rows);state$phase<-4L;saveRDS(state,checkpoint)}
  results<-do.call(rbind,state$rows[coverage_key(design)]);rownames(results)<-NULL
  write.csv(results,archive,row.names=FALSE)
  if(!all(results$valid))warning("Some intervals failed: retained in archive and denominator diagnostics.")
}
write.csv(summarize_parameter_coverage(results),file.path(output_directory,"summary.csv"),row.names=FALSE)
paired<-summarize_paired_prices(results)
if(nrow(paired))write.csv(paired,file.path(output_directory,"pricing_parameter_comparison.csv"),row.names=FALSE)
print(summarize_parameter_coverage(results)[c("case","parameter","replications","valid_intervals","coverage_hac")])
