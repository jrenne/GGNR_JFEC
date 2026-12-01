# Local refinement of the original criterion, including natural max() boundaries.
# All economic parameters remain free. A trial is accepted only if the original
# criterion improves; the local smooth formula is used for derivatives only.
refine_piecewise_criterion <- function(problem, max_iterations=20L, cores=4L) {
  source("code/inference/sandwich_helpers.R",local=environment())
  theta<-problem$theta;basis<-problem$estimate$differentiation_basis
  basis<-basis[names(theta),names(theta),drop=FALSE]
  fit<-problem$evaluate_fit(theta,record=TRUE)
  metric<-Inf
  for(iteration in seq_len(max_iterations)) {
    anchor<-theta;branches<-fit$nominal_branches
    indices<-which(abs(fit$shadow_trace_pp)<1e-4)
    expand<-function(z)setNames(anchor+drop(basis%*%z),names(anchor))
    evaluate<-function(z)problem$evaluate_fit(expand(z),branches=branches,record=TRUE)
    zero<-setNames(rep(0,length(theta)),names(theta))
    derivative<-numerical_local_derivatives(zero,function(z)evaluate(z)$fval_t,1e-3,cores)
    H<-derivative$H;score<-colSums(derivative$scores)
    if(length(indices)) {
      parts<-lapply(seq_along(theta),function(j){
        a<-b<-zero;a[j]<-1e-4;b[j]<--1e-4
        (evaluate(a)$shadow_trace_pp[indices]-evaluate(b)$shadow_trace_pp[indices])/2e-4
      })
      A<-do.call(rbind,parts)
      if(qr(A)$rank<ncol(A))stop("Dependent local boundaries; inspect the retained estimate.")
      multipliers<-solve(crossprod(A),crossprod(A,score))
      residual<-score-drop(A%*%multipliers)
      target<-ifelse(branches[indices],1e-8,-1e-8)
    } else residual<-score
    metric<-max(abs(residual)/sqrt(colSums(derivative$scores^2)))
    if(metric<1e-5)break
    # Damping concerns step proposals only; it does not change reported inference.
    smallest<-min(eigen(H,symmetric=TRUE,only.values=TRUE)$values)
    proposal_H<-H+diag(max(0,1e-4-smallest),length(theta))
    direction<-if(length(indices))solve(rbind(cbind(proposal_H,A),
      cbind(t(A),matrix(0,ncol(A),ncol(A)))),c(score,target-fit$shadow_trace_pp[indices]))[seq_along(theta)] else
      solve(proposal_H,score)
    if(max(abs(direction))>2)direction<-direction*2/max(abs(direction))
    improved<-FALSE
    for(alpha in 2^-(0:10)) {
      z<-alpha*direction
      if(length(indices))for(k in 1:6){
        error<-evaluate(z)$shadow_trace_pp[indices]-target
        if(max(abs(error))<1e-11)break
        z<-z-drop(A%*%solve(crossprod(A),error))
      }
      trial<-tryCatch(problem$evaluate_fit(expand(z),record=TRUE),error=function(e)NULL)
      if(!is.null(trial)&&is.finite(trial$fval)&&
         !any(trial$nominal_branches!=branches)&&trial$fval>fit$fval+1e-9){
        theta<-expand(z);fit<-trial;improved<-TRUE;break
      }
    }
    if(!improved)break
  }
  result<-problem$estimate
  result$working_parameters<-theta;result$parameters<-fit$objects$pars
  result$final_loglik<-fit$fval;result$exact_targets<-fit$objects$targets
  result$exact_moments<-fit$objects$exact_moments
  result$stage<-"Alternative-sample re-estimate"
  result$optimizer<-list(method="Original criterion with local piecewise refinement",
    iterations=iteration,max_normalized_tangent_score=metric,
    message=if(metric<1e-5)"Local score tolerance reached" else "Further convergence checks required")
  result
}
