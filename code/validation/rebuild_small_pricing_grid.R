# Optional numerical generating-price grid; the supplied grid avoids this cost.
Rcpp::sourceCpp("code/validation/small_pricing_benchmark.cpp")
cal<-readRDS("outputs/diagnostics/parameter_coverage/calibration.rds")
quadrature<-matrix(0,160,160);quadrature[cbind(1:159,2:160)]<-sqrt(1:159)
quadrature<-quadrature+t(quadrature);decomposition<-eigen(quadrature,symmetric=TRUE)
means<-c(sqrt(sum(cal$sig^2/(1-cal$rho^2)))*qnorm(.85)-2,2)
grid<-benchmark_grid(cal$rho,cal$sig,means,decomposition$values,decomposition$vectors[1,]^2,961L,8)
grid$means<-means
saveRDS(grid,Sys.getenv("GGNR_MC_GRID_OUTPUT","outputs/diagnostics/parameter_coverage/benchmark_grid_fresh.rds"))
