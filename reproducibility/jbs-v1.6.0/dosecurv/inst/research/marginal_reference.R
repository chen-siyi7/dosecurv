a3_marginal_stan_data <- function(data,prior){
 H<-max(data$doses);a<-seq_len(H-1L);ce<-a3_efficacy_covariance(data$J)[1:H,1:H,drop=FALSE]
 if(anyNA(data$Y_E))stop('The research reference profile requires complete paired outcomes.')
 mt<-as.vector(tapply(data$Y_T,data$doses,mean));me<-as.vector(tapply(data$Y_E,data$doses,mean))
 ct<-data$Y_T-mt[data$doses];ee<-data$Y_E-me[data$doses]
 sxx<-sum(ct^2);center<-sum(ct*ee)/sxx;residual<-ee-center*ct
 paired<-!is.na(data$Y_E);sum_by<-function(x,index)as.vector(rowsum(c(x,rep(0,H)),c(index,1:H),reorder=FALSE)[as.character(1:H),1])
 out<-list(H=H,nt=tabulate(data$doses,nbins=H),np=tabulate(data$doses[paired],nbins=H),
  tt=sum_by(data$Y_T,data$doses),tp=sum_by(data$Y_T[paired],data$doses[paired]),
  ep=sum_by(data$Y_E[paired],data$doses[paired]),t2t=sum_by(data$Y_T^2,data$doses),
  t2p=sum_by(data$Y_T[paired]^2,data$doses[paired]),e2p=sum_by(data$Y_E[paired]^2,data$doses[paired]),
  tep=sum_by(data$Y_T[paired]*data$Y_E[paired],data$doses[paired]),
  prior_mode=prior$mode,baseline_risk=as.integer(prior$baseline_risk),
  log_width=prior$log_width[a],log_span_location=prior$log_span_location,
  slope_precision=if(H>1L)solve(prior$covariance[a,a,drop=FALSE])else matrix(0,0,0),
  baseline_location=prior$baseline_location,baseline_sd=prior$baseline_sd,
  efficacy_precision=solve(ce),efficacy_logdet=as.numeric(determinant(ce,logarithm=TRUE)$modulus),
  mean_observed=as.vector(rbind(mt,me)),sxx=sxx,regression_center=center,regression_scale=sqrt(sxx),
  residual_sse=sum(residual^2),residual_cross=sum(ct*residual),efficacy_covariance=ce)
 for(key in c('nt','np','tt','tp','ep','t2t','t2p','e2p','tep','log_width'))
  out[[key]]<-array(as.numeric(out[[key]]),dim=length(out[[key]]))
 out
}

a3_warm_reference <- function(model){
 d<-list(J=5L,Y_T=c(-1.3,-1,-.8),Y_E=c(.1,.4,.2),doses=rep(1L,3L))
 sd<-a3_marginal_stan_data(d,a3_prior(5L,'original'))
 fit<-suppressWarnings(rstan::sampling(model,data=sd,chains=1L,cores=1L,iter=2L,warmup=1L,
   seed=144000001L,init=list(list(v=c(log(.6),log(.6),0))),refresh=0L,
   control=list(adapt_engaged=FALSE,stepsize=.01,metric='dense_e')))
 stopifnot(fit@mode==0L);invisible(TRUE)
}
