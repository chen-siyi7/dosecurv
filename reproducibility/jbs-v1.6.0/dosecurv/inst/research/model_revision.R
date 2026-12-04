sys.source("inst/research/jbs_native.R", envir = environment())

a3_profiles <- function() {
 list(original=list(mode=0L,span=1.5,global_sd=.6,local_sd=.4,length_scale=.3,baseline_risk=FALSE),
      shared_working=list(mode=1L,span=1.5,global_sd=.6,local_sd=.4,length_scale=.3,baseline_risk=FALSE),
      shared_risk=list(mode=2L,span=2.5,global_sd=.6,local_sd=.6,length_scale=.25,baseline_risk=FALSE),
      shared_risk_baseline=list(mode=2L,span=2.5,global_sd=.6,local_sd=.6,length_scale=.25,baseline_risk=TRUE),
      shared_working_flexible=list(mode=1L,span=1.5,global_sd=.6,local_sd=.8,length_scale=.20,baseline_risk=FALSE))
}

a3_prior <- function(J,profile='shared_risk',dose_grid=seq(0,1,length.out=J)) {
 settings<-if(is.character(profile))a3_profiles()[[profile]]else profile
 stopifnot(!is.null(settings),length(dose_grid)==J,all(is.finite(dose_grid)),all(diff(dose_grid)>0))
 x<-(dose_grid-min(dose_grid))/diff(range(dose_grid));mid<-(head(x,-1)+tail(x,-1))/2
 covariance<-settings$global_sd^2+settings$local_sd^2*exp(-abs(outer(mid,mid,'-'))/settings$length_scale)
 list(mode=settings$mode,baseline_risk=settings$baseline_risk,grid=dose_grid,x=x,
  log_width=log(diff(x)),log_span_location=log(settings$span)-.5*(settings$global_sd^2+settings$local_sd^2),
  covariance=covariance,precision=solve(covariance),baseline_location=qnorm(.05),baseline_sd=1.25,
  profile=profile,settings=settings)
}

a3_target_args <- function(prior) {
 list(prior_mode=prior$mode,baseline_risk=prior$baseline_risk,
      log_width=prior$log_width,log_span_location=prior$log_span_location,
      precision=prior$precision,baseline_location=prior$baseline_location,baseline_sd=prior$baseline_sd)
}

a3_stan_data <- function(data,prior) {
 list(J=data$J,N=length(data$Y_T),Y_T=data$Y_T,Y_E=ifelse(is.na(data$Y_E),0,data$Y_E),
  dose=as.integer(data$doses),efficacy_observed=as.integer(!is.na(data$Y_E)),
  prior_mode=prior$mode,baseline_risk_prior=as.integer(prior$baseline_risk),
  log_width=prior$log_width,log_span_location=prior$log_span_location,
  slope_precision=prior$precision,baseline_location=prior$baseline_location,baseline_sd=prior$baseline_sd,
  efficacy_cholesky=t(chol(a3_efficacy_covariance(data$J,packed=TRUE))))
}

a3_efficacy_covariance <- function(J,packed=FALSE) {
 G<-rbind(diag(J-1L),rep(-1,J-1L));D<-diff(diag(J),differences=2L)
 Q<-crossprod(D%*%G)+crossprod(G[1:2,,drop=FALSE])/4
 covariance<-matrix(0,J,J);covariance[1,1]<-4
 covariance[-1,-1]<-solve(Q)
 if(packed)return(covariance)
 A<-cbind(rep(1,J),G);A%*%covariance%*%t(A)
}

a3_native <- function() {
 stopifnot(length(unique(unname(tools::md5sum(c('inst/study/a1_nll.cpp','inst/research/a1_reference.h')))))==1L)
 env<-new.env(parent=asNamespace('dosecurv'))
 jbs_source_cpp('inst/research/model_revision.cpp',env=env,cacheDir='/tmp/a3-rcpp-cache')
 env
}

a3_backend <- function(prior,native=a3_native()) {
 env<-a1_study_backend();env$prior<-prior;env$native<-native
 env$neg_log_post<-function(theta,Y_T,Y_E,doses,J) {
  do.call(native$a3_nll,c(list(theta=theta,Y_T=Y_T,Y_E=Y_E,doses=doses,J=J),a3_target_args(prior)))
 }
 environment(env$neg_log_post)<-environment()
 env
}

a3_nll_R <- function(theta,Y_T,Y_E,doses,J,prior) {
 nll<-dosecurv::neg_log_post(theta,Y_T,Y_E,doses,J)
 if(prior$mode==0L)return(nll)
 delta<-dosecurv::softplus(theta[2:J]);logdelta<-ifelse(theta[2:J]< -30,theta[2:J],log(delta))
 z<-logdelta-prior$log_width-prior$log_span_location
 if(prior$mode==2L)z<-z-theta[2*J+1L]
 nll<-nll-.25*sum((theta[2:J]+1)^2)+.5*as.numeric(crossprod(z,prior$precision%*%z))-
    sum(plogis(theta[2:J],log.p=TRUE)-logdelta)
 if(prior$baseline_risk)nll<-nll-theta[1]^2/8+
    .5*((theta[1]/exp(theta[2*J+1L])-prior$baseline_location)/prior$baseline_sd)^2+theta[2*J+1L]
 nll
}

a3_importance <- function(fit,data,prior,native,n=32768L,seed=1L) {
 set.seed(seed);p<-length(fit$theta);broad<-rbinom(n,1L,.15)==1L
 samples<-matrix(0,n,p)
 for(b in c(FALSE,TRUE)) {
  k<-sum(broad==b);if(!k)next
  samples[broad==b,]<-mvtnorm::rmvt(k,sigma=fit$cov*if(b)4 else 1,df=if(b)3 else 7,delta=fit$theta,type='shifted')
 }
 l1<-mvtnorm::dmvt(samples,delta=fit$theta,sigma=fit$cov,df=7,log=TRUE,type='shifted')+log(.85)
 l2<-mvtnorm::dmvt(samples,delta=fit$theta,sigma=4*fit$cov,df=3,log=TRUE,type='shifted')+log(.15)
 mx<-pmax(l1,l2);proposal<-mx+log(exp(l1-mx)+exp(l2-mx))
 target<-do.call(native$a3_log_targets,c(list(samples=samples),data,a3_target_args(prior)))
 psis<-loo::psis(target-proposal,r_eff=1)
 weights<-as.numeric(stats::weights(psis,normalize=TRUE,log=FALSE))
 list(samples=samples,weights=weights,k=as.numeric(loo::pareto_k_values(psis)),
      ess=1/sum(weights^2),n=n)
}

a3_risk_summary <- function(samples,J,weights=rep(1/nrow(samples),nrow(samples))) {
 up<-dosecurv::unpack_samples(samples,J)
 q<-pnorm(up$mu_T/up$sT)
 r<-pnorm((-1-up$mu_E)/up$sE)
 data.frame(dose=seq_len(J),p_excess=as.vector(crossprod(weights,q>.2)),
  p_inactive=as.vector(crossprod(weights,r>.3)),mean_risk=as.vector(crossprod(weights,q)))
}
