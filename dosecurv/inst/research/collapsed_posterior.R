sys.source("inst/research/jbs_native.R", envir = environment())

a3_collapsed_native <- function(){
 env<-new.env(parent=asNamespace('dosecurv'))
 jbs_source_cpp('inst/research/collapsed_posterior.cpp',env=env,cacheDir='/tmp/a3-collapsed-cache')
 env
}

a3_collapsed_args <- function(data,prior){
 ce<-a3_efficacy_covariance(data$J)
 active<-max(data$doses);pa<-matrix(0,data$J-1L,data$J-1L)
 if(active>1L)pa[1:(active-1L),1:(active-1L)]<-solve(prior$covariance[1:(active-1L),1:(active-1L),drop=FALSE])
 target_args<-a3_target_args(prior);target_args$precision<-pa
 c(data,target_args,list(active=active,efficacy_precision=solve(ce),
  efficacy_logdet=as.numeric(determinant(ce,logarithm=TRUE)$modulus)))
}

a3_hyper <- function(theta,J,active=J)theta[c(if(active>1L)2:active,(2*J+1):(2*J+3))]

a3_expand_hyper <- function(hyper,J,active,prior=NULL,draw_future=FALSE){
 n<-nrow(hyper);out<-matrix(0,n,J+2L)
 if(active>1L)out[,1:(active-1L)]<-hyper[,1:(active-1L),drop=FALSE]
 out[,J:(J+2L)]<-hyper[,active:(active+2L),drop=FALSE]
 if(!is.null(prior)&&active<J){
  future<-active:(J-1L)
  if(prior$mode==0L)out[,future]<-if(draw_future)matrix(rnorm(n*length(future),-1,sqrt(2)),n)else -1 else{
   m<-matrix(rep(prior$log_width+prior$log_span_location,each=n),n,J-1L)
   if(prior$mode==2L)m<-m+out[,J]
   if(active>1L){
    a<-1:(active-1L);Caa<-prior$covariance[a,a,drop=FALSE]
    regression<-prior$covariance[future,a,drop=FALSE]%*%solve(Caa)
    observed<-log(softplus(out[,a,drop=FALSE]))-m[,a,drop=FALSE]
    conditional_mean<-m[,future,drop=FALSE]+observed%*%t(regression)
    conditional_cov<-prior$covariance[future,future,drop=FALSE]-regression%*%prior$covariance[a,future,drop=FALSE]
   }else{conditional_mean<-m[,future,drop=FALSE];conditional_cov<-prior$covariance}
   logdelta<-if(draw_future)mvtnorm::rmvnorm(n,rep(0,length(future)),conditional_cov)+conditional_mean else conditional_mean
   delta<-exp(logdelta)
   out[,future]<-ifelse(logdelta< -30,logdelta,ifelse(delta>30,delta,log(expm1(delta))))
  }
 }
 out
}

a3_fit_collapsed <- function(data,prior,native,theta_init=NULL){
 args<-a3_collapsed_args(data,prior);J<-data$J;active<-args$active
 init<-if(is.null(theta_init))c(rep(-1,active-1),log(.6),log(.6),0)else a3_hyper(theta_init,J,active)
 batch<-function(h)-do.call(native$a3_collapsed_eval,c(list(hyper=a3_expand_hyper(h,J,active)),args))$log_target
 target<-function(h)batch(matrix(h,nrow=1L))[1L]
 gradient<-function(h){
  p<-length(h);step<-1e-5*pmax(1,abs(h));a<-matrix(rep(h,2L*p),2L*p,p,byrow=TRUE)
  a[cbind(seq_len(p),seq_len(p))]<-h+step
  a[cbind(p+seq_len(p),seq_len(p))]<-h-step
  f<-batch(a);(f[seq_len(p)]-f[p+seq_len(p)])/(2*step)
 }
 fit<-optim(init,target,gr=gradient,method='BFGS',control=list(maxit=1000L,reltol=1e-9))
 h<-fit$par;p<-length(h);step<-2e-4*pmax(1,abs(h));offset<-list(rep(0,p))
 for(j in seq_len(p))for(s in c(-1,1)){z<-rep(0,p);z[j]<-s*step[j];offset[[length(offset)+1L]]<-z}
 for(j in 1:(p-1L))for(k in (j+1L):p)for(a in c(-1,1))for(b in c(-1,1)){
  z<-rep(0,p);z[j]<-a*step[j];z[k]<-b*step[k];offset[[length(offset)+1L]]<-z
 }
 f<-batch(sweep(do.call(rbind,offset),2,h,'+'));H<-matrix(0,p,p)
 for(j in seq_len(p))H[j,j]<-(f[2*j]+f[2*j+1L]-2*f[1L])/step[j]^2
 index<-1L+2L*p
 for(j in 1:(p-1L))for(k in (j+1L):p){
  ff<-f[index+1:4];index<-index+4L;H[j,k]<-H[k,j]<-(ff[1]-ff[2]-ff[3]+ff[4])/(4*step[j]*step[k])
 }
 ev<-eigen(H,symmetric=TRUE,only.values=TRUE)$values
 if(fit$convergence!=0L||any(!is.finite(ev))||min(ev)<=0)return(list(ok=FALSE))
 list(ok=TRUE,theta=fit$par,cov=solve(H),args=args,objective=fit$value,prior=prior,active=active)
}

a3_collapsed_importance <- function(fit,native,n=16384L,seed=NULL){
 if(!is.null(seed))set.seed(seed)
 p<-length(fit$theta);broad<-rbinom(n,1L,.15)==1L;samples<-matrix(0,n,p)
 for(b in c(FALSE,TRUE))if(any(broad==b))samples[broad==b,]<-
  mvtnorm::rmvt(sum(broad==b),sigma=fit$cov*if(b)4 else 1,df=if(b)3 else 7,delta=fit$theta,type='shifted')
 l1<-mvtnorm::dmvt(samples,delta=fit$theta,sigma=fit$cov,df=7,log=TRUE,type='shifted')+log(.85)
 l2<-mvtnorm::dmvt(samples,delta=fit$theta,sigma=4*fit$cov,df=3,log=TRUE,type='shifted')+log(.15)
 mx<-pmax(l1,l2);proposal<-mx+log(exp(l1-mx)+exp(l2-mx))
 full<-a3_expand_hyper(samples,fit$args$J,fit$active,fit$prior,draw_future=TRUE)
 evaluated<-do.call(native$a3_collapsed_eval,c(list(hyper=full),fit$args,list(risks=TRUE)))
 psis<-loo::psis(evaluated$log_target-proposal,r_eff=1)
 w<-as.numeric(stats::weights(psis,normalize=TRUE,log=FALSE))
 risks<-lapply(evaluated[c('p_excess','p_inactive','p_gross','p_over','p_under')],function(m){
  m[!is.finite(m)]<-0;as.vector(crossprod(w,m))
 })
 list(samples=full,weights=w,risks=risks,k=as.numeric(loo::pareto_k_values(psis)),ess=1/sum(w*w),n=n)
}
