d6_general_stan_data<-function(data,prior){
 H<-max(data$doses);given<-sort(unique(data$doses));O<-length(given)
 mt<-vapply(given,function(j)mean(data$Y_T[data$doses==j]),numeric(1));me<-vapply(given,function(j)mean(data$Y_E[data$doses==j]),numeric(1))
 idx<-match(data$doses,given);ct<-data$Y_T-mt[idx];ce<-data$Y_E-me[idx];sxx<-sum(ct^2)
 center<-sum(ct*ce)/sxx;resid<-ce-center*ct
 list(H=H,O=O,observed_dose=array(as.integer(given),dim=O),nt=array(as.numeric(tabulate(idx,nbins=O)),dim=O),mean_observed=as.vector(rbind(mt,me)),
  sxx=sxx,residual_sse=sum(resid^2),residual_cross=sum(ct*resid),regression_center=center,regression_scale=sqrt(sxx),
  prior_mode=prior$mode,baseline_risk=as.integer(prior$baseline_risk),
  log_width=array(prior$log_width[seq_len(H-1L)],dim=H-1L),log_span_location=prior$log_span_location,
  slope_precision=if(H>1L)solve(prior$covariance[seq_len(H-1L),seq_len(H-1L),drop=FALSE])else matrix(0,0,0),
  baseline_location=prior$baseline_location,baseline_sd=prior$baseline_sd,
  efficacy_covariance=a3_efficacy_covariance(data$J)[given,given,drop=FALSE])
}
d6_general_reference_fallback<-a3_reference_fallback
body(d6_general_reference_fallback)<-do.call(substitute,list(body(a3_reference_fallback),list(a3_marginal_stan_data=as.name('d6_general_stan_data'))))

d6_reference_trial<-function(scen,kind,truth,native,diagnostic_native,reference_model,N=54L){
 J<-length(scen$mu_T);zt<-rnorm(N);ze<-rnorm(N);rho<-rep(scen$rho,length.out=J)
 candidates<-switch(kind,balanced=seq_len(J),oracle_safe=which(truth$tox<.20),oracle_optimal=truth$obd)
 base<-list(selected=NA_integer_,dose_history=integer(),Y_T=numeric(),Y_E=numeric(),n_dose=integer(J),n_efficacy=integer(J),
  stopped_fit=FALSE,stopped_tox=FALSE,stopped_fut=FALSE,stop_reason='oracle_empty_safe_set',decisions=list(),
  settings=list(reference=kind,privileged=kind!='balanced',deployable=FALSE,N_trial=N,cohort=3L))
 if(!length(candidates)||anyNA(candidates))return(base)
 doses<-rep(rep(candidates,length.out=N/3L),each=3L)
 data<-list(Y_T=scen$mu_T[doses]+scen$sigma_T*zt,Y_E=scen$mu_E[doses]+scen$sigma_E*(rho[doses]*zt+sqrt(1-rho[doses]^2)*ze),doses=as.integer(doses),J=J)
 grid<-if(is.null(scen$dose_grid))seq(0,1,length.out=J)else scen$dose_grid
 prior<-a3_prior(J,'shared_working',grid);engine<-a3_trial_backend(prior,native=native,reference_model=reference_model)
 assign('a3_reference_fallback',d6_general_reference_fallback,environment(engine$fit_laplace))
 fit<-do.call(engine$fit_laplace,data);if(!isTRUE(fit$ok))fit<-do.call(engine$fit_laplace,data)
 base$dose_history<-doses;base$Y_T<-data$Y_T;base$Y_E<-data$Y_E;base$n_dose<-base$n_efficacy<-tabulate(doses,nbins=J)
 base$inference_diagnostics<-do.call(rbind,environment(engine$fit_laplace)$state$inference)
 if(!fit$ok){base$stopped_fit<-TRUE;base$stop_reason<-'fit_failure';return(base)}
 samples<-engine$sample_posterior(fit$theta,fit$cov,1024L)
 risks<-engine$posterior_admissibility(samples,J,.20,.30)
 eligible<-base$n_dose>=3L&risks$p_tox_excess<.45&risks$p_inactive_excess<.45
 score<-colMeans(d6_eval(samples,J,scen$util,diagnostic_native,20L)$joint)
 if(risks$p_tox_excess[1]>.85){base$stop_reason<-'toxicity';base$stopped_tox<-TRUE}else
 if(any(eligible)){base$selected<-which.max(ifelse(eligible,score,-Inf));base$stop_reason<-'complete'}else base$stop_reason<-'no_eligible_final_dose'
 base$decisions<-list(list(n=N,stage='final',fit_ok=TRUE,n_dose=base$n_dose,n_efficacy=base$n_dose,eligible=eligible,risks=risks,utility=score,selected=base$selected))
 base
}
