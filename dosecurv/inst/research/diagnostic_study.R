d6_native_truth<-function(scen,method,targets,external){
 J<-length(scen$mu_T);tr<-a1_population_truth(scen)
 if(method=='boin12_native'){
  ok<-tr$admissible;score<-.6*(1-tr$inactivity)+.4*(1-tr$tox)
  return(if(any(ok))which.max(ifelse(ok,score,-Inf))else NA_integer_)
 }
 if(method=='united_continuous'){
  ok<-scen$mu_T<targets$mean_t&scen$mu_E>targets$mean_e
  return(if(any(ok))which.max(ifelse(ok,scen$mu_E,-Inf))else NA_integer_)
 }
 gh<-a1_normal_quadrature(80L)
 t<-vapply(scen$mu_T,function(mu)sum(gh$weights*plogis(mu+scen$sigma_T*gh$nodes)),numeric(1))
 e<-vapply(scen$mu_E,function(mu)sum(gh$weights*plogis(mu+scen$sigma_E*gh$nodes)),numeric(1))
 ok<-t<targets$phi&e>targets$delta1
 if(!any(ok))return(NA_integer_)
 args<-c(list(probt=t,probe=e,method='max.effprob'),targets[c('phi','phi1','phi2','delta','delta1')],
  list(tterm=as.numeric(t<targets$phi),eterm=as.numeric(e>targets$delta1),stopT=.95,stopE=.99,w1=.33,w2=1.09,
  plow.ast=targets$phi1,pupp.ast=targets$phi2,qlow.ast=targets$delta1/2,qupp.ast=targets$delta,psi00=40,psi11=60))
 k<-do.call(external$obd.select,args);if(!length(k)||!is.finite(k))NA_integer_ else as.integer(k)
}
d6_metrics<-function(r,truth,native_target=truth$obd,delta=c(.01,.02)){
 selected<-r$selected;none<-is.na(selected);valid<-!none&&truth$admissible[selected];N<-length(r$dose_history)
 active<-!is.na(truth$obd);unsafe<-truth$tox[r$dose_history]>=.20
 final<-Filter(function(d)identical(d$stage,'final'),r$decisions)
 final<-if(length(final))tail(final,1)[[1]]else NULL
 eligible<-if(active&&!is.null(final$eligible))final$eligible[truth$obd]else NA
 out<-c(correct=if(active)!none&&selected==truth$obd else none,
  near01=if(active)valid&&truth$best-truth$utility[selected]<=delta[1]+1e-12 else none,
  near02=if(active)valid&&truth$best-truth$utility[selected]<=delta[2]+1e-12 else none,
  loss=truth$best-if(valid)truth$utility[selected]else 0,
  overdose=if(N)mean(unsafe)else 0,overdose_patients=sum(unsafe),
  no_recommendation=none,unsafe_recommendation=!none&&truth$tox[selected]>=.20,
  inactive_recommendation=!none&&truth$inactivity[selected]>=.30,
  enrolled=N,fit_failure=isTRUE(r$stopped_fit),
  never_optimal=if(active)!any(r$dose_history==truth$obd)else NA,
  optimal_patients=if(active)sum(r$dose_history==truth$obd)else NA,
  optimal_eligible=eligible,
  native_correct=if(is.na(native_target))none else !none&&selected==native_target,
  native_target=native_target,selected=selected)
 hist<-r$diagnostic_history
 c(out,triggers=sum(vapply(hist,function(d)isTRUE(d$trigger)&&!is.null(d$probabilities),logical(1))),
  allocation_analyses=sum(vapply(hist,function(d)!is.null(d$probabilities),logical(1))),
  lookahead=sum(vapply(hist,function(d)identical(d$method,'lookahead'),logical(1))),
  precision_fallback=sum(vapply(hist,function(d)identical(d$method,'lookahead_precision_fallback'),logical(1))),
  association_triggers=sum(vapply(hist,function(d)isTRUE(d$association_trigger),logical(1))),
  posterior_fits=if(is.null(r$inference_diagnostics))0L else nrow(r$inference_diagnostics),
  reference_fits=if(is.null(r$inference_diagnostics))0L else sum(r$inference_diagnostics$method=='reference_mcmc'))
}

d6_study_systems<-function(scen,m,native,dn,model){
 J<-length(scen$mu_T);grid<-if(is.null(scen$dose_grid))seq(0,1,length.out=J)else scen$dose_grid
 p<-a3_prior(J,'shared_working',grid);cache<-new.env(parent=emptyenv())
 engines<-setNames(lapply(m$policies,function(policy)d6_policy_backend(p,policy,native,dn,model,cache,
  m$taylor_threshold,m$lookahead_bank,m$lookahead_futures)),m$policies)
 list(engines=engines,cache=cache)
}
