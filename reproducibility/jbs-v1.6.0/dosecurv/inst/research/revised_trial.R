a3_trial_backend <- function(prior,learning=c('one_cohort','two_cohorts','two_cohorts_floor'),
                             particles=2048L,max_particles=32768L,min_ess=400,
                             max_k=.7,native=a3_collapsed_native(),
                             reference_path='output_A1/model_revision/marginal_reference_model.rds',fit_cache=NULL,
                             reference_model=NULL) {
 learning<-match.arg(learning);env<-a1_study_backend();state<-new.env(parent=emptyenv())
 state$last<-NULL;state$inference<-state$policy<-list();state$floor_candidate<-NA_integer_;state$reference<-reference_model
 old_allocation<-dosecurv:::.allocation_probabilities
 old_gate<-dosecurv:::.frontier_allocation_gate
 env$fit_laplace<-function(Y_T,Y_E,doses,J,theta_init=NULL,maxit=200L){
  data<-list(Y_T=Y_T,Y_E=Y_E,doses=doses,J=J)
  key<-NULL
  if(!is.null(fit_cache)){
   key<-digest::digest(list(data,prior,theta_init,particles,max_particles,min_ess,max_k,
                          get('.Random.seed',envir=.GlobalEnv)),algo='xxhash64')
   if(exists(key,envir=fit_cache,inherits=FALSE)){
    cached<-get(key,envir=fit_cache,inherits=FALSE);state$last<-cached$last
    diag<-cached$diagnostic;diag$cache_hit<-TRUE
    state$inference[[length(state$inference)+1L]]<-diag
    assign('.Random.seed',cached$rng_after,envir=.GlobalEnv)
    return(cached$result)
   }
  }
  fit<-try(a3_fit_collapsed(data,prior,native,theta_init),silent=TRUE)
  ok<-!inherits(fit,'try-error')&&isTRUE(fit$ok);is<-NULL;n<-particles
  if(ok)repeat {
   is<-suppressWarnings(a3_collapsed_importance(fit,native,n=n));is$method<-'importance'
   ok<-is.finite(is$k)&&is$k<=max_k&&is$ess>=min_ess
   if(ok||n>=max_particles)break
   n<-min(2L*n,max_particles)
  }
  fallback<-NULL
  if(!ok){
   if(is.null(state$reference))state$reference<-readRDS(reference_path)
   fallback<-try(a3_reference_fallback(data,prior,native,state$reference,theta_init),silent=TRUE)
   ok<-!inherits(fallback,'try-error')&&isTRUE(fallback$ok)
   if(ok){is<-fallback$importance;n<-is$n;fit<-list(args=fallback$args,ok=TRUE);}
  }
  state$inference[[length(state$inference)+1L]]<-data.frame(n=length(Y_T),particles=if(is.null(is))0L else n,
    k=if(is.null(is))NA_real_ else is$k,ess=if(is.null(is))0 else is$ess,ok=ok,
    method=if(!ok)'failed'else is$method,rhat=if(ok&&!is.null(is$rhat))is$rhat else NA_real_,
    divergences=if(ok&&!is.null(is$divergences))is$divergences else NA_real_,cache_hit=FALSE,
    failure_reason=if(ok)''else if(inherits(fallback,'try-error'))as.character(fallback)else
      paste(capture.output(print(fallback$diagnostics)),collapse=' '))
  if(!ok)return(list(ok=FALSE,theta=theta_init,cov=diag(1,2L*J+3L)))
  state$last<-list(fit=fit,importance=is,data=data)
  set<-if(!is.null(fallback)&&ok)fallback$theta else
    do.call(native$a3_collapsed_eval,c(list(hyper=a3_expand_hyper(matrix(fit$theta,1L),J,fit$active,prior)),fit$args,list(point=TRUE)))$samples[1L,]
  result<-list(ok=TRUE,theta=set,cov=diag(1,length(set)))
  if(!is.null(key))assign(key,list(last=state$last,diagnostic=tail(state$inference,1L)[[1L]],
                result=result,rng_after=get('.Random.seed',envir=.GlobalEnv)),envir=fit_cache)
  result
 }
 env$sample_posterior<-function(theta_hat,cov,S=200L){
  last<-state$last;is<-last$importance;index<-sample.int(nrow(is$samples),S,replace=TRUE,prob=is$weights)
  samples<-do.call(native$a3_collapsed_eval,c(list(hyper=is$samples[index,,drop=FALSE]),last$fit$args,
                                              list(draw=TRUE)))$samples
  attr(samples,'integrated_risks')<-is$risks;samples
 }
 env$posterior_admissibility<-function(samples,J,pi_T,pi_E,xT_max=.5,xE_min=plogis(-1)){
  stopifnot(pi_T==.2,pi_E==.3,xT_max==.5,abs(xE_min-plogis(-1))<1e-12)
  risks<-dosecurv::posterior_admissibility(samples,J,pi_T,pi_E,xT_max,xE_min)
  integrated<-attr(samples,'integrated_risks');stopifnot(!is.null(integrated))
  risks$p_tox_excess<-integrated$p_excess;risks$p_inactive_excess<-integrated$p_inactive
  risks$p_over<-integrated$p_over;risks$p_under<-integrated$p_under
  risks$p_gross_35<-integrated$p_gross;risks
 }
 env$.frontier_allocation_gate<-function(risks,gate,n_dose,pi_T,mode='strict',probe_min=6L,
                         probe_anchor=.2,probe_margin=.1,probe_gross=.5,probe_hard=.8){
  out<-old_gate(risks,gate,n_dose,pi_T,mode,probe_min,probe_anchor,probe_margin,probe_gross,probe_hard)
  state$floor_candidate<-NA_integer_
  stopifnot(abs(probe_margin-.15)<1e-12)
  gross<-risks$p_gross_35
  if(mode!='strict'&&!is.na(out$candidate)){
   out$p_gross_excess<-gross
   out$checks['candidate_gross_risk_bounded']<-unname(gross[out$candidate]<probe_gross)
   out$probe_eligible[]<-FALSE;out$probe_eligible[out$candidate]<-all(out$checks)
   out$admissible<-gate$admissible|out$probe_eligible
  }
  baseline<-out$admissible
  if(learning!='one_cohort'&&mode!='strict'&&any(n_dose>0L)){
   h<-max(which(n_dose>0L))
   if(h>1L&&n_dose[h]<6L&&!gate$admissible[h]){
    checks<-c(learning_second_cohort=TRUE,under_six=n_dose[h]>=3L&&n_dose[h]<6L,
      anchor_observed=n_dose[h-1L]>=probe_min,anchor_admissible=unname(gate$admissible[h-1L]),
      anchor_safe=unname(risks$p_tox_excess[h-1L]<probe_anchor),
      candidate_below_hard_limit=unname(risks$p_tox_excess[h]<probe_hard),
      candidate_gross_risk_bounded=unname(gross[h]<probe_gross))
    if(all(checks)){
     out$probe_eligible[h]<-TRUE;out$admissible[h]<-TRUE;out$candidate<-h;out$anchor<-h-1L
     out$checks<-checks;out$p_gross_excess<-gross
    }
   }
  }
  if(learning=='two_cohorts_floor'&&any(out$probe_eligible))state$floor_candidate<-which(out$probe_eligible)[1L]
  state$policy[[length(state$policy)+1L]]<-list(n=sum(n_dose),baseline_admissible=baseline,
     admissible=out$admissible,floor_changed=FALSE,extra_second_cohort=any(out$probe_eligible&n_dose>0L))
  out
 }
 env$.allocation_probabilities<-function(values,allowed,allocation,scores=NULL){
  probabilities<-old_allocation(values,allowed,allocation,scores)
  j<-state$floor_candidate
  if(!is.na(j)&&allowed[j]&&probabilities[j]<.15){
   probabilities[-j]<-probabilities[-j]*(1-.15)/(1-probabilities[j]);probabilities[j]<-.15
   state$policy[[length(state$policy)]]$floor_changed<-TRUE
  }
  probabilities
 }
 env$reset<-function(){state$last<-NULL;state$inference<-state$policy<-list();state$floor_candidate<-NA_integer_}
 env$run<-function(scen,...){
  args<-list(...)
  if(!is.null(args$cohort)&&args$cohort!=3L)stop('The research learning profile requires cohorts of three.')
  if(!is.null(args$criterion)&&args$criterion!='joint')stop('The research profile requires joint utility.')
  if(!is.null(args$algorithm)&&args$algorithm!='revised')stop('The research profile requires the revised engine.')
  if(!is.null(args$toxicity_rule)&&args$toxicity_rule!='population_tail')stop('The research profile requires population-tail evidence.')
  env$reset();r<-env$simulate_trial(scen,...)
  r$inference_diagnostics<-do.call(rbind,state$inference);r$policy_diagnostics<-state$policy
  r$settings$toxicity_prior<-prior;r$settings$posterior_method<-'collapsed_importance'
  r$settings$learning<-learning;r$settings$particles<-particles
  r$settings$max_particles<-max_particles;r$settings$min_ess<-min_ess;r$settings$max_k<-max_k
  r
 }
 env
}

a3_design_settings <- function(xi=.55) {
 c(a1_common_settings(),list(toxicity_rule='population_tail',min_final=3L,
    xi=xi,xi_untried=.20,runin_escalate=.10,runin_deescalate=.30,pi_T_stop=.85,
    untried_gate='frontier',probe_min=3L,probe_anchor=min(.50,xi),probe_margin=.15,
    probe_gross=.65,probe_hard=.90))
}

a3_run_trial <- function(scen,profile='shared_risk',learning='two_cohorts',seed=1L,xi=.55,
                         native=a3_collapsed_native(),particles=2048L){
 grid<-if(is.null(scen$dose_grid))seq(0,1,length.out=length(scen$mu_T))else scen$dose_grid
 engine<-a3_trial_backend(a3_prior(length(grid),profile,grid),learning,native=native,particles=particles)
 set.seed(seed);do.call(engine$run,c(list(scen=scen),a3_design_settings(xi)))
}
