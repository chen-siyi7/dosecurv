a3_enrich_diagnostics <- function(engine){
 old<-engine$fit_laplace;state<-environment(old)$state
 engine$fit_laplace<-function(...){
  ans<-old(...);i<-length(state$inference);last<-state$last
  state$inference[[i]]$reference_mcse<-if(isTRUE(ans$ok)&&!is.null(last$importance$mcse))last$importance$mcse else NA_real_
  state$inference[[i]]$target_error<-if(isTRUE(ans$ok)&&!is.null(last$importance$target_error))last$importance$target_error else NA_real_
  ans
 }
 engine
}

a3_study_engines <- function(scen,frozen,native,model){
 J<-length(scen$mu_T);grid<-if(is.null(scen$dose_grid))seq(0,1,length.out=J)else scen$dose_grid
 profiles<-c(original='original',shared=as.character(frozen$candidate$profile))
 caches<-lapply(profiles,function(x)new.env(parent=emptyenv()))
 engines<-list()
 for(p in names(profiles))for(l in c('one','learning')){
  mode<-if(l=='one')'one_cohort'else as.character(frozen$candidate$learning)
  factory<-if(mode=='safe_anchor_two')a3_safety_learning_backend else a3_trial_backend
  extra<-if(mode=='safe_anchor_two')list()else list(learning=mode)
  engines[[paste(p,l,sep='_')]]<-a3_enrich_diagnostics(do.call(factory,c(list(prior=a3_prior(J,profiles[[p]],grid)),extra,
    list(native=native,reference_model=model,fit_cache=caches[[p]],particles=frozen$particles,
    max_particles=frozen$max_particles,min_ess=frozen$min_ess,max_k=frozen$max_k))))
 }
 list(engines=engines,caches=caches)
}

a3_metrics <- function(result,truth){
 d<-result$inference_diagnostics
 c(a1_metrics(result,truth),gross_overdose=mean(truth$tox[result$dose_history]>=.30),
  gross_unsafe_recommendation=!is.na(result$selected)&&truth$tox[result$selected]>=.30,
  probe_cohorts=sum(vapply(result$decisions,function(z)isTRUE(z$probe_used),logical(1))),
  second_probe_cohorts=sum(vapply(result$decisions,function(z){
   isTRUE(z$probe_used)&&z$n_dose[z$next_dose]>0L
  },logical(1))),
  reference_fits=sum(d$method=='reference_mcmc'),reference_evaluations=sum(d$method=='reference_mcmc'&!d$cache_hit),
  cached_fits=sum(d$cache_hit),
  failed_fit_attempts=sum(!d$ok),posterior_analyses=nrow(d))
}
