a4_sources <- function(){
 unique(c(list.files('R',full.names=TRUE),paste0('inst/research/',c('model_revision.R','model_revision.cpp',
  'a1_reference.h','collapsed_posterior.R','collapsed_posterior.cpp','revised_trial.R','safety_learning.R',
  'reference_fallback.R','marginal_reference.stan','marginal_reference.R','revision_study.R',
  'candidate_learning.R','candidate_study.R','prepare_candidate_learning.R','calibrate_candidate_learning.R')),
  'inst/study/a1_study.R','inst/study/a1_gate_revision.R','inst/study/a1_nll.cpp',
  'inst/algorithm/A1-candidate-learning-protocol.md'))
}

a4_study_engines <- function(scen,frozen,native,model){
 J<-length(scen$mu_T);grid<-if(is.null(scen$dose_grid))seq(0,1,length.out=J)else scen$dose_grid
 profiles<-c(original='original',shared='shared_working')
 caches<-lapply(profiles,function(x)new.env(parent=emptyenv()));engines<-list()
 for(p in names(profiles))for(l in c('one','learning')){
  extra<-if(l=='one')list(learning='one_cohort')else as.list(frozen$candidate[1,c('candidate_futility','first_cap','first_hard','first_gross')])
  factory<-if(l=='one')a3_trial_backend else a4_candidate_learning_backend
  engines[[paste(p,l,sep='_')]]<-a3_enrich_diagnostics(do.call(factory,c(list(prior=a3_prior(J,profiles[[p]],grid)),extra,
    list(native=native,reference_model=model,fit_cache=caches[[p]],particles=frozen$particles,
      max_particles=frozen$max_particles,min_ess=frozen$min_ess,max_k=frozen$max_k))))
 }
 list(engines=engines,caches=caches)
}

a4_metrics <- function(r,truth){
 core<-a3_metrics(r,truth)
 core['second_probe_cohorts']<-sum(vapply(r$decisions,function(d){
   isTRUE(d$probe_used)&&d$next_dose>1L&&d$n_dose[d$next_dose]>0L
 },logical(1)))
 c(core,first_continuation_cohorts=sum(vapply(r$decisions,function(d){
   isTRUE(d$probe_used)&&d$next_dose==1L&&d$n_dose[1L]>0L
 },logical(1))),futility_vetoed_decisions=sum(vapply(r$policy_diagnostics,function(d){
   any(d$futility_vetoed)
 },logical(1))))
}
