a5_study_engines <- function(scen,frozen,native,model){
 J<-length(scen$mu_T);grid<-if(is.null(scen$dose_grid))seq(0,1,length.out=J)else scen$dose_grid
 profiles<-c(original='original',shared='shared_working')
 caches<-lapply(profiles,function(x)new.env(parent=emptyenv()));engines<-list()
 for(p in names(profiles))for(l in c('one','learning')){
  extra<-if(l=='one')list(learning='one_cohort')else as.list(frozen$candidate[1,c('candidate_futility','first_cap','first_hard','first_gross','second_hard')])
  factory<-if(l=='one')a3_trial_backend else a5_tight_learning_backend
  engines[[paste(p,l,sep='_')]]<-a3_enrich_diagnostics(do.call(factory,c(list(prior=a3_prior(J,profiles[[p]],grid)),extra,
    list(native=native,reference_model=model,fit_cache=caches[[p]],particles=frozen$particles,
      max_particles=frozen$max_particles,min_ess=frozen$min_ess,max_k=frozen$max_k))))
 }
 list(engines=engines,caches=caches)
}
