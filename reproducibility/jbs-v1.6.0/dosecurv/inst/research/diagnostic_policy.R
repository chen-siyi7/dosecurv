d6_probability_best<-function(values,allowed){
 if(!any(allowed))stop('No allowable allocation')
 v<-values;v[,!allowed]<--Inf
 tabulate(max.col(v,ties.method='first'),nbins=ncol(v))/nrow(v)
}
d6_lookahead_scores<-function(state,prior,native,diagnostic_native,util,allowed,
 bank_size=4096L,futures=64L,quadrature=16L){
 data<-state$last$data;J<-data$J;nd<-tabulate(data$doses,nbins=J);ids<-which(allowed)
 do_bank<-function(B){
  samples<-d6_posterior_bank(state,native,B,'lookahead');up<-unpack_samples(samples,J)
  vals<-d6_eval(samples,J,util,diagnostic_native,quadrature)$joint
  pt<-(pnorm(up$mu_T/up$sT)>.2)*1;pe<-(pnorm((-1-up$mu_E)/up$sE)>.3)*1
  future<-d6_local_rng(d6_seed(data,'future_cohorts'),{
   ix<-rep(sample.int(B,futures/2L,replace=TRUE),2)
   zt<-matrix(rnorm(futures/2L*3L),futures/2L,3L);ze<-matrix(rnorm(futures/2L*3L),futures/2L,3L)
   list(ix=ix,zt=rbind(zt,-zt),ze=rbind(ze,-ze))
  })
  yt<-ye<-matrix(0,length(ids)*futures,3L)
  for(k in seq_along(ids)){
   j<-ids[k];ii<-(k-1L)*futures+seq_len(futures);ix<-future$ix
   yt[ii,]<-up$mu_T[ix,j]+up$sT[ix]*future$zt
   ye[ii,]<-up$mu_E[ix,j]+up$sE[ix]*(up$rho[ix]*future$zt+sqrt(1-up$rho[ix]^2)*future$ze)
  }
  a<-diagnostic_native$d6_lookahead(up$mu_T,up$mu_E,up$sT,up$sE,up$rho,vals,pt,pe,nd,
    as.integer(rep(ids,each=futures)),yt,ye,.45,3L,0)
  scores<-matrix(a$value,futures,length(ids));ess<-matrix(a$ess,futures,length(ids))
  pairs<-(scores[seq_len(futures/2L),,drop=FALSE]+scores[futures/2L+seq_len(futures/2L),,drop=FALSE])/2
  pT<-colMeans(pt);pE<-colMeans(pe);eligible<-nd>=3L&pT<.45&pE<.45
  current<-if(pT[1]>.85||!any(eligible))0 else max(colMeans(vals)[eligible])
  list(scores=colMeans(scores),mcse=apply(pairs,2,sd)/sqrt(nrow(pairs)),
   gain=colMeans(scores)-current,ess_min=apply(ess,2,min),ess_q05=apply(ess,2,quantile,.05),
   low_ess=colMeans(ess<64),bank_size=B,futures=futures,allowed=ids,
   future_value=scores, future_t=yt,future_e=ye,posterior_samples=samples)
 }
 a<-do_bank(bank_size)
 if(any(a$ess_q05<64|a$ess_min<8))a<-do_bank(2L*bank_size)
 a$ok<-all(a$ess_q05>=64&a$ess_min>=8)
 a
}

d6_policy_backend<-function(prior,policy=c('greedy_joint','pb_joint','trigger_pb','kg_joint','trigger_kg','pb_independent','pb_association'),
 native,diagnostic_native,reference_model,fit_cache=NULL,threshold=.005,lookahead_bank=4096L,lookahead_futures=64L,
 force_trigger=NULL){
 policy<-match.arg(policy)
 e<-a5_tight_learning_backend(prior,second_hard=.60,candidate_futility=.65,first_cap=9L,
  native=native,reference_model=reference_model,fit_cache=fit_cache)
 state<-environment(e$fit_laplace)$state;aux<-new.env(parent=emptyenv());aux$log<-list()
 old_fit<-e$fit_laplace;old_gate<-e$.frontier_allocation_gate;old_risks<-e$posterior_admissibility
 e$fit_laplace<-function(...){aux$allowed<-NULL;old_fit(...)}
 e$posterior_admissibility<-function(...){r<-old_risks(...);aux$risks<-r;r}
 e$.frontier_allocation_gate<-function(risks,gate,n_dose,pi_T,mode='strict',probe_min=3L,probe_anchor=.45,
  probe_margin=.15,probe_gross=.50,probe_hard=.90){
  r<-old_gate(risks,gate,n_dose,pi_T,mode,probe_min,probe_anchor,probe_margin,probe_gross,probe_hard)
  aux$allowed<-r$admissible&seq_along(n_dose)<=max(which(n_dose>0))+1L;r
 }
 e$.conditional_utilities<-function(samples,M,util,J,criterion){
  d<-d6_diagnostics(samples,J,util,diagnostic_native,20L)
  nd<-tabulate(state$last$data$doses,nbins=J)
  allowed<-if(is.null(aux$allowed))nd>=3L&aux$risks$p_tox_excess<.45&aux$risks$p_inactive_excess<.45 else aux$allowed
  joint<-policy!='pb_independent'
  assoc<-d6_association_trigger(d,allowed)
  if(policy=='pb_association')joint<-assoc
  aux$current<-list(d=d,samples=samples,allowed=allowed,util=util,joint=joint,association_trigger=assoc)
  aux$log[[length(aux$log)+1L]]<-list(n=length(state$last$data$Y_T),stage=if(is.null(aux$allowed))'final'else'allocation',
   n_dose=nd,allowed=allowed,taylor=d$taylor,exact_fixed=d$exact_fixed,association_linear=d$association_linear,
   mean_independent=d$mean_independent,mean_joint=d$mean_joint,association_trigger=assoc,joint_used=joint)
  if(joint)d$values$joint else d$values$independent
 }
 e$.allocation_probabilities<-function(values,allowed,allocation,scores=NULL){
  a<-aux$current;pb<-d6_probability_best(values,allowed)
  trigger<-if(is.null(force_trigger))d6_trigger(a$d,allowed,threshold,pb)else force_trigger
  use_pb<-policy%in%c('pb_joint','pb_independent','pb_association')||(policy=='trigger_pb'&&trigger)
  use_kg<-policy=='kg_joint'||(policy=='trigger_kg'&&trigger)
  if(sum(allowed)==1L){p<-as.numeric(allowed);use_kg<-FALSE;method<-'only_allowed'}else if(use_kg){
   k<-d6_lookahead_scores(state,prior,native,diagnostic_native,a$util,allowed,lookahead_bank,lookahead_futures)
   if(k$ok){p<-numeric(length(allowed));p[k$allowed[which.max(k$scores)]]<-1;method<-'lookahead'}else{p<-pb;method<-'lookahead_precision_fallback'}
   ii<-length(aux$log);aux$log[[ii]]$lookahead<-k[setdiff(names(k),c('posterior_samples','future_t','future_e','future_value'))]
  }else if(use_pb){p<-pb;method<-'probability_best'}else{
   p<-as.numeric(seq_along(allowed)==which.max(ifelse(allowed,colMeans(values),-Inf)));method<-'greedy'
  }
  ii<-length(aux$log);aux$log[[ii]]$trigger<-trigger;aux$log[[ii]]$method<-method
  aux$log[[ii]]$probabilities<-p;p
 }
 old_run<-e$run
 e$run<-function(scen,...){
  aux$log<-list();aux$allowed<-NULL;aux$current<-NULL
  r<-old_run(scen,...);r$diagnostic_history<-aux$log;r$settings$diagnostic_policy<-policy
  r$settings$diagnostic_threshold<-threshold;r$settings$quadrature<-20L
  r$settings$lookahead_bank<-lookahead_bank;r$settings$lookahead_futures<-lookahead_futures;r
 }
 a3_enrich_diagnostics(e)
}
