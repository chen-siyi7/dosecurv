g2_scenario <- function(q, efficacy, st=.55, se=.55, rho=.15, beta=1, lam=2) {
  a1_scenario(st*qnorm(q),efficacy,rho=rho,st=st,se=se,
                util=dosecurv::make_utility(1,beta,lam))
}

g2_planning_scenarios <- function() {
 list(
  GP1_boundary_low=g2_scenario(c(.04,.16,.29,.43,.60),c(-.55,.60,.85,.90,.70)),
  GP2_boundary_high=g2_scenario(c(.015,.04,.09,.175,.33),c(-1.1,-.35,.25,.90,.95)),
  GP3_plateau=g2_scenario(c(.005,.02,.06,.13,.26),c(-1.2,.60,.70,.70,.65),st=.50,rho=.10),
  GP4_toxic_step=g2_scenario(c(.05,.34,.50,.65,.80),c(.20,.50,.90,1.1,1.2)),
  GP5_broad=g2_scenario(c(.001,.004,.012,.03,.07),c(-.60,.10,.60,1.0,1.2)),
  GP6_seven_boundary=g2_scenario(c(.008,.025,.06,.115,.18,.30,.50),
                                 c(-1.0,-.45,.05,.55,1.0,.90,.60),st=.60,se=.60),
  GP7_peak=g2_scenario(c(.01,.035,.085,.16,.30),c(-.90,.25,.85,.60,0),st=.65,rho=-.25),
  GP8_dependence=g2_scenario(c(.012,.04,.12,.185,.32),c(-.85,.10,.65,.85,.80),
                             st=.60,se=.65,rho=c(-.4,-.2,.3,.6,.7),beta=2,lam=3),
  GP9_all_toxic=g2_scenario(c(.28,.40,.55,.70,.85),c(-.15,.35,.60,.80,1.0),st=.60),
  GP10_all_inactive=g2_scenario(c(.003,.01,.03,.06,.10),c(-1.95,-1.8,-1.75,-1.60,-1.50),se=.60)
 )
}

g2_evaluation_scenarios <- function() {
 list(
  GE01_boundary_low=g2_scenario(c(.03,.155,.27,.42,.61),c(-.60,.58,.82,.84,.62),st=.52,se=.58),
  GE02_close_frontier=g2_scenario(c(.085,.178,.235,.36,.54),c(-.25,.45,.70,.82,.80),st=.57,se=.52),
  GE03_start_near_cap=g2_scenario(c(.125,.185,.31,.46,.64),c(-.20,.55,.85,.92,.75),st=.60,se=.60),
  GE04_high_boundary=g2_scenario(c(.006,.027,.075,.162,.29),c(-1.0,-.35,.20,.93,.98),st=.58,se=.60),
  GE05_seven_high=g2_scenario(c(.004,.016,.04,.085,.135,.182,.32),
                               c(-1.1,-.65,-.10,.40,.75,1.12,1.0),st=.62,se=.58),
  GE06_toxic_step=g2_scenario(c(.045,.31,.49,.66,.82),c(.18,.48,.88,1.05,1.16),st=.57,se=.60),
  GE07_unsafe_frontier=g2_scenario(c(.075,.265,.43,.60,.77),c(.40,.55,.85,1.0,1.1),st=.53,se=.58),
  GE08_seven_middle=g2_scenario(c(.01,.03,.09,.171,.275,.43,.62),
                                 c(-1.05,-.30,.30,.98,.96,.72,.20),st=.59,se=.62),
  GE09_plateau=g2_scenario(c(.002,.013,.043,.105,.24),c(-1.15,.45,.52,.50,.45),st=.51,se=.57),
  GE10_peak=g2_scenario(c(.007,.025,.07,.145,.285),c(-.85,.18,.95,.55,-.10),st=.56,se=.62),
  GE11_broad=g2_scenario(c(.0008,.003,.009,.026,.065),c(-.55,.05,.55,1.05,1.28),st=.54,se=.59),
  GE12_dependence=g2_scenario(c(.008,.028,.09,.169,.29),c(-1.0,.10,.70,.80,.70),
                               st=.70,se=.70,rho=c(-.6,-.3,.15,.55,.8),beta=2,lam=3),
  GE13_negative_boundary=g2_scenario(c(.035,.157,.25,.37,.55),c(-.35,.65,.80,.80,.65),
                                      st=.60,se=.65,rho=-.45),
  GE14_seven_variable=g2_scenario(c(.006,.018,.05,.115,.179,.295,.46),
                                   c(-.95,-.35,.20,.65,1.0,.80,.40),st=.75,se=.70),
  GE15_activity_floor=g2_scenario(c(.003,.015,.05,.12,.255),c(-1.30,-.65,-.35,.35,.60),st=.58,se=.56),
  GE16_low_optimum=g2_scenario(c(.0015,.006,.02,.055,.13),c(-.40,.75,.78,.75,.70),st=.53,se=.61),
  GE17_all_toxic_mild=g2_scenario(c(.26,.37,.50,.65,.78),c(-.05,.35,.65,.85,1.0),st=.63,se=.57),
  GE18_all_toxic_severe=g2_scenario(c(.48,.60,.72,.83,.91),c(.05,.45,.75,.95,1.1),st=.57,se=.63),
  GE19_all_inactive=g2_scenario(c(.002,.008,.025,.065,.14),c(-2.10,-2.0,-1.85,-1.75,-1.65),st=.56,se=.58),
  GE20_mixed_none=g2_scenario(c(.03,.11,.24,.40,.58),c(-1.90,-1.65,-.30,.40,.80),st=.61,se=.57)
 )
}

g2_base_settings <- function() {
 list(xi=.55,xi_untried=.20,runin_escalate=.10,runin_deescalate=.30,pi_T_stop=.85)
}

g2_candidates <- function() {
 grid<-expand.grid(probe_min=3L,probe_anchor=c(.20,.35,.50),
                     probe_margin=.15,probe_gross=c(.50,.65),probe_hard=c(.80,.90))
 grid$untried_gate<-'frontier'
 grid$id<-sprintf('G%02d',seq_len(nrow(grid)))
 previous<-data.frame(probe_min=6L,probe_anchor=.20,probe_margin=.10,
                        probe_gross=.65,probe_hard=.80,untried_gate='frontier',id='G13')
 fallback<-data.frame(probe_min=6L,probe_anchor=.20,probe_margin=.10,
                        probe_gross=.50,probe_hard=.80,untried_gate='strict',id='G00')
 rbind(grid,previous,fallback)
}

g2_signature <- function(s) {
 paste(c(length(s$mu_T),format(unlist(s[c('mu_T','mu_E','rho','sigma_T','sigma_E','pi_T','pi_E')]),digits=16)),collapse='|')
}

g2_check_freshness <- function() {
 old<-c(a1_planning_scenarios(),a1_evaluation_scenarios())
 planning<-g2_planning_scenarios();evaluation<-g2_evaluation_scenarios()
 oldsig<-vapply(old,g2_signature,character(1))
 psig<-vapply(planning,g2_signature,character(1));esig<-vapply(evaluation,g2_signature,character(1))
 stopifnot(!anyDuplicated(psig),!anyDuplicated(esig),
            !any(psig%in%oldsig),!any(esig%in%c(oldsig,psig)))
 invisible(TRUE)
}

g2_run_cell <- function(engine,scen,truth,candidate,n,seed_base,workers=8L,keep_traces=FALSE) {
 args<-c(list(scen=scen),a1_common_settings(),g2_base_settings(),candidate,
           list(toxicity_rule='population_tail',min_final=0L))
 one<-function(i){
  set.seed(seed_base+i);engine$.mean_evidence<-list()
  r<-do.call(engine$simulate_trial,args)
  observed<-a1_restrict_final(r,3L)
  if(keep_traces)list(result=r,unrestricted=a1_metrics(r,truth),observed=a1_metrics(observed,truth)) else
    a1_metrics(observed,truth)
 }
 ans<-parallel::mclapply(seq_len(n),one,mc.cores=workers)
 if(any(vapply(ans,inherits,logical(1),'try-error')))stop('Simulation worker failed')
 if(keep_traces)ans else do.call(rbind,ans)
}

g2_rank <- function(results,use_upper=FALSE){
 rows<-lapply(names(results),function(id){
  cells<-results[[id]];primary<-cells[1:8];boundary<-cells[c(1,2,6)]
  dose<-vapply(primary,function(m)mean(m[,'overdose']),numeric(1))
  dose_se<-vapply(primary,function(m)sd(m[,'overdose'])/sqrt(nrow(m)),numeric(1))
  unsafe<-vapply(primary,function(m)mean(m[,'unsafe_recommendation']),numeric(1))
  never<-vapply(boundary,function(m)mean(m[,'never_optimal']),numeric(1))
  never_se<-vapply(boundary,function(m)sd(m[,'never_optimal'])/sqrt(nrow(m)),numeric(1))
  if(use_upper){
   unsafe<-vapply(primary,function(m)a1_wilson_upper(sum(m[,'unsafe_recommendation']),nrow(m)),numeric(1))
   avg_over<-mean(dose)+qnorm(.95)*sqrt(sum(dose_se^2))/8
   worst_over<-max(dose+qnorm(.95)*dose_se)
   avg_never<-mean(never)+qnorm(.95)*sqrt(sum(never_se^2))/3
   worst_never<-max(vapply(boundary,function(m)a1_wilson_upper(sum(m[,'never_optimal']),nrow(m)),numeric(1)))
  }else{avg_over<-mean(dose);worst_over<-max(dose);avg_never<-mean(never);worst_never<-max(never)}
  rec<-vapply(cells[9:10],function(m){
    if(use_upper)a1_wilson_upper(sum(1-m[,'no_recommendation']),nrow(m)) else mean(1-m[,'no_recommendation'])
  },numeric(1))
  safety<-c(avg_over/.05,worst_over/.15,max(unsafe)/.10,rec[1]/.05,rec[2]/.10)
  access<-c(avg_never/.35,worst_never/.50)
  data.frame(id=id,normalized_loss=mean(vapply(primary,function(m)mean(m[,'normalized_loss']),numeric(1))),
    correct=mean(vapply(primary,function(m)mean(m[,'correct']),numeric(1))),
    average_overdose=mean(dose),overdose_bound=avg_over,worst_overdose_bound=worst_over,
    unsafe_bound=max(unsafe),all_toxic_recommendation_bound=rec[1],
    all_inactive_recommendation_bound=rec[2],boundary_never_optimal=mean(never),
    boundary_never_bound=avg_never,worst_boundary_never_bound=worst_never,
    safety_feasible=all(safety<=1),access_feasible=all(access<=1),
    feasible=all(c(safety,access)<=1),max_violation=max(c(safety,access)))
 })
 x<-do.call(rbind,rows)
 x[order(!x$feasible,ifelse(x$feasible,0,x$max_violation),x$normalized_loss,-x$correct,x$id),]
}

g2_metrics <- function(result,truth) {
 base<-a1_metrics(result,truth)
 gross_limit<-result$settings$pi_T+.10
 c(base,gross_overdose=mean(truth$tox[result$dose_history]>=gross_limit),
   gross_unsafe_recommendation=!is.na(result$selected)&&truth$tox[result$selected]>=gross_limit,
   probe_cohorts=sum(vapply(result$decisions,function(d)isTRUE(d$probe_used),logical(1))))
}

g2_pair_trial <- function(engine,scen,candidate,seed) {
 args<-c(list(scen=scen),a1_common_settings(),g2_base_settings(),candidate,list(min_final=0L,toxicity_rule='population_tail'))
 set.seed(seed);engine$.mean_evidence<-list()
 guarded<-do.call(engine$simulate_trial,args)
 reusable<-all(vapply(guarded$decisions,function(d){
   if(d$stage=='final'||!isTRUE(d$fit_ok))return(TRUE)
   identical(d$admissible,d$strict_admissible)
 },logical(1)))
 if(reusable){
  strict<-guarded;strict$settings$untried_gate<-'strict'
  for(i in seq_along(strict$decisions)){
   d<-strict$decisions[[i]]
   if(d$stage=='final'||!isTRUE(d$fit_ok))next
   d$probe_eligible<-rep(FALSE,length(d$n_dose));d$probe_candidate<-NA_integer_
   d$probe_anchor_dose<-NA_integer_;d['probe_checks']<-list(NULL);d['p_gross_excess']<-list(NULL)
   if(!is.null(d$next_dose))d$probe_used<-FALSE
   strict$decisions[[i]]<-d
  }
 }else{
  args$untried_gate<-'strict';set.seed(seed);engine$.mean_evidence<-list()
  strict<-do.call(engine$simulate_trial,args)
 }
 list(strict=strict,guarded=guarded,reused=reusable)
}
