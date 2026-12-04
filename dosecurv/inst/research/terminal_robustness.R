t7_qinnovation<-function(p,shape='normal',endpoint='T'){
  p<-pmin(pmax(p,1e-14),1-1e-14)
  if(shape=='normal')return(qnorm(p))
  if(shape=='t4')return(qt(p,4)*sqrt(.5))
  s<-.6;mu<-exp(s*s/2);sd<-sqrt((exp(s*s)-1)*exp(s*s))
  if(endpoint=='T')(exp(s*qnorm(p))-mu)/sd else -(exp(s*qnorm(1-p))-mu)/sd
}
t7_dgp<-function(q,r,type,util){
  J<-length(q);st<-se<-rep(.6,J);rho<-rep(.25,J);shape<-'normal'
  if(type=='unequal_endpoint'){st[]<-.45;se[]<-.85}
  if(type=='heteroscedastic'){st<-seq(.45,.85,length.out=J);se<-rev(st)}
  if(type=='heavy_tail')shape<-'t4'
  if(type=='skew')shape<-'skew'
  if(type=='varying_dependence')rho<-seq(-.60,.80,length.out=J)
  mt<--st*t7_qinnovation(1-q,shape,'T');me<--1-se*t7_qinnovation(r,shape,'E')
  scen<-a1_scenario(.6*qnorm(q),-1-.6*qnorm(r),rho=.25,st=.6,se=.6,util=util)
  list(q=q,r=r,type=type,shape=shape,st=st,se=se,rho=rho,mt=mt,me=me,scen=scen)
}
t7_potential<-function(dgp,zt,ze){
  J<-length(dgp$q);T<-E<-matrix(NA_real_,length(zt),J)
  for(j in seq_len(J)){
    T[,j]<-dgp$mt[j]+dgp$st[j]*t7_qinnovation(pnorm(zt),dgp$shape,'T')
    z<-dgp$rho[j]*zt+sqrt(1-dgp$rho[j]^2)*ze
    E[,j]<-dgp$me[j]+dgp$se[j]*t7_qinnovation(pnorm(z),dgp$shape,'E')
  }
  list(T=T,E=E)
}
t7_dgp_truth<-function(dgp,n=100L){
  gh<-a1_normal_quadrature(n);zt<-rep(gh$nodes,times=n);ze<-rep(gh$nodes,each=n)
  w<-as.vector(outer(gh$weights,gh$weights));p<-t7_potential(dgp,zt,ze)
  u<-colSums(w*dgp$scen$util(plogis(p$T),plogis(p$E)));ok<-dgp$q<.20&dgp$r<.30
  obd<-if(any(ok))as.integer(which.max(ifelse(ok,u,-Inf)))else NA_integer_
  list(utility=u,tox=dgp$q,inactivity=dgp$r,admissible=ok,obd=obd,best=if(is.na(obd))0 else u[obd],
    range=diff(range(u)),bounded_t=colSums(w*plogis(p$T)),bounded_e=colSums(w*plogis(p$E)))
}
t7_robust_definition<-function(){
  util<-dosecurv::make_utility(1,1,2)
  bases<-list(
    clear_active=list(q=c(.02,.06,.12,.28,.45),r=pnorm((-1-c(-.8,.15,.85,1.0,.9))/.6)),
    near_cap=list(q=c(.115,.186,.30,.45,.62),r=pnorm((-1-c(-.72,.61,.93,.89,.69))/.6)),
    toxic_active=list(q=c(.35,.45,.55,.70,.85),r=c(.12,.08,.04,.02,.02)),
    safe_inactive=list(q=c(.02,.05,.09,.14,.18),r=c(.55,.50,.48,.46,.45)),
    mixed_null=list(q=c(.03,.11,.28,.42,.60),r=c(.85,.75,.12,.03,.02)),
    global_null=list(q=c(.30,.40,.55,.70,.85),r=c(.65,.60,.55,.52,.50)))
  types<-c('gaussian','unequal_endpoint','heteroscedastic','heavy_tail','skew','varying_dependence')
  cases<-list()
  for(type in types)for(base in names(bases)){
    key<-paste(base,type,sep='__');cases[[key]]<-t7_dgp(bases[[base]]$q,bases[[base]]$r,type,util)
    cases[[key]]$base<-base
  }
  configs<-list()
  for(method in c('boin12_native','gboinet_native','united_continuous')){
    g<-switch(method,boin12_native=expand.grid(cT=c(.81,.90,.95),cE=c(.71,.80,.90)),
      gboinet_native=expand.grid(cT=c(.65,.80,.95),cE=c(.50,.80,.99)),
      united_continuous=expand.grid(cT=c(.50,.75,.90),cE=c(.50,.75,.90)))
    g$method<-method;g$id<-paste0(method,'_T',100*g$cT,'_E',100*g$cE)
    g$native<-if(method=='boin12_native')g$cT==.95&g$cE==.90 else if(method=='gboinet_native')g$cT==.95&g$cE==.99 else g$cT==.90&g$cE==.90
    configs[[method]]<-g
  }
  list(cases=cases,configs=do.call(rbind,configs),replicates=60L,seed=730000000L,
    policies=c('pb_joint','greedy_joint'),terminal_pairs=data.frame(cT=c(.45,.45,.10),cE=c(.45,.20,.10)),
    purpose='Exploratory development screen; no candidate selection or confirmatory claim',
    calibration='Require per-case null one-sided 95% error upper <=.05 global / .10 partial-mixed; active exposure upper <=5.4. Among passes minimize equal-active common utility loss. Separately report near-matches to PB error or exposure; never force a match.',
    created=Sys.time())
}
t7_replace_literals<-function(expr,replacements){
  if(is.numeric(expr)&&length(expr)==1L){
    for(k in names(replacements))if(identical(as.numeric(expr),as.numeric(k)))return(replacements[[k]])
    return(expr)
  }
  if(is.call(expr))for(i in seq_along(expr)){
    if(identical(expr[[i]],quote(expr=)))next
    expr[i]<-list(t7_replace_literals(expr[[i]],replacements))
  }
  expr
}
t7_external_config<-function(cT,cE,method,external){
  e<-new.env(parent=.GlobalEnv);e$cT<-cT;e$cE<-cE
  names<-c('d6_external_trial','d6_boin12_admissible','d6_boin12_decision','d6_boin12_final',
    'd6_gboinet_decision','d6_gboinet_final','d6_united_decision')
  for(name in names){f<-get(name,.GlobalEnv);environment(f)<-e;assign(name,f,e)}
  if(method=='boin12_native')body(e$d6_boin12_admissible)<-t7_replace_literals(body(e$d6_boin12_admissible),list('0.95'=quote(cT),'0.9'=quote(cE)))
  if(method=='gboinet_native')for(name in c('d6_gboinet_decision','d6_gboinet_final')){
    f<-get(name,e);body(f)<-t7_replace_literals(body(f),list('0.05'=quote(1-cT),'0.01'=quote(1-cE),'0.95'=quote(cT),'0.99'=quote(cE)));assign(name,f,e)
  }
  if(method=='united_continuous'){
    f<-e$d6_united_decision
    body(f)<-substitute(BODY,list(BODY=body(f)))
    txt<-paste(deparse(body(f)),collapse='\n')
    txt<-gsub('pt[given] > 0.9','pt[given] > cT',txt,fixed=TRUE)
    txt<-gsub('pe[given] > 0.9','pe[given] > cE',txt,fixed=TRUE)
    txt<-gsub('pt[highest] <= 0.9','pt[highest] <= cT',txt,fixed=TRUE)
    body(f)<-parse(text=txt)[[1]];e$d6_united_decision<-f
  }
  e
}
t7_inject_clinical<-function(engine,potential){
  engine$.t7_potential<-potential;f<-engine$simulate_trial
  replace<-function(x){
    if(is.call(x)&&identical(x[[1]],as.name('<-'))&&length(x)==3L){
      if(identical(x[[2]],as.name('Y_T'))&&is.call(x[[3]])&&identical(x[[3]][[1]],as.name('c'))){
        x[[3]]<-quote(c(Y_T,.t7_potential$T[ids,current]));return(x)
      }
      if(identical(x[[2]],as.name('Y_E'))&&is.call(x[[3]])&&identical(x[[3]][[1]],as.name('c'))){
        x[[3]]<-quote(c(Y_E,.t7_potential$E[ids,current]));return(x)
      }
    }
    if(is.call(x))for(i in seq_along(x)){
      if(identical(x[[i]],quote(expr=)))next
      x[i]<-list(replace(x[[i]]))
    }
    x
  }
  body(f)<-replace(body(f));environment(f)<-engine;engine$simulate_trial<-f;engine
}
t7_inject_external<-function(e,potential){
  e$.t7_potential<-potential;f<-e$d6_external_trial
  replace<-function(x){
    if(is.call(x)&&identical(x[[1]],as.name('<-'))&&length(x)==3L){
      if(identical(x[[2]],as.name('t')))return(quote(t<-.t7_potential$T[ids,current]))
      if(identical(x[[2]],as.name('e')))return(quote(e<-.t7_potential$E[ids,current]))
    }
    if(is.call(x))for(i in seq_along(x)){
      if(identical(x[[i]],quote(expr=)))next
      x[i]<-list(replace(x[[i]]))
    }
    x
  }
  body(f)<-replace(body(f));environment(f)<-e;e$d6_external_trial<-f;e
}
t7_native_population_target<-function(dgp,tr,method,targets,external){
  if(method=='boin12_native'){ok<-tr$admissible;score<-.6*(1-tr$inactivity)+.4*(1-tr$tox)}else
  if(method=='united_continuous'){ok<-dgp$mt<targets$mean_t&dgp$me>targets$mean_e;score<-dgp$me}else{
    t<-tr$bounded_t;e<-tr$bounded_e;ok<-t<targets$phi&e>targets$delta1
    if(!any(ok))return(NA_integer_)
    args<-c(list(probt=t,probe=e,method='max.effprob'),targets[c('phi','phi1','phi2','delta','delta1')],
      list(tterm=as.numeric(t<targets$phi),eterm=as.numeric(e>targets$delta1),stopT=.95,stopE=.99,w1=.33,w2=1.09,
      plow.ast=targets$phi1,pupp.ast=targets$phi2,qlow.ast=targets$delta1/2,qupp.ast=targets$delta,psi00=40,psi11=60))
    z<-do.call(external$obd.select,args);return(if(!length(z)||!is.finite(z))NA_integer_ else as.integer(z))
  }
  if(any(ok))as.integer(which.max(ifelse(ok,score,-Inf)))else NA_integer_
}
t7_robust_preflight<-function(m,native,dn,model,external,targets){
  dg<-m$cases$clear_active__gaussian;sc<-dg$scen
  set.seed(730900001L);zt<-rnorm(54);ze<-rnorm(54);rho<-rep(sc$rho,5)
  pot<-list(T=sapply(1:5,function(j)sc$mu_T[j]+sc$sigma_T*zt),E=sapply(1:5,function(j)sc$mu_E[j]+sc$sigma_E*(rho[j]*zt+sqrt(1-rho[j]^2)*ze)))
  settings<-readRDS('output_A1/diagnostic_revision/study_definition.rds')$settings
  p<-a3_prior(5L,'shared_working');old<-d6_policy_backend(p,'pb_joint',native,dn,model)
  new<-t7_inject_clinical(d6_policy_backend(p,'pb_joint',native,dn,model),pot)
  set.seed(730900001L);a<-do.call(old$run,c(list(scen=sc),settings))
  set.seed(730900001L);b<-do.call(new$run,c(list(scen=sc),settings))
  stopifnot(identical(a$dose_history,b$dose_history),identical(a$Y_T,b$Y_T),identical(a$Y_E,b$Y_E),identical(a$selected,b$selected))
  for(method in unique(m$configs$method)){
    cfg<-m$configs[m$configs$method==method&m$configs$native,]
    e<-t7_inject_external(t7_external_config(cfg$cT,cfg$cE,method,external),pot)
    set.seed(730900001L);a<-d6_external_trial(sc,method,external,targets)
    set.seed(730900001L);b<-e$d6_external_trial(sc,method,external,targets)
    stopifnot(identical(a$dose_history,b$dose_history),identical(a$Y_T,b$Y_T),identical(a$Y_E,b$Y_E),identical(a$selected,b$selected))
  }
  TRUE
}
t7_run_robustness<-function(root='output_A1/terminal_revision',workers=6L){
  source('inst/research/diagnostic_methods.R');d6_sources_load()
  for(f in c('diagnostic_policy.R','diagnostic_comparators.R','diagnostic_runtime.R','terminal_frontier.R'))source(file.path('inst/research',f))
  d6_prepare_runtime();path<-file.path(root,'robustness_definition.rds')
  if(file.exists(path))m<-readRDS(path)else{m<-t7_robust_definition();saveRDS(m,path)}
  model<-readRDS('output_A1/learning_revision/marginal_reference_model.rds');a3_warm_reference(model)
  native<-a3_collapsed_native();dn<-d6_native();external<-d6_external_environment();targets<-d6_external_targets()
  external$boundaries<-do.call(external$gridoptim,targets[c('phi','phi1','phi2','delta','delta1')])
  saveRDS(list(definition_md5=tools::md5sum(path),source_md5=tools::md5sum('inst/research/terminal_robustness.R'),session=sessionInfo()),file.path(root,'robustness_manifest.rds'))
  stopifnot(t7_robust_preflight(m,native,dn,model,external,targets));cat('Robustness adapters exactly replayed Gaussian clinical and all three native defaults.\n')
  settings<-readRDS('output_A1/diagnostic_revision/study_definition.rds')$settings
  dir.create(file.path(root,'robustness'),showWarnings=FALSE);truths<-lapply(m$cases,t7_dgp_truth)
  checks<-vapply(seq_along(m$cases),function(i)max(abs(truths[[i]]$utility-t7_dgp_truth(m$cases[[i]],140L)$utility)),numeric(1))
  stopifnot(max(checks)<1e-4);saveRDS(truths,file.path(root,'robustness_truth.rds'))
  write.csv(data.frame(case=names(m$cases),utility_quadrature_difference=checks),file.path(root,'robustness_truth_audit.csv'),row.names=FALSE)
  for(ci in seq_along(m$cases)){
    case<-names(m$cases)[ci];dg<-m$cases[[ci]];tr<-truths[[ci]];reg<-t7_case_region(tr)
    folder<-file.path(root,'robustness',case);dir.create(folder,showWarnings=FALSE)
    ans<-parallel::mclapply(seq_len(m$replicates),function(i){
      path<-file.path(folder,sprintf('rep_%03d.rds',i));if(file.exists(path))return(NULL)
      seed<-m$seed+100000L*ci+i
      set.seed(seed);zt<-rnorm(54);ze<-rnorm(54);pot<-t7_potential(dg,zt,ze)
      p<-a3_prior(length(dg$q),'shared_working');cache<-new.env(parent=emptyenv());rows<-list();trials<-list();ri<-0L
      for(arm in m$policies){
        engine<-t7_inject_clinical(d6_policy_backend(p,arm,native,dn,model,cache),pot)
        set.seed(seed);r<-do.call(engine$run,c(list(scen=dg$scen),settings));trials[[arm]]<-r
        for(g in seq_len(nrow(m$terminal_pairs))){
          term<-t7_terminal(r,arm,m$terminal_pairs$cT[g],m$terminal_pairs$cE[g]);ri<-ri+1L
          rows[[ri]]<-data.frame(case=case,base=dg$base,dgp=dg$type,region=reg$region,family=reg$family,replicate=i,
            arm=arm,configuration=paste(arm,m$terminal_pairs$cT[g],m$terminal_pairs$cE[g],sep='_'),native=FALSE,
            cT=m$terminal_pairs$cT[g],cE=m$terminal_pairs$cE[g],as.list(t7_metrics(r,tr,term)),native_correct=NA,
            fit_failure=isTRUE(r$stopped_fit),reference_fits=sum(r$inference_diagnostics$method=='reference_mcmc'))
        }
      }
      for(g in seq_len(nrow(m$configs))){
        cfg<-m$configs[g,];arm<-cfg$method;e<-t7_inject_external(t7_external_config(cfg$cT,cfg$cE,arm,external),pot)
        set.seed(seed);r<-e$d6_external_trial(dg$scen,arm,external,targets)
        nt<-t7_native_population_target(dg,tr,arm,targets,external)
        ri<-ri+1L;rows[[ri]]<-data.frame(case=case,base=dg$base,dgp=dg$type,region=reg$region,family=reg$family,replicate=i,
          arm=arm,configuration=cfg$id,native=cfg$native,cT=cfg$cT,cE=cfg$cE,
          as.list(t7_metrics(r,tr,list(selected=r$selected,eligible=rep(NA,length(dg$q))))),
          native_correct=if(is.na(nt))is.na(r$selected)else !is.na(r$selected)&&r$selected==nt,
          fit_failure=FALSE,reference_fits=0L)
        if(cfg$native)trials[[arm]]<-r
      }
      saveRDS(list(metrics=do.call(rbind,rows),trials=trials,seed=seed),path);NULL
    },mc.cores=workers)
    bad<-vapply(ans,inherits,logical(1),'try-error');if(any(bad)){print(ans[bad]);stop('Robustness worker failed')}
    cat('Robustness ',ci,'/',length(m$cases),' ',case,': ',m$replicates,' paired replicates complete\n',sep='')
  }
  invisible(TRUE)
}
