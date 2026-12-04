d6_external_environment<-function(root='inst/research/boinet'){
 e<-new.env(parent=.GlobalEnv)
 for(f in c('gridoptim','obd.select','utility.scoring','utility.weighted','utility.truncated.linear'))
  sys.source(file.path(root,paste0('cran_boinet_R_',f,'.R')),e)
 e
}
d6_external_targets<-function(){
 gh<-a1_normal_quadrature(60L)
 mt<-.60*qnorm(.20);me<--1-.60*qnorm(.30)
 phi<-sum(gh$weights*plogis(mt+.60*gh$nodes))
 delta1<-sum(gh$weights*plogis(me+.60*gh$nodes))
 delta<-sum(gh$weights*plogis(.30+.60*gh$nodes))
 list(mean_t=mt,mean_e=me,phi=phi,phi1=.1*phi,phi2=1.4*phi,delta=delta,delta1=delta1)
}
d6_boin12_admissible<-function(n,t,e,targetT=.20,targetE=.70){
 a<-pbeta(targetT,1+t,1+n-t,lower.tail=FALSE)<.95 & pbeta(targetE,1+e,1+n-e)<.90
 toxic<-which(pbeta(targetT,1+t,1+n-t,lower.tail=FALSE)>=.95)
 if(length(toxic))a[seq.int(min(toxic),length(n))]<-FALSE
 a
}
d6_boin12_decision<-function(data,J){
 n<-tabulate(data$Dose,nbins=J);t<-vapply(seq_len(J),function(j)sum(data$Toxicity[data$Dose==j]),numeric(1))
 e<-vapply(seq_len(J),function(j)sum(data$Efficacy[data$Dose==j]),numeric(1));d<-tail(data$Dose,1)
 a<-d6_boin12_admissible(n,t,e);boundary<-BOIN::get.boundary(.20,2L,1L)
 le<-boundary$lambda_e;ld<-boundary$lambda_d
 ub<-(100*.7*.8+40*.8*.3+60*.2*.7+100)/200
 q<-(100*e+40*(n-t-e))/100
 desirability<-pbeta(ub,1+q,1+n-q,lower.tail=FALSE)
 nextd<-NA_integer_
 if(any(a)){
  if(n[d]>=9L&&t[d]/n[d]<ld&&d<J&&n[d+1L]==0L&&a[d]&&a[d+1L])nextd<-d+1L else
  if(t[d]/n[d]>=ld){
   lower<-which(a&seq_len(J)<d)
   if(length(lower))nextd<-max(lower)else if(d==1L&&a[d])nextd<-d
  }else{
   top<-if(t[d]/n[d]>le&&n[d]>=6L)d else min(J,d+1L)
   candidates<-seq.int(max(1L,d-1L),top);candidates<-candidates[a[candidates]]
   if(length(candidates)){
    tied<-candidates[desirability[candidates]==max(desirability[candidates])]
    nextd<-if(length(tied)==1L)tied else tied[1L+floor(runif(1)*length(tied))]
   }
  }
 }
 list(next_dose=as.integer(nextd),admissible=a,desirability=desirability)
}
d6_boin12_final<-function(n,t,e,targetT=.20,targetE=.70){
 given<-which(n>0L);admissible<-which(d6_boin12_admissible(n,t,e,targetT,targetE)&n>0L)
 if(!length(admissible))return(NA_integer_)
 rates<-Iso::pava(t[given]/n[given]);distance<-abs(rates-targetT)
 mtd<-max(given[distance<=min(distance)+1e-10])
 a<-admissible[admissible<=mtd];if(!length(a))return(NA_integer_)
 score<-(1+.6*e[a]+.4*(n[a]-t[a]))/(n[a]+2)
 a[which(score>=max(score)-1e-12)[1L]]
}
d6_gboinet_decision<-function(n,t,e,current,targets,external){
 J<-length(n);pt<-pe<-numeric(J);pt[n>0]<-t[n>0]/n[n>0];pe[n>0]<-e[n>0]/n[n>0]
 b<-external$boundaries
 if(is.null(b))b<-do.call(external$gridoptim,targets[c('phi','phi1','phi2','delta','delta1')])
 l1<-b$lambda1;l2<-b$lambda2;eta<-b$eta1;d<-current
 if(pt[d]<=l1&&pe[d]<=eta)nextd<-d+1L else if(pt[d]<l2&&pe[d]>eta)nextd<-d else if(pt[d]>=l2)nextd<-d-1L else{
  if(d<J&&n[d+1L]==0L)nextd<-d+1L else{
   a<-seq.int(max(1L,d-1L),min(J,d+1L));a<-a[pe[a]==max(pe[a])];nextd<-if(length(a)==1L)a else sample(a,1L)
  }
 }
 tt<-pbeta(targets$phi,1+t,1+n-t);et<-pbeta(targets$delta1,1+e,1+n-e,lower.tail=FALSE)
 allowed<-tt>=.05&et>=.01;ad<-which(allowed)
 if(!length(ad))nextd<-NA_integer_ else if(nextd==0L){nextd<-if(allowed[1])1L else NA_integer_}else
  if(nextd==J+1L)nextd<-J else if(!allowed[nextd]){
   if(d<nextd){if(any(ad>=nextd))nextd<-min(ad[ad>=nextd])else nextd<-d}else
    nextd<-if(any(ad<=nextd))max(ad[ad<=nextd])else NA_integer_
  }
 list(next_dose=as.integer(nextd),admissible=allowed,tox_evidence=tt,eff_evidence=et)
}
d6_gboinet_final<-function(n,t,e,targets,external,stopped=FALSE){
 if(stopped)return(NA_integer_);a<-which(n>0L);J<-length(n)
 tt<-pbeta(targets$phi,1+t[a],1+n[a]-t[a]);et<-pbeta(targets$delta1,1+e[a],1+n[a]-e[a],lower.tail=FALSE)
 if(!any(tt>=.05&et>=.01))return(NA_integer_)
 if(length(a)==1L)return(as.integer(a))
 args<-c(list(probt=Iso::pava(t[a]/n[a]),probe=e[a]/n[a],method='max.effprob'),
  targets[c('phi','phi1','phi2','delta','delta1')],list(tterm=tt,eterm=et,stopT=.95,stopE=.99,
  w1=.33,w2=1.09,plow.ast=targets$phi1,pupp.ast=targets$phi2,qlow.ast=targets$delta1/2,qupp.ast=targets$delta,psi00=40,psi11=60))
 k<-do.call(external$obd.select,args)
 if(!length(k)||is.na(k)||k<1L)return(NA_integer_);as.integer(a[k])
}

d6_united_mle<-function(n,sumy,sumy2,plateau,tolerance=1e-3,maxit=1000L){
 K<-length(n);k<-plateau;mean<-sumy/n
 mean[k:K]<-sum(sumy[k:K])/sum(n[k:K])
 variance<-pmax(1e-12,(sumy2-2*mean*sumy+n*mean^2)/n)
 for(iter in seq_len(maxit)){
  weight<-n/variance
  collapsed<-c(if(k>1L)(sumy/n)[seq_len(k-1L)],sum(weight[k:K]*(sumy/n)[k:K])/sum(weight[k:K]))
  fit<-Iso::pava(collapsed,w=c(if(k>1L)weight[seq_len(k-1L)],sum(weight[k:K])))
  updated<-c(if(k>1L)fit[seq_len(k-1L)],rep(fit[k],K-k+1L))
  change<-max(abs(updated-mean));mean<-updated
  variance<-pmax(1e-12,(sumy2-2*mean*sumy+n*mean^2)/n)
  if(change<=tolerance)break
 }
 if(iter>=maxit)stop('UNITED likelihood iteration did not converge')
 loglik<--.5*sum(n*(log(2*pi*variance)+1))
 list(mean=mean,variance=variance,loglik=loglik,aic=2*(k+K)-2*loglik,iterations=iter)
}
d6_united_decision<-function(n,yt,ye,current,targets,final=FALSE){
 J<-length(n);given<-which(n>0);K<-length(given);pt<-pe<-rep(0,J)
 mt<-me<-vt<-ve<-rep(NA_real_,J)
 for(j in given){mt[j]<-mean(yt[[j]]);me[j]<-mean(ye[[j]]);vt[j]<-var(yt[[j]]);ve[j]<-var(ye[[j]])
  pt[j]<-stats::pt((mt[j]-targets$mean_t)/sqrt(vt[j]/n[j]),df=n[j]-1)
  pe[j]<-stats::pt((targets$mean_e-me[j])/sqrt(ve[j]/n[j]),df=n[j]-1)
 }
 toxic<-given[pt[given]>.90];futile<-given[pe[given]>.90]
 aT<-if(length(toxic))seq_len(min(toxic)-1L)else seq_len(J)
 aE<-if(length(futile))which(seq_len(J)>max(futile))else seq_len(J)
 eligible<-intersect(intersect(aT,aE),given);highest<-max(given)
 if(!final&&highest<J&&pt[highest]<=.90)return(list(next_dose=highest+1L,admissible=intersect(aT,aE),tox_evidence=pt,eff_evidence=pe))
 if(!length(eligible))return(list(next_dose=NA_integer_,selected=NA_integer_,admissible=integer(),tox_evidence=pt,eff_evidence=pe))
 fits<-lapply(seq_len(K),function(k)d6_united_mle(n[given],vapply(ye[given],sum,numeric(1)),vapply(ye[given],function(y)sum(y*y),numeric(1)),k))
 indices<-match(eligible,given);best<-indices[which.min(vapply(fits,'[[',numeric(1),'aic')[indices])];obd<-given[best]
 nextd<-if(final)obd else current+sign(obd-current)
 list(next_dose=as.integer(nextd),selected=as.integer(obd),admissible=intersect(aT,aE),tox_evidence=pt,eff_evidence=pe,
  plateau=obd,aic=vapply(fits,'[[',numeric(1),'aic'))
}

d6_external_trial<-function(scen,method,external,targets=d6_external_targets(),N=54L){
 J<-length(scen$mu_T);zt<-rnorm(N);ze<-rnorm(N);rho<-rep(scen$rho,length.out=J)
 n<-integer(J);tox<-eff<-numeric(J);yt<-ye<-replicate(J,numeric(),simplify=FALSE);hist<-YT<-YE<-numeric()
 current<-1L;decisions<-list();stopped<-FALSE
 for(start in seq.int(1L,N,by=3L)){
  ids<-start:min(N,start+2L);t<-scen$mu_T[current]+scen$sigma_T*zt[ids]
  e<-scen$mu_E[current]+scen$sigma_E*(rho[current]*zt[ids]+sqrt(1-rho[current]^2)*ze[ids])
  n[current]<-n[current]+length(ids);yt[[current]]<-c(yt[[current]],t);ye[[current]]<-c(ye[[current]],e)
  YT<-c(YT,t);YE<-c(YE,e);hist<-c(hist,rep(current,length(ids)))
  tox[current]<-tox[current]+sum(if(method=='boin12_native')t>0 else plogis(t))
  eff[current]<-eff[current]+sum(if(method=='boin12_native')e> -1 else plogis(e))
  if(method=='boin12_native')d<-d6_boin12_decision(data.frame(Dose=hist,Toxicity=as.numeric(YT>0),Efficacy=as.numeric(YE> -1)),J)else
   if(method=='gboinet_native')d<-d6_gboinet_decision(n,tox,eff,current,targets,external)else d<-d6_united_decision(n,yt,ye,current,targets)
  decisions[[length(decisions)+1L]]<-c(list(n=sum(n),current=current,n_dose=n),d)
  if(is.na(d$next_dose)){stopped<-TRUE;break}
  current<-d$next_dose
 }
 selected<-if(stopped)NA_integer_ else if(method=='boin12_native')d6_boin12_final(n,tox,eff)else
  if(method=='gboinet_native')d6_gboinet_final(n,tox,eff,targets,external)else d6_united_decision(n,yt,ye,current,targets,TRUE)$selected
 list(selected=selected,dose_history=as.integer(hist),Y_T=YT,Y_E=YE,n_dose=n,n_efficacy=n,
  stopped_fit=FALSE,stop_reason=if(stopped)'native_early_stop'else'complete',stopped_tox=FALSE,stopped_fut=stopped,
  decisions=decisions,settings=list(pi_T=.20,pi_E=.30,N_trial=N,cohort=3L,external_method=method,targets=targets,
   implementation=if(method=='boin12_native')'BOIN12 published-rule reconstruction, simFastBOIN2.2.0 strict conventions; audited native C++'else
    if(method=='gboinet_native')'boinet1.6.0 decision logic; bounded continuous score input'else'UNITED paper Algorithm2 reconstruction; prefix/suffix admissibility'))
}
