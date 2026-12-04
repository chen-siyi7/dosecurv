t7_bounds <- function(x,n,level=.95) {
  c(lower=if(x==0)0 else qbeta(1-level,x,n-x+1),
    upper=if(x==n)1 else qbeta(level,x+1,n-x))
}
t7_case_region <- function(tr) {
  active<-!is.na(tr$obd)
  family<-if(active)'active' else if(all(tr$tox>=.20)&all(tr$inactivity>=.30))'global' else
    if(all(tr$tox>=.20))'toxic_active' else if(all(tr$inactivity>=.30))'safe_inactive' else 'mixed'
  region<-if(active) {
    if(tr$tox[tr$obd]<=.15&&tr$inactivity[tr$obd]<=.20)'clearly_acceptable' else 'boundary_active'
  } else if(all(tr$tox>=.25|tr$inactivity>=.40))'clearly_unacceptable' else 'boundary_null'
  list(active=active,family=family,region=region)
}
t7_terminal <- function(r,arm,cT,cE) {
  final<-Filter(function(d)identical(d$stage,'final'),r$decisions)
  if(!length(final))return(list(selected=NA_integer_,eligible=rep(FALSE,length(r$n_dose)),reason='stopped_before_terminal'))
  d<-tail(final,1)[[1]]
  if(is.null(d$eligible)||!any(d$eligible))return(list(selected=NA_integer_,eligible=rep(FALSE,length(r$n_dose)),reason='terminal_stop_or_no_eligible'))
  ok<-d$n_dose>=3L&d$risks$p_tox_excess<cT&d$risks$p_inactive_excess<cE
  stopifnot(!any(ok&!d$eligible))
  if(!any(ok))return(list(selected=NA_integer_,eligible=ok,reason='stricter_terminal_gate'))
  scores<-d$utility
  if(arm=='pb_association') {
    hist<-Filter(function(h)identical(h$stage,'final'),r$diagnostic_history)
    stopifnot(length(hist)>0L);h<-tail(hist,1)[[1]]
    rank0<-which.max(ifelse(ok,h$mean_independent,-Inf))
    rank1<-which.max(ifelse(ok,h$mean_independent+h$association_linear,-Inf))
    scores<-if(rank0!=rank1)h$mean_joint else h$mean_independent
  }
  stopifnot(length(scores)==length(ok),all(is.finite(scores[ok])))
  list(selected=which.max(ifelse(ok,scores,-Inf)),eligible=ok,reason='recommended')
}
t7_metrics <- function(r,tr,term) {
  sel<-term$selected;none<-is.na(sel);active<-!is.na(tr$obd)
  valid<-!none&&tr$admissible[sel]
  c(correct=if(active)!none&&sel==tr$obd else none,
    near01=if(active)valid&&tr$best-tr$utility[sel]<=.01+1e-12 else none,
    near02=if(active)valid&&tr$best-tr$utility[sel]<=.02+1e-12 else none,
    loss=tr$best-if(valid)tr$utility[sel]else 0,
    false_recommendation=!none&&!valid,
    toxic_recommendation=!none&&tr$tox[sel]>=.20,
    inactive_recommendation=!none&&tr$inactivity[sel]>=.30,
    no_recommendation=none,selected=sel,
    optimal_eligible=if(active)term$eligible[tr$obd]else NA,
    never_optimal=if(active)!any(r$dose_history==tr$obd)else NA,
    optimal_patients=if(active)sum(r$dose_history==tr$obd)else NA,
    overdose_patients=sum(tr$tox[r$dose_history]>=.20),
    overdose=mean(tr$tox[r$dose_history]>=.20),enrolled=length(r$dose_history))
}
t7_summarize <- function(d,keys) {
  splitkey<-interaction(d[keys],drop=TRUE,lex.order=TRUE)
  lapply(split(d,splitkey),function(x){
    metrics<-setdiff(names(x),c('case','region','family','arm','replicate','cT','cE','selected'))
    out<-x[1,keys,drop=FALSE];out$n<-nrow(x)
    for(k in metrics){
      z<-x[[k]];z<-z[is.finite(z)]
      out[[k]]<-if(length(z))mean(z)else NA_real_
      out[[paste0(k,'_mcse')]]<-if(length(z)>1)sd(z)/sqrt(length(z))else NA_real_
      if(k%in%c('correct','near01','near02','false_recommendation','toxic_recommendation','inactive_recommendation','no_recommendation','never_optimal','optimal_eligible')) {
        b<-if(length(z))t7_bounds(sum(z),length(z))else c(NA,NA)
        out[[paste0(k,'_lower95')]]<-b[1];out[[paste0(k,'_upper95')]]<-b[2]
      }
    }
    out
  })
}
t7_run_frontier <- function(root='.',workers=4L) {
  src<-file.path(root,'output_A1/diagnostic_revision');out<-file.path(root,'output_A1/terminal_revision')
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  protocol<-file.path(root,'inst/research/terminal_protocol.txt')
  frozen<-file.path(out,'protocol.txt')
  if(file.exists(frozen))stopifnot(identical(unname(tools::md5sum(protocol)),unname(tools::md5sum(frozen)))) else file.copy(protocol,frozen)
  m<-readRDS(file.path(src,'study_definition.rds'))
  grid<-expand.grid(cT=c(.05,.10,.20,.30,.45),cE=c(.05,.10,.20,.30,.45))
  grid$config<-sprintf('T%02d_E%02d',100*grid$cT,100*grid$cE)
  write.csv(grid,file.path(out,'terminal_grid.csv'),row.names=FALSE)
  inputs<-list.files(file.path(src,'full'),pattern='[.]rds$',recursive=TRUE,full.names=TRUE)
  input_manifest<-data.frame(path=inputs,md5=unname(tools::md5sum(inputs)))
  write.csv(input_manifest,file.path(out,'input_manifest.csv'),row.names=FALSE)
  saveRDS(list(grid=grid,inputs=input_manifest,protocol_md5=tools::md5sum(protocol),
    source_md5=tools::md5sum(file.path(root,'inst/research/terminal_frontier.R')),
    created=Sys.time(),session=sessionInfo()),file.path(out,'manifest.rds'))
  arms<-c(m$policies,m$references);dir.create(file.path(out,'cases'),showWarnings=FALSE)
  one<-function(case) {
    rows<-list();audit<-list();i<-0L;ai<-0L
    files<-inputs[basename(dirname(inputs))==case];tr<-m$truth[[case]];reg<-t7_case_region(tr)
    for(f in files){
      a<-readRDS(f)
      for(j in seq_along(a$replicates))for(arm in intersect(arms,names(a$trials[[j]]))){
        r<-a$trials[[j]][[arm]]
        terms<-lapply(seq_len(nrow(grid)),function(g)t7_terminal(r,arm,grid$cT[g],grid$cE[g]))
        baseline<-terms[[which(grid$cT==.45&grid$cE==.45)]]
        same<-identical(as.integer(baseline$selected),as.integer(r$selected))
        if(!same)stop('Baseline replay failed: ',case,' ',a$replicates[j],' ',arm)
        ai<-ai+1L;audit[[ai]]<-data.frame(case=case,arm=arm,replicate=a$replicates[j],baseline_replay=same,
          enrolled=length(r$dose_history),overdose_patients=sum(tr$tox[r$dose_history]>=.20),
          terminal_present=any(vapply(r$decisions,function(d)identical(d$stage,'final'),logical(1))))
        mm<-t(vapply(terms,function(term)t7_metrics(r,tr,term),numeric(15)))
        i<-i+1L;rows[[i]]<-cbind(data.frame(case=case,region=reg$region,family=reg$family,arm=arm,
          replicate=a$replicates[j],cT=grid$cT,cE=grid$cE),as.data.frame(mm))
      }
    }
    d<-do.call(rbind,rows);au<-do.call(rbind,audit)
    for(k in c('enrolled','overdose_patients','overdose','never_optimal','optimal_patients')) {
      z<-split(d[[k]],interaction(d$arm,d$replicate,drop=TRUE))
      stopifnot(all(vapply(z,function(x)length(unique(x))==1L,logical(1))))
    }
    saveRDS(d,file.path(out,'cases',paste0(case,'.rds')),compress='gzip')
    write.csv(au,file.path(out,'cases',paste0(case,'_audit.csv')),row.names=FALSE)
    s<-do.call(rbind,t7_summarize(d,c('case','region','family','arm','cT','cE')))
    write.csv(s,file.path(out,'cases',paste0(case,'_summary.csv')),row.names=FALSE)
    cat(case,': ',nrow(au),' paths, ',nrow(d),' terminal replays; exact baseline replay passed\n',sep='')
    list(summary=s,audit=au)
  }
  res<-parallel::mclapply(names(m$evaluation),one,mc.cores=workers,mc.preschedule=FALSE)
  failed<-vapply(res,inherits,logical(1),'try-error')
  if(any(failed)){print(res[failed]);stop('A terminal replay worker failed')}
  summaries<-do.call(rbind,lapply(res,`[[`,'summary'));audits<-do.call(rbind,lapply(res,`[[`,'audit'))
  write.csv(summaries,file.path(out,'scenario_summary.csv'),row.names=FALSE)
  write.csv(audits,file.path(out,'replay_audit.csv'),row.names=FALSE)
  invisible(list(summary=summaries,audit=audits,definition=m))
}
