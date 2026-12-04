sys.source("inst/research/jbs_native.R", envir = environment())

a1_study_backend <- function(cache_dir = '/tmp/a1-rcpp-cache') {
  stopifnot(requireNamespace('dosecurv'), requireNamespace('Rcpp'))
  env <- new.env(parent = asNamespace('dosecurv'))
  jbs_source_cpp('inst/study/a1_nll.cpp', env = env, cacheDir = cache_dir)
  env$neg_log_post <- env$a1_nll
  env$fit_laplace <- dosecurv::fit_laplace
  environment(env$fit_laplace) <- env
  env$.mean_evidence <- list()
  env$posterior_admissibility <- function(samples,J,pi_T,pi_E,xT_max=.5,xE_min=stats::plogis(-1)) {
    risks <- dosecurv::posterior_admissibility(samples,J,pi_T,pi_E,xT_max,xE_min)
    .mean_evidence[[length(.mean_evidence)+1L]] <<- .posterior_mean_tox_exceed(samples,stats::qlogis(xT_max),J)
    risks
  }
  environment(env$posterior_admissibility) <- env
  env$.conditional_utilities <- function(samples,M,util,J,criterion) {
    if(criterion=='plugin') return(dosecurv:::.conditional_utilities(samples,M,util,J,criterion))
    up <- dosecurv::unpack_samples(samples,J)
    parameters <- environment(util)
    if(!all(vapply(c('alpha','beta','lam'),exists,logical(1),envir=parameters,inherits=FALSE)))
      stop('Compiled utility requires the declared make_utility family')
    rho <- if(criterion=='joint')up$rho else rep(0,nrow(samples))
    a1_conditional_utility(up$mu_T,up$mu_E,up$sT,up$sE,rho,M,
                           get('alpha',parameters),get('beta',parameters),get('lam',parameters))
  }
  environment(env$.conditional_utilities) <- env
  env$simulate_trial <- dosecurv::simulate_trial
  environment(env$simulate_trial) <- env
  env
}

a1_normal_quadrature <- function(n) {
  jacobi <- matrix(0, n, n)
  for (i in seq_len(n - 1L)) jacobi[i, i+1L] <- jacobi[i+1L, i] <- sqrt(i)
  e <- eigen(jacobi, symmetric = TRUE)
  list(nodes = e$values, weights = e$vectors[1L, ]^2)
}

a1_population_truth <- function(scen, n = 80L) {
  gh <- a1_normal_quadrature(n)
  z1 <- rep(gh$nodes, times = n)
  z2 <- rep(gh$nodes, each = n)
  w <- as.vector(outer(gh$weights, gh$weights))
  J <- length(scen$mu_T)
  rho <- rep(scen$rho, length.out = J)
  utility <- vapply(seq_len(J), function(j) {
    yt <- scen$mu_T[j] + scen$sigma_T * z1
    ye <- scen$mu_E[j] + scen$sigma_E * (rho[j]*z1 + sqrt(1-rho[j]^2)*z2)
    sum(w * scen$util(plogis(yt), plogis(ye)))
  }, numeric(1))
  tox <- pnorm(0, scen$mu_T, scen$sigma_T, lower.tail = FALSE)
  inactivity <- pnorm(-1, scen$mu_E, scen$sigma_E)
  tox[abs(tox-scen$pi_T)<1e-12] <- scen$pi_T
  inactivity[abs(inactivity-scen$pi_E)<1e-12] <- scen$pi_E
  admissible <- tox < scen$pi_T & inactivity < scen$pi_E
  obd <- if (any(admissible)) as.integer(which.max(ifelse(admissible, utility, -Inf))) else NA_integer_
  list(utility = utility, tox = tox, inactivity = inactivity, admissible = admissible,
       obd = obd, best = if (is.na(obd)) 0 else utility[obd],
       range = diff(range(utility)))
}

a1_scenario <- function(mt, me, rho = 0.2, st = .55, se = .55,
                        pi_T = .2, pi_E = .3, util = dosecurv::make_utility(1,1,2)) {
  list(mu_T=mt, mu_E=me, rho=rho, sigma_T=st, sigma_E=se, pi_T=pi_T, pi_E=pi_E, util=util)
}

a1_planning_scenarios <- function() {
  list(
    P1_peak = a1_scenario(c(-2.6,-1.9,-1.2,-.55,.15),c(-1.6,-.25,.9,1.1,1)),
    P2_plateau = a1_scenario(c(-2.8,-2.1,-1.5,-.9,-.3),c(-.7,.65,.75,.75,.72),st=.6,se=.6),
    P3_wide = a1_scenario(c(-3.4,-2.9,-2.4,-1.9,-1.4),c(-.4,.3,.9,1.4,1.7),se=.65),
    P4_narrow = a1_scenario(c(-1.7,-1,-.45,.1,.65),c(-.8,.3,.9,1,.7)),
    P5_seven = a1_scenario(c(-2.9,-2.35,-1.8,-1.25,-.7,-.15,.4),
                            c(-1.5,-.7,.1,.8,1,.75,.35),rho=-.2,st=.6,se=.6),
    P6_dependence = a1_scenario(c(-2.4,-1.65,-.95,-.35,.3),c(-1.3,-.1,.75,.55,-.25),
                                 rho=c(-.6,-.3,.5,.7,.8),st=.65,se=.65),
    P7_all_toxic = a1_scenario(c(-.2,.1,.4,.7,1),c(-.5,0,.5,1,1.3),st=.65),
    P8_all_inactive = a1_scenario(c(-3.2,-2.7,-2.2,-1.7,-1.2),c(-2,-1.9,-1.8,-1.7,-1.6))
  )
}

a1_evaluation_scenarios <- function() {
  scenarios <- dosecurv::dosecurv_scenarios[setdiff(names(dosecurv::dosecurv_scenarios),'S4b')]
  scenarios$S8 <- a1_scenario(c(-2.5,-2,-1.5,-1,-.2),c(-.6,.2,.8,1.1,1),rho=.3,st=.5,se=.5)
  scenarios$S9 <- a1_scenario(c(-2.5,-1.9,-1.3,-.7,-.1),c(-.5,.9,1,1,1),rho=.3,st=.5,se=.5)
  scenarios$S10 <- a1_scenario(c(-3,-2.6,-2.2,-1.8,-1.4),c(-.5,.1,.7,1.3,1.9),rho=.3,st=.5,se=.5)
  scenarios$all_toxic <- a1_scenario(c(.5,1,1.5,2,2.5),c(0,.5,1,1.5,2),rho=0,st=.5,se=.5)
  scenarios$all_inactive <- a1_scenario(c(-3,-2.7,-2.4,-2.1,-1.8),rep(-3,5),rho=0,st=.5,se=.5)
  scenarios$toxicity_boundary <- a1_scenario(qnorm(c(.1,.18,.2,.22,.35))*.5,
                                             c(-.2,.3,.8,1,1),rho=0,st=.5,se=.5)
  base <- dosecurv::dosecurv_scenarios$S3
  scenarios$S3_interpolated_J7 <- a1_scenario(
    approx(1:5,base$mu_T,xout=seq(1,5,length.out=7))$y,
    approx(1:5,base$mu_E,xout=seq(1,5,length.out=7))$y,rho=0,st=.5,se=.5)
  scenarios
}

a1_candidate_settings <- function() {
  grid <- expand.grid(xi=c(.35,.45,.55),xi_untried=c(.15,.20,.30),profile=1:2)
  grid$runin_escalate <- ifelse(grid$profile==1L,.10,.20)
  grid$runin_deescalate <- ifelse(grid$profile==1L,.30,.40)
  grid$profile <- NULL
  grid <- rbind(grid,data.frame(xi=.45,xi_untried=.20,runin_escalate=.10,runin_deescalate=.40),
                data.frame(xi=.25,xi_untried=.10,runin_escalate=.05,runin_deescalate=.20))
  grid$pi_T_stop <- .85
  grid$id <- sprintf('C%02d',seq_len(nrow(grid)))
  grid
}

a1_common_settings <- function() {
  list(algorithm='revised',allocation='probability_best',criterion='joint',
       N_trial=54L,cohort=3L,n_runin=9L,activity_min=3L,efficacy_lag=0L,
       S_interim=150L,M_interim=40L,S_final=400L,M_final=100L)
}

a1_restrict_final <- function(result, minimum) {
  result$settings$min_final <- minimum
  last <- length(result$decisions)
  if (result$stop_reason!='complete') return(result)
  decision <- result$decisions[[last]]
  eligible <- decision$admissible & result$n_efficacy >= minimum
  decision$eligible <- eligible
  if (!any(eligible)) {
    result$selected <- NA_integer_
    result$stop_reason <- 'no_eligible_final_dose'
    decision$selected <- NULL
  } else {
    result$selected <- as.integer(which.max(ifelse(eligible,decision$utility,-Inf)))
    decision$selected <- result$selected
  }
  result$decisions[[last]] <- decision
  result
}

a1_metrics <- function(result, truth) {
  selected <- result$selected
  none <- is.na(selected)
  valid <- !none && truth$admissible[selected]
  loss <- truth$best - if (valid) truth$utility[selected] else 0
  c(correct=if(is.na(truth$obd)) none else !none && selected==truth$obd,
    loss=loss, overdose=mean(truth$tox[result$dose_history]>=result$settings$pi_T),
    no_recommendation=none, unsafe_recommendation=!none && truth$tox[selected]>=result$settings$pi_T,
    inactive_recommendation=!none && truth$inactivity[selected]>=result$settings$pi_E,
    fit_failure=result$stopped_fit,enrolled=length(result$dose_history),
    normalized_loss=if(truth$range>0) loss/truth$range else 0,
    selected=selected,
    never_optimal=if(is.na(truth$obd)) NA_real_ else !any(result$dose_history==truth$obd))
}

a1_run_cell <- function(engine, scen, truth, thresholds, n, seed_base, workers=8L,
                        toxicity_rule='population_tail', minimum=3L, keep_traces=FALSE) {
  args <- c(list(scen=scen),a1_common_settings(),thresholds,
            list(toxicity_rule=toxicity_rule,min_final=if(keep_traces)0L else minimum))
  one <- function(i) {
    set.seed(seed_base+i)
    result <- do.call(engine$simulate_trial,args)
    if(keep_traces) {
      observed <- a1_restrict_final(result,3L)
      list(unrestricted=a1_metrics(result,truth),observed=a1_metrics(observed,truth),result=result)
    } else a1_metrics(result,truth)
  }
  ans <- parallel::mclapply(seq_len(n),one,mc.cores=workers,mc.preschedule=TRUE)
  if(any(vapply(ans,inherits,logical(1),'try-error'))) stop('Simulation worker failed')
  if(keep_traces) ans else do.call(rbind,ans)
}

a1_summary <- function(metrics) {
  columns <- setdiff(colnames(metrics),c('selected','never_optimal'))
  data.frame(metric=columns,estimate=colMeans(metrics[,columns,drop=FALSE]),
             mcse=apply(metrics[,columns,drop=FALSE],2,sd)/sqrt(nrow(metrics)),
             row.names=NULL)
}

a1_wilson_upper <- function(events,n,z=qnorm(.95)) {
  p<-events/n
  (p+z*z/(2*n)+z*sqrt(p*(1-p)/n+z*z/(4*n*n)))/(1+z*z/n)
}

a1_rank_candidates <- function(results, use_upper=FALSE) {
  candidates<-names(results)
  rows<-lapply(candidates,function(id){
    cells<-results[[id]]
    primary<-cells[1:6]
    loss<-mean(vapply(primary,function(m)mean(m[,'normalized_loss']),numeric(1)))
    correct<-mean(vapply(primary,function(m)mean(m[,'correct']),numeric(1)))
    overdose<-vapply(primary,function(m)mean(m[,'overdose']),numeric(1))
    overdose_se<-vapply(primary,function(m)sd(m[,'overdose'])/sqrt(nrow(m)),numeric(1))
    unsafe<-vapply(primary,function(m)mean(m[,'unsafe_recommendation']),numeric(1))
    if(use_upper) {
      unsafe<-vapply(primary,function(m)a1_wilson_upper(sum(m[,'unsafe_recommendation']),nrow(m)),numeric(1))
      avg_over<-mean(overdose)+qnorm(.95)*sqrt(sum(overdose_se^2))/6
      worst_over<-max(overdose+qnorm(.95)*overdose_se)
    } else {avg_over<-mean(overdose);worst_over<-max(overdose)}
    toxic<-cells[[7L]];inactive<-cells[[8L]]
    tox_rec<-if(use_upper)a1_wilson_upper(sum(1-toxic[,'no_recommendation']),nrow(toxic)) else mean(1-toxic[,'no_recommendation'])
    inactive_rec<-if(use_upper)a1_wilson_upper(sum(1-inactive[,'no_recommendation']),nrow(inactive)) else mean(1-inactive[,'no_recommendation'])
    constraints<-c(avg_over/.05,worst_over/.15,max(unsafe)/.10,tox_rec/.05,inactive_rec/.10)
    data.frame(id=id,normalized_loss=loss,correct=correct,average_overdose=mean(overdose),
               overdose_bound=avg_over,worst_overdose_bound=worst_over,
               unsafe_bound=max(unsafe),all_toxic_recommendation_bound=tox_rec,
               all_inactive_recommendation_bound=inactive_rec,
               feasible=all(constraints<=1),max_violation=max(constraints))
  })
  table<-do.call(rbind,rows)
  table[order(!table$feasible,ifelse(table$feasible,0,table$max_violation),
               table$normalized_loss,-table$correct,table$id),]
}

a1_mean_counterfactual <- function(result, mean_evidence) {
  parameters<-result$settings
  if(parameters$pi_T>=.5 || parameters$pi_T_stop<=parameters$xi) return(NULL)
  result$settings$toxicity_rule<-'legacy_mean'
  evidence_index<-0L
  for(i in seq_along(result$decisions)) {
    d<-result$decisions[[i]]
    if(!isTRUE(d$fit_ok)) next
    evidence_index<-evidence_index+1L
    evidence<-mean_evidence[[evidence_index]]
    if(is.null(evidence))stop('Missing counterfactual evidence')
    d$tox_evidence<-evidence
    result$decisions[[i]]<-d
    if(evidence[1L]>parameters$pi_T_stop) {
      if(i!=length(result$decisions) || result$stop_reason!='toxicity') return(NULL)
      next
    }
    if(i==length(result$decisions) && result$stop_reason=='toxicity') {
      if(d$stage=='final') {
        if(any(d$eligible))return(NULL)
        result$stop_reason<-'no_eligible_final_dose'
      } else {
        if(any(d$allowed))return(NULL)
        result$stop_reason<-'futility'
      }
      result$stopped_tox<-FALSE
      result$stopped_fut<-result$stop_reason=='futility'
      next
    }
    if(d$stage!='runin' || is.null(d$next_dose))next
    current<-d$current;allowed<-d$allowed;J<-length(allowed)
    next_dose<-current
    if(evidence[current]<parameters$runin_escalate && current<J && allowed[current+1L]) {
      next_dose<-current+1L
    } else if(evidence[current]>parameters$runin_deescalate && current>1L) {
      lower<-which(allowed & seq_len(J)<current)
      if(length(lower))next_dose<-max(lower)
    }
    if(!allowed[next_dose]) {
      lower<-which(allowed & seq_len(J)<=current)
      if(!length(lower))return(NULL)
      next_dose<-max(lower)
    }
    if(next_dose!=d$next_dose)return(NULL)
  }
  result
}

a1_pair_trial <- function(engine,scen,thresholds,seed) {
  args<-c(list(scen=scen),a1_common_settings(),thresholds,list(min_final=0L))
  set.seed(seed);engine$.mean_evidence<-list()
  tail<-do.call(engine$simulate_trial,c(args,list(toxicity_rule='population_tail')))
  mean<-a1_mean_counterfactual(tail,engine$.mean_evidence)
  reused<-!is.null(mean)
  if(!reused) {
    set.seed(seed);engine$.mean_evidence<-list()
    mean<-do.call(engine$simulate_trial,c(args,list(toxicity_rule='legacy_mean')))
  }
  list(tail=tail,mean=mean,reused=reused)
}
