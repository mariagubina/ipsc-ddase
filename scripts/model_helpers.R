# Shared beta-binomial GLMM functions. The response is a two-column count matrix.
source('scripts/common.R'); suppressPackageStartupMessages(library(glmmTMB))
set.seed(cfg$model$seed)
# Every analysis subset must contain baseline + follow-up and enough informative donors.
prepare <- function(d, with_tf=TRUE) {
  d <- copy(d)
  covs <- unlist(cfg$model$covariates)
  assert_cols(d,c('alt_hap_reads','ref_hap_reads','day','donor_id',covs))
  d <- d[complete.cases(d[,c('alt_hap_reads','ref_hap_reads','day','donor_id',covs,if(with_tf)c('delta_tf','baseline_tf')),with=FALSE])]
  d <- d[,if(0 %in% day && uniqueN(day)>=q$min_timepoints) .SD,by=donor_id]
  if(uniqueN(d$donor_id)<q$min_het_donors) stop('Too few paired donors')
  d[,`:=`(day_f=factor(day),time=day/3,donor_id=factor(donor_id))]
  if(with_tf) {
    # Within-stage centering removes common TF trends. Mundlak decomposition
    # separates within-donor predictor variation from stable between-donor differences.
    d[,delta_center:=delta_tf-mean(delta_tf),by=day]
    d[,delta_mean:=mean(delta_center),by=donor_id]
    d[,delta_within:=delta_center-delta_mean]
    if(sd(d$delta_within)<q$min_tf_sd) stop('Insufficient within-donor TF variability')
  }
  # Treat pseudotime as optional: it can mediate the biological effect itself.
  if('pseudotime' %in% covs) d[,pseudotime:=pseudotime-mean(pseudotime),by=day]
  d
}
form <- function(d, fixed, random='(1|donor_id)', covariates=TRUE) {
  cvars <- if(covariates) unlist(cfg$model$covariates) else character()
  # Remove only constant covariates; fail on multicollinearity, not silently drop terms.
  cvars <- cvars[vapply(cvars,function(x) uniqueN(d[[x]])>1,logical(1))]
  terms <- unique(c(fixed,cvars)); rhs <- if(length(terms)) paste(terms,collapse='+') else '1'
  mm <- model.matrix(as.formula(paste('~',rhs)),d)
  if(qr(mm)$rank<ncol(mm)) stop('Rank-deficient fixed effects; review covariates')
  as.formula(paste('cbind(alt_hap_reads,ref_hap_reads) ~',rhs,if(nzchar(random)) paste('+',random) else ''))
}
fit_bb <- function(d,f) glmmTMB(f,data=d,family=betabinomial(link='logit'),control=glmmTMBControl(rank_check='stop',optCtrl=list(iter.max=1000,eval.max=1000)))
ok <- function(f) isTRUE(f$fit$convergence==0) && isTRUE(f$sdr$pdHess) && is.finite(as.numeric(logLik(f)))
lrt <- function(a,b) {
  if(!ok(a)||!ok(b)) stop('Non-converged model or non-positive-definite Hessian')
  x <- 2*(as.numeric(logLik(b))-as.numeric(logLik(a))); df <- attr(logLik(b),'df')-attr(logLik(a),'df')
  if(x < -1e-5 || df<=0) stop('Invalid likelihood-ratio comparison')
  c(stat=max(x,0),p=pchisq(max(x,0),df,lower.tail=FALSE))
}
primary_forms <- function(d,random='(1|donor_id)') {
  # A constant baseline predictor or donor mean carries no information in a subset.
  adj <- c('day_f',c('baseline_tf','delta_mean')[vapply(c('baseline_tf','delta_mean'),function(x) uniqueN(d[[x]])>1,logical(1))])
  list(null=form(d,adj,random),full=form(d,c(adj,'delta_within'),random))
}
primary <- function(d) {
  d <- prepare(d); f <- primary_forms(d); a <- fit_bb(d,f$null); b <- fit_bb(d,f$full); test <- lrt(a,b)
  co <- summary(b)$coefficients$cond['delta_within',]; beta <- unname(co[1]); se <- unname(co[2]); ri <- as.numeric(VarCorr(b)$cond$donor_id[1,1])
  list(fit=b,null=a,data=d,result=data.table(n_donors=uniqueN(d$donor_id),n_observations=nrow(d),n_complete_trajectories=sum(d[,.(n=uniqueN(day)),by=donor_id]$n==4),mean_depth=mean(d$alt_hap_reads+d$ref_hap_reads),beta_tf=beta,beta_log2=beta/log(2),se=se,ci_lower=beta-1.96*se,ci_upper=beta+1.96*se,pvalue=unname(test['p']),random_intercept_var=ri,dispersion=sigma(b),status='ok'))
}
# Parametric beta-binomial simulation: phi is beta precision in glmmTMB.
# Draw new donor random effects, not fixed conditional fitted values.
sim_counts <- function(f,d,beta_shift=0) {
  eta <- predict(f,newdata=d,type='link',re.form=NA)
  v <- as.numeric(VarCorr(f)$cond$donor_id[1,1]); u <- rnorm(uniqueN(d$donor_id),0,sqrt(v)); names(u) <- unique(as.character(d$donor_id))
  p <- plogis(eta+u[as.character(d$donor_id)]+beta_shift*(if('delta_within' %in% names(d)) d$delta_within else 0)); p <- pmax(1e-8,pmin(1-1e-8,p)); phi <- sigma(f)
  n <- d$alt_hap_reads+d$ref_hap_reads; a <- rbinom(nrow(d),n,rbeta(nrow(d),p*phi,(1-p)*phi)); z <- copy(d); z[,`:=`(alt_hap_reads=a,ref_hap_reads=n-a)]; z
}
