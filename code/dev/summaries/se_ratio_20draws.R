# Chi-squared check of empirical vs mean model SE for the 20-draw cells (Table 2, eTables 9 and 10).
# Reads the shared synthetic_validation draw files; every number is synthetic.
pr <- read.csv(gzfile('/mnt/project-files/synthetic_validation/pipeline_recovery_draws.csv.gz'), stringsAsFactors=FALSE, colClasses=c(analysis='character'))
pr$world[is.na(pr$world) | pr$world==''] <- 'null'
il <- read.csv(gzfile('/mnt/project-files/synthetic_validation/injury_lag_lambda_draws.csv.gz'), stringsAsFactors=FALSE)
il$world[is.na(il$world) | il$world==''] <- 'null'
lm <- read.csv('/mnt/project-files/synthetic_validation/lme_only_draws.csv', stringsAsFactors=FALSE)
out <- list()
f <- function(lab, w, est, se) {
  n <- length(est); sd <- sd(est); ms <- mean(se); r <- sd/ms
  chi <- (n-1)*sd^2/ms^2; p <- 2*min(pchisq(chi,n-1), 1-pchisq(chi,n-1))
  data.frame(cell=lab, world=w, n=n, emp=signif(sd,3), mod=signif(ms,3), r=round(r,3),
             z_old=round((r-1)/(r/sqrt(2*(n-1))),2), z_null=round((r-1)*sqrt(2*(n-1)),2), chi=round(chi,1), p=signif(p,2))
}
W <- c('null','small','large','confnull')
for (a in c('04 death (T7)','05 compliance (T4)','05 PS tidal volume (T5)','06 platelets slope, ventilated','06 creatinine slope, ventilated'))
  for (w in W) { d <- pr[pr$analysis==a & pr$world==w & (!grepl('^05',a) | pr$estimand=='b2 (log PFVC)'),]; out[[length(out)+1]] <- f(a,w,d$est,d$se) }
for (mk in c('platelets','creatinine')) for (m in c('main','no VT/PBW','6 mL/kg band')) for (w in W) {
  d <- il[il$marker==mk & il$model==m & il$lag==1 & il$adjustment=='none' & il$term=='lambda' & il$world==w,]
  out[[length(out)+1]] <- f(paste('07',mk,m),w,d$est,d$se) }
for (mk in c('platelets','creatinine')) for (w in c('null','small','large')) {
  d <- lm[lm$marker==mk & lm$adj=='adjusted' & lm$world==w,]; out[[length(out)+1]] <- f(paste('lme',mk),w,d$est,d$se) }
o <- do.call(rbind,out); print(o, row.names=FALSE)
cat('cells',nrow(o),' old flags',sum(abs(o$z_old)>2),' null flags',sum(abs(o$z_null)>2),' chi flags',sum(o$p<0.0455),'\n')
