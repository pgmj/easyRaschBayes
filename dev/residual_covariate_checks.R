# Checks of plot_residual_covariate(), see dev/covariate-residuals-plan.md.
# Run from the package root, SIMFIT from dev/covariate_residuals_proto.R simfit:
#   Rscript dev/residual_covariate_checks.R lin SIMFIT    # linear DIF in q5
#   Rscript dev/residual_covariate_checks.R bent SIMFIT   # DIF that rises and falls, and phq9
suppressMessages({pkgload::load_all(".",quiet=TRUE);library(brms)}); set.seed(1)
s <- readRDS(commandArgs(TRUE)[2]); d <- s$fit$data; d$age <- s$age
pl <- function(m, dat, f) { t<-Sys.time(); z <- plot_residual_covariate(m, age, data=dat, output="data"); cat(f, "secs", round(as.numeric(Sys.time()-t,units="secs")),"\n")
 print(sapply(split(z,z$item), function(q) round(c(change=q$residual[40]-q$residual[1], maxabs=max(abs(q$residual)), outside=mean(q$outside)),2)))
 ggplot2::ggsave(paste0("dev/results/residual_covariate_",f,".png"), plot_residual_covariate(m, age, data=dat), width=8, height=7, dpi=100) }
if (commandArgs(TRUE)[1]=="lin") {
 pl(s$fit, d, "sim_baseline")
 r <- dif_statistic(s$fit, covariate_var=age, data=d, chains=2, cores=2, iter=1500, warmup=500, refresh=0, seed=1)
 pl(r$dif_model, d, "sim_difmodel")
} else {
 # DIF in q5 that rises and then falls with age, no linear part
 tau <- lapply(.model_tau_draws(readRDS("vignettes/fits/fit_pcm_phq9.rds"), "item"), function(m) sort(colMeans(m)))
 n<-600; age<-round(runif(n,18,80)); z<-(age-mean(age))/sd(age); th<-.45+.4*z+rnorm(n,0,1.2)
 d2 <- do.call(rbind, lapply(names(tau), function(i){ loc<-th+if(i=="q5") .8*(.8-z^2) else 0
  lp<-cbind(0,t(apply(outer(loc,tau[[i]],"-"),1,cumsum))); p<-exp(lp-apply(lp,1,max)); p<-p/rowSums(p)
  data.frame(id=as.character(1:n),item=i,age=age,response=1L+rowSums(runif(n)>t(apply(p,1,cumsum))[,-4]))}))
 b <- update(s$fit, newdata=d2, chains=2, cores=2, iter=1200, warmup=500, refresh=0, seed=1)
 r <- dif_statistic(b, covariate_var=age, data=d2, chains=2, cores=2, iter=1500, warmup=500, refresh=0, seed=1)
 print(as.data.frame(r$summary[r$summary$item=="q5",]),digits=2)
 pl(r$dif_model, d2, "sim_bent_difmodel")
 h <- readRDS("vignettes/fits/fit_pcm_phq9.rds"); a <- data.frame(id=as.character(1:nrow(phq9)), age=phq9$age)
 pl(h, a, "phq9")
}
