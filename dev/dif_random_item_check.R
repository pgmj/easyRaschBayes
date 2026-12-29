# Does the random item effect of dichotomous DIF models, (1 | item), give the
# same trend as the random rater effect in interaction_statistic("group")
# (dev/interaction-group.qmd)? Small paired check, run in the container
# 2026-12-27: no DIF, impact 0.3, 8 items from -1.5 to 1.5, 100, 200 and 400
# persons, 12 datasets each, dif_statistic()'s model with (1 | item) and with
# fixed item effects. Result: dev/dif-anchor-plan.md.
# Run from the package root: Rscript dev/dif_random_item_check.R
suppressMessages({devtools::load_all(".",quiet=TRUE);library(brms);library(dplyr)})
sim<-function(s,n,k){set.seed(s);g<-rep(c("ref","foc"),length.out=n);th<-rnorm(n,ifelse(g=="foc",.3,0));loc<-seq(-1.5,1.5,length.out=k)
 d<-expand.grid(id=seq_len(n),item=sprintf("I%02d",seq_len(k)),stringsAsFactors=FALSE);d$group<-factor(g[d$id],c("ref","foc"));d$y<-rbinom(nrow(d),1,plogis(th[d$id]-loc[as.integer(factor(d$item))]));d$id<-factor(d$id);d}
one<-function(j){n<-j$n;k<-j$k;d<-sim(5000+100*j$cond+j$rep,n,k)
 m0<-brm(y~1+(1|item)+(1|id),data=d,family=bernoulli(),empty=TRUE)
 rf<-suppressMessages(dif_statistic(m0,group_var=group,item_var=item,person_var=id,data=d,refit=FALSE,anchor="mean"))
 # the DIF model of dif_statistic() before 2026-12-27, with (1 | item)
 rf$dif_formula<-bf(as.formula(paste("y ~ 1 + (1 | item) + (1 | id) + difgroup +",paste0("difc",seq_len(k-1),collapse=" + "))))
 rf$dif_prior<-rf$dif_prior[!rf$dif_prior$coef%in%paste0("item",seq_len(k-1)),]
 rd<-rf$dif_data;cn<-grep("^difc[0-9]+$",names(rd),value=TRUE);cn<-cn[order(as.integer(sub("difc","",cn)))];it<-unique(rd$item);B<-.stz_basis(k)
 rx<-rd;rx$item<-factor(rx$item);contrasts(rx$item)<-contr.sum(k)
 f2<-as.formula(paste("y ~ 1 + item + (1 | id) + difgroup +",paste(cn,collapse="+")))
 ft<-function(f,dat){x<-suppressWarnings(brm(f,data=dat,prior=rf$dif_prior,family=bernoulli(),seed=j$rep,chains=2,cores=1,iter=900,warmup=400,backend="stanli",refresh=0,silent=2,control=list(adapt_delta=.9)));dr<-.extract_dif_fixed(x,it,cn,B,"difgroup")$draws_mat;rbind(m=colMeans(dr),s=apply(dr,2,sd))[,sort(it)]}
 a<-ft(rf$dif_formula,rd);b<-ft(f2,rx)
 data.frame(n=n,k=k,rep=j$rep,item=sort(it),loc=seq(-1.5,1.5,length.out=k),random=a[1,],fixed=b[1,],zr=a[1,]/a[2,],zf=b[1,]/b[2,])}
jobs<-merge(data.frame(cond=1:3,n=c(100,200,400),k=c(8,8,8)),data.frame(rep=1:12));t0<-Sys.time()
o<-parallel::mclapply(seq_len(nrow(jobs)),function(i)tryCatch(one(jobs[i,]),error=function(e)conditionMessage(e)),mc.cores=4,mc.preschedule=FALSE)
bad<-!vapply(o,is.data.frame,TRUE);if(any(bad))print(unique(unlist(o[bad])))
o<-bind_rows(o[!bad]);saveRDS(o,"dev/results/dif_random_item_check.rds")
o|>group_by(n,k,rep)|>summarise(r=coef(lm(random~loc))[[2]],f=coef(lm(fixed~loc))[[2]],.groups="drop")|>group_by(n,k)|>summarise(slope_random=mean(r),slope_fixed=mean(f),se=sd(f)/sqrt(n()),diff=mean(r-f),se_diff=sd(r-f)/sqrt(n()),reps=n(),.groups="drop")|>as.data.frame()|>print(digits=2);print(Sys.time()-t0)
