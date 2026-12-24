# How good is 1/sqrt(information) for short scales? Exact calculation over all
# sum scores, item parameters taken as known, no simulation. Results are in
# dev/information-curve-design.md. Run from the package root (a few seconds).
suppressMessages(devtools::load_all(quiet=TRUE))
fit<-readRDS("vignettes/fits/fit_pcm_phq9.rds")
d<-brms::as_draws_df(fit)
tau<-lapply(.model_tau_draws(fit,"item",draws=d),colMeans); s<-mean(d$sd_id__Intercept)
sh<-mean(unlist(tau)); mu<- -sh; tau<-lapply(tau,function(x) x-sh)
cat("sigma",s," person mean on centred scale",mu,"\n")
pr<-function(th,t){e<-c(0,cumsum(th-t));e<-exp(e-max(e));e/sum(e)}
sdist<-function(th,tau){p<-1;for(t in tau){q<-pr(th,t);r<-numeric(length(p)+length(q)-1);for(k in seq_along(q)){i<-seq_along(p)+k-1;r[i]<-r[i]+p*q[k]};p<-r};p}
g<-seq(-12,12,.05)
run<-function(lab,tau,s,mu,ths){
 P<-t(vapply(g,sdist,numeric(sum(lengths(tau))+1),tau=tau))
 I<-vapply(g,function(th)sum(vapply(tau,function(t){p<-pr(th,t);k<-seq_along(p)-1;sum(p*(k-sum(p*k))^2)},0)),0)
 w<-dnorm(g,mu,s);w<-w/sum(w)
 J<-P*w; m<-colSums(J); eap<-colSums(J*g)/m; psd<-sqrt(colSums(J*g^2)/m-eap^2)
 # WLE: root of (r-E)+J3/(2I)
 mom<-vapply(g,function(th){a<-0;b<-0;for(t in tau){p<-pr(th,t);k<-seq_along(p)-1;e<-sum(p*k);a<-a+e;b<-b+sum(p*(k-e)^3)};c(a,b)},numeric(2))
 wle<-vapply(0:(ncol(P)-1),function(r)approx(-(r-mom[1,]+mom[2,]/(2*I)),g,0,ties="ordered")$y,0)
 rel_curve<-sum(w*s^2*I/(s^2*I+1)); rel_exact<-1-sum(m*psd^2)/s^2; rel_sub<-1-sum(w/I)/s^2
 o<-t(vapply(ths,function(th){i<-which.min(abs(g-th));p<-P[i,];ew<-sum(p*wle)
  c(th,SEM=1/sqrt(I[i]),sdWLE=sqrt(sum(p*wle^2)-ew^2),rmseWLE=sqrt(sum(p*(wle-th)^2)),approxPSD=1/sqrt(I[i]+1/s^2),meanPSD=sum(p*psd))},numeric(6)))
 cat("\n==",lab," | reliability exact",round(rel_exact,3)," curve mean",round(rel_curve,3)," subtractive",round(rel_sub,3),"\n");print(round(o,2))}
T<-c(-3,-2,-1,0,1,2,3)
for(n in c(2,4,9)) run(paste("PHQ",n,"items"),tau[seq_len(n)],s,mu,T)
for(n in c(6,12,24)) for(sg in c(.5,1.3)) run(paste(n,"dichotomous sigma",sg),as.list(seq(-2,2,length.out=n)),sg,0,c(0,1,2,3))
