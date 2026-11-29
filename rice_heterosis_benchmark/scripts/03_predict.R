suppressMessages({ .libPaths(c(Sys.getenv("RLIB"),.libPaths())); library(BGLR) })
D<-"/home/user/ClaudeCode/rice_heterosis_benchmark/data"
A<-as.matrix(read.csv(paste0(D,"/A.csv"),header=FALSE))
Dk<-as.matrix(read.csv(paste0(D,"/Dk.csv"),header=FALSE))
ph<-read.csv(paste0(D,"/pheno_tab.csv"),stringsAsFactors=FALSE)
variety<-ph$variety; tester<-ph$tester; n<-nrow(ph); set.seed(1)
Xtester<-model.matrix(~tester)[,-1,drop=FALSE]
cvfolds<-function(k=5){ uv<-unique(variety); fv<-sample(rep(1:k,length.out=length(uv)))
  lapply(1:k,function(i) which(variety %in% uv[fv==i])) }
runcv<-function(y,kernels,reps=3,k=5){ accs<-c()
  for(rp in 1:reps){ folds<-cvfolds(k); pred<-rep(NA,n)
    for(f in folds){ yNA<-y; yNA[f]<-NA
      ETA<-c(list(list(X=Xtester,model="FIXED")),lapply(kernels,function(K) list(K=K,model="RKHS")))
      fm<-BGLR(y=yNA,ETA=ETA,nIter=1200,burnIn=250,verbose=FALSE,saveAt=tempfile()); pred[f]<-fm$yHat[f] }
    ok<-!is.na(y)&!is.na(pred); accs<-c(accs,cor(pred[ok],y[ok])) }
  c(mean(accs),sd(accs)) }
traits<-c("GWP","SPP","KGW"); targets<-c("F1","MPH"); res<-data.frame()
for(tr in traits){ for(tg in targets){ y<-ph[[paste0(tg,"_",tr)]]
  if(mean(!is.na(y))<0.3) next
  for(mn in c("A","A+D")){ kers<-if(mn=="A") list(A) else list(A,Dk)
    a<-runcv(y,kers)
    res<-rbind(res,data.frame(trait=tr,target=tg,model=mn,acc=round(a[1],3),sd=round(a[2],3),n=sum(!is.na(y))))
    cat(sprintf("%-4s %-4s %-3s acc=%.3f ± %.3f (n=%d)\n",tr,tg,mn,a[1],a[2],sum(!is.na(y)))) }}}
write.csv(res,"/home/user/ClaudeCode/rice_heterosis_benchmark/results/rice_acc.csv",row.names=FALSE)
cat("done\n")
