# Hybrid genomic prediction (Technow et al. 2014 maize Dent x Flint).
# Additive(GCA) vs Additive+Dominance(SCA/heterosis) GBLUP, under T0/T1/T2 CV.
suppressMessages({ .libPaths(c(Sys.getenv("RLIB"),.libPaths())); library(BGLR) })
S<-Sys.getenv("S"); set.seed(1)
load(paste0(S,"/sommer_src/sommer/data/DT_technow.RData"))
DT<-DT_technow; Md<-Md_technow; Mf<-Mf_technow
dent<-as.character(DT$dent); flint<-as.character(DT$flint); n<-nrow(DT)
# hybrid additive dosage (0/1/2) and dominance (heterozygosity 0/1)
Za <- Md[dent,] + Mf[flint,]
Zd <- (Md[dent,] != Mf[flint,])*1
# relationship matrices (VanRaden-style), centered
cen<-function(Z){ Zc<-scale(Z,center=TRUE,scale=FALSE); K<-tcrossprod(Zc); K/mean(diag(K)) }
A<-cen(Za); D<-cen(Zd)
cat("A,D built. mean hybrid heterozygosity:",round(mean(Zd),3),"\n")

runBGLR<-function(y,tst,K_list){
  yNA<-y; yNA[tst]<-NA
  ETA<-lapply(K_list,function(K) list(K=K,model="RKHS"))
  fm<-BGLR(y=yNA,ETA=ETA,nIter=1500,burnIn=300,verbose=FALSE,saveAt=tempfile())
  cor(fm$yHat[tst],y[tst])
}
make_folds<-function(scheme,k=5){
  folds<-list()
  if(scheme=="T0"){
    f<-sample(rep(1:k,length.out=n))
    for(i in 1:k) folds[[i]]<-which(f==i)
  } else if(scheme=="T1"){
    ud<-unique(dent); fd<-sample(rep(1:k,length.out=length(ud)))
    for(i in 1:k){ heldD<-ud[fd==i]; folds[[i]]<-which(dent %in% heldD) }
  } else if(scheme=="T2"){
    ud<-unique(dent); uf<-unique(flint)
    fd<-sample(rep(1:k,length.out=length(ud))); ff<-sample(rep(1:k,length.out=length(uf)))
    for(i in 1:k){ heldD<-ud[fd==i]; heldF<-uf[ff==i]
      tst<-which(dent %in% heldD & flint %in% heldF)
      folds[[i]]<-tst }
  }
  folds
}
traits<-c("GY","GM"); schemes<-c("T0","T1","T2")
models<-list(A=list(A), "A+D"=list(A,D))
res<-data.frame()
for(tr in traits){ y<-DT[[tr]]
 for(sc in schemes){ folds<-make_folds(sc,5)
  for(mn in names(models)){
    accs<-c(); ntest<-c()
    for(i in seq_along(folds)){ tst<-folds[[i]]
      if(length(tst)<5) next
      # for T2 also remove training rows sharing a held parent (strict: train = disjoint parents)
      if(sc=="T2"){ heldD<-unique(dent[tst]); heldF<-unique(flint[tst])
        trn<-which(!(dent %in% heldD) & !(flint %in% heldF))
        yNA<-y; yNA[-trn]<-NA; yNA[tst]<-NA  # only train on disjoint, test on tst
        ETA<-lapply(models[[mn]],function(K) list(K=K,model="RKHS"))
        fm<-BGLR(y=yNA,ETA=ETA,nIter=1500,burnIn=300,verbose=FALSE,saveAt=tempfile())
        a<-cor(fm$yHat[tst],y[tst])
      } else a<-runBGLR(y,tst,models[[mn]])
      accs<-c(accs,a); ntest<-c(ntest,length(tst))
    }
    res<-rbind(res,data.frame(trait=tr,scheme=sc,model=mn,
               acc=mean(accs),sd=sd(accs),mean_ntest=round(mean(ntest))))
    cat(sprintf("%s %s %-3s  acc=%.3f ± %.3f  (ntest~%d, folds=%d)\n",tr,sc,mn,mean(accs),sd(accs),round(mean(ntest)),length(accs)))
  }
 }
}
write.csv(res,paste0("/home/user/ClaudeCode/hybrid_prediction_benchmark/results/hybrid_acc.csv"),row.names=FALSE)
cat("done\n")
