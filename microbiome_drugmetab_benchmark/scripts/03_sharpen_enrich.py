import json, numpy as np, warnings
warnings.filterwarnings("ignore")
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score, average_precision_score
from scipy.stats import spearmanr, fisher_exact
DD="/home/user/ClaudeCode/microbiome_drugmetab_benchmark"
d=np.load(f"{DD}/results/arrays.npz",allow_pickle=True)
y=d["y"]; nmet=d["nmet"]; PHYS=d["PHYS"]; FG=d["FG"]; FP=d["FP"]
fg_cols=list(d["fg_cols"]); phys_cols=list(d["phys_cols"]); drugs=list(d["drugs"])
X=np.hstack([PHYS,FG,FP])

def cv(X,yy,k=5,seeds=5):
    A=[];P=[]
    for s in range(seeds):
        skf=StratifiedKFold(k,shuffle=True,random_state=s); oof=np.zeros(len(yy))
        for tr,te in skf.split(X,yy):
            c=RandomForestClassifier(n_estimators=400,random_state=s,n_jobs=-1,class_weight="balanced")
            c.fit(X[tr],yy[tr]); oof[te]=c.predict_proba(X[te])[:,1]
        A.append(roc_auc_score(yy,oof)); P.append(average_precision_score(yy,oof))
    return np.mean(A),np.std(A),np.mean(P)

print("=== Task A: any metabolism (n>=1) vs none  — prevalence-dominated ===")
a,s,p=cv(X,y); print(f"  AUROC={a:.3f}±{s:.3f} AUPRC={p:.3f} (prev={y.mean():.2f})")

print("=== Task B: SHARPENED  extensively metabolized (n>=10) vs untouched (n==0) ===")
mask=(nmet==0)|(nmet>=10); yB=(nmet[mask]>=10).astype(int)
a,s,p=cv(X[mask],yB); print(f"  n={mask.sum()}  pos={yB.sum()}  AUROC={a:.3f}±{s:.3f} AUPRC={p:.3f} (prev={yB.mean():.2f})")

print("=== Task C: regression — predict #metabolizing strains (Spearman, OOF) ===")
from sklearn.ensemble import RandomForestRegressor
oof=np.zeros(len(nmet))
for s in range(5):
    skf=StratifiedKFold(5,shuffle=True,random_state=s).split(X,y)
    tmp=np.zeros(len(nmet))
    for tr,te in StratifiedKFold(5,shuffle=True,random_state=s).split(X,y):
        r=RandomForestRegressor(n_estimators=400,random_state=s,n_jobs=-1); r.fit(X[tr],nmet[tr]); tmp[te]=r.predict(X[te])
    oof+=tmp
oof/=5; rho=spearmanr(oof,nmet).correlation
print(f"  Spearman(pred, actual #strains) = {rho:.3f}")

print("\n=== Mechanistic check: paper's reactive groups enriched in metabolized drugs? ===")
# map paper-relevant groups
keys={"azo":"Number_of_azo_groups","nitro":"Number_of_nitro_groups","ester":"Number_of_esters",
      "lactone(cyclic ester)":"Number_of_cyclic_esters__lactones_","amide":"Number_of_amides",
      "urea":"Number_of_urea_groups","sulfonamide":"Number_of_sulfonamides",
      "nitrile":"Number_of_nitriles","hydrazine":"Number_of_hydrazine_groups"}
enr=[]
for lab,col in keys.items():
    if col not in fg_cols: continue
    j=fg_cols.index(col); v=FG[:,j]>0
    # 2x2: has group x metabolized
    a=int(((v)&(y==1)).sum()); b=int(((v)&(y==0)).sum())
    c=int(((~v)&(y==1)).sum()); dd=int(((~v)&(y==0)).sum())
    ndrug=int(v.sum())
    if ndrug==0: continue
    orr,pv=fisher_exact([[a,b],[c,dd]])
    met_rate=a/ndrug if ndrug else 0
    # avg strains among drugs with the group
    avgstr=nmet[v].mean()
    enr.append((lab,ndrug,met_rate,avgstr,orr,pv))
    print(f"  {lab:22s} n_drugs={ndrug:3d}  %metabolized={met_rate*100:4.0f}  avg#strains={avgstr:5.1f}  OR={orr:5.2f}  p={pv:.1e}")
print(f"  [reference] all drugs       n_drugs={len(y):3d}  %metabolized={y.mean()*100:4.0f}  avg#strains={nmet.mean():5.1f}")
json.dump({"taskB_sharpen":{"auroc":round(float(a),3)},"spearman_nstrains":round(float(rho),3),
           "enrichment":[{"group":e[0],"n":e[1],"pct_met":round(e[2],3),"avg_strains":round(float(e[3]),2),"OR":round(float(e[4]),2),"p":float(e[5])} for e in enr]},
          open(f"{DD}/results/sharpen_enrich.json","w"),indent=1)
