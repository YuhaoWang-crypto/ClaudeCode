import json, numpy as np, warnings
warnings.filterwarnings("ignore")
from sklearn.metrics import roc_auc_score
DD="/home/user/ClaudeCode/microbiome_drugmetab_benchmark"
gsb=json.load(open(f"{DD}/data/gene_strain_blast.json"))
pheno=json.load(open(f"{DD}/data/pheno.json")); thr=gsb["thr"]
bit=gsb["gene_strain_bit"]; mapped_si=sorted(set(int(si) for g in bit for si in bit[g]))
gp=json.load(open(f"{DD}/results/gene_pred.json"))["per_drug"]
allgenes=list(bit.keys())
def lab(drug,si):
    v=pheno[drug].get(str(si))
    if not v: return None
    pc,fc,p=v; return int(pc>=thr[drug] and p<0.05 and fc<0)
rng=np.random.default_rng(0)
real=[]; rand=[]
for rr in gp:
    drug=rr["drug"]; genes=set(rr["genes"])
    y=[];idx=[]
    for si in mapped_si:
        l=lab(drug,si)
        if l is None: continue
        y.append(l); idx.append(si)
    y=np.array(y)
    if y.sum()<2 or (len(y)-y.sum())<2: continue
    xr=np.array([max(bit[g].get(str(si),0.0) for g in genes) for si in idx])
    real.append(roc_auc_score(y,xr))
    # null: random genes NOT the true ones
    pool=[g for g in allgenes if g not in genes]
    aucs=[]
    for g in rng.choice(pool,size=min(40,len(pool)),replace=False):
        xx=np.array([bit[g].get(str(si),0.0) for si in idx])
        if xx.std()==0: continue
        aucs.append(roc_auc_score(y,xx))
    rand.append(np.mean(aucs))
real=np.array(real); rand=np.array(rand)
from scipy.stats import wilcoxon
w,pv=wilcoxon(real,rand)
print(f"true gene  median AUROC = {np.median(real):.3f}")
print(f"random gene median AUROC = {np.median(rand):.3f}  (phylogeny/co-occurrence floor)")
print(f"paired Wilcoxon p = {pv:.2e}  (n={len(real)} drugs)")
print(f"true > random in {int((real>rand).sum())}/{len(real)} drugs")
json.dump({"true":real.tolist(),"rand":rand.tolist(),"wilcoxon_p":float(pv),
           "median_true":float(np.median(real)),"median_rand":float(np.median(rand))},
          open(f"{DD}/results/specificity.json","w"),indent=1)
