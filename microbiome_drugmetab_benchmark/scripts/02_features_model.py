import csv, json, numpy as np, warnings
warnings.filterwarnings("ignore")
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score, average_precision_score
from sklearn.preprocessing import StandardScaler
from rdkit import Chem
from rdkit.Chem import AllChem, DataStructs
S="/tmp/claude-0/-home-user-ClaudeCode/c81fcc41-5259-555f-8ab0-723534301ee1/scratchpad"
B=f"{S}/zimmdata/ex/Data_drug_bacteria_gene_mapping"
DD="/home/user/ClaudeCode/microbiome_drugmetab_benchmark"
labels=json.load(open(f"{DD}/data/labels.json"))

rows=list(csv.reader(open(f"{B}/Input/TableS2_DrugScreenInfo.csv"),delimiter=';'))
hdr=rows[0]
idx={h:i for i,h in enumerate(hdr)}
fg_cols=[h for h in hdr if h.startswith("Number_of_") or h=="Bicyclic"]
phys_cols=["molLogP","molPSA","molWeight","molArea","molVolume","molCACO2","molPGPINHIB","molPGPSUBST","molLogS","molHERG"]
def fget(r,c):
    try: return float(r[idx[c]])
    except: return np.nan

drugs=[]; y=[]; nmet=[]; FG=[]; PHYS=[]; smiles=[]
for r in rows[1:]:
    if len(r)<len(hdr): continue
    name=r[idx["MOLENAME"]].strip()
    if name not in labels: continue
    sm=r[idx["SMILES"]].strip() or r[idx["smiles"]].strip()
    drugs.append(name); y.append(labels[name]["metabolized"]); nmet.append(labels[name]["n_metabolizing"])
    FG.append([fget(r,c) for c in fg_cols]); PHYS.append([fget(r,c) for c in phys_cols]); smiles.append(sm)
y=np.array(y); nmet=np.array(nmet)
FG=np.nan_to_num(np.array(FG)); PHYS=np.array(PHYS)
# impute phys NaNs with column median
for j in range(PHYS.shape[1]):
    m=np.nanmedian(PHYS[:,j]); PHYS[np.isnan(PHYS[:,j]),j]=m
# Morgan fingerprints
def fp(sm):
    mol=Chem.MolFromSmiles(sm)
    if mol is None: return np.zeros(1024)
    bv=AllChem.GetMorganFingerprintAsBitVect(mol,2,nBits=1024)
    a=np.zeros(1024); DataStructs.ConvertToNumpyArray(bv,a); return a
FP=np.array([fp(s) for s in smiles])
print(f"drugs matched: {len(drugs)}  metabolized: {y.sum()}  prevalence: {y.mean():.2f}")
print(f"valid SMILES: {sum(Chem.MolFromSmiles(s) is not None for s in smiles)}/{len(smiles)}")

def cv_auc(X,y,model='rf',k=5,seed=0):
    skf=StratifiedKFold(n_splits=k,shuffle=True,random_state=seed)
    aucs=[]; aps=[]; oof=np.zeros(len(y))
    for tr,te in skf.split(X,y):
        if model=='rf': clf=RandomForestClassifier(n_estimators=400,random_state=seed,n_jobs=-1,class_weight="balanced")
        else:
            clf=LogisticRegression(max_iter=2000,class_weight="balanced")
            sc=StandardScaler().fit(X[tr]); X=X.copy(); 
        if model!='rf':
            sc=StandardScaler().fit(X[tr]); Xtr=sc.transform(X[tr]); Xte=sc.transform(X[te])
            clf.fit(Xtr,y[tr]); p=clf.predict_proba(Xte)[:,1]
        else:
            clf.fit(X[tr],y[tr]); p=clf.predict_proba(X[te])[:,1]
        oof[te]=p
    # pooled across folds (repeat seeds for stability)
    return roc_auc_score(y,oof), average_precision_score(y,oof)

feats={"Physchem(10)":PHYS,"FunctionalGroups(%d)"%FG.shape[1]:FG,
       "Morgan FP(1024)":FP,"Phys+FG":np.hstack([PHYS,FG]),"Phys+FG+FP":np.hstack([PHYS,FG,FP])}
res={}
for name,X in feats.items():
    a=[]; p=[]
    for seed in range(5):
        au,ap=cv_auc(X,y,'rf',5,seed); a.append(au); p.append(ap)
    res[name]={"AUROC":round(np.mean(a),3),"AUROC_sd":round(np.std(a),3),
               "AUPRC":round(np.mean(p),3)}
    print(f"{name:22s} AUROC={np.mean(a):.3f}±{np.std(a):.3f}  AUPRC={np.mean(p):.3f}")
print(f"[baseline] prevalence (AUPRC floor)={y.mean():.3f},  AUROC floor=0.5")
json.dump({"n":len(drugs),"prevalence":float(y.mean()),"results":res},
          open(f"{DD}/results/model_auc.json","w"),indent=1)

# feature importance on Phys+FG (interpretable)
clf=RandomForestClassifier(n_estimators=800,random_state=0,n_jobs=-1,class_weight="balanced")
Xi=np.hstack([PHYS,FG]); names=phys_cols+fg_cols
clf.fit(Xi,y); imp=clf.feature_importances_
order=np.argsort(imp)[::-1][:15]
print("\nTop structural features driving metabolism prediction:")
topfeat=[]
for o in order:
    # mean value in metabolized vs not, to show direction
    hi=Xi[y==1,o].mean(); lo=Xi[y==0,o].mean()
    arrow="↑metab" if hi>lo else "↓metab"
    print(f"  {names[o]:55s} imp={imp[o]:.3f}  {arrow} ({lo:.2f}->{hi:.2f})")
    topfeat.append({"feature":names[o],"importance":round(float(imp[o]),4),"mean_notMet":round(float(lo),3),"mean_Met":round(float(hi),3)})
json.dump(topfeat,open(f"{DD}/results/top_features.json","w"),indent=1)
np.savez(f"{DD}/results/arrays.npz",y=y,nmet=nmet,PHYS=PHYS,FG=FG,FP=FP,drugs=np.array(drugs,dtype=object),fg_cols=np.array(fg_cols,dtype=object),phys_cols=np.array(phys_cols,dtype=object))
