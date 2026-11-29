import csv, re, json, numpy as np, warnings
warnings.filterwarnings("ignore")
from sklearn.metrics import roc_auc_score
from scipy.stats import mannwhitneyu, pointbiserialr
S="/tmp/claude-0/-home-user-ClaudeCode/c81fcc41-5259-555f-8ab0-723534301ee1/scratchpad"
B=f"{S}/zimmdata/ex/Data_drug_bacteria_gene_mapping"
DD="/home/user/ClaudeCode/microbiome_drugmetab_benchmark"
gsb=json.load(open(f"{DD}/data/gene_strain_blast.json"))
pheno=json.load(open(f"{DD}/data/pheno.json")); thr=gsb["thr"]; strains=gsb["strains"]
bit=gsb["gene_strain_bit"]  # gene-> {si:bitscore}
mapped_si=set(int(si) for g in bit for si in bit[g])  # strains whose genome is in BLAST DB

# ---- TableS13: gene x drug parent-drug matrix ----
rows=list(csv.reader(open(f"{B}/Input/TableS13_gene_drug_matrix.csv"),delimiter=';'))
drugrow=rows[0]; labelrow=rows[1]
# parent-drug columns: labelrow == "Parent drug"
parent_cols={}  # col idx -> drug name
for j,lab in enumerate(labelrow):
    if lab.strip()=="Parent drug":
        # drug name is the non-empty drugrow at or before j
        nm=drugrow[j].strip()
        if nm: parent_cols[j]=nm
gene_drugs={}
for r in rows[2:]:
    if not r or not r[0].strip(): continue
    g=r[0].strip()
    ds=[nm for j,nm in parent_cols.items() if j<len(r) and r[j].strip()=="1"]
    if ds: gene_drugs[g]=ds
print("genes with >=1 parent-drug link:",len(gene_drugs))
print("distinct drugs with an identified gene:",len({d for v in gene_drugs.values() for d in v}))

# match TableS13 drug name -> pheno drug key (uppercase/prefix)
pkeys=list(pheno.keys())
def match_drug(dn):
    u=dn.upper().strip()
    for k in pkeys:
        if k==u or k.startswith(u) or k.split()[0]==u: return k
    # token
    for k in pkeys:
        if u in k: return k
    return None

# invert: drug -> responsible genes
drug_genes={}
for g,ds in gene_drugs.items():
    for dn in ds:
        pk=match_drug(dn)
        if pk: drug_genes.setdefault(pk,set()).add(g)

def pheno_label(drug,si):
    v=pheno[drug].get(str(si))
    if not v: return None
    pc,fc,p=v
    return int(pc>=thr[drug] and p<0.05 and fc<0)

rowsout=[]
pooled_x=[]; pooled_y=[]
for drug,genes in sorted(drug_genes.items()):
    y=[]; x=[]
    for si in mapped_si:
        lab=pheno_label(drug,si)
        if lab is None: continue
        b=max(bit[g].get(str(si),0.0) for g in genes)
        y.append(lab); x.append(b)
    y=np.array(y); x=np.array(x)
    if y.sum()<2 or (len(y)-y.sum())<2: 
        continue
    auc=roc_auc_score(y,x)
    rowsout.append({"drug":drug,"genes":sorted(genes),"n_strains":int(len(y)),
                    "n_metabolizing":int(y.sum()),"AUROC":round(float(auc),3)})
    pooled_x+=list(x); pooled_y+=list(y)
rowsout.sort(key=lambda r:-r["AUROC"])
aucs=[r["AUROC"] for r in rowsout]
print(f"\ndrugs testable (>=2 pos & >=2 neg strains, gene mapped): {len(rowsout)}")
print(f"per-drug AUROC: median={np.median(aucs):.3f}  mean={np.mean(aucs):.3f}  >0.7: {sum(a>0.7 for a in aucs)}/{len(aucs)}  >0.5: {sum(a>0.5 for a in aucs)}/{len(aucs)}")
px,py=np.array(pooled_x),np.array(pooled_y)
print(f"POOLED gene-bitscore vs metabolism: AUROC={roc_auc_score(py,px):.3f}  (n={len(py)} drug-strain pairs, {py.sum()} positive)")
print("\nTop drugs (gene homolog predicts metabolizing strains):")
for r in rowsout[:12]:
    print(f"  {r['drug'][:28]:28s} AUROC={r['AUROC']:.2f}  n={r['n_strains']} met={r['n_metabolizing']}  genes={','.join(r['genes'][:3])}")
print("\nWorst drugs:")
for r in rowsout[-5:]:
    print(f"  {r['drug'][:28]:28s} AUROC={r['AUROC']:.2f}  n={r['n_strains']} met={r['n_metabolizing']}  genes={','.join(r['genes'][:3])}")
json.dump({"per_drug":rowsout,"pooled_auroc":float(roc_auc_score(py,px)),
           "median_auroc":float(np.median(aucs)),"n_drugs":len(rowsout)},
          open(f"{DD}/results/gene_pred.json","w"),indent=1)
np.savez(f"{DD}/results/gene_pred_arrays.npz",px=px,py=py,aucs=np.array(aucs))
