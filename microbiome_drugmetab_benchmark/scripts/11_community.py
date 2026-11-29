import csv, json, numpy as np, warnings
warnings.filterwarnings("ignore")
from scipy.stats import spearmanr
S="/tmp/claude-0/-home-user-ClaudeCode/c81fcc41-5259-555f-8ab0-723534301ee1/scratchpad"
B=f"{S}/zimmdata/ex/Data_drug_bacteria_gene_mapping"
DD="/home/user/ClaudeCode/microbiome_drugmetab_benchmark"

# drug -> responsible genes (TableS13 parent columns)
rows=list(csv.reader(open(f"{B}/Input/TableS13_gene_drug_matrix.csv"),delimiter=';'))
dr,lab=rows[0],rows[1]
pcol={j:dr[j].strip() for j,l in enumerate(lab) if l.strip()=="Parent drug" and dr[j].strip()}
gene_drugs={r[0].strip():[nm for j,nm in pcol.items() if j<len(r) and r[j].strip()=="1"] for r in rows[2:] if r and r[0].strip()}
def genes_for(pref):
    return [g for g,ds in gene_drugs.items() if any(d.upper().replace(" ","").startswith(pref) for d in ds)]

cdrugs={"FAMCICLOVIR":("Slope_FAMCICLOVIR","FAMCICLO"),
        "DILTIAZEM":("Slope_DILTIAZEM","DILTIAZEM"),
        "NORETHINDRONE ACETATE":("Slope_NORETHINDRONEACETATE","NORETHINDRONEACETATE")}

def load(path,delim=';',key0=True):
    r=list(csv.reader(open(path,encoding="latin-1"),delimiter=delim))
    cols=[c.strip() for c in r[0][1:]]
    d={}
    for row in r[1:]:
        if not row or not row[0].strip(): continue
        d[row[0].strip()]={c:row[i+1].strip() for i,c in enumerate(cols) if i+1<len(row)}
    return cols,d
_,s16=load(f"{B}/Output/TableS16_community_drug_metabolism.csv")
c18,s18=load(f"{B}/Input/TableS18_community_ShortBRED_proteins.csv")   # key=gene
c17,s17=load(f"{B}/Input/TableS17_community_OTUs.csv")                 # key=taxon
# transpose s18/s17 to gene->{comm:val}
def tofloat(x):
    try: return float(x)
    except: return np.nan
gene_ab={g:{c:tofloat(v) for c,v in row.items()} for g,row in s18.items()}
tax={t:{c:tofloat(v) for c,v in row.items()} for t,row in s17.items()}

def loo_spearman(x,y):
    # leave-one-out predicted (linear) vs actual, Spearman
    n=len(y); pred=np.zeros(n)
    for i in range(n):
        m=np.ones(n,bool); m[i]=False
        a,b=np.polyfit(x[m],y[m],1)
        pred[i]=a*x[i]+b
    return spearmanr(pred,y).correlation

res={}
for dn,(scol,pref) in cdrugs.items():
    gs=[g for g in genes_for(pref) if g in gene_ab]
    comms=[c for c in c18 if c in c17 and c in s16]
    # metabolism slope y
    y=np.array([tofloat(s16[c].get(scol)) for c in comms])
    keep=~np.isnan(y)
    comms=[c for c,k in zip(comms,keep) if k]; y=y[keep]
    if len(comms)<8 or not gs: print(f"{dn}: skip n={len(comms)} gs={gs}"); continue
    gA=np.array([np.nansum([gene_ab[g].get(c,0.0) for g in gs]) for c in comms])
    rG=spearmanr(gA,y).correlation; pG=spearmanr(gA,y).pvalue
    looG=loo_spearman(gA,y)
    # taxonomy: Bacteroides genus (principled) + best taxon (optimistic)
    def taxvec(substr,exact=False):
        for t,tv in tax.items():
            if (t==substr) if exact else (substr in t and "s__" not in t and t.endswith(substr.split("__")[-1])):
                return np.array([tv.get(c,np.nan) for c in comms])
        return None
    # genus Bacteroides: find row ending with g__Bacteroides
    bact=None
    for t,tv in tax.items():
        if t.endswith("g__Bacteroides"):
            bact=np.array([tv.get(c,np.nan) for c in comms]); break
    rB=spearmanr(bact,y,nan_policy='omit').correlation if bact is not None else None
    best=(0.0,None)
    for t,tv in tax.items():
        if not any(k in t for k in ["p__","g__","s__"]): continue
        x=np.array([tv.get(c,np.nan) for c in comms])
        if np.sum(~np.isnan(x))<len(comms)*0.8 or np.nanstd(x)==0: continue
        r=spearmanr(x,y,nan_policy='omit').correlation
        if r is not None and not np.isnan(r) and abs(r)>abs(best[0]): best=(r,t)
    res[dn]={"n":len(comms),"genes":gs,"rho_gene":round(float(rG),3),"p_gene":float(pG),
             "loo_gene":round(float(looG),3),"rho_Bacteroides":round(float(rB),3) if rB==rB else None,
             "best_taxon":best[1],"rho_best_taxon":round(float(best[0]),3)}
    print(f"{dn:22s} n={len(comms)} genes={gs}")
    print(f"   gene Σ  ρ={rG:+.3f} (p={pG:.1e})  LOO ρ={looG:+.3f}  | Bacteroides ρ={rB:+.3f}  | best taxon ρ={best[0]:+.3f} [{str(best[1]).split('|')[-1]}]")
json.dump(res,open(f"{DD}/results/community.json","w"),indent=1)
np.savez(f"{DD}/results/community_arrays.npz",
         **{f"{dn}|y":np.array([tofloat(s16[c].get(cdrugs[dn][0])) for c in [cc for cc in c18 if cc in c17 and cc in s16]]) for dn in res},
         **{f"{dn}|g":np.array([np.nansum([gene_ab[g].get(c,0.0) for g in res[dn]['genes']]) for c in [cc for cc in c18 if cc in c17 and cc in s16]]) for dn in res})
print("saved community.json")
