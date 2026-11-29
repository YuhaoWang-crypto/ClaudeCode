import csv, json, numpy as np, warnings, matplotlib
warnings.filterwarnings("ignore"); matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
S="/tmp/claude-0/-home-user-ClaudeCode/c81fcc41-5259-555f-8ab0-723534301ee1/scratchpad"
B=f"{S}/zimmdata/ex/Data_drug_bacteria_gene_mapping"
DD="/home/user/ClaudeCode/microbiome_drugmetab_benchmark"
res=json.load(open(f"{DD}/results/community.json"))
A=np.load(f"{DD}/results/community_arrays.npz")
# rebuild taxonomy matrix for permutation null of best-taxon
def load(path):
    r=list(csv.reader(open(path,encoding="latin-1"),delimiter=';'))
    cols=[c.strip() for c in r[0][1:]]; d={}
    for row in r[1:]:
        if row and row[0].strip():
            d[row[0].strip()]={c:row[i+1].strip() for i,c in enumerate(cols) if i+1<len(row)}
    return cols,d
c17,s17=load(f"{B}/Input/TableS17_community_OTUs.csv")
c18,_=load(f"{B}/Input/TableS18_community_ShortBRED_proteins.csv")
_,s16=load(f"{B}/Output/TableS16_community_drug_metabolism.csv")
comms=[c for c in c18 if c in c17 and c in s16]
def tf(x):
    try:return float(x)
    except:return np.nan
TAX=[]  # list of (name, vec over comms)
for t,row in s17.items():
    if not any(k in t for k in ["p__","g__","s__"]): continue
    x=np.array([tf(row.get(c,"nan")) for c in comms])
    if np.sum(~np.isnan(x))>=len(comms)*0.8 and np.nanstd(x)>0: TAX.append((t,x))
print(f"taxa in null scan: {len(TAX)}, communities: {len(comms)}")

cdrugs={"FAMCICLOVIR":"Slope_FAMCICLOVIR","DILTIAZEM":"Slope_DILTIAZEM","NORETHINDRONE ACETATE":"Slope_NORETHINDRONEACETATE"}
rng=np.random.default_rng(0)
for dn,scol in cdrugs.items():
    if dn not in res: continue
    y=np.array([tf(s16[c].get(scol,"nan")) for c in comms]); keep=~np.isnan(y)
    yv=y[keep]; idx=np.where(keep)[0]
    # permutation null: max|rho| over all taxa for shuffled y
    nullmax=[]
    for _ in range(500):
        yp=rng.permutation(yv)
        m=max(abs(spearmanr(x[idx],yp,nan_policy='omit').correlation) for _,x in TAX)
        nullmax.append(m)
    res[dn]["best_taxon_null_mean"]=round(float(np.mean(nullmax)),3)
    res[dn]["best_taxon_null_p95"]=round(float(np.percentile(nullmax,95)),3)
    print(f"{dn:20s} best-taxon ρ={res[dn]['rho_best_taxon']:+.3f} | permutation null max|ρ|: mean={np.mean(nullmax):.3f} p95={np.percentile(nullmax,95):.3f}")
json.dump(res,open(f"{DD}/results/community.json","w"),indent=1)

# ---- figure ----
fig,axes=plt.subplots(1,2,figsize=(14.5,5.6),gridspec_kw={"width_ratios":[1.15,1]})
ax=axes[0]
colors={"FAMCICLOVIR":"#2e7d4f","DILTIAZEM":"#b0592c","NORETHINDRONE ACETATE":"#3f6ea5"}
for dn in res:
    y=A[f"{dn}|y"]; g=A[f"{dn}|g"]
    m=~np.isnan(y)
    gg=g[m]; yy=y[m]
    gg=(gg-gg.min())/(gg.max()-gg.min()+1e-9)
    ax.scatter(gg,yy,color=colors[dn],s=28,alpha=0.8,label=f"{dn.title()} (ρ={res[dn]['rho_gene']:+.2f}{'*' if res[dn]['p_gene']<0.05 else ''})")
    a,b=np.polyfit(gg,yy,1); xs=np.linspace(0,1,10); ax.plot(xs,a*xs+b,color=colors[dn],lw=1.3,alpha=0.7)
ax.set_xlabel("responsible metabolizing-gene abundance (ShortBRED, scaled)",fontsize=10)
ax.set_ylabel("community drug-metabolism rate (slope)",fontsize=10)
ax.set_title("A. Does the gut-gene abundance predict metabolism\nin 28 real fecal communities?",fontsize=11,loc="left")
ax.legend(fontsize=8.5,loc="upper left")
ax=axes[1]
drugs=list(res.keys()); x=np.arange(len(drugs)); w=0.2
gene=[res[d]["rho_gene"] for d in drugs]
bact=[res[d]["rho_Bacteroides"] for d in drugs]
btax=[res[d]["rho_best_taxon"] for d in drugs]
null=[res[d]["best_taxon_null_p95"] for d in drugs]
ax.bar(x-1.5*w,gene,w,label="responsible gene (prespecified)",color="#2e7d4f")
ax.bar(x-0.5*w,bact,w,label="Bacteroides genus",color="#7fa8c9")
ax.bar(x+0.5*w,btax,w,label="best of 700+ taxa (cherry-picked)",color="#c9b27f")
ax.bar(x+1.5*w,null,w,label="best-taxon chance ceiling (perm p95)",color="#d9d9d9",hatch="//")
ax.axhline(0,c="#333",lw=0.8)
ax.set_xticks(x); ax.set_xticklabels([d.title().replace(" ","\n") for d in drugs],fontsize=8.5)
ax.set_ylabel("Spearman ρ with community metabolism",fontsize=10)
ax.set_title("B. Gene vs taxonomy (best-taxon is inflated by\nscanning 700+ taxa at n=28)",fontsize=11,loc="left")
ax.legend(fontsize=7.8,loc="upper right"); ax.set_ylim(-0.05,0.95)
plt.tight_layout(); plt.savefig(f"{DD}/results/fig4_community.png",dpi=130,bbox_inches="tight")
print("saved",f"{DD}/results/fig4_community.png")
