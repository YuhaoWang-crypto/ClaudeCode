import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
DD="/home/user/ClaudeCode/microbiome_drugmetab_benchmark"
gp=json.load(open(f"{DD}/results/gene_pred.json")); per=gp["per_drug"]
sp=json.load(open(f"{DD}/results/specificity.json"))
gsb=json.load(open(f"{DD}/data/gene_strain_blast.json")); pheno=json.load(open(f"{DD}/data/pheno.json")); thr=gsb["thr"]; bit=gsb["gene_strain_bit"]
mapped=sorted(set(int(si) for g in bit for si in bit[g]))
def lab(drug,si):
    v=pheno[drug].get(str(si))
    if not v: return None
    pc,fc,p=v; return int(pc>=thr[drug] and p<0.05 and fc<0)

fig,axes=plt.subplots(1,3,figsize=(17,5.4),gridspec_kw={"width_ratios":[1.25,0.8,0.9]})
# A: per-drug AUROC sorted
ax=axes[0]
per2=sorted(per,key=lambda r:r["AUROC"])
names=[r["drug"].title()[:22] for r in per2]; au=[r["AUROC"] for r in per2]
cols=["#2e7d4f" if a>=0.7 else ("#e0a53f" if a>=0.6 else "#c0504d") for a in au]
ax.barh(range(len(au)),au,color=cols)
ax.axvline(0.5,ls="--",c="#888",lw=1); ax.axvline(gp["median_auroc"],ls="-",c="#2e7d4f",lw=1)
ax.text(gp["median_auroc"]+0.005,0.3,f"median {gp['median_auroc']:.2f}",color="#2e7d4f",fontsize=8.5,rotation=90,va="bottom")
ax.set_yticks(range(len(au))); ax.set_yticklabels(names,fontsize=8)
ax.set_xlabel("AUROC: gene-homolog BLAST score → which strains metabolize",fontsize=9.5)
ax.set_xlim(0.45,1.0); ax.set_title("A. Does the identified gene predict the\nmetabolizing strains? (per drug, 64 strains)",fontsize=10.5,loc="left")
# B: specificity paired
ax=axes[1]
t=np.array(sp["true"]); r=np.array(sp["rand"])
for i in range(len(t)): ax.plot([0,1],[t[i],r[i]],"-",color="#bbb",lw=0.7,zorder=1)
ax.scatter(np.zeros(len(t)),t,color="#2e7d4f",s=28,zorder=3,label="identified gene")
ax.scatter(np.ones(len(r)),r,color="#9e9e9e",s=28,zorder=3,label="random metab. gene")
ax.plot([0,1],[np.median(t),np.median(r)],"o-",color="#111",lw=2,ms=9,zorder=4)
ax.set_xticks([0,1]); ax.set_xticklabels(["identified\ngene","random\ngene"],fontsize=9.5)
ax.axhline(0.5,ls="--",c="#888",lw=1)
ax.set_ylabel("per-drug AUROC",fontsize=10)
ax.set_title(f"B. Specificity control\ntrue {np.median(t):.2f} vs random {np.median(r):.2f}\n(17/17, Wilcoxon p={sp['wilcoxon_p']:.0e})",fontsize=10,loc="left")
ax.set_ylim(0.4,1.0)
# C: exemplar — Famciclovir bitscore in metabolizing vs not
ax=axes[2]
ex=[d for d in per if d["drug"]=="FAMCICLOVIR"]
ex=ex[0] if ex else per2[-1]
drug=ex["drug"]; genes=ex["genes"]
met=[];non=[]
for si in mapped:
    l=lab(drug,si)
    if l is None: continue
    b=max(bit[g].get(str(si),0.0) for g in genes)
    (met if l==1 else non).append(b)
bp=ax.boxplot([non,met],
              tick_labels=[f"not\nmetabolized\n(n={len(non)})",f"metabolized\n(n={len(met)})"],patch_artist=True,widths=0.6,showfliers=False)
for patch,c in zip(bp['boxes'],["#c0504d","#2e7d4f"]): patch.set_facecolor(c); patch.set_alpha(0.5)
for i,(d,c) in enumerate(zip([non,met],["#c0504d","#2e7d4f"])):
    ax.scatter(np.random.default_rng(1).normal(i+1,0.07,len(d)),d,color=c,s=16,zorder=3)
ax.set_ylabel("best BLAST bitscore to metabolizing gene",fontsize=9.5)
ax.set_title(f"C. Example: {drug.title()} (AUROC {ex['AUROC']:.2f})\ngene={','.join(genes[:2])}",fontsize=10,loc="left")
plt.tight_layout(); plt.savefig(f"{DD}/results/fig2_gene_pred.png",dpi=130,bbox_inches="tight")
print("saved",f"{DD}/results/fig2_gene_pred.png")
