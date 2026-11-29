import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
DD="/home/user/ClaudeCode/microbiome_drugmetab_benchmark"
m=json.load(open(f"{DD}/results/model_auc.json")); prev=m["prevalence"]
se=json.load(open(f"{DD}/results/sharpen_enrich.json"))
d=np.load(f"{DD}/results/arrays.npz",allow_pickle=True); nmet=d["nmet"]

fig,axes=plt.subplots(1,3,figsize=(17,5.2),gridspec_kw={"width_ratios":[1,1,1.15]})
# A: feature-set AUROC (Task A) + sharpened
ax=axes[0]
order=["Physchem(10)","FunctionalGroups(85)","Morgan FP(1024)","Phys+FG","Phys+FG+FP"]
au=[m["results"][k]["AUROC"] for k in order]; sd=[m["results"][k]["AUROC_sd"] for k in order]
labels=[k.replace("(","\n(") for k in order]+["SHARPENED\n(n≥10 vs 0)"]
vals=au+[0.790]; sds=sd+[0.016]
cols=["#b8c4b0"]*5+["#2f6b4f"]
bars=ax.bar(range(6),vals,yerr=sds,color=cols,capsize=3)
ax.axhline(0.5,ls="--",c="#888",lw=1); ax.text(5.4,0.51,"random 0.5",fontsize=8,ha="right",color="#666")
ax.set_xticks(range(6)); ax.set_xticklabels(labels,fontsize=7.5,rotation=20,ha="right")
ax.set_ylabel("Held-out CV AUROC",fontsize=11); ax.set_ylim(0.45,0.85)
ax.set_title("A. Can 2D structure predict microbiome metabolism?",fontsize=11,loc="left")
for i,v in enumerate(vals): ax.text(i,v+sds[i]+0.006,f"{v:.2f}",ha="center",fontsize=8.5)
# B: distribution of #metabolizing strains
ax=axes[1]
ax.hist(nmet,bins=np.arange(0,78,3),color="#7fa8c9",edgecolor="white")
ax.axvline(nmet.mean(),color="#c0392b",ls="--",lw=1.5); ax.text(nmet.mean()+2,ax.get_ylim()[1]*0.8,f"mean={nmet.mean():.0f}",color="#c0392b",fontsize=9)
ax.set_xlabel("# gut-bacterial strains metabolizing the drug",fontsize=10)
ax.set_ylabel("# drugs",fontsize=11)
ax.set_title("B. Metabolism breadth (271 drugs × 76 strains)",fontsize=11,loc="left")
ax.text(0.97,0.55,f"{(nmet==0).sum()} drugs\nuntouched",transform=ax.transAxes,ha="right",fontsize=9,color="#555")
# C: reactive-group enrichment
ax=axes[2]
enr=sorted(se["enrichment"],key=lambda e:e["avg_strains"],reverse=True)
g=[e["group"] for e in enr]; av=[e["avg_strains"] for e in enr]; nd=[e["n"] for e in enr]
y=np.arange(len(g))
colors=["#8e44ad" if e["avg_strains"]>30 else ("#e67e22" if e["avg_strains"]>15 else "#95a5a6") for e in enr]
ax.barh(y,av,color=colors)
ax.axvline(nmet.mean(),color="#c0392b",ls="--",lw=1.5)
ax.text(nmet.mean()+0.5,0.9,f"population mean {nmet.mean():.0f}",color="#c0392b",fontsize=8)
ax.set_yticks(y); ax.set_yticklabels(g,fontsize=9); ax.invert_yaxis()
ax.set_xlabel("avg # strains metabolizing drugs WITH this group",fontsize=9.5)
ax.set_title("C. Paper's reactive groups: real but rare",fontsize=11,loc="left")
for i,e in enumerate(enr):
    ax.text(av[i]+0.6,i,f"n={e['n']}, {e['pct_met']*100:.0f}% met",va="center",fontsize=7.8,color="#333")
plt.tight_layout(); plt.savefig(f"{DD}/results/fig1_drugmetab.png",dpi=130,bbox_inches="tight")
print("saved",f"{DD}/results/fig1_drugmetab.png")
