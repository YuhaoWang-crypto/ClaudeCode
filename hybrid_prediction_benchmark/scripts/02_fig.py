import csv, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
DD="/home/user/ClaudeCode/hybrid_prediction_benchmark"
rows=list(csv.DictReader(open(f"{DD}/results/hybrid_acc.csv")))
def get(tr,sc,mo): 
    for r in rows:
        if r["trait"]==tr and r["scheme"]==sc and r["model"]==mo: return float(r["acc"]),float(r["sd"])
    return None,None
schemes=["T0","T1","T2"]; sclab={"T0":"T0\nboth parents\ntested","T1":"T1\none parent\nuntested","T2":"T2\nboth parents\nuntested"}
fig,axes=plt.subplots(1,2,figsize=(14,5.6),gridspec_kw={"width_ratios":[1.1,1]})
# A: accuracy decline by scheme, A model, GY vs GM
ax=axes[0]; x=np.arange(3); w=0.36
for off,tr,c in [(-w/2,"GY","#c0592c"),(w/2,"GM","#2e7d4f")]:
    a=[get(tr,s,"A")[0] for s in schemes]; sd=[get(tr,s,"A")[1] for s in schemes]
    ax.bar(x+off,a,w,yerr=sd,capsize=3,label={"GY":"GY (grain yield)","GM":"GM (dry matter)"}[tr],color=c)
    for xi,v in zip(x+off,a): ax.text(xi,v+0.02,f"{v:.2f}",ha="center",fontsize=9)
ax.set_xticks(x); ax.set_xticklabels([sclab[s] for s in schemes],fontsize=9)
ax.set_ylabel("Hybrid prediction accuracy  r(pred, observed)",fontsize=10.5)
ax.set_ylim(0,1.0); ax.legend(fontsize=10,loc="upper right")
ax.set_title("A. Predicting untested maize hybrids from parental genotypes\n(Technow 2014: 123 Dent × 86 Flint, 1254 hybrids)",fontsize=11,loc="left")
ax.axhline(0.5,ls=":",c="#999",lw=1)
# B: dominance (heterosis) increment A -> A+D
ax=axes[1]
labels=[]; dA=[]; dAD=[]
for tr in ["GY","GM"]:
    for s in schemes:
        labels.append(f"{tr}\n{s}"); dA.append(get(tr,s,"A")[0]); dAD.append(get(tr,s,"A+D")[0])
x=np.arange(len(labels)); w=0.38
ax.bar(x-w/2,dA,w,label="additive only (GCA)",color="#9db4c0")
ax.bar(x+w/2,dAD,w,label="additive + dominance (GCA+SCA)",color="#8e6fb0")
ax.set_xticks(x); ax.set_xticklabels(labels,fontsize=8.5)
ax.set_ylabel("accuracy",fontsize=10.5); ax.set_ylim(0,1.0)
ax.set_title("B. Does modeling dominance (heterosis) help?\nSmall gain in T0/T1, none in T2",fontsize=11,loc="left")
ax.legend(fontsize=9,loc="upper right")
for xi,va,vd in zip(x,dA,dAD):
    d=vd-va; ax.text(xi,max(va,vd)+0.02,f"{d:+.02f}",ha="center",fontsize=7.5,color="#60497a")
plt.tight_layout(); plt.savefig(f"{DD}/results/fig1_hybrid.png",dpi=135,bbox_inches="tight")
print("saved",f"{DD}/results/fig1_hybrid.png")
