import csv, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
DD="/home/user/ClaudeCode/rice_heterosis_benchmark"
rows=list(csv.DictReader(open(f"{DD}/results/rice_acc.csv")))
def g(tr,tg,mo):
    for r in rows:
        if r["trait"]==tr and r["target"]==tg and r["model"]==mo: return float(r["acc"]),float(r["sd"])
    return np.nan,np.nan
traits=["GWP","SPP","KGW"]; tlab={"GWP":"GWP\n(yield)","SPP":"SPP\n(spikelets)","KGW":"KGW\n(grain wt)"}
fig,axes=plt.subplots(1,2,figsize=(14,5.6),gridspec_kw={"width_ratios":[1,1.05]})
# A: F1 vs MPH (additive+dom model), by trait
ax=axes[0]; x=np.arange(3); w=0.36
f1=[g(t,"F1","A+D")[0] for t in traits]; mph=[g(t,"MPH","A+D")[0] for t in traits]
f1s=[g(t,"F1","A+D")[1] for t in traits]; mphs=[g(t,"MPH","A+D")[1] for t in traits]
ax.bar(x-w/2,f1,w,yerr=f1s,capsize=3,label="F1 performance",color="#2e7d4f")
ax.bar(x+w/2,mph,w,yerr=mphs,capsize=3,label="mid-parent heterosis (MPH)",color="#b0592c")
for xi,v in zip(x-w/2,f1): ax.text(xi,v+0.02,f"{v:.2f}",ha="center",fontsize=8.5)
for xi,v in zip(x+w/2,mph): ax.text(xi,v+0.02,f"{v:.2f}",ha="center",fontsize=8.5)
ax.set_xticks(x); ax.set_xticklabels([tlab[t] for t in traits],fontsize=9.5)
ax.set_ylabel("prediction accuracy  r(pred, obs)",fontsize=10.5); ax.set_ylim(0,0.85)
ax.axhline(0,c="#333",lw=0.8); ax.legend(fontsize=9.5,loc="upper right")
ax.set_title("A. F1 performance is predictable; heterosis itself is much harder\n(rice, 390 hybrids × 2 testers, hold out whole varieties)",fontsize=10.5,loc="left")
# B: dominance contribution A vs A+D
ax=axes[1]
cats=[(t,tg) for t in traits for tg in ["F1","MPH"]]
labels=[f"{t}\n{tg}" for t,tg in cats]
aA=[g(t,tg,"A")[0] for t,tg in cats]; aAD=[g(t,tg,"A+D")[0] for t,tg in cats]
x=np.arange(len(cats)); w=0.38
ax.bar(x-w/2,aA,w,label="additive only",color="#9db4c0")
ax.bar(x+w/2,aAD,w,label="additive + dominance",color="#8e6fb0")
ax.set_xticks(x); ax.set_xticklabels(labels,fontsize=8)
ax.set_ylabel("accuracy",fontsize=10.5); ax.set_ylim(0,0.85)
ax.legend(fontsize=9,loc="upper right")
for xi,va,vd in zip(x,aA,aAD):
    d=vd-va; c="#1a7a3a" if d>0.02 else ("#b02a2a" if d<-0.02 else "#777")
    ax.text(xi,max(va,vd)+0.02,f"{d:+.02f}",ha="center",fontsize=8,color=c,weight="bold" if abs(d)>0.05 else "normal")
# highlight GWP MPH
gi=[i for i,(t,tg) in enumerate(cats) if t=="GWP" and tg=="MPH"][0]
ax.annotate("dominance boosts\nYIELD heterosis\n(rice ≠ maize)",(gi,aAD[gi]),(gi-0.3,0.6),
            fontsize=8.5,ha="center",color="#60497a",arrowprops=dict(arrowstyle="->",color="#60497a"))
ax.set_title("B. Does dominance help? Only for YIELD heterosis\n(maize: GCA≫SCA; rice yield MPH: nonadditive matters)",fontsize=10.5,loc="left")
plt.tight_layout(); plt.savefig(f"{DD}/results/fig1_rice_heterosis.png",dpi=135,bbox_inches="tight")
print("saved")
