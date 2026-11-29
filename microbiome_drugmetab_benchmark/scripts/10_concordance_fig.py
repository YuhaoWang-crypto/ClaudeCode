import csv, json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import fisher_exact
S="/tmp/claude-0/-home-user-ClaudeCode/c81fcc41-5259-555f-8ab0-723534301ee1/scratchpad"
B=f"{S}/zimmdata/ex/Data_drug_bacteria_gene_mapping"
DD="/home/user/ClaudeCode/microbiome_drugmetab_benchmark"
def num(x):
    try:return float(x)
    except:return None
rows=list(csv.DictReader(open(f"{B}/Output/TableS5_drug_metabolite_candidates_filtering.csv"),delimiter=';'))
good=[r for r in rows if r.get("GoodFilter")=="1" and r.get("DrugConsumedFlag")=="1"]
D=np.load(f"{DD}/results/arrays.npz",allow_pickle=True)
FG=D["FG"]; fg_cols=list(D["fg_cols"]); drugs=list(D["drugs"])
fgidx={c:i for i,c in enumerate(fg_cols)}
drug2fg={d:FG[i] for i,d in enumerate(drugs)}

RX={ "reduction (+2H)":2.0157,"dehydrogenation (−2H)":-2.0157,
 "hydroxylation (+O)":15.9949,"−O":-15.9949,"+H2O":18.0106,"−H2O":-18.0106,
 "deacetylation (−C2H2O)":-42.0106,"acetylation (+C2H2O)":42.0106,
 "demethylation (−CH2)":-14.0157,"methylation (+CH2)":14.0157,
 "decarboxylation (−CO2)":-43.9898,"+4H":4.0313,"−CO":-27.9949,
 "deglyc pentose (−C5H8O4)":-132.0423,"deglucuronidation":-176.0321,"desulfation (−SO3)":-79.9568}
tol=0.02
deltas=np.array([num(r["DrugMassDeltaSmoothed"]) for r in good])
rxn_of=[]; 
for d in deltas:
    best=None;bd=tol
    for nm,m in RX.items():
        if abs(d-m)<bd: bd=abs(d-m);best=nm
    rxn_of.append(best)
nz=[(d,r,g["ParentDrug"]) for d,r,g in zip(deltas,rxn_of,good) if abs(d)>0.5]  # drop unchanged-drug peak
matched=sum(1 for d,r,_ in nz if r)
# enrichment null: reaction windows coverage over the |delta|<300 axis
axis=600.0; cover=len(RX)*2*tol/axis
print(f"metabolite features (GoodFilter&consumed, |Δm|>0.5): {len(nz)}")
print(f"matched a biotransformation: {matched} ({100*matched/len(nz):.0f}%)  vs random coverage ~{100*cover:.1f}%  -> {matched/len(nz)/cover:.0f}x enrichment")

# ---- functional-group concordance ----
def drugs_with_rxn(target):
    return set(drug for d,r,drug in nz if r==target)
def fg_has(drug,cols):
    v=drug2fg.get(drug)
    if v is None: return None
    return int(any(v[fgidx[c]]>0 for c in cols if c in fgidx))
tests=[("deacetylation (−C2H2O)",["Number_of_esters"],"ester"),
       ("reduction (+2H)",["Number_of_azo_groups","Number_of_nitro_groups","Number_of_ketones"],"azo/nitro/ketone"),
       ("demethylation (−CH2)",["Number_of_methoxy_groups__OCH3"],"methoxy"),
       ("−O",["Number_of_phenols","Number_of_aromatic_hydroxyl_groups"],"phenol/Ar-OH")]
allmet=set(drug for _,_,drug in nz)
conc=[]
print("\nFunctional-group concordance (parent drug has the matching group?):")
for rxn,cols,lab in tests:
    dr=drugs_with_rxn(rxn)
    dr=[d for d in dr if drug2fg.get(d) is not None]
    bg=[d for d in allmet if d not in set(dr) and drug2fg.get(d) is not None]
    a=sum(fg_has(d,cols) for d in dr); b=len(dr)-a
    c=sum(fg_has(d,cols) for d in bg); e=len(bg)-c
    if len(dr)==0: continue
    orr,pv=fisher_exact([[a,b],[c,e]])
    print(f"  {rxn:22s}->{lab:16s}  with-group {a}/{len(dr)}={100*a/len(dr):.0f}%   other metabolized {c}/{len(bg)}={100*c/max(len(bg),1):.0f}%   OR={orr:.2f} p={pv:.1e}")
    conc.append({"rxn":rxn,"fg":lab,"n":len(dr),"pct_in":a/len(dr),"pct_bg":c/max(len(bg),1),"OR":float(orr) if orr!=float('inf') else 999,"p":float(pv)})

json.dump({"n_features":len(nz),"matched":matched,"match_pct":matched/len(nz),
           "fold_enrichment":matched/len(nz)/cover,"concordance":conc},
          open(f"{DD}/results/metab_concordance.json","w"),indent=1)

# ---- figure ----
fig,axes=plt.subplots(1,2,figsize=(15,5.6),gridspec_kw={"width_ratios":[1.4,1]})
ax=axes[0]
dd=deltas[(np.abs(deltas)<60)&(np.abs(deltas)>0.5)]
ax.hist(dd,bins=np.arange(-60,60,1),color="#6b8cae",edgecolor="none")
lab_rx=[(-42,"−42 deacetyl",1.0),(-18,"−H2O",0.78),(-16,"−O",0.60),(-14,"−CH2 demethyl",0.88),
        (-2,"−2H",1.0),(2,"+2H reduction",0.90),(14,"+CH2 methyl",0.70),(16,"+O hydroxyl",1.0),
        (18,"+H2O hydrolysis",0.80),(42,"+42 acetyl",0.72)]
ymax=ax.get_ylim()[1]; ax.set_ylim(0,ymax*1.18)
for m,t,h in lab_rx:
    ax.axvline(m,color="#c0392b",lw=0.6,ls=":",alpha=0.55)
    ax.annotate(t,(m,ymax*h),(m,ymax*1.02+ (ymax*0.1 if m%4==0 else 0)),fontsize=7,ha="center",color="#902",
                arrowprops=dict(arrowstyle="-",color="#c0392b",lw=0.4))
ax.set_xlabel("metabolite mass shift Δm vs parent drug (Da)",fontsize=11)
ax.set_ylabel("# metabolite features",fontsize=11)
ax.set_title("A. Drug→metabolite mass shifts cluster at known biotransformations\n(gut-bacterial MS, 854 quality features, |Δm|<60)",fontsize=11,loc="left")
ax=axes[1]
labs=[c["rxn"].split(" (")[0]+"\n→"+c["fg"] for c in conc]
pin=[c["pct_in"]*100 for c in conc]; pbg=[c["pct_bg"]*100 for c in conc]
x=np.arange(len(conc)); w=0.38
ax.bar(x-w/2,pin,w,label="drugs showing this reaction",color="#2e7d4f")
ax.bar(x+w/2,pbg,w,label="other metabolized drugs",color="#b9b9b9")
ax.set_xticks(x); ax.set_xticklabels(labs,fontsize=8)
ax.set_ylabel("% parent drugs carrying the matching group",fontsize=10)
ax.set_title("B. Mass-shift chemistry matches parent drug's\nfunctional group (concordance)",fontsize=11,loc="left")
ax.legend(fontsize=8,loc="upper right")
for i,c in enumerate(conc):
    star="*" if c["p"]<0.05 else ""
    ax.text(i,max(pin[i],pbg[i])+3,f"OR={c['OR']:.1f}{star}",ha="center",fontsize=8)
ax.set_ylim(0,105)
plt.tight_layout(); plt.savefig(f"{DD}/results/fig3_metab_delta.png",dpi=130,bbox_inches="tight")
print("\nsaved",f"{DD}/results/fig3_metab_delta.png")
