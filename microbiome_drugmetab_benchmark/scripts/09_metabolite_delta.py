import csv, json, numpy as np
S="/tmp/claude-0/-home-user-ClaudeCode/c81fcc41-5259-555f-8ab0-723534301ee1/scratchpad"
B=f"{S}/zimmdata/ex/Data_drug_bacteria_gene_mapping"
DD="/home/user/ClaudeCode/microbiome_drugmetab_benchmark"
rows=list(csv.DictReader(open(f"{B}/Output/TableS5_drug_metabolite_candidates_filtering.csv"),delimiter=';'))
def num(x):
    try: return float(x)
    except: return None
# analysis set: quality metabolites co-occurring with drug consumption
good=[r for r in rows if r.get("GoodFilter")=="1" and r.get("DrugConsumedFlag")=="1"]
deltas=np.array([num(r["DrugMassDeltaSmoothed"]) for r in good if num(r["DrugMassDeltaSmoothed"]) is not None])
print(f"GoodFilter & DrugConsumed metabolite features: {len(good)}   with numeric delta: {len(deltas)}")
print(f"delta range: {deltas.min():.1f} .. {deltas.max():.1f}")

# biotransformation library (neutral monoisotopic mass shifts, Da)
RX={
 "reduction (+2H)":2.0157,"oxidation/dehydrogenation (-2H)":-2.0157,
 "+H2O (hydration/hydrolysis add)":18.0106,"-H2O (dehydration)":-18.0106,
 "deacetylation (-C2H2O)":-42.0106,"acetylation (+C2H2O)":42.0106,
 "demethylation (-CH2)":-14.0157,"methylation (+CH2)":14.0157,
 "decarboxylation (-CO2)":-43.9898,"-CO":-27.9949,
 "dehydroxylation/-O":-15.9949,"+O (hydroxylation)":15.9949,
 "deamination (-NH, +O ~ -NH3+H2O)":-0.9840,
 "deglucuronidation (-C6H8O6)":-176.0321,"deglycosylation hexose (-C6H10O5)":-162.0528,
 "deglyc pentose (-C5H8O4)":-132.0423,"desulfation (-SO3)":-79.9568,
 "reduction x2 (+4H)":4.0313,"-C2H4":-28.0313,
}
tol=0.02
# match each delta to nearest reaction within tol
import collections
hit=collections.Counter(); matched=0
rxn_of=[]
for d in deltas:
    best=None;bd=tol
    for nm,m in RX.items():
        if abs(d-m)<=bd: bd=abs(d-m); best=nm
    rxn_of.append(best)
    if best: hit[best]+=1; matched+=1
print(f"\nmetabolite features whose delta matches a known biotransformation (±{tol} Da): {matched}/{len(deltas)} ({100*matched/len(deltas):.0f}%)")
# null: random deltas drawn uniformly over same range, same count, matching rate
rng=np.random.default_rng(0)
nullrates=[]
for _ in range(200):
    rd=rng.uniform(deltas.min(),deltas.max(),len(deltas))
    nm=sum(any(abs(x-m)<=tol for m in RX.values()) for x in rd)
    nullrates.append(nm/len(deltas))
print(f"null (uniform-random deltas) match rate: {100*np.mean(nullrates):.0f}% ± {100*np.std(nullrates):.0f}%")
print("\nTop biotransformations recovered:")
for nm,c in hit.most_common(14):
    print(f"  {nm:40s} {c:4d}  (Δm={RX[nm]:+.4f})")
json.dump({"n_metab":len(deltas),"matched":int(matched),"match_rate":matched/len(deltas),
           "null_rate":float(np.mean(nullrates)),"rx_counts":dict(hit),"RX":RX,"tol":tol},
          open(f"{DD}/results/metab_delta.json","w"),indent=1)
# save per-metabolite rxn + parent for concordance
out=[]
for r,rx in zip(good,rxn_of):
    out.append({"drug":r["ParentDrug"],"delta":num(r["DrugMassDeltaSmoothed"]),"rxn":rx})
json.dump(out,open(f"{DD}/data/metab_rxn.json","w"))
np.save(f"{DD}/results/deltas.npy",deltas)
