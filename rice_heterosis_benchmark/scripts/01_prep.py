import numpy as np, openpyxl, json
RH="/tmp/claude-0/-home-user-ClaudeCode/c81fcc41-5259-555f-8ab0-723534301ee1/scratchpad/ricehet"
OUT="/home/user/ClaudeCode/rice_heterosis_benchmark/data"
HET={frozenset("AG"):"R",frozenset("CT"):"Y",frozenset("GC"):"S",frozenset("AT"):"W",frozenset("GT"):"K",frozenset("AC"):"M"}
# ---- parse thinned hapmap ----
f=open(f"{RH}/thin.hmp.txt")
hdr=f.readline().split()
samples=hdr[11:]
sidx={s:i for i,s in enumerate(samples)}
geno=[]; snpids=[]
for line in f:
    p=line.split()
    al=p[1].split("/")
    if len(al)!=2: continue
    a1,a2=al; hetc=HET.get(frozenset(a1+a2))
    g=np.full(len(samples),np.nan)
    for i,c in enumerate(p[11:]):
        if c==a1: g[i]=0.0
        elif c==a2: g[i]=2.0
        elif hetc and c==hetc: g[i]=1.0
        # else missing
    maf_ok=np.nanmean(g)/2.0
    miss=np.mean(np.isnan(g))
    if miss>0.2: continue
    if maf_ok<0.05 or maf_ok>0.95: continue
    # impute missing with mean
    m=np.nanmean(g); g[np.isnan(g)]=m
    geno.append(g.astype(np.float32)); snpids.append(p[0])
G=np.array(geno).T   # samples x SNP
print("samples",len(samples),"SNPs kept",G.shape[1])
np.savez(f"{OUT}/geno.npz",G=G,samples=np.array(samples),snps=np.array(snpids))

# ---- phenotypes from xlsx ----
wb=openpyxl.load_workbook(f"{RH}/Rice_267.xlsx",read_only=True); ws=wb["Sheet1"]
rows=list(ws.iter_rows(values_only=True)); H=rows[0]
col={c:i for i,c in enumerate(H)}
traits=["PBP","SBP","SPP","PNP","GWP","KGW"]
def val(r,t):
    v=r[col[t]]
    try: return float(v)
    except: return np.nan
# accumulate per accession, per datatype, averaged over locations
import collections
data=collections.defaultdict(lambda: collections.defaultdict(list))  # acc -> dtype -> list of trait-dicts
for r in rows[1:]:
    acc=r[col["Accession ID"]]; dt=r[col["Data type"]]
    if acc is None or dt is None: continue
    data[str(acc)][dt].append({t:val(r,t) for t in traits})
def meanrec(recs,t):
    vs=[x[t] for x in recs if not np.isnan(x[t])]
    return float(np.mean(vs)) if vs else np.nan
pheno={}
for acc,dd in data.items():
    pheno[acc]={}
    for dt,recs in dd.items():
        for t in traits:
            pheno[acc][f"{dt}|{t}"]=meanrec(recs,t)
json.dump({"traits":traits,"pheno":pheno},open(f"{OUT}/pheno.json","w"))
# report coverage
accs=[s for s in samples if s.startswith("B")]
print("variety samples with geno:",len(accs))
has9311=sum(1 for a in accs if a in pheno and not np.isnan(pheno[a].get("×9311 F1|GWP",np.nan)))
hasNip=sum(1 for a in accs if a in pheno and not np.isnan(pheno[a].get("×Nip F1|GWP",np.nan)))
print("varieties with ×9311 F1 GWP:",has9311,"| ×Nip F1 GWP:",hasNip)
print("testers in geno:", "9311" in samples, "Nipponbare" in samples)
