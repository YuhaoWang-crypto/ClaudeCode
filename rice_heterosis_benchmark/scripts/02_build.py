import numpy as np, json
D="/home/user/ClaudeCode/rice_heterosis_benchmark/data"
z=np.load(f"{D}/geno.npz",allow_pickle=True)
G=z["G"].astype(np.float64); samples=list(z["samples"])
sidx={s:i for i,s in enumerate(samples)}
P=json.load(open(f"{D}/pheno.json")); pheno=P["pheno"]; traits=P["traits"]
testers={"9311":"×9311","Nipponbare":"×Nip"}
gam=G/2.0  # haploid gamete alt-freq per inbred, in [0,1]
rows=[]  # each hybrid: variety, tester, Za, Zd, F1 dict, MPH dict
varlist=[s for s in samples if s.startswith("B")]
Za=[]; Zd=[]; meta=[]; F1={t:[] for t in traits}; MPH={t:[] for t in traits}
for tname,pref in testers.items():
    gt=gam[sidx[tname]]
    for v in varlist:
        if v not in pheno: continue
        f1={t:pheno[v].get(f"{pref} F1|{t}",np.nan) for t in traits}
        hmp={t:pheno[v].get(f"{pref} Hmp|{t}",np.nan) for t in traits}
        if np.isnan(f1["GWP"]): continue
        gv=gam[sidx[v]]
        za=gv+gt
        zd=gv*(1-gt)+(1-gv)*gt   # heterozygosity (dominance)
        Za.append(za); Zd.append(zd); meta.append((v,tname))
        for t in traits:
            F1[t].append(f1[t]); MPH[t].append(hmp[t])
Za=np.array(Za); Zd=np.array(Zd)
def grm(Z):
    Zc=Z-Z.mean(0); K=Zc@Zc.T; return K/np.mean(np.diag(K))
A=grm(Za); Dk=grm(Zd)
print("hybrids:",Za.shape[0],"| SNP:",Za.shape[1])
print("mean hybrid heterozygosity:",round(float(Zd.mean()),3))
np.savez(f"{D}/kernels.npz",A=A,D=Dk,
         variety=np.array([m[0] for m in meta]),tester=np.array([m[1] for m in meta]),
         **{f"F1_{t}":np.array(F1[t]) for t in traits},
         **{f"MPH_{t}":np.array(MPH[t]) for t in traits})
# quick heterosis summary
for t in ["GWP","KGW","SPP"]:
    m=np.array(MPH[t]); m=m[~np.isnan(m)]
    print(f"MPH {t}: mean={m.mean():.2f}  %positive(heterosis)={100*np.mean(m>0):.0f}%")
print("saved kernels.npz")
