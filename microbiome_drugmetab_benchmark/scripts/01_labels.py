import csv, json, numpy as np
S="/tmp/claude-0/-home-user-ClaudeCode/c81fcc41-5259-555f-8ab0-723534301ee1/scratchpad"
B=f"{S}/zimmdata/ex/Data_drug_bacteria_gene_mapping"
OUT="/home/user/ClaudeCode/microbiome_drugmetab_benchmark/data"
rows=list(csv.reader(open(f"{B}/Output/TableS3_drug_fold_changes.csv"),delimiter=';'))
bact_row=rows[0]; sub=rows[1]
# locate bacterium blocks: every group of 5 cols starting at idx2
# sub labels: col0 DrugName, col1 adaptive threshold, then per bact: %consumed,%STD,FC,FCSTD,p(FDR)
names=[]; blocks=[]
i=2
while i+4 < len(sub):
    name=bact_row[i].strip()
    if not name: name=sub[i].replace("% consumed","").strip()
    names.append(name)
    blocks.append(i)  # %consumed at i, FC at i+2, p(FDR) at i+4
    i+=5
# controls to exclude
is_ctrl=lambda n: n.lower().startswith("control ph")
labels={}
for r in rows[2:]:
    if not r or not r[0].strip(): continue
    drug=r[0].strip()
    try: thr=float(r[1])
    except: thr=20.0
    nhit=0; nstrain=0
    for bi,nm in zip(blocks,names):
        if is_ctrl(nm): continue
        try:
            pc=float(r[bi]); fc=float(r[bi+2]); p=float(r[bi+4])
        except: continue
        nstrain+=1
        if pc>=thr and p<0.05 and fc<0:   # significant depletion beyond adaptive threshold
            nhit+=1
    labels[drug]={"n_metabolizing":nhit,"n_strains_tested":nstrain,"adaptive_thr":thr,
                  "metabolized":int(nhit>=1)}
json.dump(labels,open(f"{OUT}/labels.json","w"),indent=0)
vals=[v["n_metabolizing"] for v in labels.values()]
met=sum(v["metabolized"] for v in labels.values())
print(f"drugs: {len(labels)}")
print(f"metabolized by >=1 strain: {met}  (paper reports ~176/271)")
print(f"median metabolizing strains among metabolized: {np.median([x for x in vals if x>0]):.0f}")
print(f"max metabolizing strains for one drug: {max(vals)}")
print("distribution n_metabolizing: ", np.percentile(vals,[50,75,90,99]).round(1))
