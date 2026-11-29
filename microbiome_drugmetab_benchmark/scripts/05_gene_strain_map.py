import csv, re, json, numpy as np
S="/tmp/claude-0/-home-user-ClaudeCode/c81fcc41-5259-555f-8ab0-723534301ee1/scratchpad"
B=f"{S}/zimmdata/ex/Data_drug_bacteria_gene_mapping"
DD="/home/user/ClaudeCode/microbiome_drugmetab_benchmark"

# ---- 1. TableS3: strain list + per drug per strain phenotype ----
rows=list(csv.reader(open(f"{B}/Output/TableS3_drug_fold_changes.csv"),delimiter=';'))
bact=rows[0]; strains=[]; blocks=[]; i=2
while i+4<len(bact):
    nm=bact[i].strip(); strains.append(nm); blocks.append(i); i+=5
ctrl=lambda n:n.lower().startswith("control ph")
# phenotype: pheno[drug][strain_idx] = (pct, fc, p); plus adaptive thr
pheno={}; thr={}
for r in rows[2:]:
    if not r or not r[0].strip(): continue
    dr=r[0].strip(); 
    try: thr[dr]=float(r[1])
    except: thr[dr]=20.0
    v={}
    for si,(bi,nm) in enumerate(zip(blocks,strains)):
        if ctrl(nm): continue
        try: v[si]=(float(r[bi]),float(r[bi+2]),float(r[bi+4]))
        except: v[si]=None
    pheno[dr]=v
real_strains={si:nm for si,nm in enumerate(strains) if not ctrl(nm)}

def toks(s):
    s=s.strip().strip('"')
    # drop a leading accession-like token (has a dot, or uppercase letters followed by digits)
    first=s.split(" ")[0] if s else ""
    if ("." in first) or re.match(r'^[A-Z]{2,}\d', first) or re.match(r'^[A-Z0-9]{6,}$',first):
        s=s[len(first):].strip()
    s=s.lower().replace("[","").replace("]","").replace("="," ")
    s=re.sub(r'subsp\.|str\.|serovar|substr\.|genome.*|assembly.*|supercont.*|scfld.*|scaffold.*|contig.*|cont\d.*|whole.*',' ',s)
    s=re.sub(r'[^a-z0-9 ]',' ',s)
    words=s.split()
    sp=" ".join(words[:2])
    # rename harmonization
    ren={"erysipelatoclostridium ramosum":"clostridium ramosum","hungatella hathewayi":"clostridium hathewayi",
         "holdemanella biformis":"eubacterium biforme","clostridioides difficile":"clostridium difficile",
         "lactobacillus reuteri":"lactobacillus reuteri"}
    sp=ren.get(sp,sp)
    digtok=set(w for w in words if any(c.isdigit() for c in w) and w not in ("1","2","3","4","0"))
    return sp,digtok

# strain lookup
strain_keys={}
for si,nm in real_strains.items():
    sp,dt=toks(nm); strain_keys[si]=(sp,dt,nm)

def map_genome(gs):
    sp,dt=toks(gs)
    cand=[si for si,(ssp,sdt,_) in strain_keys.items() if ssp==sp]
    if not cand: return None
    if len(cand)==1: return cand[0]
    # disambiguate by digit tokens
    best=None;bestn=-1
    for si in cand:
        ov=len(dt & strain_keys[si][1])
        if ov>bestn: bestn=ov; best=si
    return best

# ---- 2. TableS14 BLAST: gene -> strain -> max bitscore/pident ----
f=open(f"{B}/Input/TableS14_Gene_Genome_BLAST_results.csv",encoding="latin-1")
brows=list(csv.reader(f,delimiter=';',quotechar='"'))
gene_strain_bit={}; gene_strain_pid={}
unmapped=set()
for r in brows[1:]:
    if len(r)<12: continue
    g=r[0].strip(); gs=r[1].strip()
    try: pid=float(r[2]); bit=float(r[11])
    except: continue
    si=map_genome(gs)
    if si is None: unmapped.add(re.sub(r'^\S+ ','',gs)[:40]); continue
    gene_strain_bit.setdefault(g,{}); gene_strain_pid.setdefault(g,{})
    if bit>gene_strain_bit[g].get(si,-1):
        gene_strain_bit[g][si]=bit; gene_strain_pid[g][si]=pid

print("strains (non-control):",len(real_strains))
print("genes with BLAST hits:",len(gene_strain_bit))
print("unmapped genome strings (sample):",list(unmapped)[:8], "..." if len(unmapped)>8 else "")
# coverage: how many strains mapped at least once
mapped_si=set(si for g in gene_strain_bit for si in gene_strain_bit[g])
print("strains receiving >=1 mapped BLAST hit:",len(mapped_si),"/",len(real_strains))

json.dump({"strains":real_strains,"thr":thr,
           "gene_strain_bit":{g:{str(k):v for k,v in d.items()} for g,d in gene_strain_bit.items()},
           "gene_strain_pid":{g:{str(k):v for k,v in d.items()} for g,d in gene_strain_pid.items()}},
          open(f"{DD}/data/gene_strain_blast.json","w"))
# save pheno
json.dump({dr:{str(k):v for k,v in vv.items()} for dr,vv in pheno.items()},
          open(f"{DD}/data/pheno.json","w"))
print("saved gene_strain_blast.json, pheno.json")
