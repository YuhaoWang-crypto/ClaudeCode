import numpy as np,pandas as pd,time,json,sys
from koinapy import Koina
seqs=["LGGNEQVTR","GAGSSEPVTGLDAK","VEATFGVDESNAK","YILAGVENSK","TPVISGGPYEYR","TPVITGAPYEYR","DGLDAASYYAPVR","ADVTPADFSEWSK","GTFIIDPGGVIR","GTFIIDPAAVIR","LFLQFGAQGSPFLK"]  # iRT kit peptides
d=pd.DataFrame(dict(peptide_sequences=seqs,precursor_charges=2,collision_energies=25.0,instrument_types="QE",fragmentation_types="HCD"))
M=dict(Prosit_2019_intensity='intensities',Prosit_2020_intensity_HCD='intensities',ms2pip_HCD2021='intensities',AlphaPept_ms2_generic='intensities',UniSpec='intensities',Prosit_2019_irt='irt',AlphaPept_rt_generic='irt',Deeplc_hela_hf='irt',Chronologer_RT='rt',AlphaPept_ccs_generic='ccs')
rows=[];out={}
for m,k in M.items():
    r={}
    for n,u,s in [('local','localhost:8500',False),('public','koina.wilhelmlab.org:443',True)]:
        try:
            c=Koina(m,server_url=u,ssl=s); t=time.time(); p=c.predict(d,df_output=False); r[n]=(p,time.time()-t)
        except Exception as e: r[n]=(None,str(e)[:160].replace('\n',' '))
    a=r['local'][0]
    if a is None: rows.append((m,'LOCAL FAIL',r['local'][1]));continue
    k=k if k in a else [x for x in a if x not in('mz','annotation')][0]
    A=np.asarray(a[k],float); out[m]={'local':np.nan_to_num(A).tolist(),'ann':[[x.decode() if isinstance(x,bytes) else str(x) for x in y] for y in a.get('annotation',[])]}
    if r['public'][0] is None: rows.append((m,k,A.shape,f"{r['local'][1]:.2f}s",'public: '+r['public'][1]));continue
    B=np.asarray(r['public'][0][k],float); out[m]['public']=np.nan_to_num(B).tolist()
    rows.append((m,k,A.shape,f"{r['local'][1]:.2f}s",'max|diff|=%.2e'%np.nanmax(np.abs(A-B)),'r=%.8f'%np.corrcoef(np.nan_to_num(A).ravel(),np.nan_to_num(B).ravel())[0,1]))
for r in rows: print(*r)
json.dump(dict(seqs=seqs,out=out),open(sys.argv[1],'w'))
