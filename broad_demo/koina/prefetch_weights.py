# parallel weight fetch, md5-verified, both mirrors, into <model>/1/zenodo.zip exactly as start.py does
import sys,glob,hashlib,zipfile,time,os
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests
def one(p):
    p=Path(p); L=[l.strip() for l in open(p) if l.strip()]
    md5=[l.split(':')[1].strip() for l in L if l.startswith('md5')][0]
    urls=sorted([l for l in L if not l.startswith('md5')], key=lambda u:'figshare' not in u)
    z=p.parent/'zenodo.zip'; err=[]
    for u in urls:
        try:
            r=requests.get(u,timeout=60); r.raise_for_status(); h=hashlib.md5(r.content).hexdigest()
            if h!=md5: err.append(f'{u} md5 {h}!={md5} len={len(r.content)}'); continue
            z.write_bytes(r.content); zipfile.ZipFile(z).extractall(p.parent)
            return f'OK {p.parent.parent.name} {len(r.content)/1e6:.1f}MB {u} {err or ""}'
        except Exception as e: err.append(f'{u} {str(e)[:150]}')
    return f'FAIL {p.parent.parent.name} {err}'
with ThreadPoolExecutor(6) as ex:
    for r in ex.map(one,glob.glob(sys.argv[1]+'/*/*/1/.zenodo')): print(r,flush=True)
