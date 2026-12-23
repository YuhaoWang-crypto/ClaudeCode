"""Rewrite hard-coded cuda:0 in a TorchScript archive's code to cpu (weights untouched). usage: FILE BACKUP"""
import sys,zipfile,shutil,re,hashlib
f,b=sys.argv[1:]; shutil.copy(f,b); n=0
with zipfile.ZipFile(b) as i, zipfile.ZipFile(f,'w',zipfile.ZIP_STORED) as o:
    for it in i.infolist():
        d=i.read(it)
        if it.filename.endswith('.py'): d,k=re.subn(rb'torch\.device\("cuda(:0)?"\)',b'torch.device("cpu")',d); n+=k
        if it.filename.endswith('.debug_pkl'): continue
        o.writestr(it,d)
print(f,'replaced',n,'new md5',hashlib.md5(open(f,'rb').read()).hexdigest())
