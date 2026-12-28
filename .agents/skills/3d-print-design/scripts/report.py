from pathlib import Path as P
import base64,subprocess,json,csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
S=P(__file__).resolve().parent
r=json.loads(P('results.json').read_text())['fine']
fit=json.loads((S.parent/'reference/fit.tab.txt').read_text())
cl={'24.3':dict(off=4.2,on=4.5,strain=.3,loose=2.3,tight=5.4),'25':dict(off=8,on=8.7,strain=.6,loose=5.1,tight=9.8),'26':dict(off=32,on=34,strain=1.1,loose=19,tight=40)}
for k in ['off','on','loose','tight','stretch']:
    assert str(cl['24.3']['strain' if k=='stretch' else k]) in fit['let'][k]
with open('comparison.csv','w',encoding='utf-8-sig') as f:
    w=csv.writer(f);w.writerow(['桌厚 mm','指标','Codex','Claude','差值','差异 %'])
    for d,c in cl.items():
        for key,name in [('off','拔出 N'),('on','推入 N'),('strain','弹片应变 %')]:
            x,y=r[d][key],c[key];w.writerow([d,name,round(x,4),y,round(x-y,4),round((x/y-1)*100,2)])
def enc(p):return base64.b64encode(P(p).read_bytes()).decode()
maps={}
for key in [*cl,'hanging','tug']:
    g=np.load(key+'.npz');p=g['p'];t=g['t'];vm=g['vm'];scale={'tug':4,'hanging':22}.get(key,1)
    fig,ax=plt.subplots(figsize=(5.1,5.15))
    path=np.load('profile.npy');path=np.vstack((path,path[0]))
    im=ax.tripcolor(*(p+scale*g['u']),t.T,facecolors=vm,cmap='viridis',rasterized=True)
    ax.plot(*path.T,'--',color='#24393c',lw=.65,alpha=.7)
    ax.set_aspect('equal');ax.axis('off')
    ax.set_title(f'{key}   /   displacement ×{scale}',fontsize=10,color='#19383a')
    cb=fig.colorbar(im,shrink=.74,pad=.02);cb.set_label('von Mises  (MPa)');cb.outline.set_visible(False)
    fig.tight_layout();fig.savefig(key+'.png',dpi=160);plt.close()
    maps[key]='data:image/png;base64,'+enc(key+'.png')
files={k:enc(k) for k in ['hook.3mf','hook.stl','hook.step','coupon.stl','comparison.csv']}
js=subprocess.check_output(['node_modules/.bin/esbuild',str(S/'view.js'),'--bundle','--minify']).decode()
data=dict(stl=files['hook.stl'],files=files,maps=maps,r=r,cl=cl)
P('demo.html').write_text((S/'page.html').read_text().replace('PAYLOAD',json.dumps(data)).replace('VIEWER',js))
