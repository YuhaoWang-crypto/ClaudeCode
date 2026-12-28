"""Plane stress, mm/N/MPa. Frictionless normal contact, Coulomb postprocessing."""
import numpy as np, triangle, json
from skfem import MeshTri,Basis,ElementVector,ElementTriP2,asm
from skfem.models.elasticity import linear_elasticity
from scipy.sparse.linalg import splu
from scipy.sparse import diags
from pathlib import Path
ref=Path(__file__).resolve().parents[1]/'reference'
E=2500.;nu=.35;mu=.25;W=32.
def solve(area,plot):
    p=np.load('profile.npy');i=np.arange(len(p))
    tri=triangle.triangulate(dict(vertices=p,segments=np.c_[i,np.roll(i,-1)]),f'pq28a{area}')
    m=MeshTri(tri['vertices'].T.copy(),tri['triangles'].T.copy())
    b=Basis(m,ElementVector(ElementTriP2()))
    lam=E*nu/(1-nu**2);G=E/(2*(1+nu))
    K=W*asm(linear_elasticity(lam,G),b)
    y,z=b.doflocs[:,1::2]
    boundary=np.zeros(len(y),bool);boundary[b.get_dofs().all()//2]=True
    top=boundary&(y>=1.199)&(y<=49.001)&(abs(z-25)<1e-6)
    low=boundary&(y>=8)&(y<=47)&(z>-1.21)&(z<2)
    # Hold one horizontal DOF; vertical penalty at contact nodes (no tensile reaction).
    pin=2*np.flatnonzero(top)[0]
    pts=m.p[:,m.t].mean(axis=1);Y,Z=pts
    def case(name,thick=None):
        F=np.zeros(b.N)
        if thick is None:
            test=json.loads((ref/(name+'.test.txt')).read_text())
            for load in test['forces']:
                a,h=[float(x.split()[0]) for x in load['spot'][1:]]
                f=float(load['force'][2].split()[0])
                nodes=np.flatnonzero(boundary&(abs(z-h)<1e-5)&(abs(y-a)<=3))
                r=y[nodes]-a
                weights=np.linalg.lstsq(np.array([np.ones(len(r)),r]),[1,0],rcond=None)[0]
                assert min(weights)>0 and abs(weights.sum()-1)<1e-7
                F[2*nodes+1]+=f*weights
        bottom=low if thick else np.zeros_like(top)
        target=np.where(bottom,25-(thick or 25)-z,0.)
        active=top| (bottom&(target<0))
        penalty=1e5
        for step in range(60):
            k=np.zeros(b.N);k[pin]=penalty;k[1::2]=penalty*active
            rhs=F.copy();rhs[1::2]+=k[1::2]*target
            u=splu((K+diags(k)).tocsc()).solve(rhs)
            dz=u[1::2]
            new=(top&(dz<0))|(bottom&(dz>target))
            if np.array_equal(active,new):break
            active=new
        else:raise ValueError('contact failed')
        R=(target-dz)*k[1::2]
        assert abs(R.sum()+F.sum())<1e-4
        assert abs(R@y+F[1::2]@y)<.001
        grad=b.interpolate(u).grad.mean(axis=-1)
        ex=grad[0,0];ez=grad[1,1];g=grad[0,1]+grad[1,0]
        sx=2*G*ex+lam*(ex+ez);sz=2*G*ez+lam*(ex+ez)
        vm=np.sqrt(sx*sx+sz*sz-sx*sz+3*(G*g)**2)
        eps=(ex+ez+np.hypot(ex-ez,g))/2
        leaf=(Y>9)&(Y<41)&(Z>-3.5)&(Z<2)
        j=np.argmin(dz)
        out=dict(N=float(R[top].sum()),peak=float(vm.max()),down=float(-dz[j]),maxdisp=float(np.hypot(u[0::2],dz).max()),strain=float(100*eps[leaf].max()),penetration=float(abs(R).max()/penalty),iterations=step+1)
        if thick:
            out.update(off=2*mu*out['N'],on=(2*mu+2.6/34)*out['N'])
        if plot:
            np.savez(name+'.npz',p=m.p,t=m.t,u=u[b.nodal_dofs],vm=vm)
        print(area,name,len(m.t.T),{k:round(v,5) for k,v in out.items()},flush=True)
        return out
    return {**{name:case(name) for name in ['hanging','tug']},**{str(d):case(str(d),d) for d in ([24.3,25,26,24.15,24.45,24.85,25.15,25.85,26.15] if plot else [24.3,25,26])}}
if __name__=='__main__':
    results={}
    for label,area in [('coarse',1.2),('fine',.45)]:
        results[label]=solve(area,label=='fine')
        if label=='fine':Path('results.json').write_text(json.dumps(results,indent=2))
