import cadquery as cq, numpy as np, trimesh, json
from shapely.geometry import Polygon
def hook(desk=25,width=32,squeeze=1.4,leaf=2,reach=54,room=44):
    # PR5 nominal 8 mm band. Coordinates in side view are y,z.
    b=-8.6
    s=b-8-room
    def w(): return cq.Workplane("YZ",origin=(-width/2,0,0))
    def disk(y,z,r):return w().center(y,z).circle(r).extrude(width)
    part=(w().moveTo(-8,desk).lineTo(-8,b+6).radiusArc((2,b-4),-10)
        .lineTo(35,b-4).radiusArc((47,b-16),12).lineTo(47,s+16).radiusArc((35,s+4),12)
        .lineTo(6,s+4).radiusArc((0,s+10),6).lineTo(0,s+12).lineTo(-8,s+12)
        .lineTo(-8,s+10).radiusArc((6,s-4),-14).lineTo(35,s-4).radiusArc((55,s+16),-20)
        .lineTo(55,b-16).radiusArc((35,b+4),-20).lineTo(2,b+4).radiusArc((0,b+6),2)
        .lineTo(0,desk).lineTo(reach-5,desk).lineTo(reach,desk+1.6)
        .threePointArc((reach+.8,desk+2.8),(reach-.6,desk+3.6)).lineTo(0,desk+8)
        .radiusArc((-8,desk),-8).close().extrude(width))
    root=w().polyline([(40,b-4),(40,-1.2),(47,-1.2)]).radiusArc((55,-9.2),8).lineTo(55,b-16).close().extrude(width)
    a=np.array([44,-1.2-leaf/2]);c=np.array([10,squeeze-leaf/2])
    v=(c-a)[::-1]*[1,-1];v*=leaf/2/np.linalg.norm(v)
    spring=w().polyline([tuple(p) for p in [a+v,c+v,c-v,a-v]]).close().extrude(width)
    part=part.union(root).union(disk(-3,s+12,5)).union(spring).union(disk(9.5,squeeze-1.5,1.5)).cut(disk(0,desk,1.2))
    face=part.faces('>X').val()
    assert not face.innerWires()
    pts=[]
    for edge in face.outerWire().Edges():
        p=[p.toTuple()[1:] for p in edge.positions(np.linspace(0,1,2 if edge.geomType()=='LINE' else max(5,int(edge.Length()/.32))))]
        if pts and np.linalg.norm(np.subtract(pts[-1],p[-1]))<1e-6:p.reverse()
        if len(pts)==2 and np.linalg.norm(np.subtract(pts[-1],p[0]))>1e-6:pts.reverse()
        if pts:assert np.linalg.norm(np.subtract(pts[-1],p[0]))<1e-5,(pts[-1],p)
        pts.extend(p if not pts else p[1:])
    poly=Polygon(pts[:-1]);assert poly.is_valid and abs(poly.area-face.Area())<1
    assert poly.buffer(-.8).geom_type=="Polygon" and not poly.buffer(-.8).is_empty
    np.save('profile.npy',pts[:-1])
    # Loft between bevel face and the inset profile at full depth.
    for sign in [-1,1]:
        def wire(d):
            r=14.5-d
            return (cq.Workplane('YZ',origin=(sign*(width/2-d),0,0)).moveTo(8+d,s+16-r)
                    .lineTo(35,s+16-r).radiusArc((35+r,s+16),-r).lineTo(35+r,-24-d)
                    .lineTo(8+d,-24-d).close().val())
        part=part.cut(cq.Solid.makeLoft([wire(-.01),wire(2.5)],ruled=True))
    return part
if __name__=='__main__':
    obj=hook()
    assert obj.val().isValid() and obj.solids().size()==1
    obj.val().exportStep('hook.step')
    vol=obj.val().Volume()
    assert abs(cq.importers.importStep('hook.step').val().Volume()-vol)<.05
    bed=obj.rotate((0,0,0),(0,1,0),90).translate((65,8,16))
    for ext in ['stl','3mf']:
        path='hook.'+ext
        cq.exporters.export(bed,path,tolerance=.02,angularTolerance=.12)
        m=trimesh.load(path,force='mesh')
        print(ext,m.extents,m.is_volume,m.volume,vol,flush=True)
        assert m.is_volume and abs(m.volume/vol-1)<.001 and np.allclose(m.extents,[97.6,63,32],atol=.02)
    n=m.face_normals
    bad=(n[:,2]<-.709)&(m.triangles_center[:,2]>.01)
    print('unsupported area >45 deg',m.area_faces[bad].sum())
    coupon=bed.intersect(cq.Workplane('XY').box(250,160,3,centered=False).translate((0,0,10))).translate((0,0,-10))
    cq.exporters.export(coupon,'coupon.stl')
    assert trimesh.load('coupon.stl').is_volume
