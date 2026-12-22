import netCDF4 as nc, numpy as np, sys
d=nc.Dataset(sys.argv[1]); X=np.stack([d['coordx'][:],d['coordy'][:],d['coordz'][:]],1)
names=[''.join(c.decode() for c in r if c) for r in d['eb_names'][:].data]
P=np.array([[0.2429,-0.3891,0.1881],[-0.4584,-0.0158,0.1881],[0.2150,0.4025,0.19],[-0.062,0.0196,0.2]])
corners={'TETRA':[(0,1,2,3),(1,2,0,3),(2,0,1,3),(3,0,2,1)],
 'WEDGE':[(0,1,2,3),(1,2,0,4),(2,0,1,5),(3,5,4,0),(4,3,5,1),(5,4,3,2)],
 'PYRAMID':[(0,1,3,4),(1,2,0,4),(2,3,1,4),(3,0,2,4)],
 'HEX':[(0,1,3,4),(1,2,0,5),(2,3,1,6),(3,0,2,7),(4,7,5,0),(5,4,6,1),(6,5,7,2),(7,6,4,3)]}
for k,n in enumerate(names):
    t=n.split('-')[1]; c=d['connect%d'%(k+1)][:].astype(np.int64)-1
    sj=np.full(len(c),np.inf)
    for (a,b,e,f) in corners[t]:
        e1=X[c[:,b]]-X[c[:,a]]; e2=X[c[:,e]]-X[c[:,a]]; e3=X[c[:,f]]-X[c[:,a]]
        det=np.einsum('ij,ij->i',np.cross(e1,e2),e3)
        sj=np.minimum(sj,det/(np.linalg.norm(e1,axis=1)*np.linalg.norm(e2,axis=1)*np.linalg.norm(e3,axis=1)))
    cen=X[c].mean(1)
    print(f"{n}: n={len(c)} SJ min {sj.min():.3g}, <0.05: {(sj<0.05).sum()}, <0.01: {(sj<0.01).sum()}, <=0: {(sj<=0).sum()}")
    for p in P:
        m=np.linalg.norm(cen-p,axis=1)<0.006
        if m.any():
            i=np.argmin(np.where(m,sj,np.inf)); print(f"   near {p}: {m.sum()} cells, min SJ {sj[i]:.3g} at {cen[i].round(4)}")
    bad=np.argsort(sj)[:5]; print("   worst at", [tuple(cen[i].round(3)) for i in bad])
