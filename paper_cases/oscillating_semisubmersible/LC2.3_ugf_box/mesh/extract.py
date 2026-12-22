"""Extract the oset_surf sideset faces (pyramid quads, tet triangles) of the OC5 UGF mesh.

Usage: python extract.py oc5-pointwise-delaunay.exo osetsurf.npz
"""
import netCDF4 as nc, numpy as np, sys
d=nc.Dataset(sys.argv[1])
c1=np.asarray(d["connect1"][:]); c2=np.asarray(d["connect2"][:]); n1=len(c1)
el=np.asarray(d["elem_ss2"][:]); sd=np.asarray(d["side_ss2"][:])
PYR={1:[0,1,4],2:[1,2,4],3:[2,3,4],4:[3,0,4],5:[0,3,2,1]}
TET={1:[0,1,3],2:[1,2,3],3:[0,3,2],4:[0,2,1]}
tris=[];quads=[]
for e,s in zip(el,sd):
    if e<=n1: f=c1[e-1][PYR[s]]
    else: f=c2[e-1-n1][TET[s]]
    (quads if len(f)==4 else tris).append(f)
tris=np.array(tris);quads=np.array(quads)
X=np.column_stack([np.asarray(d[c][:]) for c in ("coordx","coordy","coordz")])
np.savez(sys.argv[2],tris=tris,quads=quads,X=X[np.unique(np.concatenate([tris.ravel(),quads.ravel()]))-1],ids=np.unique(np.concatenate([tris.ravel(),quads.ravel()])))
print(tris.shape,quads.shape, "pyr elems",np.sum(el<=n1))
