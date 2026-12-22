# Prism-stack layer count and height per wall face, by walking wedges outward from the wall.
import sys, numpy as np, netCDF4
C=np.array([[0.57735*np.cos(np.radians(a)),0.57735*np.sin(np.radians(a))] for a in (180,60,-60)])
def cls(P):
    r0=np.hypot(P[:,0],P[:,1]); ro=np.min(np.hypot(P[:,None,0]-C[:,0],P[:,None,1]-C[:,1]),1)
    k=np.full(len(P),'members     ',dtype='<U12')
    k[(ro<0.125)&(P[:,2]>-0.285)]='upper cols'
    k[(ro<0.245)&(P[:,2]<=-0.275)]='heave plates'
    k[(r0<0.07)]='main col'
    return k
def key(t): t=np.sort(t,1).astype(np.int64); return (t[:,0]<<42)|(t[:,1]<<21)|t[:,2]
d=netCDF4.Dataset(sys.argv[1]); d.set_auto_mask(False)
X=np.stack([d["coordx"][:],d["coordy"][:],d["coordz"][:]],1)
nm=["".join(c.decode() for c in n if c) for n in d["eb_names"][:]]
offs=np.cumsum([0]+[d.dimensions[f"num_el_in_blk{i+1}"].size for i in range(len(nm))])
bw=nm.index('oset-WEDGE'); W=d[f"connect{bw+1}"][:]-1; n=len(W)
kb=key(W[:,[0,1,2]]); kt=key(W[:,[3,4,5]])
# neighbour across each triangle: map key -> wedges having it
K=np.concatenate([kb,kt]); I=np.concatenate([np.arange(n),np.arange(n)]); o=np.argsort(K); K=K[o]; I=I[o]
same=K[1:]==K[:-1]; nb_b=np.full(n,-1); nb_t=np.full(n,-1)
a=I[:-1][same]; b=I[1:][same]; ka=K[:-1][same]
for x,y in ((a,b),(b,a)):
    isb=kb[x]==ka; nb_b[x[isb]]=y[isb]; nb_t[x[~isb]]=y[~isb]
ks=nm and None
s=[i for i,_ in enumerate(d['ss_names'][:])][["".join(c.decode() for c in r if c) for r in d['ss_names'][:]].index('oc5_wall')]
el=d[f"elem_ss{s+1}"][:]-1; sd=d[f"side_ss{s+1}"][:]-1
m=(el>=offs[bw])&(el<offs[bw+1]); w0=el[m]-offs[bw]; side=sd[m]   # side 3 = tri 0,2,1 ; side 4 = tri 3,4,5
tri=(side==3)|(side==4); w0=w0[tri]; side=side[tri]
start_bot=side==3
cur=w0.copy(); fromb=start_bot.copy(); L=np.ones(len(cur),int); active=np.ones(len(cur),bool)
wallc=np.where(start_bot[:,None],X[W[w0][:,[0,1,2]]].mean(1),X[W[w0][:,[3,4,5]]].mean(1))
for it in range(40):
    nxt=np.where(fromb,nb_t[cur],nb_b[cur]); go=active&(nxt>=0)
    if not go.any(): break
    # entering next wedge through the shared triangle: is it its bottom?
    shared=np.where(fromb,kt[cur],kb[cur])
    fb=np.where(go, kb[np.maximum(nxt,0)]==shared, fromb)
    cur=np.where(go,nxt,cur); fromb=fb; L+=go; active=go
topc=np.where(fromb[:,None],X[W[cur][:,[3,4,5]]].mean(1),X[W[cur][:,[0,1,2]]].mean(1))
h=np.linalg.norm(topc-wallc,axis=1)*1e3; k=cls(wallc)
print(f"  {len(w0)} wall faces on prisms (of {m.sum()} on wedges, {len(el)} total wall faces)")
for c in sorted(set(k)):
    q=k==c; print(f"  {c:12s} layers p10/median {np.percentile(L[q],10):.0f}/{np.median(L[q]):.0f}, stack height p10/median {np.percentile(h[q],10):.2f}/{np.median(h[q]):.2f} mm, faces with <10 layers {100*np.mean(L[q]<10):.1f}%")
