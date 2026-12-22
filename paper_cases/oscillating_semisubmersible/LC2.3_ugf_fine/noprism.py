import sys, numpy as np, netCDF4
sys.path.insert(0,'/Users/mkuhn/repos_for_cases/Exawind2Phase_cases/paper_cases/oscillating_semisubmersible/mesh_ugf_fine')
from check_exo import FACES
d=netCDF4.Dataset(sys.argv[1]); d.set_auto_mask(False)
X=np.stack([d["coordx"][:],d["coordy"][:],d["coordz"][:]],1)
nm=["".join(c.decode() for c in n if c) for n in d["eb_names"][:]]
offs=np.cumsum([0]+[d.dimensions[f"num_el_in_blk{i+1}"].size for i in range(len(nm))])
ss=["".join(c.decode() for c in r if c) for r in d['ss_names'][:]]; k=ss.index('oc5_wall')
el=d[f"elem_ss{k+1}"][:]-1; sd=d[f"side_ss{k+1}"][:]-1
P=[]
for bi,b in enumerate(nm):
    if 'WEDGE' in b: continue
    m=(el>=offs[bi])&(el<offs[bi+1]); c=d[f"connect{bi+1}"][:]-1
    t=b.split('-')[1]
    for e,s in zip(el[m]-offs[bi],sd[m]): P.append((b,X[c[e][FACES[t][s]]].mean(0)))
print(len(P))
C=np.array([p[1] for p in P]); 
# cluster by rounding to 2 cm
keys={}
for b,c in P: keys.setdefault((b,tuple(np.round(c/0.02)*0.02)),[]).append(c)
for (b,k),v in sorted(keys.items(),key=lambda x:-len(x[1])): print(f"{b:14s} {len(v):4d} faces near {np.round(np.mean(v,0),4)}")
