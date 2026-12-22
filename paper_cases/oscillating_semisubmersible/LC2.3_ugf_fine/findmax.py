import glob, numpy as np, netCDF4 as nc, sys
d=sys.argv[1]; res=[]
for f in sorted(glob.glob(d+'/out/HOS_NWT_OC5.e.*')):
    x=nc.Dataset(f); names=[''.join(c.decode() for c in r if c) for r in x['name_nod_var'][:].data]
    nt=x.dimensions['time_step'].size
    def v(n,t): return x['vals_nod_var%d'%(names.index(n)+1)][t,:]
    X=np.stack([x['coordx'][:],x['coordy'][:],x['coordz'][:]],1)
    for t in range(1,nt):
        u=np.sqrt(sum(v('velocity_'+c,t)**2 for c in 'xyz'))
        ib=v('iblank',t); i=np.argmax(u)
        res.append((t,u[i],*X[i],ib[i],v('volume_of_fluid',t)[i],f[-4:]))
for t in sorted(set(r[0] for r in res)):
    rr=sorted([r for r in res if r[0]==t],key=lambda r:-r[1])[:6]
    for r in rr: print('t%d |u|=%.3g at (%.4f %.4f %.4f) iblank %g vof %.2f file %s'%r)
