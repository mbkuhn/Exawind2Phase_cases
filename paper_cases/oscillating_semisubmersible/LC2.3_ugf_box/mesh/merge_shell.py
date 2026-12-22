"""Append the shell from mesh_shell.py to the OC5 Kynema-UGF exodus mesh.

New pyramids go into block 1 (oset-PYRAMID), new tets into block 2 (oset-TETRA). Sideset 1
(oc5_wall) is kept (element ids shifted where they point into block 2); sideset 2 (oset_surf)
is replaced by the faces on the new outer cylinder.

Usage: python merge_shell.py orig.exo shell.npz new.exo
"""
import sys
import numpy as np
import netCDF4 as nc

src, shell, dst = sys.argv[1:4]
s = np.load(shell)
d = nc.Dataset(src)
nn0 = d.dimensions['num_nodes'].size
n1 = d.dimensions['num_el_in_blk1'].size
n2 = d.dimensions['num_el_in_blk2'].size
assert [d.variables[f'connect{i}'].elem_type for i in (1, 2)] == ['PYRAMID', 'TETRA']
names = [b''.join(r).decode().strip('\x00') for r in np.asarray(d['ss_names'][:]).astype('S1')]
assert names == ['oc5_wall', 'oset_surf'], names
npyr, ntet = len(s['pyr']), len(s['tets'])
assert s['tets'].min() >= 1 and s['tets'].max() == nn0 + len(s['newX'])

new_size = {
    'num_nodes': nn0 + len(s['newX']),
    'num_elem': n1 + n2 + npyr + ntet,
    'num_el_in_blk1': n1 + npyr,
    'num_el_in_blk2': n2 + ntet,
    'num_side_ss2': len(s['ss_el']),
}
o = nc.Dataset(dst, 'w', format=d.data_model)
o.setncatts({a: d.getncattr(a) for a in d.ncattrs()})
for k, dim in d.dimensions.items():
    o.createDimension(k, None if dim.isunlimited() else new_size.get(k, dim.size))
for k, v in d.variables.items():
    w = o.createVariable(k, v.dtype, v.dimensions)
    w.setncatts({a: v.getncattr(a) for a in v.ncattrs()})

for k, v in d.variables.items():
    if k in ('coordx', 'coordy', 'coordz'):
        o[k][:] = np.concatenate([np.asarray(v[:]), s['newX'][:, 'xyz'.index(k[-1])]])
    elif k == 'connect1':
        o[k][:n1] = np.asarray(v[:]); o[k][n1:] = s['pyr']
    elif k == 'connect2':
        o[k][:n2] = np.asarray(v[:]); o[k][n2:] = s['tets']
    elif k == 'elem_ss1':
        e = np.asarray(v[:]); o[k][:] = np.where(e > n1, e + npyr, e)
    elif k == 'elem_ss2':
        o[k][:] = n1 + npyr + n2 + s['ss_el'] + 1          # new tets follow the original tets
    elif k == 'side_ss2':
        o[k][:] = s['ss_side']
    elif 'time_step' in v.dimensions and d.dimensions['time_step'].size == 0:
        continue
    else:
        o[k][:] = v[:]
o.close(); d.close()
print('wrote', dst, new_size)
