"""Sanity checks for a merged OC5 UGF exodus mesh: positive element volumes, closed sidesets.

Usage: python check_mesh.py mesh.exo
"""
import sys
import numpy as np
import netCDF4 as nc

d = nc.Dataset(sys.argv[1])
X = np.column_stack([np.asarray(d[c][:]) for c in ('coordx', 'coordy', 'coordz')])
print('nodes', len(X), 'bbox', np.round([X[:, i].min() for i in range(3)], 4), np.round([X[:, i].max() for i in range(3)], 4))
con = [np.asarray(d['connect1'][:]) - 1, np.asarray(d['connect2'][:]) - 1]
used = np.zeros(len(X), bool)
tot = 0.0
for c, kind in zip(con, ('pyr', 'tet')):
    used[c.ravel()] = True
    P = X[c]
    if kind == 'tet':
        v = np.einsum('ij,ij->i', np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]), P[:, 3] - P[:, 0]) / 6
    else:
        v = np.einsum('ij,ij->i', np.cross(P[:, 2] - P[:, 0], P[:, 3] - P[:, 1]), P[:, 4] - P[:, 0]) / 6
    print(f'{kind}: n {len(c)}, vol min {v.min():.3e}, n<=0 {(v <= 0).sum()}, sum {v.sum():.4f}')
    tot += v.sum()
print(f'total volume {tot:.4f} m3, unused nodes {(~used).sum()}')
PYR = {1: [0, 1, 4], 2: [1, 2, 4], 3: [2, 3, 4], 4: [3, 0, 4], 5: [0, 3, 2, 1]}
TET = {1: [0, 1, 3], 2: [1, 2, 3], 3: [0, 3, 2], 4: [0, 2, 1]}
n1 = len(con[0])
names = [b''.join(r).decode().strip('\x00') for r in np.asarray(d['ss_names'][:]).astype('S1')]
for k, nm in enumerate(names, 1):
    el = np.asarray(d[f'elem_ss{k}'][:]) - 1; sd = np.asarray(d[f'side_ss{k}'][:])
    nA = np.zeros(3); area = 0.0; zmin, zmax, rmax = 1e9, -1e9, 0
    for e, s in zip(el, sd):
        f = con[0][e][PYR[s]] if e < n1 else con[1][e - n1][TET[s]]
        P = X[f]
        a = 0.5 * (np.cross(P[1] - P[0], P[2] - P[0]) + (np.cross(P[2] - P[0], P[3] - P[0]) if len(f) == 4 else 0))
        nA += a; area += np.linalg.norm(a)
    nodes = np.unique(np.concatenate([(con[0][e][PYR[s]] if e < n1 else con[1][e - n1][TET[s]]) for e, s in zip(el, sd)]))
    P = X[nodes]
    print(f'{nm}: faces {len(el)}, area {area:.4f}, |sum n dA| {np.linalg.norm(nA):.2e}, '
          f'z {P[:, 2].min():.3f}..{P[:, 2].max():.3f}, r max {np.hypot(P[:, 0], P[:, 1]).max():.4f}')
