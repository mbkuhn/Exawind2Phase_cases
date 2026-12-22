"""Mesh a tet shell that enlarges the OC5 Kynema-UGF overset cylinder.

The original Pointwise mesh (oc5-pointwise-delaunay.exo) ends on a cylinder r = 1.1 m,
z = -0.6..0.45 (sideset oset_surf: 26814 pyramid quad bases + 474 tet faces). The interior
mesh is kept unchanged; this script builds the region between that cylinder and a larger
one:
  * each oset_surf quad gets an outward pyramid cap (conforming to the quad), and
  * the gap between the caps/triangles and the new outer cylinder is filled with tets.

Input : osetsurf.npz from extract.py (tris, quads as 1-based exodus node ids; X, ids)
Output: shell.npz with new node coords and new pyramids/tets/outer faces in global 1-based
        node ids (new nodes numbered from num_nodes_orig + 1), consumed by merge_shell.py.

Usage: python mesh_shell.py osetsurf.npz shell.npz NUM_NODES_ORIG [R ZLO ZTOP H_FAR H_FS]
"""
import sys
import numpy as np
import gmsh

src, out, nn0 = sys.argv[1], sys.argv[2], int(sys.argv[3])
R, ZLO, ZTOP, H_FAR, H_FS = (float(v) for v in (sys.argv[4:9] or (1.6, -0.95, 0.6, 0.03, 0.015)))
FS_BAND, FS_RAMP = 0.12, 0.30  # h = H_FS for |z| < FS_BAND, linear to H_FAR at |z| = FS_RAMP

z = np.load(src)
ids = z['ids']; X = z['X']
loc = {int(g): k for k, g in enumerate(ids)}
tris = np.vectorize(loc.get)(z['tris']); quads = np.vectorize(loc.get)(z['quads'])

# ---- pyramid caps on quads (apex along outward normal) ---------------------------------
zc = 0.5 * (X[:, 2].min() + X[:, 2].max())
P = X[quads]; cen = P.mean(1)
nrm = np.cross(P[:, 2] - P[:, 0], P[:, 3] - P[:, 1])
nrm /= np.linalg.norm(nrm, axis=1)[:, None]
out_dir = cen - np.array([0.0, 0.0, zc])
flip = np.einsum('ij,ij->i', nrm, out_dir) < 0
nrm[flip] *= -1
emin = np.min(np.linalg.norm(P - np.roll(P, 1, axis=1), axis=2), axis=1)
apex = cen + nrm * (0.5 * emin)[:, None]
na = len(apex)
apex_loc = len(X) + np.arange(na)              # local indices of apex nodes
Xs = np.vstack([X, apex])
# inner discrete surface: original tris + 4 cap triangles per quad
cap = np.concatenate([np.column_stack([quads[:, i], quads[:, (i + 1) % 4], apex_loc]) for i in range(4)])
inner_tris = np.vstack([tris, cap])
print(f'inner surface: {len(tris)} tris + {len(cap)} cap tris, {na} apexes')


def size_field():
    f = gmsh.model.mesh.field.add('MathEval')
    s = f'Min({H_FAR}, Max({H_FS}, {H_FS} + ({H_FAR}-{H_FS})*(Fabs(z)-{FS_BAND})/({FS_RAMP}-{FS_BAND})))'
    gmsh.model.mesh.field.setString(f, 'F', s)
    gmsh.model.mesh.field.setAsBackgroundMesh(f)
    gmsh.option.setNumber('Mesh.MeshSizeFromPoints', 0)
    gmsh.option.setNumber('Mesh.MeshSizeFromCurvature', 0)


gmsh.initialize()
gmsh.option.setNumber('General.Terminal', 1)
gmsh.option.setNumber('General.NumThreads', 0)
# ---- step 1: outer cylinder surface mesh -----------------------------------------------
gmsh.model.add('outer')
gmsh.model.occ.addCylinder(0, 0, ZLO, 0, 0, ZTOP - ZLO, R)
gmsh.model.occ.synchronize()
size_field()
gmsh.option.setNumber('Mesh.MeshSizeExtendFromBoundary', 0)
gmsh.model.mesh.generate(2)
otag, oxyz, _ = gmsh.model.mesh.getNodes()
oX = oxyz.reshape(-1, 3)
omap = {int(t): k for k, t in enumerate(otag)}
_, onodes = gmsh.model.mesh.getElementsByType(2)
otris = np.vectorize(omap.get)(onodes.reshape(-1, 3).astype(np.int64))
used = np.unique(otris)
remap = -np.ones(len(oX), int); remap[used] = np.arange(len(used))
oX = oX[used]; otris = remap[otris]
print(f'outer surface: {len(otris)} tris, {len(oX)} nodes')
gmsh.model.remove()

# ---- step 2: discrete shell volume ------------------------------------------------------
gmsh.model.add('shell')
s_in = gmsh.model.addDiscreteEntity(2)
s_out = gmsh.model.addDiscreteEntity(2)
nin = len(Xs)
gmsh.model.mesh.addNodes(2, s_in, np.arange(1, nin + 1), Xs.ravel())
gmsh.model.mesh.addNodes(2, s_out, np.arange(nin + 1, nin + len(oX) + 1), oX.ravel())
gmsh.model.mesh.addElementsByType(s_in, 2, [], (inner_tris + 1).ravel())
gmsh.model.mesh.addElementsByType(s_out, 2, [], (otris + nin + 1).ravel())
gmsh.model.mesh.createTopology()
l_out = gmsh.model.geo.addSurfaceLoop([s_out])
l_in = gmsh.model.geo.addSurfaceLoop([s_in])
gmsh.model.geo.addVolume([l_out, l_in])
gmsh.model.geo.synchronize()
size_field()
gmsh.option.setNumber('Mesh.MeshSizeExtendFromBoundary', 1)
gmsh.option.setNumber('Mesh.Algorithm3D', 10)  # HXT
gmsh.model.mesh.generate(3)
ntag, nxyz, _ = gmsh.model.mesh.getNodes()
_, tnodes = gmsh.model.mesh.getElementsByType(4)
tets = tnodes.reshape(-1, 4).astype(np.int64)
gmsh.finalize()

allX = np.zeros((int(ntag.max()) + 1, 3)); allX[ntag.astype(np.int64)] = nxyz.reshape(-1, 3)
# check gmsh preserved the surface nodes it was given
assert np.allclose(allX[1:nin + 1], Xs), 'inner surface nodes moved'

# ---- global numbering: original surface nodes keep exodus ids, others appended ----------
ntot = int(ntag.max())
gid = np.zeros(ntot + 1, np.int64)
gid[1:len(X) + 1] = ids                                   # original nodes
new_tags = np.arange(len(X) + 1, ntot + 1)                # apexes, outer, interior
gid[new_tags] = nn0 + np.arange(1, len(new_tags) + 1)
newX = allX[new_tags]


def orient_tets(t):
    p = allX[t]
    vol = np.einsum('ij,ij->i', np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 3] - p[:, 0])
    t = t.copy(); t[vol < 0] = t[vol < 0][:, [0, 2, 1, 3]]
    return t, np.abs(vol) / 6


tets, tvol = orient_tets(tets)
# pyramids: base = quad (in original ids), apex new; base ordered so (n1-n0)x(n2-n0) points to apex
pyr = np.column_stack([quads + 1, apex_loc + 1])  # gmsh tags (1-based local)
p = allX[pyr]
pv = np.einsum('ij,ij->i', np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 4] - p[:, 0])
pyr[pv < 0] = pyr[pv < 0][:, [0, 3, 2, 1, 4]]

# outer sideset: tet faces on the outer cylinder (exodus tet sides)
TET = {1: [0, 1, 3], 2: [1, 2, 3], 3: [0, 3, 2], 4: [0, 2, 1]}
def face_keys(f):
    f = np.sort(f, axis=1)
    return f[:, 0] * (ntot + 1) ** 2 + f[:, 1] * (ntot + 1) + f[:, 2]


okeys = face_keys(otris + nin + 1)
ikeys = face_keys(inner_tris + 1)
ss_el, ss_side, inner_hits = [], [], 0
for s, f in TET.items():
    k = face_keys(tets[:, f])
    m = np.isin(k, okeys)
    ss_el.append(np.nonzero(m)[0]); ss_side.append(np.full(m.sum(), s))
    inner_hits += np.isin(k, ikeys).sum()
assert inner_hits == len(inner_tris), f'inner surface not conforming: {inner_hits} of {len(inner_tris)}'
ss_el = np.concatenate(ss_el); ss_side = np.concatenate(ss_side)
print(f'shell: {len(tets)} tets, {len(pyr)} pyramids, {len(newX)} new nodes, '
      f'{len(ss_el)} outer faces (expected {len(otris)})')
pvol = np.abs(np.einsum('ij,ij->i', np.cross(allX[pyr[:, 2]] - allX[pyr[:, 0]], allX[pyr[:, 3]] - allX[pyr[:, 1]]),
                        allX[pyr[:, 4]] - allX[pyr[:, 0]])) / 6
# tet quality: normalized volume / rms edge^3 (1 for a regular tet)
e = np.stack([np.linalg.norm(allX[tets[:, i]] - allX[tets[:, j]], axis=1)
              for i, j in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))], 1)
q = 6 * np.sqrt(2) * tvol / np.sqrt((e**2).mean(1))**3
print(f'tet quality (1 = regular): min {q.min():.3f}, 0.1% {np.percentile(q, 0.1):.3f}, median {np.median(q):.3f}')
print(f'shell volume tets {tvol.sum():.4f} + caps {pvol.sum():.4f} = {tvol.sum() + pvol.sum():.4f} m3 '
      f'(analytic {np.pi*R**2*(ZTOP-ZLO) - np.pi*1.1**2*1.05:.4f})')
np.savez(out, newX=newX, tets=gid[tets], pyr=gid[pyr], ss_el=ss_el, ss_side=ss_side,
         params=np.array([R, ZLO, ZTOP, H_FAR, H_FS]))
