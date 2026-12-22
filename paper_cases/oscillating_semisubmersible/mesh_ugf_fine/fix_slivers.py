"""Repair sliver tets in an Exodus II mesh by moving interior nodes (connectivity unchanged).

Pointwise's Delaunay fill leaves a few hundred nearly flat tets (min corner scaled Jacobian < 0.01)
in the isotropic region, and Pointwise 2022 has no volume sliver removal (UnstructuredSolver
"Smooth" does nothing on a block). This script moves the free vertices of each bad tet:
  - free = only tets use the node, and it is on no side set (walls, overset boundary),
    so prism layers, pyramids and boundaries are untouched;
  - candidates: points between the node and the centroid of its neighbours, and steps along the
    normal of the sliver's opposite face;
  - a move is kept only if it raises the minimum scaled Jacobian of all tets around the node.

Usage: python fix_slivers.py in.exo out.exo [threshold=0.05] [passes=6]
"""
import shutil, sys
import numpy as np
import netCDF4

CORN = [(0, 1, 2, 3), (1, 2, 0, 3), (2, 0, 1, 3), (3, 0, 2, 1)]   # corner, then 3 edge ends (right-handed)

def sj_tets(X, c):
    """min corner scaled Jacobian per tet; X (n,3), c (m,4)"""
    q = np.full(len(c), np.inf)
    for a, b, e, f in CORN:
        e1 = X[c[:, b]] - X[c[:, a]]; e2 = X[c[:, e]] - X[c[:, a]]; e3 = X[c[:, f]] - X[c[:, a]]
        det = np.einsum("ij,ij->i", np.cross(e1, e2), e3)
        q = np.minimum(q, det / (np.linalg.norm(e1, axis=1) * np.linalg.norm(e2, axis=1) * np.linalg.norm(e3, axis=1) + 1e-300))
    return q

def main(fin, fout, thr=0.05, passes=6):
    d = netCDF4.Dataset(fin); d.set_auto_mask(False)
    X = np.stack([d["coordx"][:], d["coordy"][:], d["coordz"][:]], 1).astype(np.float64)
    nn = len(X)
    names = ["".join(ch.decode() for ch in r if ch) for r in d["eb_names"][:]]
    fixed = np.zeros(nn, bool)
    tets = None
    for i, n in enumerate(names):
        c = d[f"connect{i + 1}"][:].astype(np.int64) - 1
        if n.endswith("TETRA"):
            tets = c
        else:
            fixed[c.ravel()] = True               # prism / pyramid / hex nodes stay put
    # side-set nodes: all nodes of the boundary elements' faces would be exact; using every node of
    # every element on a side set is stricter (also fixes the opposite vertex) and simpler
    for k in range(d.dimensions["num_side_sets"].size):
        el = d[f"elem_ss{k + 1}"][:].astype(np.int64) - 1
        offs = 0
        for i, n in enumerate(names):
            ne = d.dimensions[f"num_el_in_blk{i + 1}"].size
            m = (el >= offs) & (el < offs + ne)
            if m.any():
                fixed[(d[f"connect{i + 1}"][:].astype(np.int64)[el[m] - offs] - 1).ravel()] = True
            offs += ne
    d.close()
    # node -> tets (CSR)
    order = np.argsort(tets.ravel(), kind="stable")
    cnt = np.bincount(tets.ravel(), minlength=nn)
    ptr = np.concatenate([[0], np.cumsum(cnt)])
    tet_of = order // 4
    def ring(v):
        return tet_of[ptr[v]:ptr[v + 1]]
    q = sj_tets(X, tets)
    print(f"tets {len(tets)}, min SJ {q.min():.4g}, <0.01: {(q < 0.01).sum()}, <0.02: {(q < 0.02).sum()}, <{thr}: {(q < thr).sum()}; "
          f"free nodes {(~fixed).sum()} of {nn}")
    ts = np.array([0.15, 0.3, 0.5, 0.75, 1.0])
    rng = np.random.default_rng(0)
    for p in range(passes):
        bad = np.where(q < thr)[0]
        bad = bad[np.argsort(q[bad])]
        moved = 0
        for t in bad:
            if q[t] >= thr:
                continue
            for j in range(4):
                v = tets[t, j]
                if fixed[v]:
                    continue
                R = ring(v)
                q0 = q[R].min()
                nb = np.unique(tets[R].ravel()); nb = nb[nb != v]
                lap = X[nb].mean(0)
                # normal of the opposite face of this tet, oriented away from that face
                o = [tets[t, k] for k in range(4) if k != j]
                nrm = np.cross(X[o[1]] - X[o[0]], X[o[2]] - X[o[0]]); nrm /= np.linalg.norm(nrm) + 1e-300
                if np.dot(X[v] - X[o[0]], nrm) < 0:
                    nrm = -nrm
                h = np.mean([np.linalg.norm(X[a] - X[v]) for a in o])
                cands = [X[v] + s * (lap - X[v]) for s in ts] + [X[v] + s * h * nrm for s in (0.05, 0.1, 0.2, 0.3)] \
                      + [X[v] + 0.5 * (lap - X[v]) + s * h * nrm for s in (0.1, 0.2)] \
                      + list(X[v] + rng.normal(size=(24, 3)) * 0.15 * h)
                x0 = X[v].copy(); best, bq = None, q0
                for cpt in cands:
                    X[v] = cpt
                    qq = sj_tets(X, tets[R]).min()
                    if qq > bq + 1e-6:
                        best, bq = cpt.copy(), qq
                X[v] = best if best is not None else x0
                if best is not None:
                    q[R] = sj_tets(X, tets[R]); moved += 1
                if q[t] >= thr:
                    break
        print(f"pass {p + 1}: moved {moved} nodes; min SJ {q.min():.4g}, <0.01: {(q < 0.01).sum()}, <0.02: {(q < 0.02).sum()}, <{thr}: {(q < thr).sum()}")
        if moved == 0:
            break
    left = np.where(q < 0.01)[0]
    if len(left):
        nfree = (~fixed[tets[left]]).sum(1)
        print(f"left with SJ < 0.01: {len(left)}; free vertices per tet: {np.bincount(nfree, minlength=5).tolist()} (0..4)")
        import os
        if os.environ.get("FIX_DEBUG"):
            for t in left[np.argsort(q[left])]:
                c0 = X[tets[t]].mean(0)
                if np.linalg.norm(c0 - np.array([0.249, 0.293, 0.13])) > 0.03: continue
                info = []
                for v in tets[t]:
                    R = ring(v); others = R[R != t]
                    info.append(f"{'F' if fixed[v] else 'f'}:{q[others].min():.3f}/{len(R)}")
                print(f"  SJ {q[t]:.4f} at {c0.round(3)} vertices {info}")
    shutil.copyfile(fin, fout)
    o = netCDF4.Dataset(fout, "a")
    for k, ax in enumerate("xyz"):
        o[f"coord{ax}"][:] = X[:, k]
    o.close()
    print("wrote", fout)

if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], a[1], float(a[2]) if len(a) > 2 else 0.05, int(a[3]) if len(a) > 3 else 6)
