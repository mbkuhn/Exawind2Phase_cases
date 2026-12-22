"""Sanity checks of an Exodus mesh exported by oc5_nearbody.glf.

Checks positive element volumes (TETRA, PYRAMID, WEDGE, HEX), unused nodes, closure of each
side set (|sum n dA| ~ 0 for a closed surface), side-set areas, and the first-layer height on
the wall side set (distance from wall nodes to their nearest off-wall neighbour).
Usage: python check_exo.py mesh.exo
"""
import sys
import numpy as np
import netCDF4

# Exodus face node orderings (0-based) for each element type
FACES = {
    "TETRA":   [[0, 1, 3], [1, 2, 3], [0, 3, 2], [0, 2, 1]],
    "PYRAMID": [[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4], [0, 3, 2, 1]],
    "WEDGE":   [[0, 1, 4, 3], [1, 2, 5, 4], [0, 3, 5, 2], [0, 2, 1], [3, 4, 5]],
    "HEX":     [[0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [0, 4, 7, 3], [0, 3, 2, 1], [4, 5, 6, 7]],
}
# tetra decompositions for signed volumes
TETS = {
    "TETRA":   [[0, 1, 2, 3]],
    "PYRAMID": [[0, 1, 2, 4], [0, 2, 3, 4]],
    "WEDGE":   [[0, 1, 2, 3], [1, 2, 3, 4], [2, 3, 4, 5]],
    "HEX":     [[0, 1, 3, 4], [1, 2, 3, 6], [1, 3, 4, 6], [3, 4, 6, 7], [1, 4, 5, 6]],
}

def name(arr):
    return ["".join(c.decode() for c in n if c).strip() for n in arr]

def main(fn):
    d = netCDF4.Dataset(fn)
    d.set_auto_mask(False)
    X = np.stack([d["coordx"][:], d["coordy"][:], d["coordz"][:]], 1)
    blocks = name(d["eb_names"][:])
    ssn = name(d["ss_names"][:])
    print(f"{fn}: {len(X)} nodes, extents {X.min(0)} .. {X.max(0)}")
    used = np.zeros(len(X), bool)
    conn, offs, types, ok = [], [], [], True
    off = 0
    for i, b in enumerate(blocks):
        c = d[f"connect{i + 1}"]
        et = c.elem_type.upper().rstrip("0123456789")
        et = {"TET": "TETRA", "PYRA": "PYRAMID", "HEXAHEDRON": "HEX"}.get(et, et)
        cc = c[:] - 1
        used[cc.ravel()] = True
        vol = np.zeros(len(cc))
        for t in TETS[et]:
            a, b_, c_, e = (X[cc[:, k]] for k in t)
            vol += np.einsum("ij,ij->i", np.cross(b_ - a, c_ - a), e - a) / 6.0
        nneg = int((vol <= 0).sum())
        ok &= nneg == 0
        print(f"  block {b:14s} {et:8s} {len(cc):10d} elems, volume {vol.sum():.6f} m^3, "
              f"min {vol.min():.3e}, non-positive {nneg}")
        conn.append(cc); offs.append(off); types.append(et); off += len(cc)
    print(f"  unused nodes: {(~used).sum()}")
    offs = np.array(offs + [off])
    for k, s in enumerate(ssn):
        el = d[f"elem_ss{k + 1}"][:] - 1
        sd = d[f"side_ss{k + 1}"][:] - 1
        A = np.zeros(3); area = 0.0; wall_nodes = []
        for bi in range(len(blocks)):
            m = (el >= offs[bi]) & (el < offs[bi + 1])
            if not m.any():
                continue
            cc = conn[bi][el[m] - offs[bi]]
            for side in np.unique(sd[m]):
                ms = sd[m] == side
                f = cc[ms][:, FACES[types[bi]][side]]
                P = X[f]
                if f.shape[1] == 3:
                    n = 0.5 * np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
                else:
                    n = 0.5 * np.cross(P[:, 2] - P[:, 0], P[:, 3] - P[:, 1])
                A += n.sum(0); area += np.linalg.norm(n, axis=1).sum()
                wall_nodes.append(f.ravel())
        print(f"  sideset {s:10s} {len(el):9d} faces, area {area:.5f} m^2, |sum n dA| {np.linalg.norm(A):.2e}")
        if s == "oc5_wall":
            wn = np.unique(np.concatenate(wall_nodes))
            iswall = np.zeros(len(X), bool); iswall[wn] = True
            # first off-wall neighbour distance via element edges of cells touching the wall
            h = np.full(len(X), np.inf)
            for cc in conn:
                tw = iswall[cc]
                sel = tw.any(1) & ~tw.all(1)
                for i in range(cc.shape[1]):
                    for j in range(cc.shape[1]):
                        if i == j:
                            continue
                        a, b_ = cc[sel, i], cc[sel, j]
                        mm = iswall[a] & ~iswall[b_]
                        dist = np.linalg.norm(X[b_[mm]] - X[a[mm]], axis=1)
                        np.minimum.at(h, a[mm], dist)
            hw = h[wn][np.isfinite(h[wn])]
            print(f"  first off-wall node distance on oc5_wall [mm]: min {1e3 * hw.min():.4f}, "
                  f"median {1e3 * np.median(hw):.4f}, p99 {1e3 * np.percentile(hw, 99):.4f}")
    print("OK" if ok else "NEGATIVE VOLUMES FOUND")

if __name__ == "__main__":
    main(sys.argv[1])
