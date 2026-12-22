"""Mean tet edge length in the refinement zones of an OC5 near-body Exodus mesh (model scale).
Usage: python zone_sizes.py mesh.exo [mesh2.exo ...]"""
import sys
import numpy as np
import netCDF4

ANG = np.radians([180, 60, -60])
CC = np.stack([0.57735027 * np.cos(ANG), 0.57735027 * np.sin(ANG)], 1)
# Wang et al. (2022) Table 7 boxes / 50
BOXES = [(-0.14, 0.14, -0.08, 0.08, -0.44, 0.24), (-0.90, -0.26, -0.28, 0.28, -0.46, -0.22),
         (-0.04, 0.60, 0.22, 0.78, -0.46, -0.22), (-0.04, 0.60, -0.78, -0.22, -0.46, -0.22),
         (-0.77, -0.39, -0.14, 0.14, -0.22, 0.24), (0.10, 0.48, 0.36, 0.64, -0.22, 0.24),
         (0.10, 0.48, -0.64, -0.36, -0.22, 0.24)]

def main(fn):
    d = netCDF4.Dataset(fn); d.set_auto_mask(False)
    X = np.stack([d["coordx"][:], d["coordy"][:], d["coordz"][:]], 1)
    names = ["".join(c.decode() for c in n if c).strip() for n in d["eb_names"][:]]
    k = [i for i, n in enumerate(names) if n.endswith("TETRA")][0]
    c = d[f"connect{k + 1}"][:] - 1
    cen = X[c].mean(1)
    L = np.zeros(len(c))
    for i, j in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
        L += np.linalg.norm(X[c[:, i]] - X[c[:, j]], axis=1)
    L /= 6
    x, y, z = cen.T
    dc = np.min(np.linalg.norm(cen[:, None, :2] - CC[None], axis=2), 1)
    rm = np.hypot(x, y)
    inbox = np.zeros(len(c), bool)
    for x0, x1, y0, y1, z0, z1 in BOXES:
        inbox |= (x >= x0) & (x <= x1) & (y >= y0) & (y <= y1) & (z >= z0) & (z <= z1)
    zones = {
        "HP top-edge ring (target h/64 = 1.9)": (np.abs(dc - 0.24) < 0.025) & (np.abs(z + 0.28) < 0.025),
        "HP bottom-edge ring (h/64 = 1.9)": (np.abs(dc - 0.24) < 0.025) & (np.abs(z + 0.40) < 0.025),
        "main-column bottom (h/64 = 1.9)": (rm < 0.085) & (z > -0.42) & (z < -0.26),
        "column/HP boxes, outside rings (h/16 = 7.5)": inbox & ~((np.abs(dc - 0.24) < 0.03) & ((np.abs(z + 0.28) < 0.03) | (np.abs(z + 0.40) < 0.03))),
        "free-surface slab |z|<0.1, outside boxes (h/8 = 15)": (np.abs(z) < 0.1) & ~inbox,
        "rest (h/4 = 30)": (np.abs(z) > 0.15) & ~inbox & (rm < 1.05),
    }
    print(fn, f"{len(c)} tets")
    for k, m in zones.items():
        if m.any():
            e = 1e3 * L[m]
            print(f"  {k:52s} {m.sum():10d} tets  mean edge median {np.median(e):6.2f}  p10 {np.percentile(e, 10):6.2f}  p90 {np.percentile(e, 90):6.2f} mm")

if __name__ == "__main__":
    for f in sys.argv[1:]:
        main(f)
