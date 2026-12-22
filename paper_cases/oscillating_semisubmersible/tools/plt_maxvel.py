"""Locate the cells that set the Kynema-SGF convective time step in AMReX plotfiles.

Kynema-SGF (incflo_compute_dt.cpp) uses, over unmasked cells (mask_cell = 1),
    rate = max(|u|/dx, |v|/dy, |w|/dz)                       everywhere, and
    rate = 2 (|u|/dx + |v|/dy + |w|/dz)                       in the VOF interface band,
with dt = cfl / max(rate).

Usage:
  python plt_maxvel.py [--top N] plt...           box-level bound from Cell_H min/max (fast)
  python plt_maxvel.py --cells [--top N] plt...   cell-level, reads the top boxes' data
"""
import os
import re
import sys
import numpy as np


def read_header(p):
    L = open(os.path.join(p, 'Header')).read().split('\n')
    nv = int(L[1]); names = L[2:2 + nv]; i = 2 + nv
    t = float(L[i + 1]); fl = int(L[i + 2]); lo = np.array(L[i + 3].split(), float)
    dx = [np.array(L[i + 8 + l].split(), float) for l in range(fl + 1)]
    return names, t, fl, lo, dx


def read_cellh(p, lev):
    s = open(os.path.join(p, f'Level_{lev}', 'Cell_H')).read()
    boxes = np.array([[int(v) for v in (a + ',' + b).split(',')]
                      for a, b in re.findall(r'\(\(([-\d,]+)\) \(([-\d,]+)\)', s)])
    blocks = re.split(r'\n(\d+),(\d+)\n', s)
    nb = int(blocks[1])
    mn = np.array([l.rstrip(',').split(',') for l in blocks[3].strip().split('\n')[:nb]], float)
    mx = np.array([l.rstrip(',').split(',') for l in blocks[6].strip().split('\n')[:nb]], float)
    return boxes[:nb], mn, mx


def read_fab(p, lev, k):
    """Return (lo, data[ncomp, nz, ny, nx]) of box k at level lev."""
    s = open(os.path.join(p, f'Level_{lev}', 'Cell_H')).read()
    fname, off = re.findall(r'FabOnDisk: (\S+) (\d+)', s)[k]
    with open(os.path.join(p, f'Level_{lev}', fname), 'rb') as f:
        f.seek(int(off)); hdr = f.readline().decode()
        # AMReX RealDescriptor byte order: (8 7 ... 1) = little-endian, (1 2 ... 8) = big-endian
        dt = '<f8' if '(8 7 6 5 4 3 2 1)' in hdr else '>f8'
        m = re.search(r'\(\(([-\d,]+)\) \(([-\d,]+)\) \([-\d,]+\)\) (\d+)', hdr)
        lo = np.array(m.group(1).split(','), int); hi = np.array(m.group(2).split(','), int)
        nc = int(m.group(3)); n = hi - lo + 1
        d = np.fromfile(f, dt, nc * n.prod()).reshape(nc, n[2], n[1], n[0])
    return lo, d


def box_bounds(p):
    names, t, fl, lo, dx = read_header(p)
    ix = {n: k for k, n in enumerate(names)}
    rows = []
    for lev in range(fl + 1):
        b, mn, mx = read_cellh(p, lev)
        a = lambda n: np.maximum(np.abs(mn[:, ix[n]]), np.abs(mx[:, ix[n]]))
        rate = 2 * (a('velocityx') / dx[lev][0] + a('velocityy') / dx[lev][1] + a('velocityz') / dx[lev][2])
        for k in range(len(b)):
            rows.append((rate[k], lev, k, b[k]))
    rows.sort(key=lambda r: -r[0])
    return names, t, lo, dx, rows


def summary(p, top):
    names, t, lo, dx, rows = box_bounds(p)
    print(f'{os.path.basename(p)} t={t:.4f}  box-bound rate {rows[0][0]:.1f} 1/s')
    for rate, lev, k, b in rows[:top]:
        x0 = lo + b[:3] * dx[lev]; x1 = lo + (b[3:6] + 1) * dx[lev]
        print(f'   L{lev} x[{x0[0]:6.2f},{x1[0]:6.2f}] y[{x0[1]:5.2f},{x1[1]:5.2f}] z[{x0[2]:5.2f},{x1[2]:5.2f}]  bound {rate:.1f}')


def cells(p, top, nbox=12):
    names, t, lo0, dx, rows = box_bounds(p)
    ix = {n: k for k, n in enumerate(names)}
    best = []
    for _, lev, k, _ in rows[:nbox]:
        blo, d = read_fab(p, lev, k)
        vx, vy, vz = (d[ix[c]] for c in ('velocityx', 'velocityy', 'velocityz'))
        vof = d[ix['vof']]; mask = d[ix['mask_cell']]
        band = (vof > 1e-6) & (vof < 1 - 1e-6)
        for ax in range(3):  # neighbour differs (approximates interface_band)
            dv = np.abs(np.diff(vof, axis=ax)) > 1e-6
            sl0 = [slice(None)] * 3; sl1 = [slice(None)] * 3
            sl0[ax] = slice(0, -1); sl1[ax] = slice(1, None)
            band[tuple(sl0)] |= dv; band[tuple(sl1)] |= dv
        h = dx[lev]
        r1 = mask * np.maximum.reduce([np.abs(vx) / h[0], np.abs(vy) / h[1], np.abs(vz) / h[2]])
        r2 = np.where(band, 2 * mask * (np.abs(vx) / h[0] + np.abs(vy) / h[1] + np.abs(vz) / h[2]), 0)
        r = np.maximum(r1, r2)
        for idx in np.argsort(-r.ravel())[:top]:
            kk, jj, ii = np.unravel_index(idx, r.shape)
            xc = lo0 + (blo + np.array([ii, jj, kk]) + 0.5) * h
            best.append((r[kk, jj, ii], lev, *xc, vx[kk, jj, ii], vy[kk, jj, ii], vz[kk, jj, ii],
                         vof[kk, jj, ii], d[ix['iblank_cell'], kk, jj, ii], mask[kk, jj, ii], 'y' if band[kk, jj, ii] else 'n'))
    best.sort(key=lambda r: -r[0])
    print(f'{os.path.basename(p)} t={t:.4f}: dt for CFL 0.95 = {0.95 / best[0][0]:.4f}')
    print('    rate lev      x      y      z       u      v      w    vof iblank mask band')
    for r in best[:top]:
        print('  %6.1f  L%d %6.3f %6.3f %6.3f  %6.3f %6.3f %6.3f  %5.3f %4.0f %4.0f    %s' % r)


def main():
    args = sys.argv[1:]
    top, do_cells = 3, False
    if '--cells' in args:
        do_cells = True; args.remove('--cells')
    if '--top' in args:
        i = args.index('--top'); top = int(args[i + 1]); del args[i:i + 2]
    for p in args:
        (cells if do_cells else summary)(p, top)


if __name__ == '__main__':
    main()
