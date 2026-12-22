"""Exact CAD (STEP) of the Kynema-UGF near-body fluid region for the OC5/OC6 DeepCwind semisubmersible.

Model scale 1:50, still-water level z = 0, upstream offset column on the -x axis (same frame as
oc5-pointwise-delaunay.exo). The fluid region is the overset cylinder (radius R_OUT, z in
[Z_BOT, Z_TOP]) minus the fused floater. Member dimensions follow the OC4/OC5 definition
(Robertson et al. 2014, NREL/TP-5000-60601) and were checked against the wall of the existing
UGF mesh (pontoon/brace axes and radii fitted to < 0.1 mm).

Usage:  python make_oc5_step.py [out.step]      (needs gmsh >= 4.11 with OpenCASCADE)
"""
import math, sys
import gmsh

S = 1.0 / 50.0                      # Froude scale
# --- floater (full-scale dimensions x S) ------------------------------------------------
R_OFF   = 28.867513 * S             # offset-column centre radius (50 m / sqrt 3)
ANG     = (180.0, 60.0, -60.0)      # offset-column azimuths (deg); upstream on -x
D_MAIN, Z_MAIN = 6.5 * S, (-20.0 * S, 10.0 * S)
D_UP,   Z_UP   = 12.0 * S, (-14.0 * S, 12.0 * S)
D_BASE, Z_BASE = 24.0 * S, (-20.0 * S, -14.0 * S)
D_MEM          = 1.6 * S            # pontoons and cross braces
Z_PON_UP, Z_PON_LO = 10.0 * S, -17.0 * S
BRACE = ((D_MAIN / 2, -16.2 * S), (R_OFF - D_UP / 2, 9.13 * S))   # (radius, z) at main / offset column surfaces
FILLET_OFFSET  = False              # also fillet the brace junctions at the offset columns? They lie above Z_OFF,
                                    # where the mesh has no prism layers, so the fillets are not needed (v4-v6 had them)
R_FILLET       = 0.008              # fillet radius at the brace/column junctions (0.4 m full scale; 4 mm through v10);
                                    # the 38 deg concave corner on the upper side of each brace left no room
                                    # for T-Rex prism layers, and Kynema-UGF blew up on the flat cells there
R_CREVICE_FILL = 0.030              # sphere centred where the upper-pontoon and brace axes cross (14 mm inside each
                                    # offset column). The two equal-radius cylinders meet along knife-edge crevices on
                                    # their flanks (z ~ 0.19, all dry); Kynema-UGF blew up there with any fine mesh
                                    # (v6, v7). The sphere fills them; 0 = no fill
R_LOWER_FILL   = 0.030              # same fill at the main column, centred where the lower-pontoon and brace axes cross
                                    # (12 mm inside the column, z = -0.34). These three junctions are wet; the cells on
                                    # their flanks (SJ 0.004) are where mesh v10 blew up (job 20379077). 0 = no fill
Z_AIR          = 0.12               # floater faces are split at this height; above it everything stays dry
                                    # (LC2.3: surge only, no waves), and the mesh may use a coarser wall
                                    # treatment there (oc5_nearbody.glf). None = no split
# --- overset (near-body) region -----------------------------------------------------------
R_OUT, Z_BOT, Z_TOP = 1.1, -0.6, 0.45
Z_OFF          = 0.14               # second split: above it the glyph script grows no prism layers at all
                                    # (as in the original coarse mesh); None = no second split
BOX = None                          # (x0, x1, y0, y1, z0, z1): box test region instead of the overset cylinder

def cyl(p0, p1, r):
    d = [b - a for a, b in zip(p0, p1)]
    return (3, gmsh.model.occ.addCylinder(*p0, *d, r))

def make_floater():
    """Fused floater solid in the current gmsh model."""
    occ = gmsh.model.occ
    parts = [cyl((0, 0, Z_MAIN[0]), (0, 0, Z_MAIN[1]), D_MAIN / 2)]
    cen = [(R_OFF * math.cos(math.radians(a)), R_OFF * math.sin(math.radians(a))) for a in ANG]
    for (x, y) in cen:
        parts.append(cyl((x, y, Z_UP[0]), (x, y, Z_UP[1]), D_UP / 2))
        parts.append(cyl((x, y, Z_BASE[0]), (x, y, Z_BASE[1]), D_BASE / 2))
    rm = D_MEM / 2
    for i, (x, y) in enumerate(cen):
        u = (x / R_OFF, y / R_OFF)
        # Y pontoons (radial, main column -> offset column), extended into both columns
        for z, rin in ((Z_PON_UP, R_OFF - D_UP / 4), (Z_PON_LO, R_OFF - D_BASE / 4)):
            parts.append(cyl((0, 0, z), (u[0] * rin, u[1] * rin, z), rm))
        # cross brace (radial plane), extended 5 mm past both column surfaces along its axis
        (r0, z0), (r1, z1) = BRACE
        L = math.hypot(r1 - r0, z1 - z0); e = 0.005 / L
        ra, za = r0 - e * (r1 - r0), z0 - e * (z1 - z0)
        rb, zb = r1 + e * (r1 - r0), z1 + e * (z1 - z0)
        parts.append(cyl((u[0] * ra, u[1] * ra, za), (u[0] * rb, u[1] * rb, zb), rm))
        # crevice fill: sphere on the point where the brace axis reaches the upper-pontoon height
        if R_CREVICE_FILL > 0:
            rc = r0 + (Z_PON_UP - z0) / (z1 - z0) * (r1 - r0)
            parts.append((3, occ.addSphere(u[0] * rc, u[1] * rc, Z_PON_UP, R_CREVICE_FILL)))
        # the same at the main column, where the brace axis reaches the lower-pontoon height
        if R_LOWER_FILL > 0:
            rc = r0 + (Z_PON_LO - z0) / (z1 - z0) * (r1 - r0)
            parts.append((3, occ.addSphere(u[0] * rc, u[1] * rc, Z_PON_LO, R_LOWER_FILL)))
        # delta pontoons between neighbouring offset columns (centre to centre)
        (x2, y2) = cen[(i + 1) % 3]
        for z in (Z_PON_UP, Z_PON_LO):
            parts.append(cyl((x, y, z), (x2, y2, z), rm))
    floater, _ = occ.fuse([parts[0]], parts[1:])
    occ.synchronize()
    if R_FILLET > 0:
        # fillet the curves shared by a brace face and a column face (main or offset column)
        (r0, z0), (r1, z1) = BRACE
        def kind(f):
            (u0, v0), (u1, v1) = [gmsh.model.getParametrizationBounds(2, f)[k] for k in (0, 1)]
            p = gmsh.model.getValue(2, f, [(u0 + u1) / 2, (v0 + v1) / 2])
            if abs(math.hypot(p[0], p[1]) - D_MAIN / 2) < 1e-4:
                return "col"
            for (x, y) in cen:
                if abs(math.hypot(p[0] - x, p[1] - y) - D_UP / 2) < 1e-4 and p[2] > Z_UP[0]:
                    return "col"
            r, z = math.hypot(p[0], p[1]), p[2]
            ax = (r1 - r0, z1 - z0); L = math.hypot(*ax)
            dist = abs((r - r0) * ax[1] - (z - z0) * ax[0]) / L   # distance in the radial plane
            az = math.degrees(math.atan2(p[1], p[0]))
            if dist < rm + 1e-4 and any(abs((az - a + 180) % 360 - 180) < 3 for a in ANG):
                return "brace"
            return None
        def mid(c):
            bb = gmsh.model.getBoundingBox(1, c)
            return [(bb[i] + bb[i + 3]) / 2 for i in range(3)]
        def junctions():
            """Brace/column curves on the acute (about 38 deg) side of each brace: above the brace at
            the main column, below it at the offset columns. The obtuse sides need no fillet, and at
            the offset columns they merge with the upper pontoons, where OpenCASCADE cannot fillet."""
            faces = {f: kind(f) for (_, f) in gmsh.model.getEntities(2)}
            cs = {}
            for k in ("brace", "col"):
                cs[k] = set()
                for f, kk in faces.items():
                    if kk == k:
                        cs[k] |= {abs(c) for c in gmsh.model.getAdjacencies(2, f)[1]}
            out = []
            for c in sorted(cs["brace"] & cs["col"]):
                x, y, z = mid(c)
                at_main = math.hypot(x, y) < (r0 + r1) / 2
                if (at_main and z > z0) or (not at_main and z < z1 and FILLET_OFFSET):
                    out.append(c)
            return out
        # one curve at a time (filleting several at once fails in OpenCASCADE); a fillet runs along
        # tangent-continuous neighbours, so one call can consume several curves. Curves that cannot be
        # filleted (short leftovers next to the fillet ends) are reported and left sharp.
        n, skipped = 0, []
        for _ in range(60):
            cs = [c for c in junctions() if all(math.dist(mid(c), m) > 1e-4 for m in skipped)]
            if not cs:
                break
            try:
                # removeVolume=False: a failed fillet must not delete the solid
                new = occ.fillet([v for (_, v) in floater], cs[:1], [R_FILLET], removeVolume=False)
                occ.remove(floater, recursive=True)
                floater = new
                n += 1
            except Exception:
                skipped.append(mid(cs[0]))
            occ.synchronize()
        print(f"filleted {n} brace/column junctions (acute side) with r = {R_FILLET * 1e3:.1f} mm; "
              f"left sharp: {[[round(v, 4) for v in m] for m in skipped]}")
    # split into slabs at Z_AIR and Z_OFF; the fluid region cut by all of them keeps the split
    # lines on every floater face that crosses those heights
    for zs in [z for z in (Z_AIR, Z_OFF) if z is not None]:
        top = [(3, occ.addBox(-2, -2, zs, 4, 4, 2))]
        top2 = [(3, occ.addBox(-2, -2, zs, 4, 4, 2))]
        lo, _ = occ.cut(floater, top, removeObject=False, removeTool=True)
        hi, _ = occ.intersect(floater, top2, removeObject=True, removeTool=True)
        floater = lo + hi
        occ.synchronize()
    return floater

def build(out):
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    # check: displaced volume below z = 0 (separate model, so nothing extra ends up in the STEP file)
    gmsh.model.add("check")
    sub, _ = occ.intersect(make_floater(), [(3, occ.addBox(-2, -2, -2, 4, 4, 2))])
    occ.synchronize()
    disp = sum(occ.getMass(*v) for v in sub)
    print(f"displaced volume below SWL {disp:.6f} m^3 model = {disp * 50**3:.1f} m^3 full scale "
          f"(OC4/OC5 design 13917; OC6 Phase Ia as-built 14039.8)")
    gmsh.model.remove()
    # fluid region = overset cylinder minus floater
    gmsh.model.add("oc5")
    floater = make_floater()
    if BOX is None:
        outer = cyl((0, 0, Z_BOT), (0, 0, Z_TOP), R_OUT)
    else:
        x0, x1, y0, y1, z0, z1 = BOX
        outer = (3, occ.addBox(x0, y0, z0, x1 - x0, y1 - y0, z1 - z0))
    occ.cut([outer], floater)
    occ.removeAllDuplicates()
    occ.synchronize()
    vols = gmsh.model.getEntities(3)
    assert len(vols) == 1, vols
    vf = occ.getMass(*vols[0])
    v_out = math.pi * R_OUT**2 * (Z_TOP - Z_BOT) if BOX is None else (BOX[1]-BOX[0])*(BOX[3]-BOX[2])*(BOX[5]-BOX[4])
    print(f"fluid volume {vf:.6f} m^3, floater volume inside region {v_out - vf:.6f} m^3, "
          f"{len(gmsh.model.getEntities(2))} faces, {len(gmsh.model.getEntities(1))} edges")
    # Note: the STEP header says millimetres, but the numbers are metres. Pointwise keeps the numbers
    # as written (do not set FileUnits on import), so the grid comes out in metres.
    gmsh.write(out)
    gmsh.finalize()

if __name__ == "__main__":
    # python make_oc5_step.py [out.step] [--box x0 x1 y0 y1 z0 z1] [--zair Z|none]
    a = sys.argv[1:]
    if "--box" in a:
        i = a.index("--box"); BOX = tuple(float(v) for v in a[i + 1:i + 7]); del a[i:i + 7]
    if "--offset-fillet" in a:
        FILLET_OFFSET = True; a.remove("--offset-fillet")
    if "--no-offset-fillet" in a:
        FILLET_OFFSET = False; a.remove("--no-offset-fillet")
    if "--zoff" in a:
        i = a.index("--zoff"); Z_OFF = None if a[i + 1] == "none" else float(a[i + 1]); del a[i:i + 2]
    if "--fill" in a:
        i = a.index("--fill"); R_CREVICE_FILL = float(a[i + 1]); del a[i:i + 2]
    if "--fillet" in a:
        i = a.index("--fillet"); R_FILLET = float(a[i + 1]); del a[i:i + 2]
    if "--lower-fill" in a:
        i = a.index("--lower-fill"); R_LOWER_FILL = float(a[i + 1]); del a[i:i + 2]
    if "--zair" in a:
        i = a.index("--zair"); Z_AIR = None if a[i + 1] == "none" else float(a[i + 1]); del a[i:i + 2]
    build(a[0] if a else "oc5_nearbody.step")
