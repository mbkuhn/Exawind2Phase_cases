# Fine Kynema-UGF near-body mesh for the OC5/OC6 semisubmersible

These files build a replacement for `oc5-pointwise-delaunay.exo`. The overset region is the same: a cylinder with r = 1.1 m and z = −0.6 to 0.45 m, at 1:50 model scale. The near-wall resolution follows the NREL baseline setup of Lu Wang et al.

| File | What it is |
|---|---|
| `make_oc5_step.py` | Writes `oc5_nearbody.step`: the fluid region (overset cylinder minus the fused floater) as exact OpenCASCADE geometry. Needs `pip install gmsh`. |
| `oc5_nearbody.step` | The geometry imported by the glyph script. |
| `oc5_nearbody.glf` | The Pointwise glyph script. It builds the surface mesh, T-Rex prism layers and tets, then exports Exodus II. |
| `check_exo.py` | Checks the exported mesh: element volumes, side-set closure and areas, and first-layer height. |
| `zone_sizes.py` | Measures the tet size in each refinement zone. |
| `fix_slivers.py` | Post-processes the export: moves free interior tet nodes to repair sliver tets. Connectivity is unchanged. |
| `oc5_nearbody_v8.exo` | The current build: Pointwise output passed through `fix_slivers.py` (sha256 `38fa3493…`). Not for git. Also on Kestrel. |
| `oc5_nearbody_v4.exo` to `_v7.exo` | Earlier builds (see below). All blew up at the offset-column crevices: `v4` within 10 steps, `v6` after about 150, `v7` within 20. |

## Running it

1. If the geometry needs regenerating:
   ```bash
   python make_oc5_step.py oc5_nearbody.step
   ```
2. Build the mesh. Use `Script > Execute` in the GUI, or run it in batch:
   ```bash
   pointwise -b oc5_nearbody.glf
   ```
   This writes `oc5_nearbody_surface.pw`, `oc5_nearbody.pw` and `oc5_nearbody.exo` next to the script.
3. Check the result:
   ```bash
   python check_exo.py oc5_nearbody.exo
   ```

The geometry, spacing and refinement settings are all in the USER SETTINGS block at the top of the script:
- **`LAMBDA`** scales every size except the first-layer height, as in Wang et al.'s convergence study: 4/3 coarse, 7/6, 1 baseline, 3/4 fine.
- **`STAGE`** stops early: 1 after the surface mesh, 2 after the volume mesh.

## Geometry

- **Dimensions:** OC4/OC5 definition (Robertson et al. 2014), scaled 1:50.
- **Axes:** z = 0 at still water, and the upstream offset column on −x. This is the same frame as the existing mesh.
- **Checked against the existing mesh:** the pontoon and brace axes and radii fitted from its wall agree with these dimensions to within 0.1 mm.
- **Displaced volume:** 13,918 m³ full scale, which is the OC4/OC5 design value. The OC6 Phase Ia as-built value of 14,039.8 m³, used to normalize Ca, is 0.9% larger. The existing mesh has the same geometry.

## Using the mesh in Kynema-UGF

The export contains:
- **Element blocks:** `oset-TETRA`, `oset-PYRAMID`, `oset-WEDGE` (prism layers), and `oset-HEX` only in some builds. `v4` to `v6` have no hex block. Kynema-UGF stops at setup with "Invalid part name" if a listed block is missing, so check the names with `ncdump -v eb_names`.
- **Side sets:** `oc5_wall` and `oset_surf`.

In `LC2-oc5-nalu.yaml`, add the extra blocks (for `v4` to `v6`: `oset-WEDGE`) everywhere `[oset-PYRAMID,oset-TETRA]` appears:
- `initial_conditions` (both entries)
- `material_properties`
- the overset `mesh_parts`
- `mesh_motion` `mesh_parts`

Kynema-UGF supports WEDGE_6 and HEX_8, including in the TIOGA overset blocks.

Momentum also needs its own linear solver: GMRES with a smoother-only BoomerAMG (`bamg_max_levels: 1`), as in blade-resolved Kynema-UGF cases. The full-AMG `solve_scalar` returned NaN in the first step on the thin prism layers. See `../LC2.3_ugf_fine/LC2-oc5-nalu.yaml`.

## Junction fixes: why `v8`

The first build blew up in Kynema-UGF within 1–3 steps. Every time it started at the junctions of the 32 mm pontoons and braces with the columns.

- **Cause:** along those junction lines, T-Rex stopped before placing any layer. The wall cells there were tets and pyramids 0.03–0.07 mm high and 3–4 mm wide (aspect ratio about 100). The edge-based scheme cannot handle these. Full upwinding of momentum made no difference.
- **`BL_FULL 12`:** the first 12 layers must be complete before local stopping applies. This fixed the pontoon junctions. Wall faces without prisms dropped from 714 to 149.
- **Brace fillets:** the inclined braces meet the columns at about 38° on one side (above the brace at the main column, below it at the offset columns). Layers cannot start in that corner. `make_oc5_step.py` fillets those six junctions with r = 4 mm (0.2 m full scale). Displaced volume is unchanged at 13,918.2 m³. Four short flank pieces, which meet the column at about 90°, stay sharp. Every wall face now carries prisms.
- **`BL_MAXANGLE 160`, `BL_COLLIDE 4`:** small extra margins. The other T-Rex limits stay off, because stricter equiangle or equivolume limits (0.9 or 0.95) cut the stacks to 5–10 layers on up to half the heave plates.
- **Not available in Pointwise 2022:** advancing-front tet fill. `InteriorAlgorithm` accepts only Delaunay or Voxel.

| Build | Wall faces without prisms | Min tet scaled Jacobian | Inverted cells | Kynema-UGF smoke test |
|---|---|---|---|---|
| first (`oc5_nearbody.exo`) | 714 | 3.6e-5 | 3 pyramids | NaN or blow-up at step 1 (upper pontoon junctions) |
| `v2`: max angle 160, collision buffer 4 | 714 | 9.5e-5 | none | blow-up at step 1 (same place) |
| `v3`: + `BL_FULL 12` | 149 | 0.0055 | none | step 1 clean; blow-up at step 2 at the brace/main-column junction |
| `v4`: + brace fillets | 0 | 0.0025 | none | blow-up at step 5–9 in the pontoon/brace crevice at each offset column (z ≈ 0.185, dry) |
| `v5`: + dry zone (z > 0.12) with first layer 3.75 mm | 2,320 dry, 0 wet | 0.0007 (interior slivers) | none | passed (80 steps to t = 0.05 s) |
| `v6`: + `BL_FULL 3`, + `fix_slivers.py` | 2,320 dry, 0 wet | 0.0041 | none | smoke tests passed (123 steps); production blew up at the 180° crevice after about 150 steps (job 20293910) |
| `v7`: no layers above `Z_OFF = 0.14`, no offset-column fillets | 66,514 dry (no layers there by design), 0 wet | 0.0041 (wet main-column junction) | none | production blew up at all six crevice flanks within 20 steps (job 20305021) |
| `v8`: + crevice fill sphere (`R_CREVICE_FILL = 0.030`) | dry: no layers by design; wet: 0 | 0.0041 (wet main-column junction) | none | completed 6 periods (job 20309278) |
| `v9`: `v6` layers + offset-column fillets + fill spheres | 0 wet | not recorded here | none | blew up at t = 2.29 s (job 20309847); location unknown |
| `v10`: `v8` + off-body wake refinement | dry: by design; wet: 0 | 0.0041 (wet main-column junction) | none | blew up at t = 6.98 s at the wet main-column junction (jobs 20359860, 20379077) |
| `v11`: `v10` + reshaped wet main-column junctions | dry: by design; wet: not recounted | see below | none | ran to t = 13.51 s (3.06 periods), then blew up (jobs 20394557, 20404258); periods 1-3: \|H\| +2.4%, B +25% vs experiment |

**`v4` → `v5`, the dry zone.** The upper radial pontoon and the cross brace have the same radius (16 mm), and their axes cross 1.2 cm inside each offset column. Surfaces of two equal cylinders with crossing axes meet along curves that cross at a single point, so next to the column they form a knife-edge crevice. Prism layers from both members collided there and left flat tets (SJ 0.004, aspect ratio up to 100).

The geometry stays the same. Instead, `make_oc5_step.py` splits every floater face at `Z_AIR = 0.12`. LC2.3 is surge only, so everything above that stays dry. In the glyph script, faces above it get their own T-Rex wall condition with `BL_DS1_AIR = 3.75 mm`, the member surface spacing, so the prisms there are about isotropic, as in the original coarse mesh.

These options were tried on a small box around one junction (`make_oc5_step.py --box ...` with the `OC5_*` environment variables in the glyph script; about 20 s per build):

| Dry-zone setting | Worst crevice tet (SJ) | Notes |
|---|---|---|
| first layer 1 mm | 0.0065 | still flat in the crevice |
| first layer 3.5 or 5 mm | 0.019 / 0.017 | aspect ratio under 10 |
| no prisms on the dry faces | 0.147 | 631 flat tets along z = 0.12, where the wet layers stop abruptly |

**`v5` → `v6`, fewer forced layers.** `BL_FULL 12` also forced 12 full layers on the 3.75 mm dry first layer. The dry stacks then reached 92 mm, and 283 sliver tets formed where stacks from neighbouring members met.

`BL_FULL 3` keeps the dry stacks under about 35 mm. These checks against `v4` (12 full layers) show it does not bring back the `v1`/`v2` failure (layers never starting at the junctions):
- every wet wall face is still on a prism, with the same worst wall cell (SJ 0.10);
- there are no flat tets at the z = 0.12 transition;
- the flat-tet cluster at the wet main-column/lower-pontoon junction is unchanged (17 against 16). `v4` also has stacks of only 1–2 layers there.

`fix_slivers.py` then repairs the fill slivers it can reach: tets with SJ < 0.01 drop from 26 to 18. All 18 left have only prism or pyramid nodes; 17 of them are that main-column cluster.

**`v6` → `v7`, no layers in the crevices.** In `v6` the dry prisms were squeezed in the pontoon/brace crevices to edges of 0.5 mm, with tets at SJ 0.017. Kynema-UGF blew up there after about 150 steps at dt ≈ 3 ms; the smoke tests were too short to see it.

`make_oc5_step.py` now also splits at `Z_OFF = 0.14`, and the glyph script grows no prism layers above that, as in the original coarse mesh. Between 0.12 and 0.14 the dry faces keep their thick (3.75 mm) layers, so the thin wet layers still end gradually. The offset-column fillets are dropped: they lie above `Z_OFF`, so they no longer help. A first try at `Z_OFF = 0.15` cut through a fillet end and left 5 flat cells.

In `v7` the crevice tets have SJ ≥ 0.150 and edges ≥ 1.56 mm at all six flank spots, and every dry wall cell has SJ ≥ 0.151.

The 14 tets left with SJ < 0.01 all sit at the wet main-column junction (z ≈ −0.329), where the lower pontoon and the brace meet the main column, 0.4–0.7 mm off the wall. They are also in `v4` to `v6`. In the failed `v6` run, the velocity there stayed at about 0.6 m/s throughout (`/scratch/mkuhn/regionmax.py`).

**`v7` → `v8`, fill the crevices.** `v7` blew up faster than `v6`, at all six crevice flanks, even though its crevice tets were well shaped (SJ ≥ 0.15). The labels were also checked: every boundary face is in `oc5_wall` or `oset_surf`, and all three blocks are listed in the input. So the knife-edge geometry itself is the problem once the mesh resolves it; the original coarse mesh bridged it.

`make_oc5_step.py` now adds a sphere of radius 30 mm at each offset column, centred where the upper-pontoon and brace axes cross (r = 0.470, z = 0.20, 14 mm inside the column). It fills both flanks. It lies at z 0.17–0.23, all dry and above `Z_OFF`, so the displaced volume is unchanged; it removes 2.6e-5 m³ of air. Near the junction, the shortest CAD curve is now 14 mm (was 4.7 mm). In `v8`, all dry wall cells have SJ ≥ 0.150.

**`v8` → `v10`, wake refinement.** Through `v8` the tets 10–40 mm from the braces and columns were still 6–12 mm. The `WAKE` sources in the glyph script refine those zones along the surge direction, below z = 0.02 (53.4 M cells, 13.15 M nodes). `OC5_WAKE=0` turns them off.

**`v10` → `v11`, reshape the wet main-column junctions.** `v10` blew up in the prism layers on the flank of a lower pontoon where it meets the main column, at (0.020, −0.062, −0.330). The cells there were the same in `v8`, which survived. The geometry is the same as at the offset columns: the lower-pontoon and brace axes cross 12 mm inside the main column, and the two equal-radius cylinders leave knife-edge flanks.

`make_oc5_step.py` now adds a sphere of radius 30 mm (`R_LOWER_FILL`) at each of the three crossing points (r = 0.053, z = −0.34) and uses an 8 mm brace fillet (`R_FILLET`, was 4 mm). These junctions are wet, so the displaced volume rises from 13,918.2 to 13,923.4 m³ (+0.04%). The full-mesh comparison, within 0.12 m of the axis at −0.395 < z < −0.25 for the edges:

| | `v10` | `v11` |
|---|---|---|
| Tets with SJ < 0.01 (whole mesh) | 18 | 0 |
| Worst prism SJ (whole mesh) | 0.049 | 0.055 |
| Worst edge cosine (edge against its dual-face area) | 0.060 | 0.148 |
| Edges with cosine < 0.1 | 114 | 0 |

Other sphere radii (26–48 mm) and fillets (4–10 mm) were tried on a box around one junction (`--lower-fill`, `--fillet`, `--box -0.30 -0.02 -0.14 0.14 -0.50 -0.20`). A 48 mm sphere gave slightly better cells but adds 0.35% displaced volume. With 6 or 10 mm fillets, OpenCASCADE skipped the fillet at the 60° column.

Pointwise 2022 has no volume sliver repair. `UnstructuredSolver run Smooth` leaves a block unchanged, and the T-Rex seed-layer and blend settings made no difference.

The quality and coverage numbers come from `../LC2.3_ugf_fine/quality.py` (minimum corner scaled Jacobian per block), `stack.py` (prism layers per wall face) and `noprism.py` (wall faces without prisms).

## Resolution: literature, current mesh and new mesh

All values are model scale. h = 6 m full scale = 0.12 m.

The literature columns are:
- **[1]** Wang et al. 2022, *OC6 Phase Ia: CFD simulations of the free-decay motion of the DeepCwind semisubmersible*, Energies 15, 389. NREL baseline, Tables 6–8 and Sec. 3.3.
- **[2]** Wang et al. 2022, *Validation of CFD simulations of the moored DeepCwind offshore wind semisubmersible in irregular waves*, Ocean Eng. NREL baseline, Tables 1–3.

| Quantity | [1] free decay | [2] irregular waves | Current `oc5-pointwise-delaunay.exo` | New `oc5_nearbody.exo` (λ = 1) |
|---|---|---|---|---|
| Heave-plate edge rings, R = 0.24 ± 0.025, z = edge ± 0.025 | h/64 = 1.9 mm | h/32 = 3.75 mm | surface 3.7 mm; tets 5.0 mm | surface 1.9–2.1 mm; tets 2.5 mm |
| Main-column bottom edge | h/64 = 1.9 mm | h/32 | surface 5.2 mm; tets 5.6 mm | surface 2.1 mm; tets 2.5 mm |
| Floater surface (columns) | h/16 = 7.5 mm | h/16 | 6.6–7.6 mm | 7.0–7.5 mm |
| Heave-plate faces away from the edges | h/16 | h/16 | 3.6–3.9 mm | grades from 1.9 to 7.5 mm |
| Pontoons and braces (D = 32 mm) | h/16 (smaller where needed) | h/16 | about 7.5 mm | 3.75 mm |
| Boxes around columns and heave plates | h/16 = 7.5 mm | h/16 | tets 7.4 mm | tets 6.9 mm |
| Free-surface band | dx = 30 mm, dz = 15 mm for \|z\| < 0.1 | same, \|z\| < 0.5 | tets 12.3 mm | tets 15.1 mm |
| First cell at the wall | 0.04 mm (15 prism layers, 9.6 mm total), y+ < 1.5 | 0.4 mm (8 layers, 9.6 mm), y+ 5–30 with wall function | no prisms; first node about 1.85 mm, y+ ≈ 35–65 | 0.04 mm (20 layers × 1.25, 13.7 mm total), y+ ≈ 0.8 |
| Cells | 12.9 M trimmed hex (whole basin) | 7.5 M | 22.4 M tets + pyramids (3.75 M nodes) | 38.0 M in `v6` (11.1 M prisms, 26.8 M tets; 10.1 M nodes) |
| Turbulence model | SA-IDDES, all-y+ | SA-IDDES; switching it off changed motions < 1% | laminar (SST changes forces < 0.1%) | — |
| Time step | T/400 | T/400 | T/441 (LC2.3); T/882 gave no change | — |

Mesh sizes are measured with `zone_sizes.py`, using the mean tet edge length. A tet's mean edge is about 1.2–1.3× the "cell size" of a trimmed hex mesh with the same number of points.

### Physical scales at model scale

ν = 8.9e-7 m²/s.

| | LC2.1 | LC2.3 |
|---|---|---|
| Peak surge velocity U = ωA | 0.34 m/s | 0.27 m/s |
| Stokes-layer thickness √(2ν/ω) | 2.05 mm | 1.12 mm |
| Viscous length ν/u_τ | 0.062 mm | 0.051 mm |
| KC, heave plate / upper column / main column / members | 10.5 / 21 / 39 / 158 | 2.5 / 5.0 / 9.3 / 38 |

The current mesh puts its first node at roughly one Stokes-layer thickness from the wall, so the oscillating boundary layer is not resolved. The new mesh places about 9 prism layers (LC2.3) or 12 (LC2.1) inside it.

### Notes for using this mesh

- **Kynema-SGF free-surface resolution:** the first plan was to match the UGF free-surface slab (about 15 mm) with a level-3 SGF disk (r 1.5, |z| < 0.1). It diverged at t = 0.26 s (job 20282154). Spurious 2–4 m/s air currents formed where the disk's top edge crossed the overset fringe, and dt fell to about 0.9 ms. SGF struggles when the resolution is not uniform over the whole free surface. `LC2.3_ugf_fine` therefore uses the LC2.3 SGF grid: 31.25 mm horizontal by 18.75 mm vertical, the same mismatch as the baseline.
- **Compared with the current mesh:**
  - The new free-surface slab (15.1 mm, set by `F_FS 10`) is slightly coarser than the current mesh's 12.3 mm.
  - The far part of the overset region is coarser: p90 tet edge 25 mm against 15 mm.
  - The edge rings and the wall-normal direction are much finer.
- **Prism layers through the waterline:** the layers cross the free surface on the columns, with aspect ratios up to about 190 (7.5 mm by 0.04 mm). Watch the VOF behaviour there during the first steps.
- **Cost:** 2.9× the nodes of the current mesh. Expect about 2.9× the Kynema-UGF cost per step, so use more UGF ranks.
- **On Kestrel:** `/scratch/mkuhn/HOS_NWT_oc5_pointwise_mesh/` holds every build up to `v8`. The case inputs point to `oc5_nearbody_v8.exo`.
- **Build:** about 10 min on a laptop (`v4` took 45 min with 12 full layers everywhere), with about 12 GB peak memory, giving a 1.6 GB Exodus file. Then run `python fix_slivers.py oc5_nearbody.exo oc5_nearbody_v8.exo 0.02` (about 1 min).
- **Dry zone:** the coarse wall treatment above `Z_AIR = 0.12` (thick layers to 0.14, none above) and the crevice-fill spheres assume nothing above that gets wet. Lower it, or set `AIR_MODE none`, for cases with waves.
