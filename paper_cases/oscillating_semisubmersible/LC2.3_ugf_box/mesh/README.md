# Enlarged Kynema-UGF overset mesh for the OC5 semisubmersible

`oc5-pointwise-delaunay-r1.6.exo` = the original Pointwise mesh `oc5-pointwise-delaunay.exo`
(overset cylinder r = 1.1 m, z = -0.6..0.45, unchanged inside) plus a shell out to
r = 1.6 m, z = -0.95..0.6. Shell: one pyramid on each oset_surf quad, then gmsh (HXT) tets
sized 1.5 cm for |z| < 0.12 m, grading to 3 cm at |z| > 0.3 m. Adds 3.39M tets + 26.8k pyramids.

Steps (Python with numpy, netCDF4; gmsh for step 2, which runs on a Mac, not on Kestrel: no libGLU):

1. `python extract.py oc5-pointwise-delaunay.exo osetsurf.npz` (Kestrel)
2. `python mesh_shell.py osetsurf.npz shell.npz 3754349` (local; 3754349 = original node count)
3. `python merge_shell.py oc5-pointwise-delaunay.exo shell.npz oc5-pointwise-delaunay-r1.6.exo` (Kestrel)
4. `python check_mesh.py oc5-pointwise-delaunay-r1.6.exo` (positive volumes, closed sidesets)
