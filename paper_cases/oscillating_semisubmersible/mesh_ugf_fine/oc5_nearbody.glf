#############################################################################
# oc5_nearbody.glf
#
# Kynema-UGF near-body (overset) mesh for the OC5/OC6 DeepCwind semisubmersible,
# 1:50 model scale, with near-wall resolution following the NREL baseline setup of
#   Wang et al. (2022), OC6 Phase Ia: CFD simulations of the free-decay motion of the
#   DeepCwind semisubmersible, Energies 15, 389 (Tables 6-8, Sec. 3.3), and
#   Wang et al. (2022), Validation of CFD simulations of the moored DeepCwind offshore
#   wind semisubmersible in irregular waves, Ocean Eng. (Tables 1-3).
# All sizes are fractions of the reference size h = 6 m full scale = 0.12 m model scale.
#
# Geometry: oc5_nearbody.step (made by make_oc5_step.py): the fluid region inside the
# overset cylinder (r = 1.1 m, z = -0.6 .. 0.45 m) minus the fused floater. Same frame as
# oc5-pointwise-delaunay.exo: z = 0 at still water, upstream offset column on -x.
#
# Output: Exodus II file with
#   element blocks : <VC_NAME>-TETRA, -PYRAMID, -WEDGE (prism layers)
#   side sets      : oc5_wall (floater), oset_surf (overset boundary)
#
# Run:  pointwise -b oc5_nearbody.glf        (or Script > Execute in the GUI)
#############################################################################
package require PWI_Glyph

#============================================================================
# USER SETTINGS
#============================================================================
set SCRIPT_DIR [file dirname [file normalize [info script]]]
set STEP_FILE  [file join $SCRIPT_DIR oc5_nearbody.step]
# optional test overrides (environment): OC5_STEP file, OC5_OUT base name, OC5_BOX "x0 x1 y0 y1 z0 z1"
# (box test region made with make_oc5_step.py --box), OC5_AIR_MODE, OC5_DS1_AIR

# --- reference size and global refinement -----------------------------------
set H_REF   0.12   ;# h = 6 m full scale at 1:50 [m]
set LAMBDA  1.0    ;# refinement ratio of Wang et al.: 4/3 coarse, 7/6, 1 baseline, 3/4 fine
                    ;# (scales every size below except the first prism-layer height)

# --- target isotropic sizes as fractions of h (Energies 2022, Tables 6-8) ----
set F_CORNER  64   ;# heave-plate top/bottom edges and bottom of the main column (Table 8)
set F_FLOATER 16   ;# floater surface patch size (Table 7)
set F_MEMBER  32   ;# pontoons and braces (D = 32 mm; h/16 would give only 13 cells around)
set F_ZONE    16   ;# volume boxes around the columns and heave plates (Table 7)
set F_FS      10   ;# free-surface slab: source h/10 gives ~15 mm mean tet edge = Table 6 dz = h/8
set F_FAR      4   ;# near-floater zone / largest cell in the overset region (Table 7)
# off-body wake zones (v10). Through v8 only the wall layers and the heave-plate corners were refined; 10-40 mm
# from the braces, main column and upper columns the tets were still 6-12 mm, as in the original coarse mesh
# (3 cells per brace diameter). These zones extend along the surge direction x.
set WAKE       1      ;# 0 = no wake zones (v8 and earlier)
# Factors are nominal source spacings; with SRC_STEP 2 and SRC_DECAY 0.95 the tets come out about 1.35x larger
# (box test: nominal 3.2 mm gave a 4.3 mm median edge around a pontoon, against 8-12 mm in v8).
set F_WAKE_MEM 37.5   ;# braces/pontoons near wake: nominal 3.2 mm, actual ~4.3 mm = D/7.5
set F_WAKE_MEM2 20    ;# braces/pontoons outer wake: nominal 6 mm, actual ~8 mm
set F_WAKE_MAIN 32    ;# main column wake: nominal 3.75 mm, actual ~5 mm = D/26
set F_WAKE_UP  25     ;# upper column wake: nominal 4.8 mm, actual ~6.5 mm = D/37
set WAKE_MEM   {0.10 0.035}  ;# near zone: |shift along x| <= 0.10, radius 0.035 about the member axis
set WAKE_MEM2  {0.25 0.045}  ;# outer zone (surge excursion is +-0.19 m)
set WAKE_MAIN  {0.20 0.11}   ;# main column: |x| <= 0.20, |y| <= 0.11
set WAKE_UP    {0.25 0.16}   ;# upper columns: |x - xc| <= 0.25, |y - yc| <= 0.16
set WAKE_ZTOP  0.02          ;# wake zones stop here, so the dry junctions keep their v8 mesh

# --- zones (model scale) ------------------------------------------------------
set CORNER_HALF 0.025          ;# corner rings: R = 0.24 +- 0.025, z = edge +- 0.025 (Table 8)
set MAINBOT_R   0.085          ;# bottom of main column: R < 0.085,
set MAINBOT_Z   {-0.42 -0.26}  ;#                          z in [-0.42, -0.26] (Table 8)
set FS_HALF     0.10           ;# free-surface slab |z| < 0.10 (Table 6, first zone)

# --- prism layers (T-Rex) ------------------------------------------------------
set BL_DS1      4.0e-5  ;# first-layer height [m] (2 mm full scale; y+ < 1.5 in Energies 2022)
set BL_GROWTH   1.25    ;# growth rate (layers stop when cells become isotropic)
set BL_LAYERS   20      ;# maximum number of layers (Energies 2022: 15 layers, 0.48 m FS total)
set BL_FULL     3       ;# layers that must be complete before local stopping. 0 left flat tets on the junction lines (v1);
                        ;# 12 (v3, v4) also forced 12 layers on the thick dry-zone first layer (stacks up to 92 mm, slivers
                        ;# where they met); 3 in the box test: no tet with SJ < 0.01, dry stacks <= 25 mm
# T-Rex quality limits: stop layers locally before cells degrade. Pointwise defaults (170 deg, 1, 1, 2)
# left sliver tets and inverted pyramids where the upper pontoons meet the columns, and Kynema-UGF blew up there.
set BL_MAXANGLE 160.0   ;# TRexSkewCriteriaMaximumAngle [deg]
set BL_MINANGLE 0.0     ;# TRexSkewCriteriaMinimumAngle [deg] (0 = off)
set BL_EQUIANG  1.0     ;# TRexSkewCriteriaEquiangle (1 = off; 0.9 halved the layer count on the heave plates)
set BL_EQUIVOL  1.0     ;# TRexSkewCriteriaEquivolume (1 = off; 0.95 cut layers on 15% of the wall)
set BL_COLLIDE  4.0     ;# TRexCollisionBuffer (layers stop this many cell heights before fronts meet)
# Dry zone: floater faces above Z_AIR (split there by make_oc5_step.py) never get wet in LC2.3, so the wall
# treatment there may be coarse. Prism layers from the upper pontoon and the cross brace collided in the
# narrow crevice where both meet an offset column (z ~ 0.185) and left flat tets that blew up (mesh v4).
set Z_AIR       0.12    ;# must match make_oc5_step.py
set AIR_MODE    wall    ;# none = same layers as below | wall = own T-Rex wall condition with BL_DS1_AIR | off = no layers
set Z_OFF       0.14    ;# faces above this get no prism layers (T-Rex Off), like the original coarse mesh, so the
                        ;# pontoon/brace crevices at the offset columns (z 0.157-0.21) get isotropic tets; must match
                        ;# make_oc5_step.py. Set it above the floater (e.g. 1.0) to disable. In v6 the dry prisms were
                        ;# squeezed to 0.5 mm in those crevices and Kynema-UGF blew up there (job 20293910).
                        ;# Between Z_AIR and Z_OFF the thick dry layers let the thin wet layers end gradually.
set BL_DS1_AIR  3.75e-3 ;# first-layer height on the dry faces [m] = member surface spacing h/32, so the dry prisms are about
                        ;# isotropic (box tests: 1 mm still left flat tets in the crevice; "off" left flat tets
                        ;# along z = Z_AIR where the wet layers stop; 3.5-5 mm gave crevice SJ >= 0.017, AR < 10)

# --- sources and solver ---------------------------------------------------------
set SRC_STEP    2.0     ;# point-cloud lattice step as a multiple of the zone spacing
set SRC_DECAY   0.95    ;# point-cloud decay (0..1; higher = faster return to the background size)
set BLK_DECAY   0.6     ;# block BoundaryDecay
set DOM_DECAY   0.5     ;# floater-domain BoundaryDecay (lower = faster growth away from the edges)
set SURF_ALG    AdvancingFront  ;# surface triangulation algorithm (Delaunay | AdvancingFront)
set VOL_ALG     Delaunay        ;# block InteriorAlgorithm for the tet fill (Pointwise 2022: Delaunay or Voxel)

# --- names / files / control ----------------------------------------------------
set BC_WALL   "oc5_wall"
set BC_OUTER  "oset_surf"
set VC_NAME   "oset"
set OUT_DIR   $SCRIPT_DIR
set OUT_BASE  "oc5_nearbody"
set STAGE     3   ;# 1 = surface mesh only, 2 = + volume mesh, 3 = + Exodus export
set REGION_BOX {}
if {[info exists ::env(OC5_STEP)]}     { set STEP_FILE $::env(OC5_STEP) }
if {[info exists ::env(OC5_OUT)]}      { set OUT_BASE $::env(OC5_OUT); set OUT_DIR [file dirname $STEP_FILE] }
if {[info exists ::env(OC5_BOX)]}      { set REGION_BOX $::env(OC5_BOX) }
if {[info exists ::env(OC5_AIR_MODE)]} { set AIR_MODE $::env(OC5_AIR_MODE) }
if {[info exists ::env(OC5_DS1_AIR)]}  { set BL_DS1_AIR $::env(OC5_DS1_AIR) }
if {[info exists ::env(OC5_ZOFF)]}     { set Z_OFF $::env(OC5_ZOFF) }
if {[info exists ::env(OC5_WAKE)]}     { set WAKE $::env(OC5_WAKE) }
#============================================================================

# fixed geometry (must match make_oc5_step.py)
set R_OUT 1.1; set Z_BOT -0.6; set Z_TOP 0.45
set R_OFF 0.57735027; set R_MAIN 0.065; set R_UP 0.12; set R_BASE 0.24; set R_MEM 0.016
set Z_HP_TOP -0.28; set Z_BOTTOM -0.40; set Z_MAIN_TOP 0.20; set Z_UP_TOP 0.24
set Z_PON_UP 0.20; set Z_PON_LO -0.34
set BRACE_RZ {{0.065 -0.324} {0.45735027 0.1826}}

pw::Application reset
catch { pw::Application setUndoMaximumLevels 0 }
set T0 [clock seconds]
proc msg {s} { global T0; puts [format "\[oc5 %5ds\] %s" [expr {[clock seconds]-$T0}] $s]; flush stdout }

set PI [expr {acos(-1.0)}]
set DS_CORNER  [expr {$LAMBDA*$H_REF/$F_CORNER}]
set DS_FLOATER [expr {$LAMBDA*$H_REF/$F_FLOATER}]
set DS_MEMBER  [expr {$LAMBDA*$H_REF/$F_MEMBER}]
set DS_ZONE    [expr {$LAMBDA*$H_REF/$F_ZONE}]
set DS_FS      [expr {$LAMBDA*$H_REF/$F_FS}]
set DS_FAR     [expr {$LAMBDA*$H_REF/$F_FAR}]
msg [format "sizes \[mm\]: corner %.2f  member %.2f  floater %.2f  zones %.2f  free surface %.2f  far %.2f  first layer %.3f" \
  [expr {1e3*$DS_CORNER}] [expr {1e3*$DS_MEMBER}] [expr {1e3*$DS_FLOATER}] [expr {1e3*$DS_ZONE}] [expr {1e3*$DS_FS}] [expr {1e3*$DS_FAR}] [expr {1e3*$BL_DS1}]]

# offset-column centres (upstream on -x)
set CEN {}
foreach a {180.0 60.0 -60.0} {
  lappend CEN [list [expr {$R_OFF*cos($a*$PI/180.0)}] [expr {$R_OFF*sin($a*$PI/180.0)}]]
}
# member axes (segments) for the spacing law: Y pontoons, cross braces, delta pontoons
set MEMBERS {}
for {set i 0} {$i < 3} {incr i} {
  lassign [lindex $CEN $i] cx cy
  set ux [expr {$cx/$R_OFF}]; set uy [expr {$cy/$R_OFF}]
  lappend MEMBERS [list [list 0 0 $Z_PON_UP] [list $cx $cy $Z_PON_UP]]
  lappend MEMBERS [list [list 0 0 $Z_PON_LO] [list $cx $cy $Z_PON_LO]]
  lassign [lindex $BRACE_RZ 0] r0 z0; lassign [lindex $BRACE_RZ 1] r1 z1
  lappend MEMBERS [list [list [expr {$ux*$r0}] [expr {$uy*$r0}] $z0] [list [expr {$ux*$r1}] [expr {$uy*$r1}] $z1]]
  lassign [lindex $CEN [expr {($i+1)%3}]] dx dy
  lappend MEMBERS [list [list $cx $cy $Z_PON_UP] [list $dx $dy $Z_PON_UP]]
  lappend MEMBERS [list [list $cx $cy $Z_PON_LO] [list $dx $dy $Z_PON_LO]]
}

#============================================================================
# SPACING LAW
#============================================================================
proc distOffset {x y} {
  global CEN
  set d 1e30
  foreach c $CEN { set d [expr {min($d, hypot($x-[lindex $c 0], $y-[lindex $c 1]))}] }
  return $d
}
proc distSeg {p a b} {
  lassign $p px py pz; lassign $a ax ay az; lassign $b bx by bz
  set ux [expr {$bx-$ax}]; set uy [expr {$by-$ay}]; set uz [expr {$bz-$az}]
  set L2 [expr {$ux*$ux+$uy*$uy+$uz*$uz}]
  set t [expr {(($px-$ax)*$ux+($py-$ay)*$uy+($pz-$az)*$uz)/$L2}]
  set t [expr {max(0.0, min(1.0, $t))}]
  return [expr {sqrt(($px-$ax-$t*$ux)**2+($py-$ay-$t*$uy)**2+($pz-$az-$t*$uz)**2)}]
}
proc inCorner {x y z} {
  global CORNER_HALF R_BASE Z_HP_TOP Z_BOTTOM MAINBOT_R MAINBOT_Z
  set dc [distOffset $x $y]
  if {abs($dc-$R_BASE) <= $CORNER_HALF && (abs($z-$Z_HP_TOP) <= $CORNER_HALF || abs($z-$Z_BOTTOM) <= $CORNER_HALF)} { return 1 }
  if {hypot($x,$y) <= $MAINBOT_R && $z >= [lindex $MAINBOT_Z 0] && $z <= [lindex $MAINBOT_Z 1]} { return 1 }
  return 0
}
proc onOuter {x y z} {
  global R_OUT Z_BOT Z_TOP REGION_BOX
  if {[llength $REGION_BOX] == 6} {
    lassign $REGION_BOX x0 x1 y0 y1 z0 z1
    set e 1.0e-5
    return [expr {abs($x-$x0)<$e || abs($x-$x1)<$e || abs($y-$y0)<$e || abs($y-$y1)<$e || abs($z-$z0)<$e || abs($z-$z1)<$e}]
  }
  expr {hypot($x,$y) > $R_OUT-1.0e-3 || $z < $Z_BOT+1.0e-3 || $z > $Z_TOP-1.0e-3}
}
# target surface spacing at a point on a boundary
proc dsAt {x y z} {
  global DS_CORNER DS_FLOATER DS_MEMBER DS_FS DS_FAR FS_HALF MEMBERS R_MEM
  if {[onOuter $x $y $z]} { return [expr {abs($z) < $FS_HALF ? $DS_FS : $DS_FAR}] }
  set ds $DS_FLOATER
  if {abs($z) < $FS_HALF} { set ds [expr {min($ds,$DS_FS)}] }
  foreach m $MEMBERS {
    if {[distSeg [list $x $y $z] [lindex $m 0] [lindex $m 1]] < $R_MEM+2.0e-4} { set ds [expr {min($ds,$DS_MEMBER)}]; break }
  }
  if {[inCorner $x $y $z]} { set ds [expr {min($ds,$DS_CORNER)}] }
  return $ds
}
# inside the solid floater (columns, base columns, main column; members ignored)
proc inFloater {x y z} {
  global R_MAIN R_UP R_BASE Z_BOTTOM Z_HP_TOP Z_MAIN_TOP Z_UP_TOP
  if {$z < $Z_BOTTOM} { return 0 }
  if {hypot($x,$y) < $R_MAIN && $z < $Z_MAIN_TOP} { return 1 }
  set dc [distOffset $x $y]
  if {$dc < $R_BASE && $z < $Z_HP_TOP} { return 1 }
  if {$dc < $R_UP && $z < $Z_UP_TOP} { return 1 }
  return 0
}

#============================================================================
# 1. GEOMETRY
#============================================================================
if {![file exists $STEP_FILE]} { error "STEP file not found: $STEP_FILE (run make_oc5_step.py)" }
msg "importing $STEP_FILE"
# model size sets the geometric tolerances; 2.2 (the region diameter) assembles the
# STEP solid into two closed models (overset boundary + floater)
pw::Database setModelSize 2.2
set imp [pw::Application begin DatabaseImport]
$imp initialize -strict -type Automatic $STEP_FILE
$imp read
$imp convert
$imp end
set MODELS [pw::Database getAll -type pw::Model]
lassign [pw::Database getExtents] lo hi
msg "database: [llength $MODELS] models, [llength [pw::Database getAll -type pw::Quilt]] quilts, extents $lo .. $hi"
if {[llength $REGION_BOX] != 6 && abs([lindex $hi 0]-$R_OUT) > 0.01} { error "unexpected geometry extents (units?): $lo .. $hi" }

#============================================================================
# 2. SURFACE MESH
#============================================================================
msg "creating domains on the database"
pw::Connector setCalculateDimensionMethod Spacing
pw::Connector setCalculateDimensionSpacing $DS_FLOATER
set DOMS [pw::DomainUnstructured createOnDatabase -joinConnectors 0 -reject rej $MODELS]
if {[llength $rej] > 0} { msg "WARNING: [llength $rej] database entities rejected" }
set CONS [pw::Grid getAll -type pw::Connector]
msg "  [llength $DOMS] domains, [llength $CONS] connectors"

# dimension every connector by integrating the spacing law along it
proc dimCon {con} {
  global DS_CORNER
  set L [$con getLength -arc 1]
  set ns [expr {max(10, min(400, int(ceil(2.0*$L/$DS_CORNER))))}]
  set N 0.0
  set pPrev [$con getXYZ -arc 0.0]
  set dmin 1e30
  for {set i 1} {$i <= $ns} {incr i} {
    set p [$con getXYZ -arc [expr {double($i)/$ns}]]
    lassign [list [expr {0.5*([lindex $p 0]+[lindex $pPrev 0])}] [expr {0.5*([lindex $p 1]+[lindex $pPrev 1])}] [expr {0.5*([lindex $p 2]+[lindex $pPrev 2])}]] xm ym zm
    set ds [dsAt $xm $ym $zm]
    set dmin [expr {min($dmin,$ds)}]
    set seg [expr {sqrt(([lindex $p 0]-[lindex $pPrev 0])**2+([lindex $p 1]-[lindex $pPrev 1])**2+([lindex $p 2]-[lindex $pPrev 2])**2)}]
    set N [expr {$N + $seg/$ds}]
    set pPrev $p
  }
  set dim [expr {max(3, int(ceil($N))+1)}]
  $con setDimension $dim
  # end spacings follow the local target (smooth grading into the corner zones)
  if {$dim >= 5} {
    set avg [expr {$L/($dim-1)}]
    lassign [$con getXYZ -arc 0.0] x0 y0 z0; lassign [$con getXYZ -arc 1.0] x1 y1 z1
    set d0 [expr {min($avg, [dsAt $x0 $y0 $z0])}]; set d1 [expr {min($avg, [dsAt $x1 $y1 $z1])}]
    if {$d0 < 0.9*$avg || $d1 < 0.9*$avg} {
      set dist [$con getDistribution 1]
      catch { $dist setBeginSpacing $d0 }
      catch { $dist setEndSpacing $d1 }
    }
  }
  return $dim
}
msg "dimensioning connectors"
set mode [pw::Application begin Modify $CONS]
set NPTS 0
foreach c $CONS { incr NPTS [dimCon $c] }
$mode end
msg "  connector points: $NPTS"

# classify domains: overset boundary or floater wall
proc domSamples {dom} {
  set pts {}
  for {set e 1} {$e <= [$dom getEdgeCount]} {incr e} {
    set ed [$dom getEdge $e]
    for {set c 1} {$c <= [$ed getConnectorCount]} {incr c} {
      set con [$ed getConnector $c]
      foreach a {0.0 0.25 0.5 0.75 1.0} { lappend pts [$con getXYZ -arc $a] }
    }
  }
  return $pts
}
set WALL_DOMS {}; set OUTER_DOMS {}
foreach d $DOMS {
  set outer 1
  foreach p [domSamples $d] { if {![onOuter {*}$p]} { set outer 0; break } }
  if {$outer} { lappend OUTER_DOMS $d } else { lappend WALL_DOMS $d }
}
msg "  floater domains: [llength $WALL_DOMS], overset-boundary domains: [llength $OUTER_DOMS]"
foreach d $WALL_DOMS {
  catch { $d setUnstructuredSolverAttribute Algorithm $SURF_ALG }
  $d setUnstructuredSolverAttribute EdgeMaximumLength $DS_FLOATER
  $d setUnstructuredSolverAttribute BoundaryDecay $DOM_DECAY
}
foreach d $OUTER_DOMS {
  catch { $d setUnstructuredSolverAttribute Algorithm $SURF_ALG }
  $d setUnstructuredSolverAttribute EdgeMaximumLength $DS_FAR
}

#============================================================================
# 3. SOURCES (point clouds on lattices; refine domains and the volume)
#============================================================================
proc latticeSource {name pts} {
  set src [pw::SourcePointCloud create]
  $src setName $name
  # add in chunks to keep the command size reasonable
  for {set i 0} {$i < [llength $pts]} {incr i 5000} {
    $src addPoints [lrange $pts $i [expr {$i+4999}]]
  }
  return $src
}
# corner rings at the heave-plate edges + bottom of the main column (Table 8)
set pts {}
set st [expr {$SRC_STEP*$DS_CORNER}]
foreach c $CEN {
  lassign $c cx cy
  foreach ze [list $Z_HP_TOP $Z_BOTTOM] {
    for {set r [expr {$R_BASE-$CORNER_HALF}]} {$r <= $R_BASE+$CORNER_HALF+1e-9} {set r [expr {$r+$st}]} {
      set nth [expr {max(12, int(ceil(2.0*$PI*$r/$st)))}]
      for {set z [expr {$ze-$CORNER_HALF}]} {$z <= $ze+$CORNER_HALF+1e-9} {set z [expr {$z+$st}]} {
        for {set k 0} {$k < $nth} {incr k} {
          set th [expr {2.0*$PI*$k/$nth}]
          set x [expr {$cx+$r*cos($th)}]; set y [expr {$cy+$r*sin($th)}]
          if {![inFloater $x $y $z]} { lappend pts [list [list $x $y $z] $DS_CORNER $SRC_DECAY] }
        }
      }
    }
  }
}
for {set r 0.0} {$r <= $MAINBOT_R+1e-9} {set r [expr {$r+$st}]} {
  set nth [expr {$r < 1e-9 ? 1 : max(6, int(ceil(2.0*$PI*$r/$st)))}]
  for {set z [lindex $MAINBOT_Z 0]} {$z <= [lindex $MAINBOT_Z 1]+1e-9} {set z [expr {$z+$st}]} {
    for {set k 0} {$k < $nth} {incr k} {
      set th [expr {2.0*$PI*$k/$nth}]
      set x [expr {$r*cos($th)}]; set y [expr {$r*sin($th)}]
      if {![inFloater $x $y $z]} { lappend pts [list [list $x $y $z] $DS_CORNER $SRC_DECAY] }
    }
  }
}
set SRC_CORNER [latticeSource corner_zones $pts]
msg "source corner_zones: [llength $pts] points"

# boxes around the columns and heave plates (Table 7, full-scale ranges / 50)
set BOXES {
  {-0.14  0.14  -0.08  0.08  -0.44  0.24}
  {-0.90 -0.26  -0.28  0.28  -0.46 -0.22}
  {-0.04  0.60   0.22  0.78  -0.46 -0.22}
  {-0.04  0.60  -0.78 -0.22  -0.46 -0.22}
  {-0.77 -0.39  -0.14  0.14  -0.22  0.24}
  { 0.10  0.48   0.36  0.64  -0.22  0.24}
  { 0.10  0.48  -0.64 -0.36  -0.22  0.24}
}
set pts {}
set st [expr {$SRC_STEP*$DS_ZONE}]
foreach b $BOXES {
  lassign $b x0 x1 y0 y1 z0 z1
  for {set x $x0} {$x <= $x1+1e-9} {set x [expr {$x+$st}]} {
    for {set y $y0} {$y <= $y1+1e-9} {set y [expr {$y+$st}]} {
      for {set z $z0} {$z <= $z1+1e-9} {set z [expr {$z+$st}]} {
        if {![inFloater $x $y $z]} { lappend pts [list [list $x $y $z] $DS_ZONE $SRC_DECAY] }
      }
    }
  }
}
set SRC_ZONE [latticeSource column_zones $pts]
msg "source column_zones: [llength $pts] points"

# free-surface slab over the whole overset region (Table 6, first zone)
set pts {}
set st [expr {$SRC_STEP*$DS_FS}]
for {set x [expr {-$R_OUT}]} {$x <= $R_OUT+1e-9} {set x [expr {$x+$st}]} {
  for {set y [expr {-$R_OUT}]} {$y <= $R_OUT+1e-9} {set y [expr {$y+$st}]} {
    if {hypot($x,$y) > $R_OUT+$st} continue
    for {set z [expr {-$FS_HALF}]} {$z <= $FS_HALF+1e-9} {set z [expr {$z+$st}]} {
      if {![inFloater $x $y $z]} { lappend pts [list [list $x $y $z] $DS_FS $SRC_DECAY] }
    }
  }
}
set SRC_FS [latticeSource free_surface $pts]
msg "source free_surface: [llength $pts] points"

# off-body wake zones (see F_WAKE_* above)
if {$WAKE} {
  proc inBox {x y z} {
    global REGION_BOX R_OUT
    if {[llength $REGION_BOX] == 6} {
      lassign $REGION_BOX x0 x1 y0 y1 z0 z1
      return [expr {$x>=$x0 && $x<=$x1 && $y>=$y0 && $y<=$y1 && $z>=$z0 && $z<=$z1}]
    }
    expr {hypot($x,$y) < $R_OUT-0.05}
  }
  # union of tubes of radius wn about each member axis, shifted along x by up to +-wx
  proc memberWake {ds wx wn} {
    global MEMBERS SRC_STEP SRC_DECAY WAKE_ZTOP Z_BOTTOM
    set st [expr {$SRC_STEP*$ds}]; set seen [dict create]; set pts {}
    set shifts {}
    for {set s [expr {-$wx}]} {$s <= $wx+1e-9} {set s [expr {$s+$wn}]} { lappend shifts $s }
    foreach m $MEMBERS {
      lassign $m a b; lassign $a ax ay az; lassign $b bx by bz
      if {min($az,$bz) > $WAKE_ZTOP} continue
      set i0 [expr {int(floor((min($ax,$bx)-$wx-$wn)/$st))}]; set i1 [expr {int(ceil((max($ax,$bx)+$wx+$wn)/$st))}]
      set j0 [expr {int(floor((min($ay,$by)-$wn)/$st))}];     set j1 [expr {int(ceil((max($ay,$by)+$wn)/$st))}]
      set k0 [expr {int(floor((min($az,$bz)-$wn)/$st))}];     set k1 [expr {int(ceil((min($WAKE_ZTOP,max($az,$bz)+$wn))/$st))}]
      for {set i $i0} {$i <= $i1} {incr i} { set x [expr {$i*$st}]
        for {set j $j0} {$j <= $j1} {incr j} { set y [expr {$j*$st}]
          for {set k $k0} {$k <= $k1} {incr k} { set z [expr {$k*$st}]
            if {$z > $WAKE_ZTOP || $z < $Z_BOTTOM-0.02} continue
            set key "$i,$j,$k"
            if {[dict exists $seen $key]} continue
            set in 0
            foreach s $shifts { if {[distSeg [list [expr {$x-$s}] $y $z] $a $b] < $wn} { set in 1; break } }
            if {!$in} continue
            dict set seen $key 1
            if {![inFloater $x $y $z] && [inBox $x $y $z]} { lappend pts [list [list $x $y $z] $ds $SRC_DECAY] }
          }
        }
      }
    }
    return $pts
  }
  proc boxWake {ds cx cy wx wy z0 z1} {
    global SRC_STEP SRC_DECAY
    set st [expr {$SRC_STEP*$ds}]; set pts {}
    for {set x [expr {$cx-$wx}]} {$x <= $cx+$wx+1e-9} {set x [expr {$x+$st}]} {
      for {set y [expr {$cy-$wy}]} {$y <= $cy+$wy+1e-9} {set y [expr {$y+$st}]} {
        for {set z $z0} {$z <= $z1+1e-9} {set z [expr {$z+$st}]} {
          if {![inFloater $x $y $z] && [inBox $x $y $z]} { lappend pts [list [list $x $y $z] $ds $SRC_DECAY] }
        }
      }
    }
    return $pts
  }
  set pts [memberWake [expr {$LAMBDA*$H_REF/$F_WAKE_MEM2}] {*}$WAKE_MEM2]
  set SRC_WMEM2 [latticeSource wake_members_outer $pts]; msg "source wake_members_outer: [llength $pts] points"
  set pts [memberWake [expr {$LAMBDA*$H_REF/$F_WAKE_MEM}] {*}$WAKE_MEM]
  set SRC_WMEM [latticeSource wake_members $pts]; msg "source wake_members: [llength $pts] points"
  set pts [boxWake [expr {$LAMBDA*$H_REF/$F_WAKE_MAIN}] 0.0 0.0 {*}$WAKE_MAIN [expr {$Z_BOTTOM-0.04}] $WAKE_ZTOP]
  set SRC_WMAIN [latticeSource wake_main $pts]; msg "source wake_main: [llength $pts] points"
  set pts {}
  foreach c $CEN { lappend pts {*}[boxWake [expr {$LAMBDA*$H_REF/$F_WAKE_UP}] {*}$c {*}$WAKE_UP $Z_HP_TOP $WAKE_ZTOP] }
  set SRC_WUP [latticeSource wake_upper $pts]; msg "source wake_upper: [llength $pts] points"
}

msg "initializing surface mesh"
set um [pw::Application begin UnstructuredSolver $DOMS]
if {[catch {$um run Initialize} err]} { msg "WARNING surface initialization: $err" }
$um end
set NTRI 0; set NWTRI 0
foreach d $DOMS { incr NTRI [$d getCellCount] }
foreach d $WALL_DOMS { incr NWTRI [$d getCellCount] }
msg "  surface cells: $NTRI total, $NWTRI on the floater"
pw::Application save [file join $OUT_DIR "${OUT_BASE}_surface.pw"]
if {$STAGE < 2} { msg "STAGE 1 done"; return }

#============================================================================
# 4. VOLUME MESH (T-Rex prism layers on the floater + isotropic tets)
#============================================================================
msg "creating block"
set rej {}
set blks [pw::BlockUnstructured createFromDomains -reject rej $DOMS]
if {[llength $blks] != 1} { error "expected 1 block, got [llength $blks] ([llength $rej] domains rejected)" }
set BLK [lindex $blks 0]
$BLK setName $VC_NAME
foreach {att val} [list BoundaryDecay $BLK_DECAY EdgeMaximumLength $DS_FAR \
    TRexMaximumLayers $BL_LAYERS TRexFullLayers $BL_FULL TRexGrowthRate $BL_GROWTH \
    TRexCellType TetPyramidPrismHex TRexIsotropicHeight 1.0 TRexPushAttributes True \
    TRexSkewCriteriaMaximumAngle $BL_MAXANGLE TRexSkewCriteriaEquiangle $BL_EQUIANG \
    TRexSkewCriteriaEquivolume $BL_EQUIVOL TRexCollisionBuffer $BL_COLLIDE \
    TRexSkewCriteriaMinimumAngle $BL_MINANGLE InteriorAlgorithm $VOL_ALG] {
  if {[catch {$BLK setUnstructuredSolverAttribute $att $val} err]} { msg "  note: block attribute $att not set ($err)" }
}
# test hook: extra block attributes from the environment, OC5_BLKATTR="name value name value ..."
if {[info exists ::env(OC5_BLKATTR)]} {
  foreach {att val} $::env(OC5_BLKATTR) {
    if {[catch {$BLK setUnstructuredSolverAttribute $att $val} err]} { msg "  note: block attribute $att not set ($err)" } else { msg "  block attribute $att = $val" }
  }
}
set TW [pw::TRexCondition create]
$TW setName wall
$TW setConditionType Wall
$TW setValue $BL_DS1
# registers {block domain} (orientation detected by Pointwise); apply replaces, so apply once
# dry faces: every sample point above Z_AIR
set AIR_DOMS {}; set WET_DOMS {}; set OFF_DOMS {}
foreach d $WALL_DOMS {
  set dry 1; set high 1
  foreach p [domSamples $d] {
    if {[lindex $p 2] < $Z_AIR-1.0e-5} { set dry 0 }
    if {[lindex $p 2] < $Z_OFF-1.0e-5} { set high 0 }
  }
  if {$high && $AIR_MODE ne "none"} { lappend OFF_DOMS $d } elseif {$dry && $AIR_MODE ne "none"} { lappend AIR_DOMS $d } else { lappend WET_DOMS $d }
}
if {[llength $OFF_DOMS] > 0} {
  set TO [pw::TRexCondition create]
  $TO setName wall_off
  $TO setConditionType Off
  set regs {}
  foreach d $OFF_DOMS { lappend regs [list $BLK $d] }
  $TO apply $regs
  msg "  no layers above z = $Z_OFF: [llength $OFF_DOMS] domains"
}
set regs {}
foreach d $WET_DOMS { lappend regs [list $BLK $d] }
$TW apply $regs
msg "  T-Rex wall condition on [$TW getRegisterCount] floater domains"
if {[llength $AIR_DOMS] > 0} {
  set TA [pw::TRexCondition create]
  $TA setName wall_air
  if {$AIR_MODE eq "wall"} {
    $TA setConditionType Wall
    $TA setValue $BL_DS1_AIR
  } else {
    $TA setConditionType Off
  }
  set regs {}
  foreach d $AIR_DOMS { lappend regs [list $BLK $d] }
  $TA apply $regs
  msg "  dry zone (z > $Z_AIR): [llength $AIR_DOMS] domains, T-Rex $AIR_MODE[expr {$AIR_MODE eq "wall" ? " first layer $BL_DS1_AIR" : ""}]"
}
msg "initializing volume mesh (T-Rex + tets; the slow step)"
set um [pw::Application begin UnstructuredSolver [list $BLK]]
if {[catch {$um run Initialize} err]} { msg "WARNING volume initialization: $err" }
$um end
set nerr 0; catch { set nerr [$BLK getInitializationErrorCount] }
msg "  block cells [$BLK getCellCount], points [$BLK getPointCount], init errors $nerr"
catch { msg "  T-Rex: layers [$BLK getTRexFullLayerCount] full / [$BLK getTRexTotalLayerCount] total, height [$BLK getTRexTotalLayerHeight], prisms [$BLK getTRexPrismCount], pyramids [$BLK getTRexPyrCount], tets [$BLK getTRexTetCount], hexes [$BLK getTRexHexCount]" }
pw::Application save [file join $OUT_DIR "${OUT_BASE}.pw"]
if {$STAGE < 3} { msg "STAGE 2 done"; return }

#============================================================================
# 5. BOUNDARY CONDITIONS AND EXODUS EXPORT
#============================================================================
set solver ""
foreach s [pw::Application getCAESolverNames] { if {[string match -nocase "*exodus*" $s]} { set solver $s; break } }
if {$solver eq ""} { error "No Exodus II exporter found in this Pointwise installation" }
pw::Application setCAESolver $solver 3
foreach {name doms} [list $BC_WALL $WALL_DOMS $BC_OUTER $OUTER_DOMS] {
  set bc [pw::BoundaryCondition create]
  $bc setName $name
  foreach t {"Side Set" "SideSet" "Wall"} { if {![catch {$bc setPhysicalType $t}]} break }
  set regs {}
  foreach d $doms { lappend regs [list $BLK $d] }
  $bc apply $regs
}
set vc [pw::VolumeCondition create]
$vc setName $VC_NAME
$vc apply [list $BLK]
pw::Application save [file join $OUT_DIR "${OUT_BASE}.pw"]
set exo [file join $OUT_DIR "${OUT_BASE}.exo"]
msg "exporting $exo"
set em [pw::Application begin CaeExport [list $BLK]]
if {[catch {
  $em initialize -strict -type CAE $exo
  catch { $em setAttribute FilePrecision Double }
  if {![$em verify]} { msg "CAE verify reported problems (see messages above)" }
  $em write
} err]} { msg "CAE export error: $err" }
$em end
msg "DONE"
