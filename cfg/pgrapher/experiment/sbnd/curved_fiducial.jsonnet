// SBND effective (non-box) detector boundary for the cosmic taggers.
// ai-helper issue 50.  Counterpart of pdhd/curved_fiducial.jsonnet and
// protodunevd/curved_fiducial.jsonnet.
//
// The MicroBooNE Wire-Cell cosmic rejection (arXiv 2101.05076, sec. V.A) does not
// test a box.  It tests the EFFECTIVE boundary: the surface where reconstructed
// charge stops, which space charge moves inward from the walls.  Every tagger
// reaches the volume through IFiducial::contained().
//
// TWO FORMS OF THE VOLUME (`form`)
//
// 'poly' (the default): the form of the prototype (ToyFiducial): polygons in the
//    X-Y and the X-Z projection, binned along z and along y, and a point must be
//    inside both: a CompositeFiducial{logic: 'and'} of two PolyFiducial.  Its walls
//    are steps of one knot spacing (10 cm) along the slab axis.
//
// 'trianglemesh': one TriangleMeshFiducial (aux/src/TriangleMeshFiducial.cxx).  It
//    makes ONE closed triangle mesh from the six walls of the profile: every knot
//    of a wall is a vertex, the walls share the vertices of the edges and corners
//    where they meet, and a y or z wall is one sheet across the cathode.  So the
//    surface is continuous, with no hole and no step.  A point is inside if a ray
//    from it crosses the mesh an odd number of times.  Between knots a wall is
//    two flat triangles per cell.
//
// TWO FORMS OF THE PROFILE
//
// 1. profile = null (the default): the FLAT walls.  One 4-corner polygon in each
//    projection, at the walls of the sbnd_pr_fv box (clus.jsonnet).  With cushion 0
//    it contains the same points as that box, except a point exactly on a high wall
//    (aux/test/doctest_fiducials.cxx).  It proves the plumbing with no physics change.
//
// 2. profile = a measured 3D surface (one entry of curved_fiducial_profiles.jsonnet,
//    whose tables are in wire-cell-data, sbnd/sbnd-effective-boundary-d50-v1.json).
//    The surface is given on a grid, in cm, in the frame the taggers test
//    (x_t0cor, y_cor, z_cor for data):
//
//      x: [...]  y: [...]  z: [...]    the knots, ascending.  x spans BOTH TPCs.
//      ym, yp : [nz][nx]   y of the low / high y wall at (z knot, x knot)
//      zm, zp : [ny][nx]   z of the upstream / downstream wall at (y knot, x knot)
//      xm, xp : [nz][ny]   x of the East (x < 0) / West (x > 0) anode wall at (z knot, y knot)
//
//    The X-Y PolyFiducial (axis 2) has one slab for each z knot.  The slab polygon is
//    made of the y walls at that z (piecewise linear in x) and the anode walls at
//    that z (piecewise linear in y).  The Z-X PolyFiducial (axis 1) has one slab for
//    each y knot: the z walls at that y (piecewise linear in x) and the anode walls
//    at that y (piecewise linear in z).  A slab reaches half way to the adjacent
//    knots.  The first and the last slab continue to +-`span`, because the other
//    projection is the cut along the slab axis.  The AND of the two is a closed 3D
//    surface: the y walls depend on (x, z), the z walls on (x, y), and the anode
//    walls on (y, z).
//
// The volume spans BOTH TPCs and is continuous across the cathode, as the
// sbnd_pr_fv box is.  A cathode-crossing track is not an "exiter" at x = 0.
//
// CUSHION.  cushion_x / cushion_y / cushion_z (cm) move every wall of that axis
// inward (in the 'trianglemesh' form the walls move, then the mesh is made).
// The tagger margins are a different thing: they are the fv_tolerance vector,
// which moves the tested POINT along an axis, not the wall along its normal
// (clus/test/doctest_fiducial_tolerance_polygon.cxx).
//
// NOTHING IMPORTS THIS FILE except clus.jsonnet pr(), and pr() uses the result
// only when its curved_fv knob is on (the default).  With the knob off the
// compiled configurations are byte-identical to those before the knob.

local wc = import 'wirecell.jsonnet';

// --- the walls of the sbnd_pr_fv box, cfg/pgrapher/experiment/sbnd/clus.jsonnet (cm) ---
// = the sbnd-wires-geometry-v0206 bounding box, 1 cm inset on every face.
local XW = 201.05;    // anode faces, x = -XW (East, TPC0) and +XW (West, TPC1)
local YW = 199.312;   // y walls, y = -YW and +YW
local ZLO = 0.85;     // upstream z wall
local ZHI = 500.15;   // downstream z wall

function(profile=null,
         cushion_x=0.0, cushion_y=0.0, cushion_z=0.0,  // cm, inward from the surface
         name_prefix='sbndcurved',
         form='poly')                                  // 'poly' or 'trianglemesh'

  // The axis span of an outer slab.  It is only a bounding-box short circuit
  // (PolyFiducial::contained returns false outside the union box before it tries a
  // slab), so it must be larger than any point a tagger tests.
  local span = 1000.0;

  // Two wall knots closer than this (cm) are merged at a polygon corner.
  local gap = 0.5;

  // Slab edges along the slab axis for knots K: half way between knots.
  local edges(K) =
    [-span]
    + [0.5 * (K[i] + K[i + 1]) for i in std.range(0, std.length(K) - 2)]
    + [span];

  // One closed polygon in a plane (a, b), from four walls:
  //   lo[i], hi[i] : b of the low-b / high-b wall at the knots A[i]
  //   am[j], ap[j] : a of the low-a / high-a wall at the knots B[j]
  //   ca, cb       : the cushion along a and along b
  // The order is: low-b wall (a increases), high-a wall (b increases), high-b wall
  // (a decreases), low-a wall (b decreases).  A corner is the side wall at the
  // nearest end knot of B and the low/high wall at the nearest end knot of A.
  local poly(A, lo, hi, B, am, ap, ca, cb) =
    local nA = std.length(A);
    local nB = std.length(B);
    local a_ll = am[0] + ca;
    local a_lr = ap[0] - ca;
    local a_ul = am[nB - 1] + ca;
    local a_ur = ap[nB - 1] - ca;
    local b_ll = lo[0] + cb;
    local b_lr = lo[nA - 1] + cb;
    local b_ul = hi[0] - cb;
    local b_ur = hi[nA - 1] - cb;
    [[a_ll, b_ll]]
    + [[A[i], lo[i] + cb] for i in std.range(0, nA - 1)
       if A[i] > a_ll + gap && A[i] < a_lr - gap]
    + [[a_lr, b_lr]]
    + [[ap[j] - ca, B[j]] for j in std.range(0, nB - 1)
       if B[j] > b_lr + gap && B[j] < b_ur - gap]
    + [[a_ur, b_ur]]
    + [[A[i], hi[i] - cb] for i in std.reverse(std.range(0, nA - 1))
       if A[i] > a_ul + gap && A[i] < a_ur - gap]
    + [[a_ul, b_ul]]
    + [[am[j] + ca, B[j]] for j in std.reverse(std.range(0, nB - 1))
       if B[j] > b_ll + gap && B[j] < b_ul - gap];

  // --- the slabs, in cm.  X-Y corners are (x, y); Z-X corners are (z, x). ---
  local xy_slabs =
    if profile == null then
      [{
        min: -span,
        max: span,
        corners: [[-XW + cushion_x, -YW + cushion_y], [XW - cushion_x, -YW + cushion_y],
                  [XW - cushion_x, YW - cushion_y], [-XW + cushion_x, YW - cushion_y]],
      }]
    else
      local ze = edges(profile.z);
      [{
        min: ze[k],
        max: ze[k + 1],
        corners: poly(profile.x, profile.ym[k], profile.yp[k],
                      profile.y, profile.xm[k], profile.xp[k], cushion_x, cushion_y),
      } for k in std.range(0, std.length(profile.z) - 1)];

  local zx_slabs =
    if profile == null then
      [{
        min: -span,
        max: span,
        corners: [[ZLO + cushion_z, -XW + cushion_x], [ZHI - cushion_z, -XW + cushion_x],
                  [ZHI - cushion_z, XW - cushion_x], [ZLO + cushion_z, XW - cushion_x]],
      }]
    else
      local ye = edges(profile.y);
      local nz = std.length(profile.z);
      [{
        min: ye[j],
        max: ye[j + 1],
        // plane (a, b) = (z, x): the low-b / high-b walls are the East / West anode
        // walls along z, the low-a / high-a walls are the z walls along x.
        corners: poly(profile.z, [profile.xm[k][j] for k in std.range(0, nz - 1)],
                      [profile.xp[k][j] for k in std.range(0, nz - 1)],
                      profile.x, profile.zm[j], profile.zp[j], cushion_z, cushion_x),
      } for j in std.range(0, std.length(profile.y) - 1)];

  // PolyFiducial stacks polygon slabs along `axis`.  The corners are the two
  // TRANSVERSE coordinates in the order (axis+1, axis+2) mod 3:
  //   axis 2 (z) -> (x, y);  axis 1 (y) -> (z, x).
  // Slabs INSIDE one PolyFiducial are OR-ed, so the AND of the two projections has
  // to be the composite's.
  local to_wc(slabs) = [{
    min: s.min * wc.cm,
    max: s.max * wc.cm,
    corners: [[p[0] * wc.cm, p[1] * wc.cm] for p in s.corners],
  } for s in slabs];

  local xy_poly = {
    type: 'PolyFiducial',
    name: name_prefix + '-xy',
    data: { axis: 2, slabs: to_wc(xy_slabs) },
  };
  local xz_poly = {
    type: 'PolyFiducial',
    name: name_prefix + '-xz',
    data: { axis: 1, slabs: to_wc(zx_slabs) },
  };
  local composite = {
    type: 'CompositeFiducial',
    name: name_prefix + '-fv',
    data: {
      logic: 'and',
      fiducials: [wc.tn(xy_poly), wc.tn(xz_poly)],
    },
  };

  // --- the 'trianglemesh' form: the walls as tables, in WCT units -----------------
  // profile = null: the walls of the box, two knots per axis.
  local flat2(v) = [[v, v], [v, v]];
  local walls = if profile == null then {
    x: [-XW, XW], y: [-YW, YW], z: [ZLO, ZHI],
    xm: flat2(-XW), xp: flat2(XW), ym: flat2(-YW), yp: flat2(YW), zm: flat2(ZLO), zp: flat2(ZHI),
  } else profile;
  local cm1(a) = [v * wc.cm for v in a];
  local cm2(t) = [cm1(r) for r in t];
  local mesh = {
    type: 'TriangleMeshFiducial',
    name: name_prefix + '-fv',
    data: {
      x: cm1(walls.x), y: cm1(walls.y), z: cm1(walls.z),
      xm: cm2(walls.xm), xp: cm2(walls.xp),   // [nz][ny]
      ym: cm2(walls.ym), yp: cm2(walls.yp),   // [nz][nx]
      zm: cm2(walls.zm), zp: cm2(walls.zp),   // [ny][nx]
      cushion: [cushion_x * wc.cm, cushion_y * wc.cm, cushion_z * wc.cm],
    },
  };
  local fv =
    if form == 'poly' then composite
    else if form == 'trianglemesh' then mesh
    else error "curved_fiducial: form must be 'poly' or 'trianglemesh', not '%s'" % form;

  {
    form: form,
    fv: fv,                     // the volume of this form
    tn: wc.tn(fv),              // reference the volume by this type:name
    configs: if form == 'trianglemesh' then [mesh] else [xy_poly, xz_poly, composite],
    mesh: mesh,
    polys: [xy_poly, xz_poly],
    composite: composite,
    // the slabs in cm ({min, max, corners}), for a doc, a plot or a test:
    // boundary_xy corners are (x, y), boundary_xz corners are (z, x).
    boundary_xy: xy_slabs,
    boundary_xz: zx_slabs,
    // the box this file reduces to with profile = null, in cm
    box: { xw: XW, yw: YW, zlo: ZLO, zhi: ZHI },
  }
