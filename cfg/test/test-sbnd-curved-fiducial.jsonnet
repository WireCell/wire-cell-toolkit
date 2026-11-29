// Checks of the SBND effective-boundary configuration (ai-helper issue 50):
//   pgrapher/experiment/sbnd/curved_fiducial.jsonnet
//   pgrapher/experiment/sbnd/curved_fiducial_profiles.jsonnet
//   and its tables, wire-cell-data sbnd/sbnd-effective-boundary-d50-v1.json
//
// Every check is an assert, so a failure stops the compilation.  wire-cell-data
// must be in the path (WIRECELL_PATH, or -J / -P):
//   jsonnet -J cfg -J <wire-cell-data> cfg/test/test-sbnd-curved-fiducial.jsonnet
//   wcsonnet -P cfg -P <wire-cell-data> cfg/test/test-sbnd-curved-fiducial.jsonnet
// The output is a short summary of what was checked.

local curved_fiducial = import 'pgrapher/experiment/sbnd/curved_fiducial.jsonnet';
local profiles = import 'pgrapher/experiment/sbnd/curved_fiducial_profiles.jsonnet';
local wc = import 'wirecell.jsonnet';

// The sbnd_pr_fv box of clus.jsonnet pr(), cm.  Typed again here on purpose: if
// the box in clus.jsonnet moves, this test must be told.
local box = { xw: 201.05, yw: 199.312, zlo: 0.85, zhi: 500.15 };
// The sbnd-wires-geometry-v0206 bounding box, cm (the box is 1 cm inside it).
local wires = { xw: 202.05, yw: 200.312, zlo: -0.15, zhi: 501.15 };

local n(a) = std.length(a);
local ascending(a) = std.foldl(function(ok, i) ok && a[i] < a[i + 1], std.range(0, n(a) - 2), true);

// Twice the signed area of a polygon (positive = counter-clockwise).
local area2(c) = std.foldl(
  function(s, i) s + c[i][0] * c[(i + 1) % n(c)][1] - c[(i + 1) % n(c)][0] * c[i][1],
  std.range(0, n(c) - 1), 0.0
);

local span = 1000.0;

// The checks every list of slabs must pass.  alim / blim: [lo, hi] limits of the
// two corner coordinates.
local check_slabs(what, slabs, alim, blim) =
  assert n(slabs) >= 1 : what + ': no slab';
  assert slabs[0].min == -span && slabs[n(slabs) - 1].max == span :
         what + ': the outer slabs must reach +-' + span;
  assert std.foldl(function(ok, i) ok && slabs[i].max == slabs[i + 1].min, std.range(0, n(slabs) - 2), true) :
         what + ': slabs are not contiguous';
  assert std.foldl(function(ok, s) ok && s.min < s.max && n(s.corners) >= 4, slabs, true) :
         what + ': a slab has no width or fewer than 4 corners';
  assert std.foldl(function(ok, s) ok && area2(s.corners) > 0, slabs, true) :
         what + ': a polygon does not wind counter-clockwise';
  assert std.foldl(
    function(ok, s) ok && std.foldl(
      function(ok2, p) ok2 && p[0] >= alim[0] && p[0] <= alim[1] && p[1] >= blim[0] && p[1] <= blim[1],
      s.corners, true
    ), slabs, true
  ) : what + ': a corner is outside the allowed range';
  // no vertex is repeated
  assert std.foldl(
    function(ok, s) ok && std.foldl(
      function(ok2, i) ok2 && (s.corners[i][0] != s.corners[(i + 1) % n(s.corners)][0]
                               || s.corners[i][1] != s.corners[(i + 1) % n(s.corners)][1]),
      std.range(0, n(s.corners) - 1), true
    ), slabs, true
  ) : what + ': a polygon repeats a vertex';
  { slabs: n(slabs), vertices: std.foldl(function(t, s) t + n(s.corners), slabs, 0),
    area2: std.foldl(function(t, s) t + area2(s.corners), slabs, 0.0) };

// --- 1. profile = null is the box --------------------------------------------------
// the 'poly' form (the default): two PolyFiducial stacks, AND-ed
local flat = curved_fiducial(form='poly');
assert curved_fiducial().form == 'poly' && curved_fiducial().fv == flat.composite :
       "the default form is 'poly'";
assert flat.boundary_xy == [{
  min: -span,
  max: span,
  corners: [[-box.xw, -box.yw], [box.xw, -box.yw], [box.xw, box.yw], [-box.xw, box.yw]],
}] : 'flat: the x-y polygon is not the sbnd_pr_fv box';
assert flat.boundary_xz == [{
  min: -span,
  max: span,
  corners: [[box.zlo, -box.xw], [box.zhi, -box.xw], [box.zhi, box.xw], [box.zlo, box.xw]],
}] : 'flat: the z-x polygon is not the sbnd_pr_fv box';
assert flat.box == box : 'flat: the box constants changed';
// the components: two PolyFiducial (axis 2 = x-y corners, axis 1 = z-x corners), AND-ed
assert flat.polys[0].type == 'PolyFiducial' && flat.polys[0].data.axis == 2;
assert flat.polys[1].type == 'PolyFiducial' && flat.polys[1].data.axis == 1;
assert flat.composite.type == 'CompositeFiducial' && flat.composite.data.logic == 'and';
assert flat.composite.data.fiducials == [wc.tn(flat.polys[0]), wc.tn(flat.polys[1])];
assert flat.tn == 'CompositeFiducial:sbndcurved-fv';
assert flat.configs == [flat.polys[0], flat.polys[1], flat.composite] :
       'configs must list the polygons before the composite that names them';
// lengths go out in WCT units
assert flat.polys[0].data.slabs[0].corners[0] == [-box.xw * wc.cm, -box.yw * wc.cm];
// a cushion moves the flat walls inward
local flat3 = curved_fiducial(cushion_x=3.0, cushion_y=2.0, cushion_z=1.0);
assert flat3.boundary_xy[0].corners[0] == [-box.xw + 3.0, -box.yw + 2.0];
assert flat3.boundary_xz[0].corners[2] == [box.zhi - 1.0, box.xw - 3.0];

// the 'trianglemesh' form: one TriangleMeshFiducial with the walls of the box,
// two knots per axis, in WCT units
local mflat = curved_fiducial(form='trianglemesh');
assert mflat.form == 'trianglemesh' && mflat.fv == mflat.mesh;
assert mflat.fv.type == 'TriangleMeshFiducial' && mflat.tn == 'TriangleMeshFiducial:sbndcurved-fv';
assert mflat.configs == [mflat.mesh] : 'the mesh form has one component';
local cm2(v) = [[v * wc.cm, v * wc.cm], [v * wc.cm, v * wc.cm]];
assert mflat.mesh.data.x == [-box.xw * wc.cm, box.xw * wc.cm] && mflat.mesh.data.y == [-box.yw * wc.cm, box.yw * wc.cm]
       && mflat.mesh.data.z == [box.zlo * wc.cm, box.zhi * wc.cm] : 'flat mesh: the knots are not the box';
assert mflat.mesh.data.xm == cm2(-box.xw) && mflat.mesh.data.xp == cm2(box.xw) && mflat.mesh.data.ym == cm2(-box.yw)
       && mflat.mesh.data.yp == cm2(box.yw) && mflat.mesh.data.zm == cm2(box.zlo) && mflat.mesh.data.zp == cm2(box.zhi) :
       'flat mesh: the walls are not the box';
assert mflat.mesh.data.cushion == [0, 0, 0];
assert curved_fiducial(cushion_x=3.0, cushion_y=2.0, cushion_z=1.0).mesh.data.cushion == [3 * wc.cm, 2 * wc.cm, 1 * wc.cm];
// the same name in both forms: clus.jsonnet refers to the volume by .tn
assert flat.tn == 'CompositeFiducial:sbndcurved-fv' && mflat.fv.name == flat.composite.name;

// --- 2. every measured profile ------------------------------------------------------
local check_profile(name, reality) =
  local p = profiles[name][reality];
  local what = name + '.' + reality;
  local nx = n(p.x);
  local ny = n(p.y);
  local nz = n(p.z);
  assert ascending(p.x) && ascending(p.y) && ascending(p.z) : what + ': knots are not ascending';
  assert n(p.ym) == nz && n(p.yp) == nz && n(p.xm) == nz && n(p.xp) == nz : what + ': ym/yp/xm/xp need nz rows';
  assert n(p.zm) == ny && n(p.zp) == ny : what + ': zm/zp need ny rows';
  assert std.foldl(function(ok, r) ok && n(r) == nx, p.ym + p.yp + p.zm + p.zp, true) :
         what + ': ym/yp/zm/zp rows need nx values';
  assert std.foldl(function(ok, r) ok && n(r) == ny, p.xm + p.xp, true) : what + ': xm/xp rows need ny values';
  // the knots are inside the anode walls (the x knots) and inside the y, z walls
  assert p.x[0] > -wires.xw && p.x[nx - 1] < wires.xw && p.y[0] > -wires.yw && p.y[ny - 1] < wires.yw
         && p.z[0] > wires.zlo && p.z[nz - 1] < wires.zhi : what + ': a knot is outside the wires';
  // The measured surface is within `slack` cm outside the wire bounding box (the data
  // frame moves each TPC by up to 0.67 cm) and within `deep` cm inside it.
  local slack = 2.0;
  local deep = 25.0;
  local c0 = curved_fiducial(profile=p);
  local c1 = curved_fiducial(profile=p, cushion_x=1.0, cushion_y=1.0, cushion_z=1.0);
  local m1 = curved_fiducial(profile=p, cushion_x=1.0, cushion_y=1.0, cushion_z=1.0, form='trianglemesh');
  assert c0.form == 'poly' && c0.fv == c0.composite && c0.configs == [c0.polys[0], c0.polys[1], c0.composite];
  local xlim = [-wires.xw - slack, wires.xw + slack];
  local ylim = [-wires.yw - slack, wires.yw + slack];
  local zlim = [wires.zlo - slack, wires.zhi + slack];
  local sxy = check_slabs(what + ' x-y', c0.boundary_xy, xlim, ylim);
  local szx = check_slabs(what + ' z-x', c0.boundary_xz, zlim, xlim);
  local sxy1 = check_slabs(what + ' x-y cushion 1', c1.boundary_xy, xlim, ylim);
  local szx1 = check_slabs(what + ' z-x cushion 1', c1.boundary_xz, zlim, xlim);
  assert sxy.slabs == nz && szx.slabs == ny : what + ': one slab per z knot (x-y) and per y knot (z-x)';
  // each wall is near its nominal position
  assert std.foldl(function(ok, r) ok && std.foldl(function(o, v) o && v > -wires.yw - slack && v < -wires.yw + deep, r, true), p.ym, true) : what + ': ym is far from the wall';
  assert std.foldl(function(ok, r) ok && std.foldl(function(o, v) o && v < wires.yw + slack && v > wires.yw - deep, r, true), p.yp, true) : what + ': yp is far from the wall';
  assert std.foldl(function(ok, r) ok && std.foldl(function(o, v) o && v > wires.zlo - slack && v < wires.zlo + deep, r, true), p.zm, true) : what + ': zm is far from the wall';
  assert std.foldl(function(ok, r) ok && std.foldl(function(o, v) o && v < wires.zhi + slack && v > wires.zhi - deep, r, true), p.zp, true) : what + ': zp is far from the wall';
  assert std.foldl(function(ok, r) ok && std.foldl(function(o, v) o && v > -wires.xw - slack && v < -wires.xw + deep, r, true), p.xm, true) : what + ': xm is far from the anode';
  assert std.foldl(function(ok, r) ok && std.foldl(function(o, v) o && v < wires.xw + slack && v > wires.xw - deep, r, true), p.xp, true) : what + ': xp is far from the anode';
  // a cushion makes every polygon smaller
  assert sxy1.area2 < sxy.area2 && szx1.area2 < szx.area2 : what + ': a cushion must shrink the polygons';
  // the config objects carry every slab, in WCT units
  assert n(c0.polys[0].data.slabs) == nz && n(c0.polys[1].data.slabs) == ny;
  assert c0.polys[0].data.slabs[0].corners[0][0] == c0.boundary_xy[0].corners[0][0] * wc.cm;
  // the trianglemesh form carries the profile itself, in WCT units, and the cushion
  local md = m1.mesh.data;
  assert m1.form == 'trianglemesh' && m1.fv.type == 'TriangleMeshFiducial' && m1.configs == [m1.mesh];
  assert md.x == [v * wc.cm for v in p.x] && md.y == [v * wc.cm for v in p.y] && md.z == [v * wc.cm for v in p.z];
  assert std.foldl(function(ok, k) ok && md[k] == [[v * wc.cm for v in r] for r in p[k]],
                   ['xm', 'xp', 'ym', 'yp', 'zm', 'zp'], true) : what + ': the mesh tables are not the profile';
  assert md.cushion == [1 * wc.cm, 1 * wc.cm, 1 * wc.cm];
  { knots: [nx, ny, nz], xy: sxy, zx: szx };

// --- 3. the profile names --------------------------------------------------------
// d50 is the surface of the job's own reality: the data surface in its own frame for
// data, the MC surface in its own frame for sim.
assert std.objectFields(profiles) == ['d50', 'd50_data', 'd50_intersect', 'd50_mc'];
assert std.foldl(function(ok, k) ok && std.objectFields(profiles[k]) == ['data', 'sim'], std.objectFields(profiles), true);
assert profiles.d50.data == profiles.d50_data.data && profiles.d50.sim == profiles.d50_mc.sim;

{
  flat: 'ok',
  profiles: {
    [name]: { [reality]: check_profile(name, reality) for reality in std.objectFields(profiles[name]) }
    for name in std.objectFields(profiles)
  },
}
