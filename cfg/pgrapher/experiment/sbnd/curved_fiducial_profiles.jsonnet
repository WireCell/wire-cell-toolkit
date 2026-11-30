// SBND effective detector boundary: the MEASURED 3D surfaces for curved_fiducial.jsonnet,
// by name.  ai-helper issue 50.
//
// The tables are configuration data in wire-cell-data:
//   sbnd/sbnd-effective-boundary-d50-v1.json   (sbnd-effective-boundary-d50-v1.md: sample, method)
// so the wire-cell-data directory must be in WIRECELL_PATH, as it is for the wire and field
// files.  Jsonnet reads the file only when one of these profiles is used: by default every SBND
// job does (clus.jsonnet pr(): curved_fv on, profile d50_intersect).  With curved_fv=false, or
// with the profiles 'flat' / 'wires', it is never opened.
//
// Layout: { <profile name>: { <reality>: <profile> } }.  clus.jsonnet pr() takes the entry of
// its curved_fv_profile knob and of the job's reality.  Each profile is in the frame the taggers
// test in that kind of job: data x_t0cor, y_cor, z_cor; sim x_t0cor, y, z (cm).
//
//   d50            the surface of the job's own reality: data surface for data, MC surface for sim
//   d50_data       the data surface in every job (moved into the sim frame for sim)
//   d50_mc         the MC surface in every job (moved into the data frame for data)
//   d50_intersect  the intersection of the two (the inner wall at every knot), in both frames
//
// A profile: x, y, z: the knots, ascending (x spans both TPCs; East at x < 0).
// ym, yp [nz][nx]: y of the low / high y wall.  zm, zp [ny][nx]: z of the upstream /
// downstream wall.  xm, xp [nz][ny]: x of the East / West anode wall.  No cushion.

local s = import 'sbnd/sbnd-effective-boundary-d50-v1.json';

{
  d50: { data: s.d50_data.data, sim: s.d50_mc.sim },
  d50_data: s.d50_data,
  d50_mc: s.d50_mc,
  d50_intersect: s.d50_intersect,
}
