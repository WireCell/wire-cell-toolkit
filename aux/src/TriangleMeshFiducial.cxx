/** A closed volume bounded by six walls, tested as ONE closed triangle mesh.

    The six walls are given on grids of knots, each as a function of the two
    other coordinates:

      x : [nx] y : [ny] z : [nz]   knots, ascending (at least 2 each)
      xm, xp : [nz][ny]   x of the low / high x wall at (z knot, y knot)
      ym, yp : [nz][nx]   y of the low / high y wall at (z knot, x knot)
      zm, zp : [ny][nx]   z of the low / high z wall at (y knot, x knot)

    Between knots a wall is bilinear; beyond the first / last knot it is
    constant.  "cushion" [cx, cy, cz] moves the two walls of each axis inward
    by that distance.

    The volume is the inside of one closed triangle mesh made from the walls:

    - Take a grid of nodes whose lines are the knots plus one line beyond each
      end, on every axis.  The nodes on the outside of that grid lie on six
      faces; each face is a grid of quads.

    - Move each such node into the volume: put each coordinate in turn between
      its two walls (evaluated at the node), until nothing moves.  A node of a
      face goes to its wall at the knots, a node of an edge goes to the edge
      where two walls meet, a node of a corner goes to the corner.  The faces
      share the nodes of their edges, so the mesh has no border and no hole.

    - Each quad gives two triangles, (0,1,2) and (0,2,3), turned so that their
      normal points out.  Configuration fails if a triangle with an area points
      in (the walls fold over: a cushion that is too large, or a wall that is
      too steep), or if an edge is not in exactly two triangles.

    contained(p): a ray from p along +x crosses the mesh an odd number of times.
    A point exactly on an edge of a triangle (as seen along x) is decided as if
    it were moved by (eps, eps^2) in (y, z), and the edge function is computed
    from the lower end of the edge, so every crossing is counted exactly once.
    A grid of cells in (y, z) gives the triangles to try.

    SBND uses it for the effective detector boundary of the cosmic taggers
    (ai-helper issue 50): cfg/pgrapher/experiment/sbnd/curved_fiducial.jsonnet,
    form 'trianglemesh'.  There the default form is 'poly' (PolyFiducial).
*/

#include "WireCellIface/IFiducial.h"
#include "WireCellIface/IConfigurable.h"

#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/Units.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

// Implementation is local to this comp. unit (as BoxFiducial, PolyFiducial).
class TriangleMeshFiducial;

WIRECELL_FACTORY(TriangleMeshFiducial, TriangleMeshFiducial,
                 WireCell::IFiducial, WireCell::IConfigurable)

using namespace WireCell;

namespace {

    using P3 = std::array<double, 3>;

    // One wall: the coordinate `axis` as a bilinear function of the coordinates
    // iu (columns) and iv (rows) of the table.
    struct Wall {
        int axis{0}, iu{1}, iv{2};
        std::vector<double> U, V, T;   // T[row * nu + col]
        double shift{0};               // + cushion for a low wall, - cushion for a high wall

        static size_t interval(const std::vector<double>& K, double k)
        {
            const size_t n = K.size();
            size_t i = std::upper_bound(K.begin(), K.end(), k) - K.begin();
            i = (i == 0) ? 0 : i - 1;
            return std::min(i, n - 2);
        }

        double at(const P3& p) const
        {
            const double u = std::min(std::max(p[iu], U.front()), U.back());
            const double v = std::min(std::max(p[iv], V.front()), V.back());
            const size_t i = interval(U, u), j = interval(V, v), nu = U.size();
            const double t = (u - U[i]) / (U[i + 1] - U[i]);
            const double s = (v - V[j]) / (V[j + 1] - V[j]);
            return (1 - t) * (1 - s) * T[j * nu + i] + t * (1 - s) * T[j * nu + i + 1]
                 + (1 - t) * s * T[(j + 1) * nu + i] + t * s * T[(j + 1) * nu + i + 1] + shift;
        }
    };

    // The edge function of the directed edge u -> w at (py, pz) in the (y, z)
    // plane, computed from the lower end of the edge, and its sign for the point
    // moved by (eps, eps^2).
    inline void edge_fn(const P3& u, const P3& w, double py, double pz, double& E, int& sg)
    {
        const bool swap = (u[1] > w[1]) || (u[1] == w[1] && u[2] > w[2]);
        const P3& a = swap ? w : u;
        const P3& b = swap ? u : w;
        const double by = b[1] - a[1], bz = b[2] - a[2];
        E = by * (pz - a[2]) - bz * (py - a[1]);
        if (E != 0) {
            sg = (E > 0) ? 1 : -1;
        }
        else {
            const double tie = (bz != 0) ? -bz : by;
            sg = (tie > 0) ? 1 : ((tie < 0) ? -1 : 0);
        }
        if (swap) {
            E = -E;
            sg = -sg;
        }
    }
}

class TriangleMeshFiducial : public IFiducial, public IConfigurable {
    std::vector<P3> m_vtx;
    std::vector<std::array<int, 3>> m_tri;

    // lookup grid in (y, z)
    double m_y0{0}, m_z0{0}, m_cell{5 * units::cm};
    int m_ny{0}, m_nz{0};
    std::vector<int> m_start, m_list;   // CSR: triangles of cell c are m_list[m_start[c] .. m_start[c+1])

   public:
    TriangleMeshFiducial() {}
    virtual ~TriangleMeshFiducial() {}

    virtual Configuration default_configuration() const
    {
        Configuration cfg;
        for (const char* k : {"x", "y", "z", "xm", "xp", "ym", "yp", "zm", "zp"}) {
            cfg[k] = Json::arrayValue;
        }
        cfg["cushion"] = Json::arrayValue;
        cfg["cushion"].append(0.0);
        cfg["cushion"].append(0.0);
        cfg["cushion"].append(0.0);
        cfg["cell"] = 5 * units::cm;
        return cfg;
    }

    static std::vector<double> knots(const Configuration& cfg, const std::string& key)
    {
        std::vector<double> K;
        for (const auto& j : cfg[key]) K.push_back(j.asDouble());
        if (K.size() < 2) raise<ValueError>("TriangleMeshFiducial: '%s' needs at least 2 knots", key);
        for (size_t i = 0; i + 1 < K.size(); ++i) {
            if (!(K[i] < K[i + 1])) raise<ValueError>("TriangleMeshFiducial: knots '%s' are not ascending", key);
        }
        return K;
    }

    static Wall table(const Configuration& cfg, const std::string& key, int axis, int iu, int iv,
                      const std::vector<double>& U, const std::vector<double>& V, double shift)
    {
        Wall w;
        w.axis = axis;
        w.iu = iu;
        w.iv = iv;
        w.U = U;
        w.V = V;
        w.shift = shift;
        const auto& rows = cfg[key];
        if (rows.size() != V.size()) raise<ValueError>("TriangleMeshFiducial: '%s' needs %d rows", key, (int) V.size());
        for (const auto& row : rows) {
            if (row.size() != U.size()) raise<ValueError>("TriangleMeshFiducial: '%s' needs %d columns", key, (int) U.size());
            for (const auto& v : row) w.T.push_back(v.asDouble());
        }
        return w;
    }

    virtual void configure(const Configuration& cfg)
    {
        const auto X = knots(cfg, "x"), Y = knots(cfg, "y"), Z = knots(cfg, "z");
        P3 c{0, 0, 0};
        if (cfg["cushion"].isArray() && cfg["cushion"].size() == 3) {
            for (int a = 0; a < 3; ++a) c[a] = cfg["cushion"][a].asDouble();
        }
        else if (!cfg["cushion"].isNull()) {
            raise<ValueError>("TriangleMeshFiducial: 'cushion' must be [cx, cy, cz]");
        }
        m_cell = get(cfg, "cell", m_cell);
        if (!(m_cell > 0)) raise<ValueError>("TriangleMeshFiducial: 'cell' must be > 0");

        // the low and the high wall of each axis
        const std::array<Wall, 3> lo = {table(cfg, "xm", 0, 1, 2, Y, Z, +c[0]),
                                        table(cfg, "ym", 1, 0, 2, X, Z, +c[1]),
                                        table(cfg, "zm", 2, 0, 1, X, Y, +c[2])};
        const std::array<Wall, 3> hi = {table(cfg, "xp", 0, 1, 2, Y, Z, -c[0]),
                                        table(cfg, "yp", 1, 0, 2, X, Z, -c[1]),
                                        table(cfg, "zp", 2, 0, 1, X, Y, -c[2])};

        // grid lines: the knots plus one line outside all walls at each end
        const std::array<const std::vector<double>*, 3> K = {&X, &Y, &Z};
        std::array<std::vector<double>, 3> g;
        for (int a = 0; a < 3; ++a) {
            const double out = 1 * units::m;
            const double lo_min = *std::min_element(lo[a].T.begin(), lo[a].T.end());
            const double hi_max = *std::max_element(hi[a].T.begin(), hi[a].T.end());
            g[a].push_back(std::min(lo_min, K[a]->front()) - std::abs(c[a]) - out);
            g[a].insert(g[a].end(), K[a]->begin(), K[a]->end());
            g[a].push_back(std::max(hi_max, K[a]->back()) + std::abs(c[a]) + out);
        }
        const int n0 = g[0].size(), n1 = g[1].size(), n2 = g[2].size();

        // the nodes on the outside of the grid, moved into the volume
        std::vector<int> idx(n0 * n1 * n2, -1);
        auto at = [&](int i, int j, int k) -> int& { return idx[(i * n1 + j) * n2 + k]; };
        m_vtx.clear();
        for (int i = 0; i < n0; ++i) {
            for (int j = 0; j < n1; ++j) {
                for (int k = 0; k < n2; ++k) {
                    if (!(i == 0 || i == n0 - 1 || j == 0 || j == n1 - 1 || k == 0 || k == n2 - 1)) continue;
                    P3 p{g[0][i], g[1][j], g[2][k]};
                    int it = 0;
                    for (; it < 200; ++it) {
                        const P3 q = p;
                        for (int a = 0; a < 3; ++a) {
                            p[a] = std::min(std::max(p[a], lo[a].at(p)), hi[a].at(p));
                        }
                        double d = 0;
                        for (int a = 0; a < 3; ++a) d = std::max(d, std::abs(p[a] - q[a]));
                        if (d < 1e-9 * units::cm) break;
                    }
                    if (it == 200) {
                        raise<ValueError>("TriangleMeshFiducial: the walls do not meet at a stable edge near (%f, %f, %f)",
                                          p[0], p[1], p[2]);
                    }
                    for (int a = 0; a < 3; ++a) {
                        if (lo[a].at(p) > hi[a].at(p)) {
                            raise<ValueError>("TriangleMeshFiducial: the two walls of axis %d cross near (%f, %f, %f) "
                                              "(the cushion is too large)", a, p[0], p[1], p[2]);
                        }
                    }
                    at(i, j, k) = m_vtx.size();
                    m_vtx.push_back(p);
                }
            }
        }

        // two triangles per quad of each face, normals out
        m_tri.clear();
        const std::array<int, 3> n = {n0, n1, n2};
        for (int ax = 0; ax < 3; ++ax) {
            const int a1 = (ax == 0) ? 1 : 0, a2 = (ax == 2) ? 1 : 2;   // the other two axes, ascending
            for (int low = 1; low >= 0; --low) {
                const bool reverse = ((ax != 1) == (low == 1));
                const int fixed = low ? 0 : n[ax] - 1;
                for (int u = 0; u + 1 < n[a1]; ++u) {
                    for (int v = 0; v + 1 < n[a2]; ++v) {
                        auto node = [&](int uu, int vv) {
                            std::array<int, 3> ijk;
                            ijk[ax] = fixed;
                            ijk[a1] = uu;
                            ijk[a2] = vv;
                            return at(ijk[0], ijk[1], ijk[2]);
                        };
                        std::array<int, 4> q = {node(u, v), node(u + 1, v), node(u + 1, v + 1), node(u, v + 1)};
                        if (reverse) std::reverse(q.begin(), q.end());
                        m_tri.push_back({q[0], q[1], q[2]});
                        m_tri.push_back({q[0], q[2], q[3]});
                    }
                }
            }
        }
        check_mesh(n);
        make_grid();
    }

    // every edge in exactly two triangles, in opposite directions; no triangle
    // with an area points in
    void check_mesh(const std::array<int, 3>& n) const
    {
        std::unordered_map<uint64_t, int> count;
        const uint64_t nv = m_vtx.size();
        for (const auto& t : m_tri) {
            for (int e = 0; e < 3; ++e) ++count[(uint64_t) t[e] * nv + (uint64_t) t[(e + 1) % 3]];
        }
        for (const auto& [key, cnt] : count) {
            const uint64_t a = key / nv, b = key % nv;
            auto rev = count.find(b * nv + a);
            if (cnt != 1 || rev == count.end() || rev->second != 1) {
                raise<ValueError>("TriangleMeshFiducial: the mesh is not closed (edge %d-%d)", (int) a, (int) b);
            }
        }
        // the outward direction of each triangle is the one of its face: faces
        // were made in the order (x low, x high, y low, y high, z low, z high)
        size_t t0 = 0;
        for (int ax = 0; ax < 3; ++ax) {
            const int a1 = (ax == 0) ? 1 : 0, a2 = (ax == 2) ? 1 : 2;
            const size_t per_face = 2 * (size_t) (n[a1] - 1) * (n[a2] - 1);
            for (int low = 1; low >= 0; --low) {
                for (size_t t = t0; t < t0 + per_face; ++t) {
                    const P3 &A = m_vtx[m_tri[t][0]], &B = m_vtx[m_tri[t][1]], &C = m_vtx[m_tri[t][2]];
                    const P3 e1{B[0] - A[0], B[1] - A[1], B[2] - A[2]}, e2{C[0] - A[0], C[1] - A[1], C[2] - A[2]};
                    const P3 nn{e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2], e1[0] * e2[1] - e1[1] * e2[0]};
                    const double area2 = std::sqrt(nn[0] * nn[0] + nn[1] * nn[1] + nn[2] * nn[2]);
                    if (area2 < 2e-3 * units::mm * units::mm) continue;   // the two ends of an edge met: no area
                    const double out = low ? -nn[ax] : nn[ax];
                    if (!(out > 0)) {
                        raise<ValueError>("TriangleMeshFiducial: the walls fold over near (%f, %f, %f) "
                                          "(the cushion is too large, or a wall is too steep)", A[0], A[1], A[2]);
                    }
                }
                t0 += per_face;
            }
        }
    }

    void make_grid()
    {
        double y1 = m_vtx[0][1], z1 = m_vtx[0][2];
        m_y0 = y1;
        m_z0 = z1;
        for (const auto& p : m_vtx) {
            m_y0 = std::min(m_y0, p[1]);
            y1 = std::max(y1, p[1]);
            m_z0 = std::min(m_z0, p[2]);
            z1 = std::max(z1, p[2]);
        }
        m_ny = (int) std::floor((y1 - m_y0) / m_cell) + 1;
        m_nz = (int) std::floor((z1 - m_z0) / m_cell) + 1;
        std::vector<std::vector<int>> cells(m_ny * m_nz);
        for (size_t t = 0; t < m_tri.size(); ++t) {
            const P3 &A = m_vtx[m_tri[t][0]], &B = m_vtx[m_tri[t][1]], &C = m_vtx[m_tri[t][2]];
            // a triangle edge-on to x is never crossed
            if ((B[1] - A[1]) * (C[2] - A[2]) - (B[2] - A[2]) * (C[1] - A[1]) == 0) continue;
            const int iy0 = (int) std::floor((std::min({A[1], B[1], C[1]}) - m_y0) / m_cell);
            const int iy1 = (int) std::floor((std::max({A[1], B[1], C[1]}) - m_y0) / m_cell);
            const int iz0 = (int) std::floor((std::min({A[2], B[2], C[2]}) - m_z0) / m_cell);
            const int iz1 = (int) std::floor((std::max({A[2], B[2], C[2]}) - m_z0) / m_cell);
            for (int iy = iy0; iy <= iy1; ++iy) {
                for (int iz = iz0; iz <= iz1; ++iz) cells[iy * m_nz + iz].push_back(t);
            }
        }
        m_start.assign(1, 0);
        m_list.clear();
        for (const auto& c : cells) {
            m_list.insert(m_list.end(), c.begin(), c.end());
            m_start.push_back(m_list.size());
        }
    }

    // IFiducial
    virtual bool contained(const Point& point) const
    {
        const double px = point.x(), py = point.y(), pz = point.z();
        const double fy = std::floor((py - m_y0) / m_cell), fz = std::floor((pz - m_z0) / m_cell);
        if (!(fy >= 0 && fy < m_ny && fz >= 0 && fz < m_nz)) return false;
        const int c = (int) fy * m_nz + (int) fz;
        int crossings = 0;
        for (int k = m_start[c]; k < m_start[c + 1]; ++k) {
            const auto& t = m_tri[m_list[k]];
            const P3 &A = m_vtx[t[0]], &B = m_vtx[t[1]], &C = m_vtx[t[2]];
            double Eab, Ebc, Eca;
            int sab, sbc, sca;
            edge_fn(A, B, py, pz, Eab, sab);
            edge_fn(B, C, py, pz, Ebc, sbc);
            edge_fn(C, A, py, pz, Eca, sca);
            const bool in = (sab > 0 && sbc > 0 && sca > 0) || (sab < 0 && sbc < 0 && sca < 0);
            if (!in) continue;
            const double w = Ebc + Eca + Eab;
            const double xh = (Ebc * A[0] + Eca * B[0] + Eab * C[0]) / w;
            if (xh > px) ++crossings;
        }
        return crossings % 2 == 1;
    }
};
