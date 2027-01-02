// See StopMarks.h.
#include "WireCellClus/StopMarks.h"
#include "WireCellUtil/Exceptions.h"

#include <algorithm>
#include <cmath>

using namespace WireCell;
using namespace WireCell::Clus;
using StopMarks::Box2;
using StopMarks::Point2;

std::vector<Box2> StopMarks::seams(const std::vector<Area>& areas)
{
    std::vector<Box2> out;
    for (size_t i = 0; i < areas.size(); ++i) {
        for (size_t j = i + 1; j < areas.size(); ++j) {
            if (areas[i].anode == areas[j].anode) continue;
            const Box2 &a = areas[i].box, &b = areas[j].box;
            for (int along = 0; along < 2; ++along) {    // the shared extent is in this direction, the gap in the other
                const int across = 1 - along;
                Box2 s;
                s.low[along] = std::max(a.low[along], b.low[along]);
                s.high[along] = std::min(a.high[along], b.high[along]);
                if (!(s.low[along] < s.high[along])) continue;
                const Box2 &first = a.low[across] <= b.low[across] ? a : b, &second = a.low[across] <= b.low[across] ? b : a;
                s.low[across] = first.high[across];
                s.high[across] = second.low[across];
                if (s.low[across] > s.high[across]) continue;    // they overlap
                const bool free = std::none_of(areas.begin(), areas.end(), [&](const Area& c) {
                    return c.box.low[0] < s.high[0] && c.box.high[0] > s.low[0] && c.box.low[1] < s.high[1] && c.box.high[1] > s.low[1];
                });
                if (free) out.push_back(s);
            }
        }
    }
    return out;
}

double StopMarks::distance(const Point2& p, const Box2& box)
{
    const double y = std::max({box.low[0] - p[0], 0.0, p[0] - box.high[0]}), z = std::max({box.low[1] - p[1], 0.0, p[1] - box.high[1]});
    return std::sqrt(y * y + z * z);
}

double StopMarks::distance(const Point2& p, const std::vector<Point2>& corners)
{
    if (corners.empty()) raise<ValueError>("StopMarks: an area without corners");
    const size_t n = corners.size();
    Point2 middle{};
    for (const auto& c : corners) {
        middle[0] += c[0] / n;
        middle[1] += c[1] / n;
    }
    std::vector<Point2> ring = corners;
    std::sort(ring.begin(), ring.end(), [&](const Point2& a, const Point2& b) { return std::atan2(a[1] - middle[1], a[0] - middle[0]) < std::atan2(b[1] - middle[1], b[0] - middle[0]); });
    double best = HUGE_VAL, area = 0;
    bool left = true, right = true;    // of every side
    for (size_t i = 0; i < n; ++i) {
        const Point2 &a = ring[i], &b = ring[(i + 1) % n];
        const double uy = b[0] - a[0], uz = b[1] - a[1], py = p[0] - a[0], pz = p[1] - a[1], length = uy * uy + uz * uz;
        const double t = length > 0 ? std::clamp((py * uy + pz * uz) / length, 0.0, 1.0) : 0.0;
        best = std::min(best, std::hypot(py - t * uy, pz - t * uz));
        const double cross = uy * pz - uz * py;
        left = left && cross >= 0;
        right = right && cross <= 0;
        area += (a[0] - middle[0]) * (b[1] - middle[1]) - (a[1] - middle[1]) * (b[0] - middle[0]);
    }
    return n > 2 && area != 0 && (left || right) ? 0 : best;
}
