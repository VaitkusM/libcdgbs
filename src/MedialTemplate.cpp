// Medial-axis based quad templates over curved domains: extraction of the
// medial axis from the domain tessellation, its simplification, the depth-2
// quad template and the dual refinement to higher depths. See
// libcdgbs/MedialTemplate.hpp.
//
// Setting the environment variable CDGBS_MEDIAL_DEBUG prints the traced
// bisector chains to stderr.

#include "libcdgbs/MedialTemplate.hpp"

#include "MedialTemplateDetail.hpp"

#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace libcdgbs {

using Geometry::Point2D;
using Geometry::Point3D;
using Geometry::PointVector;
using Geometry::Vector2D;

using namespace detail; // shared with TemplateLattice.cpp

namespace {

using Domain = TemplateDomain;
using Triangle = std::array<size_t, 3>;

} // namespace

namespace detail {

double polylineLength(const std::vector<Point2D> &poly) {
    double len = 0;
    for (size_t k = 0; k + 1 < poly.size(); ++k)
        len += (poly[k + 1] - poly[k]).norm();
    return len;
}

/// Point at arc-length fraction t along a polyline.
Point2D polylineAt(const std::vector<Point2D> &poly, double t) {
    const double target = t * polylineLength(poly);
    double acc = 0;
    for (size_t k = 0; k + 1 < poly.size(); ++k) {
        const double seg = (poly[k + 1] - poly[k]).norm();
        if (acc + seg >= target && seg > 0)
            return poly[k] + (poly[k + 1] - poly[k]) * ((target - acc) / seg);
        acc += seg;
    }
    return poly.empty() ? Point2D(0, 0) : poly.back();
}

} // namespace detail

namespace {

/// Splits a polyline at arc fraction t into two halves (both keep the cut point).
void splitPolyline(const std::vector<Point2D> &poly, double t,
                   std::vector<Point2D> &first, std::vector<Point2D> &second) {
    const double target = t * polylineLength(poly);
    first.clear();
    second.clear();
    double acc = 0;
    size_t k = 0;
    first.push_back(poly.front());
    for (; k + 1 < poly.size(); ++k) {
        const double seg = (poly[k + 1] - poly[k]).norm();
        if (acc + seg >= target && seg > 0)
            break;
        acc += seg;
        first.push_back(poly[k + 1]);
    }
    const Point2D cut = k + 1 < poly.size()
                            ? poly[k] + (poly[k + 1] - poly[k]) *
                                            ((target - acc) / (poly[k + 1] - poly[k]).norm())
                            : poly.back();
    first.push_back(cut);
    second.push_back(cut);
    for (size_t m = k + 1; m < poly.size(); ++m)
        second.push_back(poly[m]);
}

/// Point-to-segment distance.
double segmentDistance(const Point2D &p, const Point2D &a, const Point2D &b,
                       Point2D *closest = nullptr) {
    const Vector2D d = b - a;
    const double len2 = d * d;
    double t = len2 > 1e-18 ? std::clamp(((p - a) * d) / len2, 0.0, 1.0) : 0.0;
    const Point2D q = a + d * t;
    if (closest)
        *closest = q;
    return (p - q).norm();
}

/// Per-side distance fields: parametric h (clamped) or Euclidean distance
/// to the side's boundary polyline.
std::vector<std::vector<double>> distanceFields(const Domain &domain, bool euclidean) {
    const size_t n = domain.s.size(), nv = domain.points.size();
    std::vector<std::vector<double>> d(n, std::vector<double>(nv, 0.0));
    for (size_t i = 0; i < n; ++i) {
        if (!euclidean) {
            for (size_t v = 0; v < nv; ++v)
                d[i][v] = std::clamp(domain.h[i][v], 0.0, 1.0);
        } else {
            const auto &poly = domain.boundary[i];
            for (size_t v = 0; v < nv; ++v) {
                double best = std::numeric_limits<double>::max();
                for (size_t k = 0; k + 1 < poly.size(); ++k)
                    best = std::min(best,
                                    segmentDistance(domain.points[v], poly[k], poly[k + 1]));
                d[i][v] = best;
            }
        }
    }
    return d;
}

/// Convex polygon in barycentric coordinates over one triangle, with a
/// provenance tag per edge: tag of the edge ARRIVING at vertex k is
/// in_tag[k] — 0..2 for the triangle's own (mesh) edges, 3 + j for the cut
/// by the bisector against label j. Used by the exact P1 lower-envelope
/// construction.
struct TaggedPoly {
    std::vector<std::array<double, 3>> v;
    std::vector<int> in_tag;
};

/// Sutherland-Hodgman clip by the half-plane {affine <= 0}, the affine
/// function given by its three vertex values (barycentric-linear).
TaggedPoly clipTagged(const TaggedPoly &in, const std::array<double, 3> &dv,
                      int cut_tag) {
    TaggedPoly out;
    const size_t m = in.v.size();
    const auto val = [&](size_t k) {
        return in.v[k][0] * dv[0] + in.v[k][1] * dv[1] + in.v[k][2] * dv[2];
    };
    for (size_t k = 0; k < m; ++k) {
        const size_t k1 = (k + 1) % m;
        const double dp = val(k), dq = val(k1);
        const bool pin = dp <= 0.0, qin = dq <= 0.0;
        const int tag = in.in_tag[k1];
        const auto cut = [&]() {
            const double t = dp / (dp - dq);
            std::array<double, 3> r;
            for (int c = 0; c < 3; ++c)
                r[c] = in.v[k][c] + (in.v[k1][c] - in.v[k][c]) * t;
            return r;
        };
        if (pin && qin) {
            out.v.push_back(in.v[k1]);
            out.in_tag.push_back(tag);
        } else if (pin && !qin) {
            out.v.push_back(cut());
            out.in_tag.push_back(tag);
        } else if (!pin && qin) {
            out.v.push_back(cut());
            out.in_tag.push_back(cut_tag);
            out.v.push_back(in.v[k1]);
            out.in_tag.push_back(tag);
        }
    }
    return out;
}

/// Exact dominance cells of the per-label affine fields on one triangle:
/// half-plane clipping with vertex-value pretests (all-positive differences
/// discard the label, all-non-positive are redundant; everywhere-ties break
/// symbolically to the lower label). Returns nonempty cells only.
struct TriCell {
    size_t label;
    TaggedPoly poly;
};
std::vector<TriCell> dominanceCells(const std::vector<std::array<double, 3>> &vals,
                                    double tie_tol) {
    const size_t m = vals.size();
    std::vector<TriCell> out;
    for (size_t i = 0; i < m; ++i) {
        TaggedPoly poly;
        poly.v = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
        poly.in_tag = {2, 0, 1}; // edge (v2,v0) arrives at v0, (v0,v1) at v1, ...
        bool alive = true;
        for (size_t j = 0; j < m && alive; ++j) {
            if (j == i)
                continue;
            // Two fields within the tolerance of each other at a vertex are
            // equal there. That is decided per vertex, so every triangle
            // around the vertex sees the same, and the cells of neighbouring
            // triangles agree along their common edge: a bisector that runs
            // within the tolerance of a mesh edge runs along it.
            std::array<double, 3> dv;
            for (int a = 0; a < 3; ++a) {
                dv[a] = vals[i][a] - vals[j][a];
                if (std::abs(dv[a]) <= tie_tol)
                    dv[a] = 0.0;
            }
            const bool tied = std::abs(dv[0]) <= tie_tol && std::abs(dv[1]) <= tie_tol &&
                              std::abs(dv[2]) <= tie_tol;
            if (tied) {
                alive = i < j; // symbolic tie-break: lower label owns ties
                continue;
            }
            if (dv[0] > tie_tol && dv[1] > tie_tol && dv[2] > tie_tol) {
                alive = false; // dominated everywhere on this triangle
                continue;
            }
            if (dv[0] <= tie_tol && dv[1] <= tie_tol && dv[2] <= tie_tol)
                continue; // redundant everywhere
            poly = clipTagged(poly, dv, 3 + int(j));
            alive = poly.v.size() >= 3;
        }
        if (!alive)
            continue;
        // Relative area in barycentric coordinates (the affine map to world
        // scales areas uniformly, so a relative threshold transfers).
        double area = 0;
        for (size_t k = 0; k < poly.v.size(); ++k) {
            const auto &a = poly.v[k], &b = poly.v[(k + 1) % poly.v.size()];
            area += a[1] * b[2] - b[1] * a[2];
        }
        if (std::abs(area) < 1e-12)
            continue;
        out.push_back({i, std::move(poly)});
    }
    return out;
}

/// Moves one endpoint of a polyline to `target`, distributing the shift
/// along the arc with linear falloff (the far endpoint stays fixed). A bare
/// endpoint move draws a straight jump, and routing through the old vertex
/// keeps the medial branch angle as a mid-edge corner — both read as "bent"
/// skeleton edges; the warp keeps the traced shape and stays smooth.
void warpEndpoint(std::vector<Point2D> &poly, bool at_front, const Point2D &target) {
    if (poly.empty())
        return;
    std::vector<double> arc(poly.size(), 0.0);
    for (size_t k = 1; k < poly.size(); ++k)
        arc[k] = arc[k - 1] + (poly[k] - poly[k - 1]).norm();
    const double total = arc.back();
    const Vector2D shift = target - (at_front ? poly.front() : poly.back());
    if (total < 1e-15) {
        for (Point2D &q : poly)
            q = target;
        return;
    }
    for (size_t k = 0; k < poly.size(); ++k) {
        const double w = at_front ? 1.0 - arc[k] / total : arc[k] / total;
        poly[k] += shift * w;
    }
}

/// Collapses tree edge ei into a single vertex at the collapsed path's arc
/// midpoint. With `straighten` (the simplification/manual collapse), the
/// incident interior edges become STRAIGHT segments — the merged
/// configuration is off the true medial axis, so any retained traced
/// geometry just relocates the bend (user decision: one straight edge).
/// Without it (mesh-scale denoise merges), polylines are endpoint-warped
/// with linear falloff, preserving the traced chains.
void collapseTreeEdge(MedialTree &tree, size_t ei, bool straighten) {
    const MedialTree::Edge edge = tree.edges[ei];
    const size_t keep = edge.a, drop = edge.b;
    auto &vk = tree.vertices[keep];
    const auto &vd = tree.vertices[drop];
    vk.uv = polylineAt(edge.polyline, 0.5);
    std::vector<size_t> sides = vk.sides;
    sides.insert(sides.end(), vd.sides.begin(), vd.sides.end());
    std::sort(sides.begin(), sides.end());
    sides.erase(std::unique(sides.begin(), sides.end()), sides.end());
    vk.sides = std::move(sides);
    tree.edges.erase(tree.edges.begin() + long(ei));
    for (auto &other : tree.edges) {
        bool touched = false;
        if (other.a == keep || other.a == drop) {
            other.a = keep;
            warpEndpoint(other.polyline, /*at_front=*/true, vk.uv);
            touched = true;
        }
        if (other.b == keep || other.b == drop) {
            other.b = keep;
            warpEndpoint(other.polyline, /*at_front=*/false, vk.uv);
            touched = true;
        }
        if (touched) {
            if (straighten && !other.spur)
                other.polyline = {tree.vertices[other.a].uv,
                                  tree.vertices[other.b].uv};
            other.length = polylineLength(other.polyline);
        }
    }
}

/// Drops tree vertices no edge references (left by merges) and remaps.
void pruneTreeVertices(MedialTree &tree) {
    std::vector<int> remap(tree.vertices.size(), -1);
    std::vector<MedialTree::Vertex> kept;
    auto touch = [&](size_t v) {
        if (remap[v] < 0) {
            remap[v] = int(kept.size());
            kept.push_back(tree.vertices[v]);
        }
    };
    for (const auto &e : tree.edges) {
        touch(e.a);
        touch(e.b);
    }
    for (auto &e : tree.edges) {
        e.a = size_t(remap[e.a]);
        e.b = size_t(remap[e.b]);
    }
    tree.vertices = std::move(kept);
}

/// Inserts a vertex on tree edge ei at arc fraction t (equidistant from the
/// edge's two sides); the part beyond it becomes a new edge at the end of
/// the edge list.
void subdivideTreeEdge(MedialTree &tree, size_t ei, double t) {
    MedialTree::Edge &edge = tree.edges[ei];
    MedialTree::Vertex mid;
    mid.uv = polylineAt(edge.polyline, t);
    mid.sides = {edge.sides[0], edge.sides[1]};
    const size_t mid_id = tree.vertices.size();
    tree.vertices.push_back(mid);
    MedialTree::Edge second = edge;
    std::vector<Point2D> p1, p2;
    splitPolyline(edge.polyline, t, p1, p2);
    edge.b = mid_id;
    edge.polyline = std::move(p1);
    edge.length = polylineLength(edge.polyline);
    second.a = mid_id;
    second.polyline = std::move(p2);
    second.length = polylineLength(second.polyline);
    second.width = edge.width;
    tree.edges.push_back(std::move(second));
}

/// The loop structure of a domain, per side: the next and previous side
/// around its loop, and whether the side is periodic (a closed loop of its
/// own, without corners). Corner c is the one between side c and next[c];
/// every non-periodic side has one.
struct SideTable {
    std::vector<size_t> next, prev;
    std::vector<char> periodic;
    size_t holes = 0;
    bool valid = false;

    explicit SideTable(const Domain &domain) {
        const size_t n = domain.s.size();
        next.resize(n);
        prev.resize(n);
        periodic.assign(n, 0);
        if (domain.loops.empty()) {
            for (size_t i = 0; i < n; ++i) {
                next[i] = (i + 1) % n;
                prev[i] = (i + n - 1) % n;
            }
            valid = true;
            return;
        }
        size_t expected = 0;
        for (const auto &lp : domain.loops) {
            if (lp.first != expected || lp.count == 0 || lp.first + lp.count > n ||
                (lp.periodic && lp.count != 1))
                return;
            for (size_t k = 0; k < lp.count; ++k) {
                const size_t i = lp.first + k;
                next[i] = lp.first + (k + 1) % lp.count;
                prev[i] = lp.first + (k + lp.count - 1) % lp.count;
                periodic[i] = lp.periodic ? 1 : 0;
            }
            expected += lp.count;
        }
        if (expected != n)
            return;
        holes = domain.loops.size() - 1;
        valid = true;
    }
    bool hasCorner(size_t side) const { return !periodic[side]; }
};

struct MeshTopo {
    std::vector<Triangle> tris;
    /// sorted mesh edge -> adjacent triangles (1 = boundary edge)
    std::map<std::pair<size_t, size_t>, std::array<int, 2>> edge_tris;

    explicit MeshTopo(const std::vector<Triangle> &triangles) : tris(triangles) {
        buildEdges();
    }
    void buildEdges() {
        for (size_t t = 0; t < tris.size(); ++t)
            for (int e = 0; e < 3; ++e) {
                auto key = std::minmax(tris[t][e], tris[t][(e + 1) % 3]);
                auto it = edge_tris.find({key.first, key.second});
                if (it == edge_tris.end())
                    edge_tris[{key.first, key.second}] = {int(t), -1};
                else
                    it->second[1] = int(t);
            }
    }
    int neighbor(size_t tri, std::pair<size_t, size_t> edge) const {
        const auto it = edge_tris.find(edge);
        if (it == edge_tris.end())
            return -1;
        return it->second[0] == int(tri) ? it->second[1] : it->second[0];
    }
};

} // namespace

std::vector<std::pair<size_t, std::vector<Point2D>>>
medialCellsOnTriangle(const std::array<Point2D, 3> &tri,
                      const std::vector<std::array<double, 3>> &values) {
    std::vector<std::pair<size_t, std::vector<Point2D>>> out;
    for (const TriCell &cell : dominanceCells(values, 1e-12)) {
        std::vector<Point2D> poly;
        poly.reserve(cell.poly.v.size());
        for (const auto &b : cell.poly.v)
            poly.push_back(tri[0] * b[0] + tri[1] * b[1] + tri[2] * b[2]);
        out.push_back({cell.label, std::move(poly)});
    }
    return out;
}

std::optional<MedialTree> extractMedialTree(const TemplateDomain &domain, bool euclidean,
                                            std::string *error) {
    const auto fail = [&](const std::string &why) -> std::optional<MedialTree> {
        if (error)
            *error = why;
        return std::nullopt;
    };
    const size_t n = domain.s.size(), nv = domain.points.size();
    if (n < 3)
        return fail("template needs at least 3 sides");
    if (domain.h.size() != n || domain.boundary.size() != n || nv == 0)
        return fail("domain is missing (s, h) fields or boundary polylines");
    const SideTable st(domain);
    if (!st.valid)
        return fail("the loops of the domain do not match its sides");
    for (size_t side = 0; side < n; ++side)
        if (domain.boundary[side].size() < 2)
            return fail("side " + std::to_string(side) + " of the domain has no boundary polyline");
    for (size_t side = 0; side < n; ++side)
        if (domain.s[side].size() != nv || domain.h[side].size() != nv)
            return fail("the (s, h) fields of the domain do not have a value per vertex");
    // Euclidean distances are not suited to holes: at the reflex corner of
    // a hole the distances to its two sides coincide on a whole sector, and
    // on a curved hole the closest boundary point of the tessellation jumps
    // from vertex to vertex.
    if (st.holes > 0 && euclidean)
        return fail("the Euclidean variant is not available for domains with holes");

    const auto d = distanceFields(domain, euclidean);
    const MeshTopo topo(domain.tris);
    const auto &tris = topo.tris;

    MedialTree tree;
    double mean_edge = 0;
    size_t edge_count = 0;
    for (const auto &[e, tt] : topo.edge_tris) {
        mean_edge += (domain.points[e.first] - domain.points[e.second]).norm();
        ++edge_count;
    }
    mean_edge /= std::max<size_t>(edge_count, 1);
    Point2D bb_lo = domain.points[0], bb_hi = bb_lo;
    for (const Point2D &p : domain.points) {
        bb_lo[0] = std::min(bb_lo[0], p[0]);
        bb_lo[1] = std::min(bb_lo[1], p[1]);
        bb_hi[0] = std::max(bb_hi[0], p[0]);
        bb_hi[1] = std::max(bb_hi[1], p[1]);
    }
    const double tol_pt = 1e-6 * std::max((bb_hi - bb_lo).norm(), 1e-12);

    // ---- Exact P1 lower envelope: per-triangle dominance cells by
    // half-plane clipping. The parametric medial axis (PMA) is where the
    // owner of the envelope changes: inside a triangle along the cell edges
    // cut by a bisector, and ACROSS a mesh edge wherever the cells on its
    // two sides belong to different fields. Vertex labels alone are NOT
    // sufficient — a field can own an interior cell without being minimal
    // at any triangle vertex.
    struct Segment {
        Point2D a, b;
        std::array<size_t, 2> pair;
    };
    std::vector<Segment> segments;
    std::set<std::array<long, 4>> seg_seen; // pair + quantized midpoint
    const auto emit = [&](const Point2D &a, const Point2D &b, size_t i, size_t j) {
        if ((b - a).norm() < 1e-3 * tol_pt)
            return; // exact duplicate point
        const Point2D mid = (a + b) / 2.0;
        const std::array<long, 4> key = {long(std::min(i, j)), long(std::max(i, j)),
                                         std::lround(mid[0] / tol_pt),
                                         std::lround(mid[1] / tol_pt)};
        if (seg_seen.insert(key).second)
            segments.push_back({a, b, {std::min(i, j), std::max(i, j)}});
    };
    const double tie_tol = 1e-10;
    const auto valuesOn = [&](size_t t) {
        std::vector<std::array<double, 3>> vals(n);
        for (size_t i = 0; i < n; ++i)
            for (int a = 0; a < 3; ++a)
                vals[i][a] = d[i][tris[t][a]];
        return vals;
    };
    std::vector<std::vector<TriCell>> cells(tris.size());
    for (size_t t = 0; t < tris.size(); ++t) {
        cells[t] = dominanceCells(valuesOn(t), tie_tol);
        const std::array<Point2D, 3> tp = {domain.points[tris[t][0]],
                                           domain.points[tris[t][1]],
                                           domain.points[tris[t][2]]};
        for (const auto &cell : cells[t]) {
            const size_t m = cell.poly.v.size();
            for (size_t k1 = 0; k1 < m; ++k1) {
                if (cell.poly.in_tag[k1] < 3)
                    continue;
                const auto &b0 = cell.poly.v[(k1 + m - 1) % m], &b1 = cell.poly.v[k1];
                emit(tp[0] * b0[0] + tp[1] * b0[1] + tp[2] * b0[2],
                     tp[0] * b1[0] + tp[1] * b1[1] + tp[2] * b1[2], cell.label,
                     size_t(cell.poly.in_tag[k1] - 3));
            }
        }
    }

    // Across the mesh edges. On a mesh with the symmetry of its domain a
    // bisector runs exactly ALONG mesh edges: each of the two triangles is
    // then one whole cell (or the cell's edge there is a part of the mesh
    // edge), and no cut shows the bisector. What a cell has of a mesh edge
    // is an interval of the edge's parameter, 0 at its vertex of the lower
    // index and 1 at the other.
    struct Piece {
        size_t label;
        double from, to;
    };
    const auto piecesOn = [&](size_t t, size_t lo, size_t hi) {
        std::vector<Piece> pieces;
        for (const auto &cell : cells[t]) {
            const size_t m = cell.poly.v.size();
            for (size_t k1 = 0; k1 < m; ++k1) {
                // The mesh edge of tag e joins the triangle's vertices e
                // and e + 1.
                const int e = cell.poly.in_tag[k1];
                if (e >= 3 || std::min(tris[t][e], tris[t][(e + 1) % 3]) != lo ||
                    std::max(tris[t][e], tris[t][(e + 1) % 3]) != hi)
                    continue;
                const int at_hi = tris[t][e] == hi ? e : (e + 1) % 3;
                const double u0 = cell.poly.v[(k1 + m - 1) % m][at_hi],
                             u1 = cell.poly.v[k1][at_hi];
                pieces.push_back({cell.label, std::min(u0, u1), std::max(u0, u1)});
            }
        }
        return pieces;
    };
    // Fields that are equal on a whole triangle have no bisector there (it
    // would be an area): dominanceCells gives the triangle to the lower
    // label, which says nothing about its edges.
    const auto tiedOn = [&](size_t t, size_t i, size_t j) {
        for (int a = 0; a < 3; ++a)
            if (std::abs(d[i][tris[t][a]] - d[j][tris[t][a]]) > tie_tol)
                return false;
        return true;
    };
    for (const auto &[edge, tt] : topo.edge_tris) {
        if (tt[1] < 0)
            continue; // an edge of the boundary
        const size_t t0 = size_t(tt[0]), t1 = size_t(tt[1]);
        const Point2D &p = domain.points[edge.first], &q = domain.points[edge.second];
        for (const Piece &a : piecesOn(t0, edge.first, edge.second))
            for (const Piece &b : piecesOn(t1, edge.first, edge.second)) {
                const double from = std::max(a.from, b.from), to = std::min(a.to, b.to);
                if (a.label == b.label || !(from < to) || tiedOn(t0, a.label, b.label) ||
                    tiedOn(t1, a.label, b.label))
                    continue;
                emit(p + (q - p) * from, p + (q - p) * to, a.label, b.label);
            }
    }
    if (segments.empty())
        return fail("no medial structure found (degenerate domain or too coarse mesh)");

    // ---- Merge segment endpoints into graph nodes (tolerance grid).
    std::vector<Point2D> node_pos;
    std::map<std::pair<long, long>, std::vector<size_t>> node_grid;
    const auto nodeFor = [&](const Point2D &p) {
        const long cx = std::lround(p[0] / tol_pt), cy = std::lround(p[1] / tol_pt);
        for (long dy = -1; dy <= 1; ++dy)
            for (long dx = -1; dx <= 1; ++dx) {
                const auto it = node_grid.find({cx + dx, cy + dy});
                if (it == node_grid.end())
                    continue;
                for (size_t id : it->second)
                    if ((node_pos[id] - p).norm() <= tol_pt)
                        return id;
            }
        node_pos.push_back(p);
        node_grid[{cx, cy}].push_back(node_pos.size() - 1);
        return node_pos.size() - 1;
    };
    struct GSeg {
        size_t na, nb;
        std::array<size_t, 2> pair;
    };
    std::vector<GSeg> gsegs;
    for (const Segment &seg : segments) {
        const size_t na = nodeFor(seg.a), nb = nodeFor(seg.b);
        if (na != nb)
            gsegs.push_back({na, nb, seg.pair});
    }

    // Transitive micro-contraction: the greedy grid merge keeps the FIRST
    // point as a cluster representative, so a chain of sub-tolerance
    // micro-segments (near-degenerate junction fans) can leave endpoints a
    // few tolerances apart and break the chains. Union-find over
    // micro-segments closes such gaps exactly; the threshold stays far
    // below mesh scale so genuine chains are never touched.
    {
        const double contract_eps = 4.0 * tol_pt;
        std::vector<size_t> uf(node_pos.size());
        for (size_t k = 0; k < uf.size(); ++k)
            uf[k] = k;
        std::function<size_t(size_t)> find = [&](size_t x) {
            while (uf[x] != x)
                x = uf[x] = uf[uf[x]];
            return x;
        };
        // Union by PROXIMITY (a gap between fragments has no segment to
        // follow): grid query over neighboring cells.
        for (size_t k = 0; k < node_pos.size(); ++k) {
            const long cx = std::lround(node_pos[k][0] / tol_pt);
            const long cy = std::lround(node_pos[k][1] / tol_pt);
            for (long dy = -5; dy <= 5; ++dy)
                for (long dx = -5; dx <= 5; ++dx) {
                    const auto it = node_grid.find({cx + dx, cy + dy});
                    if (it == node_grid.end())
                        continue;
                    for (size_t o : it->second)
                        if (o != k &&
                            (node_pos[o] - node_pos[k]).norm() < contract_eps)
                            uf[find(o)] = find(k);
                }
        }
        std::map<size_t, std::vector<size_t>> clusters;
        for (size_t k = 0; k < node_pos.size(); ++k)
            clusters[find(k)].push_back(k);
        std::vector<Point2D> new_pos;
        std::vector<size_t> remap(node_pos.size());
        for (const auto &[root, members] : clusters) {
            Point2D c(0, 0);
            for (size_t m : members)
                c += node_pos[m];
            for (size_t m : members)
                remap[m] = new_pos.size();
            new_pos.push_back(c / double(members.size()));
        }
        node_pos = std::move(new_pos);
        std::vector<GSeg> kept;
        std::set<std::array<size_t, 4>> seen;
        for (GSeg g : gsegs) {
            g.na = remap[g.na];
            g.nb = remap[g.nb];
            if (g.na == g.nb)
                continue;
            const auto k = std::minmax(g.na, g.nb);
            if (seen.insert({k.first, k.second, g.pair[0], g.pair[1]}).second)
                kept.push_back(g);
        }
        gsegs = std::move(kept);
    }
    if (gsegs.empty())
        return fail("no medial structure found (degenerate domain or too coarse mesh)");

    std::vector<std::vector<size_t>> adj(node_pos.size());
    for (size_t g = 0; g < gsegs.size(); ++g) {
        adj[gsegs[g].na].push_back(g);
        adj[gsegs[g].nb].push_back(g);
    }
    const auto isBreak = [&](size_t nid) {
        const auto &inc = adj[nid];
        if (inc.size() != 2)
            return true; // junction (>= 3) or termination (1)
        return gsegs[inc[0]].pair != gsegs[inc[1]].pair;
    };

    // ---- Chains between break nodes.
    struct Chain {
        size_t from, to;
        std::array<size_t, 2> pair;
        std::vector<Point2D> polyline;
    };
    std::vector<Chain> chains;
    std::vector<char> used(gsegs.size(), 0);
    for (size_t s0 = 0; s0 < node_pos.size(); ++s0) {
        if (!isBreak(s0))
            continue;
        for (size_t g0 : adj[s0]) {
            if (used[g0])
                continue;
            Chain chain;
            chain.from = s0;
            chain.pair = gsegs[g0].pair;
            chain.polyline.push_back(node_pos[s0]);
            size_t cur = s0, g = g0;
            for (size_t guard = 0; guard <= gsegs.size(); ++guard) {
                used[g] = 1;
                cur = gsegs[g].na == cur ? gsegs[g].nb : gsegs[g].na;
                chain.polyline.push_back(node_pos[cur]);
                if (isBreak(cur))
                    break;
                g = adj[cur][adj[cur][0] == g ? 1 : 0];
            }
            chain.to = cur;
            chains.push_back(std::move(chain));
        }
    }
    for (size_t g = 0; g < gsegs.size(); ++g)
        if (!used[g])
            return fail("a side owns an enclosed interior region (bisector loop) — "
                        "unsupported domain topology");
    if (std::getenv("CDGBS_MEDIAL_DEBUG"))
        for (const Chain &c : chains)
            std::fprintf(stderr,
                         "[medial] chain pair(%zu,%zu) (%.6f,%.6f)deg%zu -> "
                         "(%.6f,%.6f)deg%zu pts=%zu\n",
                         c.pair[0], c.pair[1], node_pos[c.from][0], node_pos[c.from][1],
                         adj[c.from].size(), node_pos[c.to][0], node_pos[c.to][1],
                         adj[c.to].size(), c.polyline.size());

    // Corner leaves. Corner c sits between side c and the next side of its
    // loop; position from the boundary polylines. Periodic sides have no
    // corner.
    const size_t no_corner = std::numeric_limits<size_t>::max();
    std::vector<size_t> corner_vertex(n, no_corner);
    for (size_t c = 0; c < n; ++c) {
        if (!st.hasCorner(c))
            continue;
        MedialTree::Vertex vert;
        vert.uv = domain.boundary[c].empty() ? Point2D(0, 0) : domain.boundary[c].back();
        vert.sides = {c, st.next[c]};
        std::sort(vert.sides.begin(), vert.sides.end());
        vert.is_corner = true;
        vert.corner = c;
        corner_vertex[c] = tree.vertices.size();
        tree.vertices.push_back(std::move(vert));
    }

    // ---- Assemble the tree: break nodes with >= 2 incident segments are
    // junctions (tree vertices, sides = union of incident pairs); degree-1
    // terminations must be corner spur ends (in the P1 fields both adjacent
    // h vanish at the corner mesh vertex, so the bisector ends there).
    const auto edgeWidth = [&](const std::vector<Point2D> &poly,
                               const std::array<size_t, 2> &pair) {
        double sum = 0;
        size_t cnt = 0;
        const size_t step = std::max<size_t>(1, poly.size() / 8);
        for (size_t k = 0; k < poly.size(); k += step) {
            double best = std::numeric_limits<double>::max();
            for (size_t side : pair)
                for (size_t m = 0; m + 1 < domain.boundary[side].size(); ++m)
                    best = std::min(best,
                                    segmentDistance(poly[k], domain.boundary[side][m],
                                                    domain.boundary[side][m + 1]));
            if (best < std::numeric_limits<double>::max()) {
                sum += best;
                ++cnt;
            }
        }
        return cnt ? sum / double(cnt) : 0.0;
    };

    std::map<size_t, size_t> vertex_of; // graph node -> tree vertex
    const auto junctionVertex = [&](size_t nid) {
        const auto it = vertex_of.find(nid);
        if (it != vertex_of.end())
            return it->second;
        MedialTree::Vertex vert;
        vert.uv = node_pos[nid];
        std::set<size_t> side_set;
        for (size_t g : adj[nid]) {
            side_set.insert(gsegs[g].pair[0]);
            side_set.insert(gsegs[g].pair[1]);
        }
        vert.sides.assign(side_set.begin(), side_set.end());
        const size_t id = tree.vertices.size();
        tree.vertices.push_back(std::move(vert));
        vertex_of[nid] = id;
        return id;
    };

    for (Chain &chain : chains) {
        const bool from_term = adj[chain.from].size() == 1;
        const bool to_term = adj[chain.to].size() == 1;
        if (from_term && to_term) {
            if (std::getenv("CDGBS_MEDIAL_DEBUG"))
                std::fprintf(stderr,
                             "[medial] both-term chain pair(%zu,%zu) from(%.6f,%.6f) "
                             "to(%.6f,%.6f) pts=%zu\n",
                             chain.pair[0], chain.pair[1], node_pos[chain.from][0],
                             node_pos[chain.from][1], node_pos[chain.to][0],
                             node_pos[chain.to][1], chain.polyline.size());
            return fail("a bisector connects two corners without a branch point");
        }
        if (from_term) { // orient junction -> termination
            std::swap(chain.from, chain.to);
            std::reverse(chain.polyline.begin(), chain.polyline.end());
        }
        MedialTree::Edge edge;
        edge.sides = chain.pair;
        edge.a = junctionVertex(chain.from);
        edge.polyline = std::move(chain.polyline);
        if (adj[chain.to].size() == 1) {
            // The corner between the chain's two sides (a loop of two
            // sides has two such corners: the nearer one).
            const size_t pi = chain.pair[0], pj = chain.pair[1];
            size_t c = no_corner;
            double corner_dist = std::numeric_limits<double>::max();
            for (const auto &cand : {std::pair<size_t, size_t>(pi, pj),
                                     std::pair<size_t, size_t>(pj, pi)}) {
                if (cand.first == cand.second || !st.hasCorner(cand.first) ||
                    st.next[cand.first] != cand.second)
                    continue;
                const double dist =
                    (edge.polyline.back() - tree.vertices[corner_vertex[cand.first]].uv)
                        .norm();
                if (dist < corner_dist) {
                    corner_dist = dist;
                    c = cand.first;
                }
            }
            if (c == no_corner)
                return fail("bisector of non-adjacent sides reaches the boundary "
                            "(unsupported domain topology)");
            const Point2D corner_uv = tree.vertices[corner_vertex[c]].uv;
            if ((edge.polyline.back() - corner_uv).norm() > 2.0 * mean_edge)
                return fail("a bisector terminates on the boundary away from its "
                            "corner");
            edge.b = corner_vertex[c];
            edge.spur = true;
            edge.polyline.back() = corner_uv;
        } else {
            edge.b = junctionVertex(chain.to);
        }
        edge.length = polylineLength(edge.polyline);
        edge.width = edgeWidth(edge.polyline, edge.sides);
        tree.edges.push_back(std::move(edge));
    }
    if (vertex_of.empty())
        return fail("no medial branch point found (degenerate domain or too coarse "
                    "mesh)");

    // Denoise: merge branch vertices linked by mesh-scale chains (a
    // higher-valent medial vertex appears as a cluster of branch
    // triangles). This is resolution cleanup, not simplification.
    const double eps = 2.0 * mean_edge;
    for (bool merged = true; merged;) {
        merged = false;
        for (size_t e = 0; e < tree.edges.size(); ++e) {
            const MedialTree::Edge &edge = tree.edges[e];
            if (edge.spur || edge.length > eps || edge.a == edge.b)
                continue;
            collapseTreeEdge(tree, e, /*straighten=*/false);
            // Self-loops left by the merge (parallel mesh-scale chains). In
            // a domain with holes a long self-loop is a cycle around a
            // hole and is kept (and refused below).
            for (size_t k = tree.edges.size(); k-- > 0;)
                if (!tree.edges[k].spur && tree.edges[k].a == tree.edges[k].b &&
                    (st.holes == 0 || tree.edges[k].length <= eps))
                    tree.edges.erase(tree.edges.begin() + long(k));
            merged = true;
            break;
        }
    }

    // Mesh-scale self-loops are noise as well (the cycle around a hole is
    // far longer). Without holes they are left as they are, as before: the
    // validation below then rejects the structure.
    if (st.holes > 0)
        for (size_t k = tree.edges.size(); k-- > 0;)
            if (!tree.edges[k].spur && tree.edges[k].a == tree.edges[k].b &&
                tree.edges[k].length <= eps)
                tree.edges.erase(tree.edges.begin() + long(k));

    // The template built on the structure identifies an edge with its two
    // end vertices, so the structure must be a simple graph. The cycle
    // around a hole between two sides A and B consists of two parallel
    // edges, (hole, A) and (hole, B): both are subdivided in the middle.
    // A self-loop, or parallel edges of the same pair of sides, would make
    // a side meet a branch vertex in two separate sectors, which the
    // template (one foot per vertex and side) cannot represent.
    if (st.holes > 0) {
        for (bool again = true; again;) {
            again = false;
            for (size_t e = 0; e < tree.edges.size() && !again; ++e) {
                if (tree.edges[e].spur)
                    continue;
                if (tree.edges[e].a == tree.edges[e].b)
                    return fail("the cycle around a hole passes through a single branch "
                                "point (hole too small for the mesh?)");
                for (size_t f = e + 1; f < tree.edges.size(); ++f) {
                    if (tree.edges[f].spur)
                        continue;
                    const bool parallel = (tree.edges[f].a == tree.edges[e].a &&
                                           tree.edges[f].b == tree.edges[e].b) ||
                                          (tree.edges[f].a == tree.edges[e].b &&
                                           tree.edges[f].b == tree.edges[e].a);
                    if (!parallel)
                        continue;
                    if (tree.edges[f].sides == tree.edges[e].sides)
                        return fail("two bisectors of the same sides join the same branch "
                                    "points (hole too small for the mesh?)");
                    subdivideTreeEdge(tree, e, 0.5);
                    subdivideTreeEdge(tree, f, 0.5);
                    again = true;
                    break;
                }
            }
        }
    }

    pruneTreeVertices(tree);

    // Validate: a connected graph with one independent cycle per hole (a
    // tree for a domain without holes), every corner reached by exactly
    // one spur, every side represented.
    if (std::getenv("CDGBS_MEDIAL_DEBUG")) {
        std::fprintf(stderr, "[medial] graph: %zu vertices, %zu edges, %zu holes\n",
                     tree.vertices.size(), tree.edges.size(), st.holes);
        for (const auto &e : tree.edges)
            std::fprintf(stderr, "[medial]   edge %zu-%zu pair(%zu,%zu) spur=%d len=%.4f\n",
                         e.a, e.b, e.sides[0], e.sides[1], int(e.spur), e.length);
    }
    if (tree.edges.size() + 1 != tree.vertices.size() + st.holes)
        return fail(st.holes == 0
                        ? "medial structure is not a tree (side region splits across a neck?)"
                        : "medial structure does not have one cycle per hole");
    std::vector<int> degree(tree.vertices.size(), 0);
    std::vector<std::vector<size_t>> incident(tree.vertices.size());
    for (size_t e = 0; e < tree.edges.size(); ++e) {
        ++degree[tree.edges[e].a];
        ++degree[tree.edges[e].b];
        incident[tree.edges[e].a].push_back(e);
        incident[tree.edges[e].b].push_back(e);
    }
    std::vector<char> seen(tree.vertices.size(), 0);
    std::vector<size_t> stack{0};
    seen[0] = 1;
    while (!stack.empty()) {
        const size_t v = stack.back();
        stack.pop_back();
        for (size_t e : incident[v]) {
            const size_t o = tree.edges[e].a == v ? tree.edges[e].b : tree.edges[e].a;
            if (!seen[o]) {
                seen[o] = 1;
                stack.push_back(o);
            }
        }
    }
    size_t corners_seen = 0;
    std::vector<char> side_covered(n, 0);
    for (size_t v = 0; v < tree.vertices.size(); ++v) {
        if (!seen[v])
            return fail("medial structure is disconnected");
        if (tree.vertices[v].is_corner) {
            ++corners_seen;
            if (degree[v] != 1)
                return fail("corner reached by more than one bisector");
        } else {
            for (size_t s : tree.vertices[v].sides)
                side_covered[s] = 1;
        }
    }
    size_t corner_count = 0;
    for (size_t c = 0; c < n; ++c)
        corner_count += st.hasCorner(c) ? 1 : 0;
    if (corners_seen != corner_count)
        return fail("not every corner is reached by its bisector spur");
    for (size_t s = 0; s < n; ++s)
        if (!side_covered[s])
            return fail("side " + std::to_string(s) + " owns no medial branch vertex");
    return tree;
}

namespace {
// The most parts the automatic simplification divides an edge of the skeleton into at one step.
constexpr size_t kMaxAutoParts = 64;
} // namespace

void simplifyMedialTree(MedialTree &tree, const MedialTemplateOptions &options) {
    // In a tree the edges at a collapsed edge become straight segments.
    // With cycles (holes) a straight chord could cut through the hole its
    // edge goes around, so there the traced shapes are kept and only their
    // ends are moved.
    const bool has_cycles = tree.edges.size() + 1 > tree.vertices.size();
    const auto collapseEdge = [&](size_t ei) {
        collapseTreeEdge(tree, ei, /*straighten=*/!has_cycles);
    };

    const auto subdivideEdge = [&](size_t ei, double t) { subdivideTreeEdge(tree, ei, t); };

    // Collapsing an edge of a cycle of three edges (or one of two parallel
    // edges) would leave a double edge or a self-loop, which the template
    // cannot represent: such edges are not collapsed. Cycles exist only
    // around holes, so in a tree every edge is collapsible.
    const auto collapsible = [&](size_t ei) {
        const size_t a = tree.edges[ei].a, b = tree.edges[ei].b;
        std::set<size_t> around_a, around_b;
        for (size_t e = 0; e < tree.edges.size(); ++e) {
            if (e == ei || tree.edges[e].spur)
                continue;
            const size_t p = tree.edges[e].a, q = tree.edges[e].b;
            if ((p == a && q == b) || (p == b && q == a))
                return false; // parallel edge
            if (p == a || q == a)
                around_a.insert(p == a ? q : p);
            if (p == b || q == b)
                around_b.insert(p == b ? q : p);
        }
        for (size_t v : around_a)
            if (around_b.count(v))
                return false; // triangle
        return true;
    };

    if (options.auto_simplify) {
        // Collapse the shortest under-threshold interior edge, repeatedly.
        for (bool again = true; again;) {
            again = false;
            size_t best = 0;
            double best_len = std::numeric_limits<double>::max();
            for (size_t e = 0; e < tree.edges.size(); ++e) {
                const auto &edge = tree.edges[e];
                if (edge.spur || edge.a == edge.b)
                    continue;
                if (edge.length < options.collapse_factor * std::max(edge.width, 1e-12) &&
                    edge.length < best_len && collapsible(e)) {
                    best = e;
                    best_len = edge.length;
                }
            }
            if (best_len < std::numeric_limits<double>::max()) {
                collapseEdge(best);
                again = true;
            }
        }
        // Subdivide over-threshold interior edges into equal arcs.
        for (size_t e = 0; e < tree.edges.size(); ++e) {
            const auto &edge = tree.edges[e];
            if (edge.spur)
                continue;
            // (No factor that is not a positive number subdivides anything; and no step
            // divides into more parts than a template can use -- a width of zero, or a
            // factor next to it, would ask for billions, each a vertex and an edge. An edge
            // that asks for more than the most is not cut evenly then: the piece cut off is
            // 1 / kMaxAutoParts of what is left each time, until what is left asks for fewer.)
            if (!(options.subdivide_factor > 0) || !std::isfinite(options.subdivide_factor))
                continue;
            const double limit = options.subdivide_factor * std::max(edge.width, 1e-12);
            if (edge.length > limit) {
                const size_t parts =
                    static_cast<size_t>(std::min(std::ceil(edge.length / limit), double(kMaxAutoParts)));
                if (parts > 1)
                    subdivideEdge(e, 1.0 / double(parts));
                // The remainder (now the appended edge) is revisited by the
                // loop as it extends past the current index.
            }
        }
    }

    // Manual edits: interior edges keyed by (sorted side pair, occurrence
    // index in deterministic order — polyline midpoint, lexicographic).
    for (const MedialTemplateOptions::Edit &edit : options.edits) {
        std::vector<size_t> matches;
        for (size_t e = 0; e < tree.edges.size(); ++e) {
            const auto &edge = tree.edges[e];
            if (edge.spur || edge.a == edge.b)
                continue;
            if (int(edge.sides[0]) == edit.sides[0] && int(edge.sides[1]) == edit.sides[1])
                matches.push_back(e);
        }
        std::sort(matches.begin(), matches.end(), [&](size_t x, size_t y) {
            const Point2D mx = polylineAt(tree.edges[x].polyline, 0.5);
            const Point2D my = polylineAt(tree.edges[y].polyline, 0.5);
            return mx[0] != my[0] ? mx[0] < my[0] : mx[1] < my[1];
        });
        if (edit.index < 0 || size_t(edit.index) >= matches.size()) {
            if (options.log)
                options.log("template edit skipped: no skeleton edge for sides (" +
                            std::to_string(edit.sides[0]) + ", " +
                            std::to_string(edit.sides[1]) + ") index " +
                            std::to_string(edit.index));
            continue;
        }
        const size_t e = matches[size_t(edit.index)];
        if (edit.op == MedialTemplateOptions::Edit::Op::Collapse) {
            if (collapsible(e))
                collapseEdge(e);
            else if (options.log)
                options.log("template edit skipped: collapsing the skeleton edge for sides (" +
                            std::to_string(edit.sides[0]) + ", " +
                            std::to_string(edit.sides[1]) + ") index " +
                            std::to_string(edit.index) +
                            " would leave a double edge around a hole");
        } else
            subdivideEdge(e, std::clamp(edit.t, 0.05, 0.95));
    }
    pruneTreeVertices(tree);
}

namespace {

/// The ordered boundary chain of one side: domain vertex runs with arc
/// positions, from corner (prev side, this) to corner (this, next side).
struct SideChain {
    std::vector<Point2D> points; ///< corner-to-corner polyline (mesh vertices)
    std::vector<double> arc;     ///< cumulative arc length per point
    std::vector<double> s;       ///< the side's s parameter per point
    double total = 0;
    /// A closed chain once around a periodic loop: the last point repeats
    /// the first, and s is unwrapped along it (monotone, changing by 1 in
    /// total, in either direction). Arc positions are taken mod total.
    bool periodic = false;
    /// The sides of the chain's loop follow each other AGAINST the chain's
    /// direction: the chain starts at the side's end corner and its s
    /// descends.
    bool reversed = false;

    Point2D at(double a, double *s_out = nullptr) const {
        for (size_t k = 0; k + 1 < points.size(); ++k) {
            if (arc[k + 1] >= a || k + 2 == points.size()) {
                const double seg = arc[k + 1] - arc[k];
                const double t = seg > 1e-15 ? std::clamp((a - arc[k]) / seg, 0.0, 1.0)
                                             : 0.0;
                if (s_out)
                    *s_out = s[k] + (s[k + 1] - s[k]) * t;
                return points[k] + (points[k + 1] - points[k]) * t;
            }
        }
        return points.back();
    }
    double arcForS(double s_star) const {
        if (periodic) {
            // Lift s* (given mod 1) into the chain's unwrapped range.
            const double lo = std::min(s.front(), s.back());
            s_star += std::ceil(lo - s_star);
            for (size_t k = 0; k + 1 < points.size(); ++k) {
                const double a = std::min(s[k], s[k + 1]), b = std::max(s[k], s[k + 1]);
                if (s_star >= a && s_star <= b && b > a) {
                    const double t = (s_star - s[k]) / (s[k + 1] - s[k]);
                    return arc[k] + (arc[k + 1] - arc[k]) * std::clamp(t, 0.0, 1.0);
                }
            }
            return 0.0;
        }
        for (size_t k = 0; k + 1 < points.size(); ++k) {
            const bool crosses = (s[k] - s_star) * (s[k + 1] - s_star) <= 0.0 &&
                                 s[k] != s[k + 1];
            if (crosses) {
                const double t = (s_star - s[k]) / (s[k + 1] - s[k]);
                return arc[k] + (arc[k + 1] - arc[k]) * std::clamp(t, 0.0, 1.0);
            }
        }
        // Outside the chain's range: the nearer end (s runs either way).
        const bool before = s.back() >= s.front() ? s_star <= s.front() : s_star >= s.front();
        return before ? 0.0 : total;
    }
    double arcForClosest(const Point2D &p, Point2D *closest = nullptr) const {
        double best = std::numeric_limits<double>::max(), best_arc = 0;
        Point2D best_q(0, 0);
        for (size_t k = 0; k + 1 < points.size(); ++k) {
            Point2D q;
            const double dist = segmentDistance(p, points[k], points[k + 1], &q);
            if (dist < best) {
                best = dist;
                const double seg = (points[k + 1] - points[k]).norm();
                best_arc = arc[k] + (seg > 1e-15 ? (q - points[k]).norm() : 0.0);
                best_q = q;
            }
        }
        if (closest)
            *closest = best_q;
        return best_arc;
    }
    std::vector<Point2D> slice(double a0, double a1) const {
        std::vector<Point2D> out{at(a0)};
        for (size_t k = 0; k < points.size(); ++k)
            if (arc[k] > a0 + 1e-12 && arc[k] < a1 - 1e-12)
                out.push_back(points[k]);
        out.push_back(at(a1));
        return out;
    }
    /// The run from arc a0 forward to a1 on a periodic chain, passing
    /// through the chain's end when a1 <= a0.
    std::vector<Point2D> sliceAround(double a0, double a1) const {
        if (a1 > a0)
            return slice(a0, a1);
        std::vector<Point2D> out = slice(a0, total);
        if (a1 <= 1e-12)
            return out; // ends at the chain's end, which is its start
        const std::vector<Point2D> rest = slice(0.0, a1);
        out.insert(out.end(), rest.begin() + 1, rest.end()); // skip the repeated point
        return out;
    }
};

/// Builds per-side boundary chains from the mesh boundary loops, split at
/// the domain corners (nearest boundary vertex to each corner position).
/// Every chain runs with the domain on its left: counter-clockwise on the
/// perimeter, clockwise on a hole.
bool buildSideChains(const Domain &domain, const MeshTopo &topo, const SideTable &st,
                     std::vector<SideChain> &chains, std::string *error) {
    const size_t n = domain.s.size();
    const auto fail = [&](const std::string &why) {
        if (error)
            *error = why;
        return false;
    };
    // Boundary loops from boundary mesh edges.
    std::map<size_t, std::vector<size_t>> next; // boundary adjacency
    for (const auto &[e, tt] : topo.edge_tris)
        if (tt[1] < 0) {
            next[e.first].push_back(e.second);
            next[e.second].push_back(e.first);
        }
    if (next.empty())
        return fail("domain mesh has no boundary");
    // Walks the boundary loop through `start`.
    const auto walkLoop = [&](size_t start, std::vector<size_t> &loop,
                              std::string &why) {
        loop.clear();
        size_t prev = start, cur = next[start][0];
        loop.push_back(start);
        while (cur != start && loop.size() <= next.size()) {
            loop.push_back(cur);
            const auto &nb = next[cur];
            if (nb.size() != 2) {
                why = "non-manifold domain boundary";
                return false;
            }
            const size_t nxt = nb[0] == prev ? nb[1] : nb[0];
            prev = cur;
            cur = nxt;
        }
        if (loop.size() < 3 || cur != start) {
            why = "domain boundary is not a single loop";
            return false;
        }
        return true;
    };
    const auto signedArea = [&](const std::vector<size_t> &loop) {
        double area = 0;
        for (size_t k = 0; k < loop.size(); ++k) {
            const Point2D &a = domain.points[loop[k]];
            const Point2D &b = domain.points[loop[(k + 1) % loop.size()]];
            area += a[0] * b[1] - b[0] * a[1];
        }
        return area;
    };

    // One mesh loop per domain loop. Without holes: the loop through the
    // first boundary vertex. With holes: all of them, each assigned to the
    // domain loop whose first side starts nearest to it.
    const size_t num_loops = st.holes + 1;
    std::vector<std::vector<size_t>> loops(num_loops);
    std::string why;
    if (st.holes == 0) {
        if (!walkLoop(next.begin()->first, loops[0], why))
            return fail(why);
    } else {
        std::vector<std::vector<size_t>> found;
        std::set<size_t> visited;
        for (const auto &entry : next) {
            if (visited.count(entry.first))
                continue;
            std::vector<size_t> loop;
            if (!walkLoop(entry.first, loop, why))
                return fail(why == "domain boundary is not a single loop"
                                ? "a domain boundary loop is not closed"
                                : why);
            visited.insert(loop.begin(), loop.end());
            found.push_back(std::move(loop));
        }
        if (found.size() != num_loops)
            return fail("the domain mesh has " + std::to_string(found.size()) +
                        " boundary loops, the domain " + std::to_string(num_loops));
        std::vector<char> taken(found.size(), 0);
        for (size_t l = 0; l < num_loops; ++l) {
            const auto &poly = domain.boundary[domain.loops[l].first];
            if (poly.empty())
                return fail("a side has no boundary polyline");
            double best = std::numeric_limits<double>::max();
            size_t pick = 0;
            for (size_t f = 0; f < found.size(); ++f)
                for (size_t v : found[f]) {
                    const double dist = (domain.points[v] - poly.front()).norm();
                    if (dist < best) {
                        best = dist;
                        pick = f;
                    }
                }
            if (taken[pick])
                return fail("two domain loops lie on the same boundary of the mesh");
            taken[pick] = 1;
            loops[l] = found[pick];
        }
    }

    chains.assign(n, {});
    for (size_t l = 0; l < num_loops; ++l) {
        std::vector<size_t> &loop = loops[l];
        // Domain on the left: CCW perimeter, CW holes.
        const double area = signedArea(loop);
        if (l == 0 ? area < 0 : area > 0)
            std::reverse(loop.begin(), loop.end());
        const size_t first = domain.loops.empty() ? 0 : domain.loops[l].first;
        const size_t count = domain.loops.empty() ? n : domain.loops[l].count;

        if (st.periodic[first]) {
            // One closed chain from the loop's first vertex, s unwrapped.
            SideChain &chain = chains[first];
            chain.periodic = true;
            const auto &sf = domain.s[first];
            double unwrapped = sf[loop[0]];
            for (size_t k = 0; k <= loop.size(); ++k) {
                const size_t v = loop[k % loop.size()];
                if (k > 0) {
                    double step = sf[v] - sf[loop[k - 1]];
                    step -= std::round(step);
                    unwrapped += step;
                }
                chain.points.push_back(domain.points[v]);
                chain.s.push_back(unwrapped);
            }
            chain.arc.resize(chain.points.size(), 0.0);
            for (size_t k = 1; k < chain.points.size(); ++k)
                chain.arc[k] =
                    chain.arc[k - 1] + (chain.points[k] - chain.points[k - 1]).norm();
            chain.total = chain.arc.back();
            if (std::abs(std::abs(chain.s.back() - chain.s.front()) - 1.0) > 1e-6)
                return fail("the s of periodic side " + std::to_string(first) +
                            " does not change by 1 around its loop");
            for (size_t k = 0; k + 1 < chain.s.size(); ++k)
                if ((chain.s[k + 1] - chain.s[k]) * (chain.s.back() - chain.s.front()) < 0)
                    return fail("the s of periodic side " + std::to_string(first) +
                                " is not monotone along its loop");
            continue;
        }

        // Corner loop indices (nearest boundary vertex to each corner position).
        std::vector<size_t> corner_at(n, 0);
        for (size_t c = first; c < first + count; ++c) {
            const Point2D corner = domain.boundary[c].back();
            double best = std::numeric_limits<double>::max();
            for (size_t k = 0; k < loop.size(); ++k) {
                const double dist = (domain.points[loop[k]] - corner).norm();
                if (dist < best) {
                    best = dist;
                    corner_at[c] = k;
                }
            }
        }
        // The sides follow each other either in the direction of the loop
        // or against it: with three or more corners, these make exactly one
        // turn one way.
        bool reversed = false;
        if (count >= 3) {
            size_t turn = 0, back = 0;
            for (size_t c = first; c < first + count; ++c) {
                turn += (corner_at[st.next[c]] + loop.size() - corner_at[c]) % loop.size();
                back += (corner_at[c] + loop.size() - corner_at[st.next[c]]) % loop.size();
            }
            if (turn != loop.size() && back == loop.size())
                reversed = true;
        } else if (count == 2) {
            // Two corners split the loop into two arcs; side `first` is
            // the one its boundary polyline lies on (compared at the
            // polyline's middle point).
            const auto &poly = domain.boundary[first];
            const Point2D mid = poly[poly.size() / 2];
            const size_t from = corner_at[st.prev[first]], to = corner_at[first];
            double on_forward = std::numeric_limits<double>::max(), on_other = on_forward;
            for (size_t k = from;; k = (k + 1) % loop.size()) {
                on_forward = std::min(on_forward, (domain.points[loop[k]] - mid).norm());
                if (k == to)
                    break;
            }
            for (size_t k = to;; k = (k + 1) % loop.size()) {
                on_other = std::min(on_other, (domain.points[loop[k]] - mid).norm());
                if (k == from)
                    break;
            }
            reversed = on_other < on_forward;
        }
        // Side i runs corner prev(i) -> corner i (reversed: the other way
        // round) along the loop.
        for (size_t i = first; i < first + count; ++i) {
            const size_t from = corner_at[reversed ? i : st.prev[i]],
                         to = corner_at[reversed ? st.prev[i] : i];
            SideChain &chain = chains[i];
            chain.reversed = reversed;
            for (size_t k = from;; k = (k + 1) % loop.size()) {
                const size_t v = loop[k];
                chain.points.push_back(domain.points[v]);
                chain.s.push_back(std::clamp(domain.s[i][v], 0.0, 1.0));
                if (k == to)
                    break;
                if (chain.points.size() > loop.size() + 1)
                    return fail("boundary corner ordering is inconsistent");
            }
            if (chain.points.size() < 2)
                return fail("side " + std::to_string(i) + " has no boundary vertices");
            chain.arc.resize(chain.points.size(), 0.0);
            for (size_t k = 1; k < chain.points.size(); ++k)
                chain.arc[k] =
                    chain.arc[k - 1] + (chain.points[k] - chain.points[k - 1]).norm();
            chain.total = chain.arc.back();
        }
    }
    return true;
}

/// Traces the iso-contour s_i = s* from the boundary (foot) inward to the
/// branch vertex's triangle; falls back to a straight segment.
std::vector<Point2D> traceFoot(const Domain &domain, const MeshTopo &topo,
                               const DomainLocator &locator, size_t side, bool periodic,
                               double s_star, const Point2D &foot, const Point2D &target) {
    const auto &sf = domain.s[side];
    const auto &tris = topo.tris;
    size_t target_tri;
    double tb[3];
    if (!locator.locate(target, target_tri, tb))
        return {foot, target};

    // Find the boundary mesh edge whose s straddles s*, belonging to a
    // boundary triangle near the foot.
    const auto value = [&](size_t v) { return std::clamp(sf[v], 0.0, 1.0); };
    // s - s* at a vertex. For a periodic s: the difference mod 1 nearest
    // to zero, which also changes sign (by a jump of 1) half a period
    // away; `jump` tells that spurious sign change from the contour.
    const auto offset = [&](size_t v) {
        if (!periodic)
            return value(v) - s_star;
        const double diff = sf[v] - s_star;
        return diff - std::round(diff);
    };
    const auto jump = [&](double fa, double fb) {
        return periodic && std::abs(fa - fb) >= 0.5;
    };
    std::pair<size_t, size_t> cur_edge{0, 0};
    int cur_tri = -1;
    double best = std::numeric_limits<double>::max();
    for (const auto &[e, tt] : topo.edge_tris) {
        if (tt[1] >= 0)
            continue;
        const double fa = offset(e.first), fb = offset(e.second);
        if (fa * fb > 0 || jump(fa, fb))
            continue;
        Point2D q;
        const double dist =
            segmentDistance(foot, domain.points[e.first], domain.points[e.second], &q);
        if (dist < best) {
            best = dist;
            cur_edge = e;
            cur_tri = tt[0];
        }
    }
    if (cur_tri < 0)
        return {foot, target};

    // The trace has arrived when its triangle holds the target -- on its rim as well: a
    // skeleton vertex can be a vertex of the mesh (on a mesh with the symmetry of its domain
    // it is), and then it is in every triangle around, of which the locator names one and the
    // trace may come by another.
    const auto holdsTarget = [&](size_t t) {
        if (t == target_tri)
            return true;
        const Point2D &a = domain.points[tris[t][0]], &b = domain.points[tris[t][1]],
                      &c = domain.points[tris[t][2]];
        const auto cross = [](const Point2D &u, const Point2D &v) { return u[0] * v[1] - u[1] * v[0]; };
        const double area = cross(b - a, c - a);
        if (!(std::abs(area) > 0))
            return false;
        const double tol = 1e-9;
        return cross(b - a, target - a) / area >= -tol && cross(c - b, target - b) / area >= -tol &&
               cross(a - c, target - c) / area >= -tol;
    };
    std::vector<Point2D> poly{foot};
    bool arrived = false;
    for (size_t guard = 0; guard <= tris.size(); ++guard) {
        // Crossing point on the current edge.
        const double fa = offset(cur_edge.first), fb = offset(cur_edge.second);
        const double t = std::abs(fa - fb) > 1e-15 ? std::clamp(fa / (fa - fb), 0.0, 1.0)
                                                   : 0.5;
        poly.push_back(domain.points[cur_edge.first] +
                       (domain.points[cur_edge.second] - domain.points[cur_edge.first]) *
                           t);
        if (holdsTarget(size_t(cur_tri))) {
            arrived = true;
            break;
        }
        // Advance through the triangle's other crossing edge.
        bool advanced = false;
        for (int e = 0; e < 3 && !advanced; ++e) {
            const size_t u = tris[size_t(cur_tri)][e],
                         w = tris[size_t(cur_tri)][(e + 1) % 3];
            const auto k = std::minmax(u, w);
            if (std::pair<size_t, size_t>(k.first, k.second) == cur_edge)
                continue;
            const double fu = offset(u), fw = offset(w);
            if (fu * fw > 0 || fu == fw || jump(fu, fw))
                continue;
            const int nb = topo.neighbor(size_t(cur_tri), {k.first, k.second});
            cur_edge = {k.first, k.second};
            advanced = true;
            if (nb < 0)
                return {foot, target}; // ran back into the boundary: give up
            cur_tri = nb;
        }
        if (!advanced)
            return {foot, target}; // plateau or noise: straight fallback
    }
    if (!arrived)
        return {foot, target}; // (went round without arriving: straight as well)
    poly.push_back(target);
    return poly;
}

} // namespace

MedialTemplate elevateTemplate(const MedialTemplate &tpl) {
    return detail::elevateWithProvenance(tpl, nullptr, nullptr, nullptr);
}

MedialTemplate detail::elevateWithProvenance(const MedialTemplate &tpl,
                                             std::vector<int> *corner_out,
                                             std::vector<int> *edge_out,
                                             std::vector<int> *face_out) {
    using VKind = MedialTemplate::Vertex::Kind;
    using EKind = MedialTemplate::Edge::Kind;
    MedialTemplate out;
    out.depth = tpl.depth + 1;
    out.sides = tpl.sides;
    out.holes = tpl.holes;

    // Edge lookup and incidence.
    std::map<std::pair<size_t, size_t>, size_t> edge_of;
    for (size_t e = 0; e < tpl.edges.size(); ++e) {
        const auto k = std::minmax(tpl.edges[e].a, tpl.edges[e].b);
        edge_of[{k.first, k.second}] = e;
    }
    std::vector<std::vector<size_t>> edge_faces(tpl.edges.size());
    for (size_t f = 0; f < tpl.faces.size(); ++f) {
        const auto &loop = tpl.faces[f].verts;
        for (size_t k = 0; k < loop.size(); ++k) {
            const auto key = std::minmax(loop[k], loop[(k + 1) % loop.size()]);
            edge_faces[edge_of.at({key.first, key.second})].push_back(f);
        }
    }

    // New vertices: corners persist; one per boundary edge; one per face.
    std::vector<int> corner_new(tpl.vertices.size(), -1);
    std::vector<int> bev(tpl.edges.size(), -1);
    std::vector<int> fv(tpl.faces.size(), -1);
    for (size_t v = 0; v < tpl.vertices.size(); ++v)
        if (tpl.vertices[v].kind == VKind::Corner) {
            corner_new[v] = int(out.vertices.size());
            out.vertices.push_back(tpl.vertices[v]);
        }
    for (size_t e = 0; e < tpl.edges.size(); ++e)
        if (edge_faces[e].size() == 1 && tpl.edges[e].kind == EKind::Boundary) {
            MedialTemplate::Vertex vert;
            vert.uv = polylineAt(tpl.edges[e].polyline, 0.5);
            vert.kind = VKind::Elevated;
            bev[e] = int(out.vertices.size());
            out.vertices.push_back(vert);
        }
    for (size_t f = 0; f < tpl.faces.size(); ++f) {
        Point2D c(0, 0);
        for (size_t v : tpl.faces[f].verts)
            c += tpl.vertices[v].uv;
        MedialTemplate::Vertex vert;
        vert.uv = c / double(tpl.faces[f].verts.size());
        vert.kind = VKind::Elevated;
        fv[f] = int(out.vertices.size());
        out.vertices.push_back(vert);
    }

    // New edges.
    std::map<std::pair<size_t, size_t>, size_t> new_edge; // dedup
    const auto addEdge = [&](size_t a, size_t b, EKind kind,
                             std::vector<Point2D> poly = {}) {
        const auto k = std::minmax(a, b);
        if (new_edge.count({k.first, k.second}))
            return;
        MedialTemplate::Edge edge;
        edge.a = a;
        edge.b = b;
        edge.kind = kind;
        edge.polyline = poly.empty()
                            ? std::vector<Point2D>{out.vertices[a].uv, out.vertices[b].uv}
                            : std::move(poly);
        new_edge[{k.first, k.second}] = out.edges.size();
        out.edges.push_back(std::move(edge));
    };
    // (1) per interior old edge: face vertex to face vertex.
    for (size_t e = 0; e < tpl.edges.size(); ++e)
        if (edge_faces[e].size() == 2)
            addEdge(size_t(fv[edge_faces[e][0]]), size_t(fv[edge_faces[e][1]]),
                    EKind::Elevated);
    // (2) per boundary old edge: its midpoint vertex to its face's vertex.
    for (size_t e = 0; e < tpl.edges.size(); ++e)
        if (bev[e] >= 0)
            addEdge(size_t(bev[e]), size_t(fv[edge_faces[e][0]]), EKind::Elevated);
    // (3) boundary edges: per old boundary vertex, the run between the
    // midpoints of its two boundary edges (through the old position);
    // corners contribute two half edges instead.
    std::vector<std::vector<size_t>> vertex_bnd(tpl.vertices.size());
    for (size_t e = 0; e < tpl.edges.size(); ++e)
        if (bev[e] >= 0) {
            vertex_bnd[tpl.edges[e].a].push_back(e);
            vertex_bnd[tpl.edges[e].b].push_back(e);
        }
    const auto halfPolyline = [&](size_t e, size_t towards_vertex) {
        std::vector<Point2D> h1, h2;
        splitPolyline(tpl.edges[e].polyline, 0.5, h1, h2);
        // h1 runs a -> mid, h2 runs mid -> b.
        if (tpl.edges[e].a == towards_vertex) {
            std::reverse(h1.begin(), h1.end()); // mid -> a
            return h1;
        }
        return h2; // mid -> b
    };
    for (size_t v = 0; v < tpl.vertices.size(); ++v) {
        if (vertex_bnd[v].size() != 2)
            continue;
        const size_t e0 = vertex_bnd[v][0], e1 = vertex_bnd[v][1];
        if (corner_new[v] >= 0) {
            for (size_t e : {e0, e1}) {
                auto half = halfPolyline(e, v);
                std::reverse(half.begin(), half.end()); // v -> mid
                addEdge(size_t(corner_new[v]), size_t(bev[e]), EKind::Boundary,
                        std::move(half));
                out.edges.back().boundary_side = tpl.edges[e].boundary_side;
            }
        } else {
            auto p = halfPolyline(e0, v);       // mid0 -> v
            const auto q = halfPolyline(e1, v); // mid1 -> v
            for (size_t k = q.size(); k-- > 1;)
                p.push_back(q[k - 1]); // continue v -> mid1 (skip duplicate v)
            addEdge(size_t(bev[e0]), size_t(bev[e1]), EKind::Boundary, std::move(p));
            // Both old edges lie on the same side (only corners join sides).
            out.edges.back().boundary_side = tpl.edges[e0].boundary_side;
        }
    }

    // New faces: one per old vertex. Chain the incident faces via shared
    // edges; boundary vertices open the chain at their boundary edges.
    std::vector<std::vector<size_t>> vertex_faces(tpl.vertices.size());
    for (size_t f = 0; f < tpl.faces.size(); ++f)
        for (size_t v : tpl.faces[f].verts)
            vertex_faces[v].push_back(f);
    for (size_t v = 0; v < tpl.vertices.size(); ++v) {
        const auto &faces = vertex_faces[v];
        if (faces.empty())
            continue;
        // Edges at v per face (the two loop edges meeting at v).
        const auto faceEdgesAt = [&](size_t f) {
            const auto &loop = tpl.faces[f].verts;
            std::array<size_t, 2> at{};
            for (size_t k = 0; k < loop.size(); ++k)
                if (loop[k] == v) {
                    const auto k0 =
                        std::minmax(loop[(k + loop.size() - 1) % loop.size()], v);
                    const auto k1 = std::minmax(v, loop[(k + 1) % loop.size()]);
                    at = {edge_of.at({k0.first, k0.second}),
                          edge_of.at({k1.first, k1.second})};
                }
            return at;
        };
        // Chain faces: start from a boundary edge when v is on the boundary.
        std::vector<size_t> order;
        std::set<size_t> remaining(faces.begin(), faces.end());
        size_t enter_edge = std::numeric_limits<size_t>::max();
        if (vertex_bnd[v].size() == 2)
            enter_edge = vertex_bnd[v][0];
        else {
            const auto at = faceEdgesAt(faces[0]);
            enter_edge = at[0];
        }
        size_t first_enter = enter_edge;
        while (!remaining.empty()) {
            // The face in `remaining` using enter_edge at v.
            size_t pick = std::numeric_limits<size_t>::max();
            for (size_t f : remaining) {
                const auto at = faceEdgesAt(f);
                if (at[0] == enter_edge || at[1] == enter_edge) {
                    pick = f;
                    break;
                }
            }
            if (pick == std::numeric_limits<size_t>::max())
                break; // inconsistent — validation will catch
            order.push_back(pick);
            remaining.erase(pick);
            const auto at = faceEdgesAt(pick);
            enter_edge = at[0] == enter_edge ? at[1] : at[0];
        }
        if (order.size() != faces.size())
            continue; // skip malformed fans; validation reports downstream

        MedialTemplate::Face face;
        {
            std::set<size_t> region;
            for (size_t f : faces)
                region.insert(tpl.faces[f].region.begin(), tpl.faces[f].region.end());
            face.region.assign(region.begin(), region.end());
        }
        if (vertex_bnd[v].size() == 2) {
            // Boundary vertex: [corner?] bev(start) fv... bev(end).
            const size_t exit_edge = enter_edge; // after the walk: the far boundary edge
            if (corner_new[v] >= 0)
                face.verts.push_back(size_t(corner_new[v]));
            face.verts.push_back(size_t(bev[first_enter]));
            for (size_t f : order)
                face.verts.push_back(size_t(fv[f]));
            face.verts.push_back(size_t(bev[exit_edge]));
        } else {
            for (size_t f : order)
                face.verts.push_back(size_t(fv[f]));
        }
        // Counter-clockwise, from the structure: in a counter-clockwise
        // face ... p, v, n ... the face lies between the edges (v, n) and
        // (v, p) going counter-clockwise around v, so a counter-clockwise
        // walk around v enters every face through its edge to n and leaves
        // it through its edge to p. (The sign of the area at the new
        // positions is no criterion: the centroids of a non-convex
        // neighbourhood can give a folded polygon.)
        if (faceEdgesAt(order.front())[1] != first_enter)
            std::reverse(face.verts.begin(), face.verts.end());
        out.faces.push_back(std::move(face));
    }
    if (corner_out)
        *corner_out = corner_new;
    if (edge_out)
        *edge_out = bev;
    if (face_out)
        *face_out = fv;
    return out;
}

std::optional<MedialTemplate> buildMedialTemplate(const TemplateDomain &domain,
                                                  const MedialTemplateOptions &options,
                                                  std::string *error) {
    const auto fail = [&](const std::string &why) -> std::optional<MedialTemplate> {
        if (error)
            *error = why;
        return std::nullopt;
    };
    const size_t n = domain.s.size();
    // (The template is lifted to the surface at the end: a point of it per vertex.)
    if (domain.world.size() != domain.points.size())
        return fail("the domain has no surface point for every vertex");

    auto tree_opt = extractMedialTree(domain, options.euclidean, error);
    if (!tree_opt)
        return std::nullopt;
    MedialTree tree = std::move(*tree_opt);
    simplifyMedialTree(tree, options);

    const SideTable st(domain); // valid: extractMedialTree checked it
    // The dual refinement places new vertices at face centroids and joins
    // them by straight edges, which fall into the hole next to its (from
    // the domain, convex) boundary.
    const bool lattice = options.refinement == MedialTemplateOptions::Refinement::Lattice;
    const bool dual_on_lattice =
        options.refinement == MedialTemplateOptions::Refinement::DualOnLattice;
    if (st.holes > 0 && std::clamp(options.depth, 2, 10) > 2 && !lattice && !dual_on_lattice)
        return fail("depths above 2 by dual refinement are not available for domains with "
                    "holes (use the lattice refinement)");
    const MeshTopo topo(domain.tris);
    const DomainLocator locator(domain.points, topo.tris);
    std::vector<SideChain> chains;
    if (!buildSideChains(domain, topo, st, chains, error))
        return std::nullopt;

    using VKind = MedialTemplate::Vertex::Kind;
    using EKind = MedialTemplate::Edge::Kind;
    MedialTemplate tpl;
    tpl.depth = 2;
    tpl.sides = n;
    tpl.holes = st.holes;

    // Skeleton vertices and corner vertices.
    std::vector<int> skel_of(tree.vertices.size(), -1);
    std::vector<size_t> corner_of(n, 0);
    for (size_t v = 0; v < tree.vertices.size(); ++v) {
        MedialTemplate::Vertex vert;
        vert.uv = tree.vertices[v].uv;
        vert.kind = tree.vertices[v].is_corner ? VKind::Corner : VKind::Skeleton;
        skel_of[v] = int(tpl.vertices.size());
        if (tree.vertices[v].is_corner)
            corner_of[tree.vertices[v].corner] = tpl.vertices.size();
        tpl.vertices.push_back(vert);
    }

    // Feet: per (branch vertex, side in its equidistant set); arc position
    // by iso-s (parametric) or closest point (Euclidean).
    std::map<std::pair<size_t, size_t>, size_t> foot_of; // (tree vertex, side) -> vertex
    std::map<std::pair<size_t, size_t>, size_t> foot_edge_of;
    std::vector<std::vector<std::pair<double, size_t>>> side_feet(n); // (arc, vertex)
    for (size_t v = 0; v < tree.vertices.size(); ++v) {
        if (tree.vertices[v].is_corner)
            continue;
        for (size_t side : tree.vertices[v].sides) {
            double arc;
            Point2D foot;
            double s_star = 0;
            if (options.euclidean) {
                arc = chains[side].arcForClosest(tree.vertices[v].uv, &foot);
            } else if (st.periodic[side]) {
                // Interpolate the periodic s within the vertex's triangle,
                // unwrapped there (its values jump by 1 across the seam).
                size_t tri = 0;
                double bary[3];
                if (!locator.locate(tree.vertices[v].uv, tri, bary))
                    return fail("a skeleton vertex lies outside the domain mesh");
                const double s0 = domain.s[side][topo.tris[tri][0]];
                s_star = 0;
                for (int k = 0; k < 3; ++k) {
                    double diff = domain.s[side][topo.tris[tri][k]] - s0;
                    diff -= std::round(diff);
                    s_star += bary[k] * (s0 + diff);
                }
                s_star -= std::floor(s_star);
                arc = chains[side].arcForS(s_star);
                foot = chains[side].at(arc);
            } else {
                std::vector<double> s_field(domain.points.size());
                for (size_t k = 0; k < domain.points.size(); ++k)
                    s_field[k] = std::clamp(domain.s[side][k], 0.0, 1.0);
                s_star = locator.interpolate(s_field, tree.vertices[v].uv);
                arc = chains[side].arcForS(s_star);
                foot = chains[side].at(arc);
            }
            if (st.periodic[side]) {
                if (arc >= chains[side].total)
                    arc -= chains[side].total; // the chain's end is its start
            } else if (arc < 1e-9 * chains[side].total ||
                       arc > (1 - 1e-9) * chains[side].total)
                return fail("a skeleton foot lands on a domain corner (degenerate "
                            "configuration)");
            MedialTemplate::Vertex vert;
            vert.uv = foot;
            vert.kind = VKind::Foot;
            const size_t foot_id = tpl.vertices.size();
            tpl.vertices.push_back(vert);
            foot_of[{v, side}] = foot_id;
            side_feet[side].push_back({arc, foot_id});

            MedialTemplate::Edge edge;
            edge.a = foot_id;
            edge.b = size_t(skel_of[v]);
            edge.kind = EKind::Foot;
            edge.polyline =
                options.euclidean
                    ? std::vector<Point2D>{foot, tree.vertices[v].uv}
                    : traceFoot(domain, topo, locator, side, st.periodic[side] != 0,
                                s_star, foot, tree.vertices[v].uv);
            foot_edge_of[{v, side}] = tpl.edges.size();
            tpl.edges.push_back(std::move(edge));
        }
    }

    // Boundary edges: each side's chain split at its feet.
    // boundary_between[(va, vb)] marks consecutive template vertices.
    for (size_t side = 0; side < n; ++side) {
        auto &feet = side_feet[side];
        std::sort(feet.begin(), feet.end());
        for (size_t k = 0; k + 1 < feet.size(); ++k)
            if (feet[k + 1].first - feet[k].first <
                1e-9 * std::max(chains[side].total, 1e-12))
                return fail("two skeleton feet coincide on side " + std::to_string(side));
        if (st.periodic[side]) {
            // No corners: one edge from every foot to the next one around
            // the loop, the last one closing it through the chain's end.
            if (feet.size() < 3)
                return fail("periodic side " + std::to_string(side) +
                            " has fewer than three skeleton feet");
            if (feet.front().first + chains[side].total - feet.back().first <
                1e-9 * std::max(chains[side].total, 1e-12))
                return fail("two skeleton feet coincide on side " + std::to_string(side));
            for (size_t k = 0; k < feet.size(); ++k) {
                const auto &from = feet[k];
                const auto &to = feet[(k + 1) % feet.size()];
                MedialTemplate::Edge edge;
                edge.a = from.second;
                edge.b = to.second;
                edge.kind = EKind::Boundary;
                edge.boundary_side = int(side);
                edge.polyline = chains[side].sliceAround(from.first, to.first);
                tpl.edges.push_back(std::move(edge));
            }
            continue;
        }
        // The chain runs from the side's start corner to its end corner,
        // or the other way round on a reversed loop.
        const bool rev = chains[side].reversed;
        std::vector<std::pair<double, size_t>> stops;
        stops.push_back({0.0, corner_of[rev ? side : st.prev[side]]});
        for (const auto &f : feet)
            stops.push_back(f);
        stops.push_back({chains[side].total, corner_of[rev ? st.prev[side] : side]});
        for (size_t k = 0; k + 1 < stops.size(); ++k) {
            MedialTemplate::Edge edge;
            edge.a = stops[k].second;
            edge.b = stops[k + 1].second;
            edge.kind = EKind::Boundary;
            edge.boundary_side = int(side);
            edge.polyline = chains[side].slice(stops[k].first, stops[k + 1].first);
            tpl.edges.push_back(std::move(edge));
        }
    }

    // Skeleton edges (interior tree edges), keyed for manual edits the
    // same way simplifyMedialTree matches them: per equidistant pair,
    // ordered by polyline midpoint (lexicographic).
    std::map<size_t, size_t> tree_edge_tpl; // tree edge -> template edge
    {
        std::map<std::array<size_t, 2>, std::vector<size_t>> by_pair;
        for (size_t e = 0; e < tree.edges.size(); ++e)
            if (!tree.edges[e].spur)
                by_pair[tree.edges[e].sides].push_back(e);
        for (auto &[pair, group] : by_pair) {
            std::sort(group.begin(), group.end(), [&](size_t x, size_t y) {
                const Point2D mx = polylineAt(tree.edges[x].polyline, 0.5);
                const Point2D my = polylineAt(tree.edges[y].polyline, 0.5);
                return mx[0] != my[0] ? mx[0] < my[0] : mx[1] < my[1];
            });
            for (size_t k = 0; k < group.size(); ++k) {
                const size_t e = group[k];
                MedialTemplate::Edge edge;
                edge.a = size_t(skel_of[tree.edges[e].a]);
                edge.b = size_t(skel_of[tree.edges[e].b]);
                edge.kind = EKind::Skeleton;
                edge.polyline = tree.edges[e].polyline;
                edge.skeleton_sides = {int(pair[0]), int(pair[1])};
                edge.skeleton_index = int(k);
                tree_edge_tpl[e] = tpl.edges.size();
                tpl.edges.push_back(edge);
            }
        }
    }

    // Faces. Corner quads: {foot on prev side, corner, foot on next side,
    // spur's branch vertex}. Side quads: two per interior skeleton edge.
    for (size_t e = 0; e < tree.edges.size(); ++e) {
        const auto &te = tree.edges[e];
        if (te.spur) {
            const size_t branch = tree.vertices[te.a].is_corner ? te.b : te.a;
            const size_t corner = tree.vertices[te.a].is_corner ? te.a : te.b;
            const size_t c = tree.vertices[corner].corner; // between side c and its next
            const size_t cn = st.next[c];
            const auto fp = foot_of.find({branch, c});
            const auto fn = foot_of.find({branch, cn});
            if (fp == foot_of.end() || fn == foot_of.end())
                return fail("corner spur's branch vertex lacks a foot");
            MedialTemplate::Face face;
            face.verts = {fp->second, corner_of[c], fn->second, size_t(skel_of[branch])};
            if (chains[c].reversed) // keep the face counter-clockwise
                std::swap(face.verts[0], face.verts[2]);
            face.region = {std::min(c, cn), std::max(c, cn)};
            tpl.faces.push_back(std::move(face));
        } else {
            for (size_t side : {te.sides[0], te.sides[1]}) {
                const auto fa = foot_of.find({te.a, side});
                const auto fb = foot_of.find({te.b, side});
                if (fa == foot_of.end() || fb == foot_of.end())
                    return fail("skeleton edge endpoint lacks a foot");
                // Order along the side (ascending arc).
                double arc_a = 0, arc_b = 0;
                for (const auto &[arc, id] : side_feet[side]) {
                    if (id == fa->second)
                        arc_a = arc;
                    if (id == fb->second)
                        arc_b = arc;
                }
                bool a_first = arc_a < arc_b;
                if (st.periodic[side]) {
                    // Around a closed side "first" means: b is the foot
                    // that follows a (the feet are sorted by arc).
                    const auto &feet = side_feet[side];
                    size_t ia = feet.size(), ib = feet.size();
                    for (size_t k = 0; k < feet.size(); ++k) {
                        if (feet[k].second == fa->second)
                            ia = k;
                        if (feet[k].second == fb->second)
                            ib = k;
                    }
                    if (ib == (ia + 1) % feet.size())
                        a_first = true;
                    else if (ia == (ib + 1) % feet.size())
                        a_first = false;
                    else
                        return fail("a skeleton edge joins feet that are not neighbours "
                                    "on periodic side " + std::to_string(side));
                }
                const size_t vP = a_first ? te.a : te.b, vQ = a_first ? te.b : te.a;
                MedialTemplate::Face face;
                face.verts = {foot_of.at({vP, side}), foot_of.at({vQ, side}),
                              size_t(skel_of[vQ]), size_t(skel_of[vP])};
                face.region = {side};
                tpl.faces.push_back(std::move(face));
            }
        }
    }

    // Validation: quads, Euler, closed edge use (boundary 1, interior 2).
    if (!tpl.faces.empty()) {
        std::map<std::pair<size_t, size_t>, int> use;
        for (const auto &face : tpl.faces) {
            if (face.verts.size() != 4)
                return fail("depth-2 face is not a quad");
            for (size_t k = 0; k < 4; ++k) {
                const auto key = std::minmax(face.verts[k], face.verts[(k + 1) % 4]);
                ++use[{key.first, key.second}];
            }
        }
        for (const auto &edge : tpl.edges) {
            const auto key = std::minmax(edge.a, edge.b);
            const auto it = use.find({key.first, key.second});
            const int expected = edge.kind == EKind::Boundary ? 1 : 2;
            if (it == use.end() || it->second != expected)
                return fail("template edge/face incidence is inconsistent");
        }
        const long euler = long(tpl.vertices.size()) - long(tpl.edges.size()) +
                           long(tpl.faces.size());
        if (euler != 1 - long(st.holes))
            return fail("template violates Euler's formula");
    }

    // With holes: no edge may leave the domain (a straight fallback foot or
    // a moved skeleton edge could cut through a hole). A point is outside
    // if the nearest point of the tessellation is not the point itself.
    double mean_edge = 0;
    for (const auto &[e, tt] : topo.edge_tris)
        mean_edge += (domain.points[e.first] - domain.points[e.second]).norm();
    mean_edge /= double(std::max<size_t>(topo.edge_tris.size(), 1));
    const auto leavesDomain = [&](const MedialTemplate &t) {
        const auto outside = [&](const Point2D &p) {
            size_t tri = 0;
            double b[3];
            if (!locator.locate(p, tri, b))
                return true;
            const Point2D q = domain.points[topo.tris[tri][0]] * b[0] +
                              domain.points[topo.tris[tri][1]] * b[1] +
                              domain.points[topo.tris[tri][2]] * b[2];
            return (q - p).norm() > 0.25 * mean_edge;
        };
        for (const auto &edge : t.edges) {
            if (edge.kind == EKind::Boundary)
                continue;
            for (size_t k = 0; k + 1 < edge.polyline.size(); ++k) {
                const Point2D &a = edge.polyline[k], &b = edge.polyline[k + 1];
                const size_t steps = std::max<size_t>(
                    1, static_cast<size_t>(std::ceil((b - a).norm() / mean_edge)));
                for (size_t m = 0; m <= steps; ++m)
                    if (outside(a + (b - a) * (double(m) / double(steps))))
                        return true;
            }
        }
        return false;
    };
    if (st.holes > 0 && leavesDomain(tpl))
        return fail("a template edge leaves the domain (through a hole)");

    // Refine to the requested depth, then lift everything to the surface.
    MedialTemplate result = std::move(tpl);
    const int target_depth = std::clamp(options.depth, 2, 10);
    if (lattice) {
        if (target_depth > 2) {
            auto refined = refineTemplateLattice(result, target_depth, options.type, error);
            if (!refined)
                return std::nullopt;
            result = std::move(*refined);
            if (leavesDomain(result))
                return fail("a refined template edge leaves the domain");
        }
    } else {
        MedialTemplate depth2;
        if (dual_on_lattice && target_depth > 2)
            depth2 = result;
        for (int depth = 2; depth < target_depth; ++depth)
            result = elevateTemplate(result);
        if (dual_on_lattice && target_depth > 2) {
            // The positions and edge paths of the lattice, where it exists.
            std::string why;
            auto refined = refineTemplateLattice(depth2, target_depth,
                                                 MedialTemplateOptions::Type::Bezier, &why);
            if (refined && leavesDomain(*refined)) {
                why = "a refined template edge leaves the domain";
                refined.reset();
            }
            if (!refined || !adoptTemplateGeometry(result, *refined, &why)) {
                if (st.holes > 0)
                    return fail("the lattice positions are not available (" + why +
                                "), and those of the dual refinement cannot be used on a "
                                "domain with holes");
                if (options.log)
                    options.log("template: the lattice positions are not available (" + why +
                                "); keeping those of the dual refinement");
            }
        }
    }

    for (auto &vert : result.vertices)
        vert.world = locator.lift(domain.world, vert.uv);
    for (auto &edge : result.edges) {
        edge.world.clear();
        edge.world.reserve(edge.polyline.size());
        for (const Point2D &p : edge.polyline)
            edge.world.push_back(locator.lift(domain.world, p));
    }
    return result;
}

std::optional<MedialAxisDisplay> buildMedialAxisDisplay(const TemplateDomain &domain,
                                                        bool euclidean,
                                                        std::string *error) {
    if (domain.world.size() != domain.points.size()) {
        if (error)
            *error = "the domain has no surface point for every vertex";
        return std::nullopt;
    }
    auto tree = extractMedialTree(domain, euclidean, error);
    if (!tree)
        return std::nullopt;
    const MeshTopo topo(domain.tris);
    const DomainLocator locator(domain.points, topo.tris);
    MedialAxisDisplay out;
    for (const auto &edge : tree->edges) {
        MedialAxisDisplay::Edge e;
        e.polyline = edge.polyline;
        e.spur = edge.spur;
        e.world.reserve(e.polyline.size());
        for (const Point2D &p : e.polyline)
            e.world.push_back(locator.lift(domain.world, p));
        out.edges.push_back(std::move(e));
    }
    return out;
}

std::vector<std::vector<int>> templateSideDistances(const MedialTemplate &tpl) {
    const size_t nv = tpl.vertices.size();
    // Vertex -> incident face regions (as per-side flags), and adjacency.
    std::vector<std::vector<size_t>> vert_sides(nv);
    for (const auto &face : tpl.faces)
        for (size_t v : face.verts)
            for (size_t side : face.region)
                vert_sides[v].push_back(side);
    std::vector<std::vector<size_t>> adjacent(nv);
    for (const auto &edge : tpl.edges) {
        adjacent[edge.a].push_back(edge.b);
        adjacent[edge.b].push_back(edge.a);
    }
    std::vector<std::vector<int>> distance(
        tpl.sides, std::vector<int>(nv, -1)); // -1 = infinite
    for (size_t side = 0; side < tpl.sides; ++side) {
        std::vector<char> in_region(nv, 0);
        for (size_t v = 0; v < nv; ++v)
            in_region[v] = std::count(vert_sides[v].begin(), vert_sides[v].end(),
                                      side) > 0;
        std::vector<size_t> frontier;
        for (const auto &edge : tpl.edges)
            if (edge.boundary_side == int(side))
                for (size_t v : {edge.a, edge.b})
                    if (in_region[v] && distance[side][v] < 0) {
                        distance[side][v] = 0;
                        frontier.push_back(v);
                    }
        while (!frontier.empty()) {
            std::vector<size_t> next;
            for (size_t v : frontier)
                for (size_t o : adjacent[v])
                    if (in_region[o] && distance[side][o] < 0) {
                        distance[side][o] = distance[side][v] + 1;
                        next.push_back(o);
                    }
            frontier = std::move(next);
        }
    }
    return distance;
}

} // namespace libcdgbs
