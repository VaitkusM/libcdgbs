// Templates of depth above 2 by subdivision of the MAT-quads (the depth-2
// template), after Section 4.2 of Vaitkus et al., "A general framework for
// adding interior control to ribbon-based multi-sided surfaces" (2025).
// See refineTemplateLattice in libcdgbs/MedialTemplate.hpp.
//
// POSITIONS. Every vertex of the result has a position IN the depth-2
// structure (a "label"): a depth-2 vertex, a point of a depth-2 edge at an
// arc-length fraction, or a point of a depth-2 face given by coordinates
// (x, y) in [0, 1]^2. A face is a curved quadrilateral; its coordinates map
// to the domain by the bilinear Coons patch of its four edge curves, each
// parametrized by arc length. Template edges are drawn inside the faces as
// well (straight in the coordinates of a face, or along a depth-2 edge), so
// they follow curved boundaries and cannot cross a hole. An edge from one
// face into the next is the straight segment where that stays in the two
// faces (see Base::path): the sides of the polygons around the medial-axis
// vertices have no corner on the depth-2 edge they cross.
//
// With m = depth / 2 (rounded down), the vertices of a side lie on m + 1
// rows, row r at the fraction 2 r / depth of the way from the boundary to
// the medial axis. A corner quad carries the (m + 1) x (m + 1) points with
// these fractions in both directions, measured from the corner.
//
// STRUCTURE. Even depth 2 m: every corner quad is an m x m grid of cells
// and every side quad a ladder of m cells; the foot edges and the medial
// axis are edge paths of the template. Odd depth 2 m + 1: the template is
// the DUAL of such a grid, the "scaffold" (one vertex per cell and per
// boundary edge of the scaffold, corners kept), which is what the dual
// refinement of elevateTemplate produces; around every medial-axis vertex
// there is a polygon instead of a vertex. The two template types differ at
// odd depths only:
//  - Bezier: the scaffold is the grid of depth 2 m itself. A side quad has
//    one column of vertices, in its middle.
//  - B-spline: the side-edges (foot edges between two side quads) stay
//    columns of the template. In the scaffold the cell columns along a run
//    of side quads are shifted for that: a side quad next to a side-edge is
//    cut in two along its length, and the cells between two cuts, astride
//    the side-edge, give the vertices ON the side-edge. A side quad between
//    a corner quad and a side-edge keeps a middle column as well (the
//    paper's "further edges"); one between two side-edges has none, so a
//    periodic side has exactly one column per side-edge at every depth. A
//    cut ends on the medial axis in a new scaffold vertex in the middle of
//    the medial-axis edge, shared with the cut of the quad opposite. If the
//    quad opposite has no cut, the cut ends in the medial-axis vertex of
//    its side-edge: the last vertex on the side-edge is then a corner of
//    the polygon around that vertex (the six-sided polygons of the paper's
//    Fig. 5), and no triangle arises. The only triangles are those around
//    a medial-axis vertex with three feet: of a three-sided region (both
//    types), or with three side-edges (B-spline type).

#include "libcdgbs/MedialTemplate.hpp"

#include "MedialTemplateDetail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <optional>
#include <queue>
#include <string>
#include <utility>
#include <vector>

namespace libcdgbs {

using Geometry::Point2D;

namespace {

using detail::polylineAt;
using detail::polylineLength;
using VKind = MedialTemplate::Vertex::Kind;
using EKind = MedialTemplate::Edge::Kind;

const size_t kNone = std::numeric_limits<size_t>::max();

/// A position in the depth-2 template.
struct Label {
    enum class Kind { Vertex, Edge, Face } kind = Kind::Vertex;
    size_t id = 0;       ///< the depth-2 vertex, edge or face
    double t = 0;        ///< Edge: arc fraction from the edge's a to its b
    double x = 0, y = 0; ///< Face: coordinates (see Base::coons)
};
Label atVertex(size_t v) {
    Label l;
    l.kind = Label::Kind::Vertex;
    l.id = v;
    return l;
}
Label onEdge(size_t e, double t) {
    Label l;
    l.kind = Label::Kind::Edge;
    l.id = e;
    l.t = t;
    return l;
}
Label inFace(size_t f, double x, double y) {
    Label l;
    l.kind = Label::Kind::Face;
    l.id = f;
    l.x = x;
    l.y = y;
    return l;
}

void appendPath(std::vector<Point2D> &out, const std::vector<Point2D> &more) {
    for (const Point2D &p : more)
        if (out.empty() || (out.back() - p).norm() > 0.0)
            out.push_back(p);
}

/// The depth-2 template with the lookups the construction needs. Face f
/// has the vertex loop v0 v1 v2 v3 (counter-clockwise) and the coordinates
/// (x, y) with v0 = (0, 0), v1 = (1, 0), v2 = (1, 1), v3 = (0, 1); its side
/// k joins v_k and v_(k+1).
///  - Side quad: v0, v1 are its feet on the boundary and v2, v3 the
///    medial-axis vertices above them, so side 0 is its boundary edge,
///    sides 1 and 3 are foot edges and side 2 is its medial-axis edge.
///  - Corner quad: v1 is the corner, v0 and v2 the feet next to it and v3
///    the medial-axis vertex, so sides 0 and 1 are boundary edges and
///    sides 2 and 3 foot edges.
struct Base {
    const MedialTemplate &tpl;
    std::vector<std::array<size_t, 4>> face_edge;  ///< depth-2 edge of side k
    std::vector<std::array<char, 4>> face_forward; ///< that edge runs v_k -> v_(k+1)
    std::vector<std::vector<size_t>> edge_faces, vertex_faces;
    std::vector<size_t> max_points; ///< per face: most points of an edge polyline
    std::string why;                ///< nonempty: unusable

    explicit Base(const MedialTemplate &t) : tpl(t) {
        std::map<std::pair<size_t, size_t>, size_t> edge_of;
        for (size_t e = 0; e < tpl.edges.size(); ++e) {
            const auto key = std::minmax(tpl.edges[e].a, tpl.edges[e].b);
            if (tpl.edges[e].polyline.size() < 2 ||
                !edge_of.emplace(std::make_pair(key.first, key.second), e).second) {
                why = "the depth-2 template has a double or empty edge";
                return;
            }
        }
        edge_faces.resize(tpl.edges.size());
        vertex_faces.resize(tpl.vertices.size());
        for (size_t f = 0; f < tpl.faces.size(); ++f) {
            const auto &loop = tpl.faces[f].verts;
            if (loop.size() != 4) {
                why = "the depth-2 template has a face that is not a quad";
                return;
            }
            std::array<size_t, 4> edges{};
            std::array<char, 4> forward{};
            size_t points = 2;
            for (size_t k = 0; k < 4; ++k) {
                const size_t a = loop[k], b = loop[(k + 1) % 4];
                const auto it = edge_of.find({std::min(a, b), std::max(a, b)});
                if (it == edge_of.end()) {
                    why = "a face side of the depth-2 template is not an edge";
                    return;
                }
                edges[k] = it->second;
                forward[k] = tpl.edges[it->second].a == a ? 1 : 0;
                edge_faces[it->second].push_back(f);
                vertex_faces[a].push_back(f);
                points = std::max(points, tpl.edges[it->second].polyline.size());
            }
            face_edge.push_back(edges);
            face_forward.push_back(forward);
            max_points.push_back(points);
        }
    }

    bool cornerQuad(size_t f) const { return tpl.faces[f].region.size() == 2; }

    Point2D edgePoint(size_t e, double t) const { return polylineAt(tpl.edges[e].polyline, t); }
    /// Arc fraction on the depth-2 edge of side k for the side parameter s
    /// (0 at v_k, 1 at v_(k+1)).
    double edgeFraction(size_t f, size_t k, double s) const {
        return face_forward[f][k] ? s : 1.0 - s;
    }
    Point2D sidePoint(size_t f, size_t k, double s) const {
        return edgePoint(face_edge[f][k], edgeFraction(f, k, s));
    }
    /// The side parameter of the point (x, y) of side k.
    static double sideParameter(size_t k, double x, double y) {
        return k == 0 ? x : k == 1 ? y : k == 2 ? 1.0 - x : 1.0 - y;
    }

    /// Bilinear Coons patch of the face's four edge curves.
    Point2D coons(size_t f, double x, double y) const {
        const Point2D bottom = sidePoint(f, 0, x), right = sidePoint(f, 1, y);
        const Point2D top = sidePoint(f, 2, 1.0 - x), left = sidePoint(f, 3, 1.0 - y);
        const Point2D p00 = sidePoint(f, 0, 0.0), p10 = sidePoint(f, 1, 0.0);
        const Point2D p11 = sidePoint(f, 2, 0.0), p01 = sidePoint(f, 3, 0.0);
        return bottom * (1.0 - y) + top * y + left * (1.0 - x) + right * x -
               (p00 * ((1.0 - x) * (1.0 - y)) + p10 * (x * (1.0 - y)) + p11 * (x * y) +
                p01 * ((1.0 - x) * y));
    }

    Point2D position(const Label &l) const {
        switch (l.kind) {
        case Label::Kind::Vertex:
            return tpl.vertices[l.id].uv;
        case Label::Kind::Edge:
            return edgePoint(l.id, l.t);
        default:
            return coons(l.id, l.x, l.y);
        }
    }

    /// The faces a label lies in or on.
    const std::vector<size_t> &faces(const Label &l, std::vector<size_t> &own) const {
        if (l.kind == Label::Kind::Vertex)
            return vertex_faces[l.id];
        if (l.kind == Label::Kind::Edge)
            return edge_faces[l.id];
        own.assign(1, l.id);
        return own;
    }
    /// The coordinates of a label in face f; false if it is not on it.
    bool chart(const Label &l, size_t f, double &x, double &y) const {
        static const double cx[4] = {0, 1, 1, 0}, cy[4] = {0, 0, 1, 1};
        if (l.kind == Label::Kind::Face) {
            x = l.x;
            y = l.y;
            return l.id == f;
        }
        for (size_t k = 0; k < 4; ++k) {
            if (l.kind == Label::Kind::Vertex) {
                if (tpl.faces[f].verts[k] != l.id)
                    continue;
                x = cx[k];
                y = cy[k];
                return true;
            }
            if (face_edge[f][k] != l.id)
                continue;
            const double s = face_forward[f][k] ? l.t : 1.0 - l.t;
            const size_t k1 = (k + 1) % 4;
            x = cx[k] + (cx[k1] - cx[k]) * s;
            y = cy[k] + (cy[k1] - cy[k]) * s;
            // The constant coordinate of a side is exact (0 or 1).
            if (k == 0 || k == 2)
                y = cy[k];
            else
                x = cx[k];
            return true;
        }
        return false;
    }

    /// The piece of a depth-2 edge between two arc fractions, in that order.
    std::vector<Point2D> subEdge(size_t e, double t0, double t1) const {
        if (t0 > t1) {
            std::vector<Point2D> out = subEdge(e, t1, t0);
            std::reverse(out.begin(), out.end());
            return out;
        }
        const auto &poly = tpl.edges[e].polyline;
        const double total = polylineLength(poly);
        std::vector<Point2D> out;
        appendPath(out, {polylineAt(poly, t0)});
        double arc = 0;
        for (size_t k = 0; k < poly.size(); ++k) {
            if (k > 0)
                arc += (poly[k] - poly[k - 1]).norm();
            if (arc > t0 * total && arc < t1 * total)
                appendPath(out, {poly[k]});
        }
        appendPath(out, {polylineAt(poly, t1)});
        return out;
    }

    /// The straight segment between two points of a face, in its
    /// coordinates, as a curve in the domain. Along a side of the face it
    /// is the piece of that depth-2 edge itself.
    std::vector<Point2D> chartSegment(size_t f, double x0, double y0, double x1,
                                      double y1) const {
        int side = -1;
        if (y0 == 0.0 && y1 == 0.0)
            side = 0;
        else if (x0 == 1.0 && x1 == 1.0)
            side = 1;
        else if (y0 == 1.0 && y1 == 1.0)
            side = 2;
        else if (x0 == 0.0 && x1 == 0.0)
            side = 3;
        if (side >= 0) {
            const size_t k = size_t(side);
            return subEdge(face_edge[f][k], edgeFraction(f, k, sideParameter(k, x0, y0)),
                           edgeFraction(f, k, sideParameter(k, x1, y1)));
        }
        const double span = std::max(std::abs(x1 - x0), std::abs(y1 - y0));
        const size_t steps = std::min<size_t>(
            64, std::max<size_t>(1, size_t(std::ceil(span * double(max_points[f] - 1)))));
        std::vector<Point2D> out;
        for (size_t i = 0; i <= steps; ++i) {
            const double w = double(i) / double(steps);
            appendPath(out, {coons(f, x0 + (x1 - x0) * w, y0 + (y1 - y0) * w)});
        }
        return out;
    }

    /// Where the straight segment from p to q crosses the depth-2 edge e, as
    /// an arc fraction of the edge; false if it does not cross it. Of
    /// several crossings the one nearest to the middle of the segment.
    bool crossing(size_t e, const Point2D &p, const Point2D &q, double &t) const {
        const auto &poly = tpl.edges[e].polyline;
        const double total = polylineLength(poly);
        const Point2D d = q - p;
        if (!(total > 0) || !(d.norm() > 0))
            return false;
        const double eps = 1e-9;
        double arc = 0, best = std::numeric_limits<double>::max();
        bool found = false;
        for (size_t k = 0; k + 1 < poly.size(); ++k) {
            const Point2D s = poly[k + 1] - poly[k];
            const double length = s.norm();
            const double det = d[0] * s[1] - d[1] * s[0];
            if (length > 0 && std::abs(det) > 1e-14 * d.norm() * length) {
                const Point2D w = poly[k] - p;
                const double u = (w[0] * s[1] - w[1] * s[0]) / det; // along p -> q
                const double v = (w[0] * d[1] - w[1] * d[0]) / det; // along the piece
                if (u >= -eps && u <= 1.0 + eps && v >= -eps && v <= 1.0 + eps &&
                    std::abs(u - 0.5) < best) {
                    best = std::abs(u - 0.5);
                    t = std::min(1.0, std::max(0.0, (arc + std::min(1.0, std::max(0.0, v)) *
                                                               length) / total));
                    found = true;
                }
            }
            arc += length;
        }
        return found;
    }

    /// The outline of a face: its four edge curves, in order.
    std::vector<Point2D> outline(size_t f) const {
        std::vector<Point2D> out;
        for (size_t k = 0; k < 4; ++k)
            appendPath(out, subEdge(face_edge[f][k], edgeFraction(f, k, 0.0),
                                    edgeFraction(f, k, 1.0)));
        return out;
    }
    /// Whether p lies in the closed polygon, up to the tolerance.
    static bool inPolygon(const std::vector<Point2D> &polygon, const Point2D &p,
                          double tolerance) {
        bool in = false;
        for (size_t i = 0, j = polygon.size() - 1; i < polygon.size(); j = i++) {
            const Point2D &a = polygon[j], &b = polygon[i];
            const Point2D d = b - a;
            const double l2 = d[0] * d[0] + d[1] * d[1];
            const double along = (p[0] - a[0]) * d[0] + (p[1] - a[1]) * d[1];
            const double w = l2 > 0 ? std::min(1.0, std::max(0.0, along / l2)) : 0.0;
            if ((p - (a + d * w)).norm() <= tolerance)
                return true;
            if ((a[1] > p[1]) != (b[1] > p[1]) &&
                p[0] < a[0] + (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1]))
                in = !in;
        }
        return in;
    }
    /// Whether the straight segment from p to q stays in the two faces.
    bool straightInside(size_t f, size_t g, const Point2D &p, const Point2D &q) const {
        const std::vector<Point2D> of = outline(f), og = outline(g);
        const double tolerance = 1e-9 * (1.0 + (q - p).norm());
        const int samples = 32;
        for (int i = 1; i < samples; ++i) {
            const Point2D x = p + (q - p) * (double(i) / samples);
            if (!inPolygon(of, x, tolerance) && !inPolygon(og, x, tolerance))
                return false;
        }
        return true;
    }

    /// A curve between two labels. Within a face they share it is straight
    /// in the coordinates of that face. Between two faces that share a
    /// depth-2 edge it is the straight segment, as long as that crosses the
    /// shared edge and stays in the two faces: an edge of the template has
    /// no corner where it leaves a face (the sides of the polygon around a
    /// medial-axis vertex all do). If the segment leaves the two faces
    /// (next to a curved boundary or a hole), the curve is straight in the
    /// coordinates of the face on either side of the crossing. Where there
    /// is no crossing, and between two points of the domain boundary (whose
    /// edge is the boundary itself), each end goes straight to the shared
    /// edge and the curve follows that edge in between.
    std::vector<Point2D> path(const Label &a, const Label &b) const {
        std::vector<size_t> own_a, own_b;
        const auto &fa = faces(a, own_a);
        const auto &fb = faces(b, own_b);
        double xa = 0, ya = 0, xb = 0, yb = 0;
        for (size_t f : fa)
            if (chart(a, f, xa, ya) && chart(b, f, xb, yb))
                return chartSegment(f, xa, ya, xb, yb);
        for (size_t f : fa)
            for (size_t g : fb)
                for (size_t k = 0; k < 4; ++k)
                    for (size_t l = 0; l < 4; ++l) {
                        if (face_edge[f][k] != face_edge[g][l])
                            continue;
                        if (!chart(a, f, xa, ya) || !chart(b, g, xb, yb))
                            continue;
                        const size_t shared = face_edge[f][k];
                        const auto onBoundary = [&](const Label &label) {
                            return label.kind == Label::Kind::Edge &&
                                   tpl.edges[label.id].kind == EKind::Boundary;
                        };
                        double tc = 0, xc = 0, yc = 0, xd = 0, yd = 0;
                        if (!(onBoundary(a) && onBoundary(b)) &&
                            crossing(shared, position(a), position(b), tc) &&
                            chart(onEdge(shared, tc), f, xc, yc) &&
                            chart(onEdge(shared, tc), g, xd, yd)) {
                            if (straightInside(f, g, position(a), position(b)))
                                return {position(a), position(b)};
                            std::vector<Point2D> out;
                            appendPath(out, chartSegment(f, xa, ya, xc, yc));
                            appendPath(out, chartSegment(g, xd, yd, xb, yb));
                            if (out.size() >= 2)
                                return out;
                        }
                        static const double cx[4] = {0, 1, 1, 0}, cy[4] = {0, 0, 1, 1};
                        // Feet of the two labels on the shared edge.
                        const double pxa = (k == 1 || k == 3) ? cx[k] : xa;
                        const double pya = (k == 0 || k == 2) ? cy[k] : ya;
                        const double pxb = (l == 1 || l == 3) ? cx[l] : xb;
                        const double pyb = (l == 0 || l == 2) ? cy[l] : yb;
                        const double ta = edgeFraction(f, k, sideParameter(k, pxa, pya));
                        const double tb = edgeFraction(g, l, sideParameter(l, pxb, pyb));
                        std::vector<Point2D> out;
                        appendPath(out, chartSegment(f, xa, ya, pxa, pya));
                        appendPath(out, subEdge(face_edge[f][k], ta, tb));
                        appendPath(out, chartSegment(g, pxb, pyb, xb, yb));
                        if (out.size() < 2)
                            out = {position(a), position(b)};
                        return out;
                    }
        return {position(a), position(b)};
    }
};

/// A cell complex over the depth-2 template with a label per vertex, and
/// the label of the dual vertex of every face and boundary edge.
struct Scaffold {
    MedialTemplate cx;
    std::vector<Label> vertex_label;
    std::vector<Label> face_dual;
    std::map<std::pair<size_t, size_t>, std::pair<int, Label>> boundary; ///< side, dual
};

/// Builds the scaffold with m cells across every quad. `shifted`: the cell
/// columns of the B-spline type at odd depths (see the head of the file);
/// otherwise the plain grid. `depth` is the depth of the template the
/// scaffold is built for: it sets the fractions of the dual labels (which
/// are used at odd depths only).
bool buildScaffold(const Base &base, size_t m, int depth, bool shifted, Scaffold &sc,
                   std::string &why) {
    const MedialTemplate &b = base.tpl;
    const auto frac = [&](size_t r) { return 2.0 * double(r) / double(depth); };
    const auto grid = [&](size_t r) { return double(r) / double(m); };

    const auto addVertex = [&](const Label &label, bool corner) {
        MedialTemplate::Vertex v;
        v.uv = base.position(label);
        v.kind = corner ? VKind::Corner : VKind::Elevated;
        sc.cx.vertices.push_back(v);
        sc.vertex_label.push_back(label);
        return sc.cx.vertices.size() - 1;
    };
    std::vector<size_t> of_base(b.vertices.size(), kNone);
    const auto baseVertex = [&](size_t v) {
        if (of_base[v] == kNone)
            of_base[v] = addVertex(atVertex(v), b.vertices[v].kind == VKind::Corner);
        return of_base[v];
    };
    const auto addFace = [&](std::vector<size_t> loop, const std::vector<size_t> &region,
                             const Label &dual) {
        MedialTemplate::Face face;
        face.verts = std::move(loop);
        face.region = region;
        sc.cx.faces.push_back(std::move(face));
        sc.face_dual.push_back(dual);
    };
    const auto addBoundary = [&](size_t p, size_t q, int side, const Label &dual) {
        sc.boundary[{std::min(p, q), std::max(p, q)}] = {side, dual};
    };

    // A foot edge is a side-edge if both faces at it are side quads.
    const auto sideEdge = [&](size_t e) {
        if (b.edges[e].kind != EKind::Foot || base.edge_faces[e].size() != 2)
            return false;
        return !base.cornerQuad(base.edge_faces[e][0]) && !base.cornerQuad(base.edge_faces[e][1]);
    };

    // Lines along foot edges, from the foot (row 0) to the medial-axis
    // vertex (row m). In the shifted scaffold the side-edges are no lines.
    std::vector<std::vector<size_t>> line(b.edges.size());
    for (size_t e = 0; e < b.edges.size(); ++e) {
        if (b.edges[e].kind != EKind::Foot || (shifted && sideEdge(e)))
            continue;
        line[e].push_back(baseVertex(b.edges[e].a));
        for (size_t r = 1; r < m; ++r)
            line[e].push_back(addVertex(onEdge(e, grid(r)), false));
        line[e].push_back(baseVertex(b.edges[e].b));
    }

    // Cuts (shifted scaffold): one along every side quad next to a
    // side-edge, ending in a vertex in the middle of its medial-axis edge.
    std::vector<std::vector<size_t>> cut(b.faces.size());
    std::vector<size_t> axis_middle(b.edges.size(), kNone);
    if (shifted)
        for (size_t f = 0; f < b.faces.size(); ++f) {
            if (base.cornerQuad(f))
                continue;
            const bool left = sideEdge(base.face_edge[f][3]);
            const bool right = sideEdge(base.face_edge[f][1]);
            if (!left && !right)
                continue;
            // Between the middle column and the side-edge, or in the
            // middle between two side-edges.
            const double x = left && right ? 0.5 : right ? 0.75 : 0.25;
            cut[f].push_back(
                addVertex(onEdge(base.face_edge[f][0], base.edgeFraction(f, 0, x)), false));
            for (size_t r = 1; r < m; ++r)
                cut[f].push_back(addVertex(inFace(f, x, grid(r)), false));
            const size_t axis = base.face_edge[f][2];
            if (axis_middle[axis] == kNone)
                axis_middle[axis] = addVertex(onEdge(axis, 0.5), false);
            cut[f].push_back(axis_middle[axis]);
        }

    // The cells of a column between two lines; `top` are the vertices on
    // the medial axis between the upper ends of the right and left line.
    const auto addColumn = [&](const std::vector<size_t> &left, const std::vector<size_t> &right,
                               const std::vector<size_t> &top, int side,
                               const std::vector<size_t> &region, const Label &bottom_dual,
                               const std::vector<Label> &cell_dual) {
        addBoundary(left[0], right[0], side, bottom_dual);
        for (size_t r = 0; r < m; ++r) {
            std::vector<size_t> loop{left[r], right[r], right[r + 1]};
            if (r + 1 == m)
                loop.insert(loop.end(), top.begin(), top.end());
            loop.push_back(left[r + 1]);
            addFace(std::move(loop), region, cell_dual[r]);
        }
    };

    for (size_t f = 0; f < b.faces.size(); ++f) {
        const auto &e = base.face_edge[f];
        const auto &region = b.faces[f].region;
        if (base.cornerQuad(f)) {
            if (b.edges[e[0]].kind != EKind::Boundary || b.edges[e[1]].kind != EKind::Boundary ||
                line[e[2]].empty() || line[e[3]].empty()) {
                why = "a corner quad of the depth-2 template has unexpected edges";
                return false;
            }
            // Grid g[i][j], i along side 0 (to the corner), j along side 1.
            std::vector<std::vector<size_t>> g(m + 1, std::vector<size_t>(m + 1, kNone));
            for (size_t r = 0; r <= m; ++r) {
                g[m - r][m] = line[e[2]][r]; // side 2: from the foot v2 to v3
                g[0][r] = line[e[3]][r];     // side 3: from the foot v0 to v3
            }
            g[m][0] = baseVertex(b.faces[f].verts[1]);
            for (size_t i = 1; i < m; ++i)
                g[i][0] = addVertex(onEdge(e[0], base.edgeFraction(f, 0, grid(i))), false);
            for (size_t j = 1; j < m; ++j)
                g[m][j] = addVertex(onEdge(e[1], base.edgeFraction(f, 1, grid(j))), false);
            for (size_t i = 1; i < m; ++i)
                for (size_t j = 1; j < m; ++j)
                    g[i][j] = addVertex(inFace(f, grid(i), grid(j)), false);
            // The dual vertex of cell (i, j) is the lattice point with the
            // rows j + 1 (from the side of side 0) and m - i (from that of
            // side 1).
            for (size_t i = 0; i < m; ++i) {
                const double x = 1.0 - frac(m - i);
                addBoundary(g[i][0], g[i + 1][0], b.edges[e[0]].boundary_side,
                            onEdge(e[0], base.edgeFraction(f, 0, x)));
                for (size_t j = 0; j < m; ++j)
                    addFace({g[i][j], g[i + 1][j], g[i + 1][j + 1], g[i][j + 1]}, region,
                            inFace(f, x, frac(j + 1)));
            }
            for (size_t j = 0; j < m; ++j)
                addBoundary(g[m][j], g[m][j + 1], b.edges[e[1]].boundary_side,
                            onEdge(e[1], base.edgeFraction(f, 1, frac(j + 1))));
            continue;
        }

        // Side quad: boundary edge, two foot edges, medial-axis edge.
        if (b.edges[e[0]].kind != EKind::Boundary || b.edges[e[1]].kind != EKind::Foot ||
            b.edges[e[3]].kind != EKind::Foot || b.edges[e[2]].kind != EKind::Skeleton) {
            why = "a side quad of the depth-2 template has unexpected edges";
            return false;
        }
        const int side = b.edges[e[0]].boundary_side;
        std::vector<Label> middle;
        for (size_t r = 0; r < m; ++r)
            middle.push_back(inFace(f, 0.5, frac(r + 1)));
        const Label middle_bottom = onEdge(e[0], 0.5);
        const std::vector<size_t> axis_top =
            axis_middle[e[2]] == kNone ? std::vector<size_t>{}
                                       : std::vector<size_t>{axis_middle[e[2]]};
        if (cut[f].empty()) {
            // One column between the two foot edges.
            addColumn(line[e[3]], line[e[1]], axis_top, side, region, middle_bottom, middle);
            continue;
        }
        const bool left = sideEdge(e[3]), right = sideEdge(e[1]);
        if (!left) // corner side on the left: the middle column
            addColumn(line[e[3]], cut[f], {}, side, region, middle_bottom, middle);
        if (!right)
            addColumn(cut[f], line[e[1]], {}, side, region, middle_bottom, middle);
        if (right) {
            // The column astride the side-edge on the right, up to the cut
            // of the next side quad; its vertices lie on the side-edge.
            const size_t se = e[1];
            const size_t next = base.edge_faces[se][0] == f ? base.edge_faces[se][1]
                                                             : base.edge_faces[se][0];
            if (cut[next].empty() || base.face_edge[next][3] != se) {
                why = "the side quads at a side-edge do not follow each other";
                return false;
            }
            std::vector<Label> on_edge;
            for (size_t r = 0; r < m; ++r)
                on_edge.push_back(onEdge(se, frac(r + 1)));
            addColumn(cut[f], cut[next], {baseVertex(b.edges[se].b)}, side, region,
                      atVertex(b.edges[se].a), on_edge);
        }
    }

    // A cut that meets no cut of the quad opposite would end in a scaffold
    // vertex with three edges, whose dual is a triangle. It ends in the
    // medial-axis vertex of its side-edge instead: the last vertex on the
    // side-edge is then a corner of the polygon around that medial-axis
    // vertex, and the columns on the two sides of the axis are joined across
    // it, as in Fig. 5 of the paper. A quad between two side-edges has no
    // column to join: the two medial-axis vertices become one, with one
    // polygon around both.
    if (shifted) {
        std::vector<size_t> merged;
        const auto root = [&](size_t v) {
            while (merged.size() < sc.cx.vertices.size())
                merged.push_back(merged.size());
            while (merged[v] != v)
                v = merged[v];
            return v;
        };
        std::vector<std::vector<size_t>> cuts_at(b.edges.size());
        for (size_t f = 0; f < b.faces.size(); ++f)
            if (!cut[f].empty())
                cuts_at[base.face_edge[f][2]].push_back(f);
        bool any = false;
        for (size_t axis = 0; axis < b.edges.size(); ++axis) {
            if (cuts_at[axis].size() != 1)
                continue;
            const size_t f = cuts_at[axis].front();
            size_t target = kNone;
            for (size_t k : {size_t(3), size_t(1)}) {
                if (!sideEdge(base.face_edge[f][k]))
                    continue;
                const size_t top = baseVertex(b.edges[base.face_edge[f][k]].b);
                const size_t end = root(top);
                if (target == kNone)
                    target = end;
                else if (end != target)
                    merged[end] = target;
            }
            if (target == kNone)
                continue;
            merged[root(axis_middle[axis])] = target;
            any = true;
        }
        if (any) {
            for (auto &face : sc.cx.faces) {
                std::vector<size_t> loop;
                for (size_t v : face.verts) {
                    const size_t r = root(v);
                    if (loop.empty() || loop.back() != r)
                        loop.push_back(r);
                }
                while (loop.size() > 1 && loop.front() == loop.back())
                    loop.pop_back();
                face.verts = std::move(loop);
            }
        }
    }

    // A medial-axis vertex with two sides whose feet are side-edges on both
    // has no line ending at it: it lies between the two cells astride those
    // side-edges and nothing else. It is not a vertex of the scaffold (its
    // dual would be a face with two sides); without it the two columns on
    // the side-edges are joined by one edge across the axis.
    if (shifted) {
        std::vector<std::vector<size_t>> around(sc.cx.vertices.size());
        for (const auto &face : sc.cx.faces)
            for (size_t k = 0; k < face.verts.size(); ++k) {
                const size_t p = face.verts[k], q = face.verts[(k + 1) % face.verts.size()];
                for (const auto &pq : {std::make_pair(p, q), std::make_pair(q, p)})
                    if (std::find(around[pq.first].begin(), around[pq.first].end(),
                                  pq.second) == around[pq.first].end())
                        around[pq.first].push_back(pq.second);
            }
        for (auto &face : sc.cx.faces)
            face.verts.erase(std::remove_if(face.verts.begin(), face.verts.end(),
                                            [&](size_t v) {
                                                return around[v].size() == 2 &&
                                                       sc.cx.vertices[v].kind != VKind::Corner;
                                            }),
                             face.verts.end());
    }

    // The edges: every face side once.
    std::map<std::pair<size_t, size_t>, size_t> seen;
    for (const auto &face : sc.cx.faces)
        for (size_t k = 0; k < face.verts.size(); ++k) {
            const size_t p = face.verts[k], q = face.verts[(k + 1) % face.verts.size()];
            const std::pair<size_t, size_t> key{std::min(p, q), std::max(p, q)};
            if (!seen.emplace(key, sc.cx.edges.size()).second)
                continue;
            MedialTemplate::Edge edge;
            edge.a = p;
            edge.b = q;
            edge.polyline = {sc.cx.vertices[p].uv, sc.cx.vertices[q].uv};
            const auto it = sc.boundary.find(key);
            if (it != sc.boundary.end()) {
                edge.kind = EKind::Boundary;
                edge.boundary_side = it->second.first;
            }
            sc.cx.edges.push_back(std::move(edge));
        }
    sc.cx.sides = b.sides;
    sc.cx.holes = b.holes;
    return true;
}

/// Places the vertices at their labels, draws the edges, orients the faces
/// counter-clockwise and checks the complex.
bool finish(const Base &base, const std::vector<Label> &labels, int depth, MedialTemplate &tpl,
            std::string &why) {
    tpl.depth = depth;
    tpl.sides = base.tpl.sides;
    tpl.holes = base.tpl.holes;
    for (size_t v = 0; v < tpl.vertices.size(); ++v)
        tpl.vertices[v].uv = base.position(labels[v]);
    for (auto &edge : tpl.edges) {
        edge.polyline = base.path(labels[edge.a], labels[edge.b]);
        edge.world.clear();
    }

    std::map<std::pair<size_t, size_t>, int> use;
    for (auto &face : tpl.faces) {
        // Counter-clockwise by the area of the polygon of its vertices.
        double area = 0;
        for (size_t k = 0; k < face.verts.size(); ++k) {
            const Point2D &p = tpl.vertices[face.verts[k]].uv;
            const Point2D &q = tpl.vertices[face.verts[(k + 1) % face.verts.size()]].uv;
            area += p[0] * q[1] - q[0] * p[1];
            ++use[{std::min(face.verts[k], face.verts[(k + 1) % face.verts.size()]),
                   std::max(face.verts[k], face.verts[(k + 1) % face.verts.size()])}];
        }
        if (area < 0)
            std::reverse(face.verts.begin(), face.verts.end());
    }
    for (const auto &edge : tpl.edges) {
        const auto it = use.find({std::min(edge.a, edge.b), std::max(edge.a, edge.b)});
        const int expected = edge.kind == EKind::Boundary ? 1 : 2;
        if (it == use.end() || it->second != expected) {
            why = "refined template: edge/face incidence is inconsistent";
            return false;
        }
    }
    if (use.size() != tpl.edges.size() ||
        long(tpl.vertices.size()) - long(tpl.edges.size()) + long(tpl.faces.size()) !=
            1 - long(tpl.holes)) {
        why = "refined template violates Euler's formula";
        return false;
    }
    return true;
}

} // namespace

std::optional<MedialTemplate> refineTemplateLattice(const MedialTemplate &depth2, int depth,
                                                    MedialTemplateOptions::Type type,
                                                    std::string *error) {
    const auto fail = [&](const std::string &why) -> std::optional<MedialTemplate> {
        if (error)
            *error = why;
        return std::nullopt;
    };
    if (depth2.depth != 2)
        return fail("the template to refine must have depth 2");
    if (depth < 2)
        return fail("the depth of a template is at least 2");
    if (depth == 2)
        return depth2;
    const Base base(depth2);
    if (!base.why.empty())
        return fail(base.why);

    const size_t m = size_t(depth) / 2;
    const bool odd = depth % 2 == 1;
    Scaffold sc;
    std::string why;
    if (!buildScaffold(base, m, depth,
                       odd && type == MedialTemplateOptions::Type::BSpline, sc, why))
        return fail(why);

    if (!odd) {
        // The grid is the template.
        if (!finish(base, sc.vertex_label, depth, sc.cx, why))
            return fail(why);
        return sc.cx;
    }

    // Odd depth: the dual of the scaffold.
    std::vector<int> corner_new, edge_vertex, face_vertex;
    MedialTemplate tpl =
        detail::elevateWithProvenance(sc.cx, &corner_new, &edge_vertex, &face_vertex);
    std::vector<Label> labels(tpl.vertices.size());
    std::vector<char> labelled(tpl.vertices.size(), 0);
    const auto set = [&](int vertex, const Label &label) {
        if (vertex >= 0 && size_t(vertex) < labels.size()) {
            labels[size_t(vertex)] = label;
            labelled[size_t(vertex)] = 1;
        }
    };
    for (size_t v = 0; v < corner_new.size(); ++v)
        set(corner_new[v], sc.vertex_label[v]);
    for (size_t e = 0; e < edge_vertex.size(); ++e) {
        if (edge_vertex[e] < 0)
            continue;
        const auto it = sc.boundary.find({std::min(sc.cx.edges[e].a, sc.cx.edges[e].b),
                                          std::max(sc.cx.edges[e].a, sc.cx.edges[e].b)});
        if (it == sc.boundary.end())
            return fail("refined template: a boundary vertex has no position");
        set(edge_vertex[e], it->second.second);
    }
    for (size_t f = 0; f < face_vertex.size(); ++f)
        set(face_vertex[f], sc.face_dual[f]);
    for (char done : labelled)
        if (!done)
            return fail("refined template: a vertex has no position");
    if (!finish(base, labels, depth, tpl, why))
        return fail(why);
    return tpl;
}

bool adoptTemplateGeometry(MedialTemplate &tpl, const MedialTemplate &source,
                           std::string *error) {
    const auto fail = [&](const std::string &why) {
        if (error)
            *error = why;
        return false;
    };
    const size_t nv = tpl.vertices.size(), nf = tpl.faces.size();
    if (source.vertices.size() != nv || source.faces.size() != nf ||
        source.edges.size() != tpl.edges.size())
        return fail("the templates differ in size");
    const size_t none = std::numeric_limits<size_t>::max();
    using Key = std::pair<size_t, size_t>;
    const auto key = [](size_t a, size_t b) { return Key(std::min(a, b), std::max(a, b)); };

    // Per template: its edges by end points, and the faces at every edge.
    struct Index {
        std::map<Key, size_t> edge;
        std::map<Key, std::vector<size_t>> faces;
    };
    const auto index = [&](const MedialTemplate &t, Index &out) {
        for (size_t e = 0; e < t.edges.size(); ++e) {
            if (t.edges[e].a >= nv || t.edges[e].b >= nv || t.edges[e].a == t.edges[e].b ||
                !out.edge.emplace(key(t.edges[e].a, t.edges[e].b), e).second)
                return false;
        }
        for (size_t f = 0; f < t.faces.size(); ++f) {
            const auto &vs = t.faces[f].verts;
            if (vs.size() < 3)
                return false;
            for (size_t k = 0; k < vs.size(); ++k) {
                if (vs[k] >= nv)
                    return false;
                auto &list = out.faces[key(vs[k], vs[(k + 1) % vs.size()])];
                if (list.size() == 2 || (!list.empty() && list.back() == f))
                    return false; // a third face, or one face twice at an edge
                list.push_back(f);
            }
        }
        return true;
    };
    Index ia, ib;
    if (!index(tpl, ia) || !index(source, ib))
        return fail("a template is not a valid complex");

    // The seed: a corner vertex (in one face, at the same place in both)
    // and its neighbour along the boundary edge of the same side.
    double extent = 0;
    for (const auto &v : tpl.vertices)
        extent = std::max(extent, (v.uv - tpl.vertices.front().uv).norm());
    const auto faceOf = [&](const MedialTemplate &t, size_t vertex, size_t &face, size_t &at) {
        size_t count = 0;
        for (size_t f = 0; f < t.faces.size(); ++f)
            for (size_t k = 0; k < t.faces[f].verts.size(); ++k)
                if (t.faces[f].verts[k] == vertex) {
                    face = f;
                    at = k;
                    ++count;
                }
        return count == 1;
    };
    // The position of the neighbour of faces[face].verts[at] whose edge
    // lies on `side` of the boundary; none if there is not exactly one.
    const auto boundaryNeighbour = [&](const MedialTemplate &t, const Index &ix, size_t face,
                                       size_t at, int side) {
        const auto &vs = t.faces[face].verts;
        const size_t n = vs.size();
        size_t found = none;
        for (size_t other : {(at + 1) % n, (at + n - 1) % n}) {
            const auto it = ix.edge.find(key(vs[at], vs[other]));
            if (it == ix.edge.end() || t.edges[it->second].kind != EKind::Boundary ||
                t.edges[it->second].boundary_side != side)
                continue;
            if (found != none)
                return none;
            found = other;
        }
        return found;
    };

    std::vector<size_t> map(nv, none), inverse(nv, none), face_map(nf, none),
        face_taken(nf, none);
    std::queue<size_t> queue;
    // Matches face `fa` of tpl to face `fb` of source, with verts[a0] and
    // its neighbour verts[a1] going to verts[b0] and verts[b1].
    const auto assign = [&](size_t fa, size_t a0, size_t a1, size_t fb, size_t b0, size_t b1) {
        const auto &va = tpl.faces[fa].verts;
        const auto &vb = source.faces[fb].verts;
        const size_t n = va.size();
        if (vb.size() != n)
            return false;
        const bool forward_a = a1 == (a0 + 1) % n, forward_b = b1 == (b0 + 1) % n;
        std::vector<std::pair<size_t, size_t>> pairs;
        for (size_t k = 0; k < n; ++k)
            pairs.push_back({va[forward_a ? (a0 + k) % n : (a0 + n - k) % n],
                             vb[forward_b ? (b0 + k) % n : (b0 + n - k) % n]});
        if (face_map[fa] != none || face_taken[fb] != none) {
            // Seen before: it must be the same match.
            if (face_map[fa] != fb || face_taken[fb] != fa)
                return false;
            for (const auto &p : pairs)
                if (map[p.first] != p.second)
                    return false;
            return true;
        }
        for (const auto &p : pairs) {
            if (map[p.first] == none && inverse[p.second] == none)
                continue;
            if (map[p.first] != p.second || inverse[p.second] != p.first)
                return false;
        }
        for (const auto &p : pairs) {
            map[p.first] = p.second;
            inverse[p.second] = p.first;
        }
        face_map[fa] = fb;
        face_taken[fb] = fa;
        queue.push(fa);
        return true;
    };

    bool seeded = false;
    for (size_t ca = 0; ca < nv && !seeded; ++ca) {
        if (tpl.vertices[ca].kind != VKind::Corner)
            continue;
        size_t cb = none;
        for (size_t v = 0; v < nv; ++v)
            if (source.vertices[v].kind == VKind::Corner &&
                (source.vertices[v].uv - tpl.vertices[ca].uv).norm() <= 1e-9 * extent) {
                if (cb != none)
                    return fail("two corner vertices coincide");
                cb = v;
            }
        size_t fa = 0, ka = 0, fb = 0, kb = 0;
        if (cb == none || !faceOf(tpl, ca, fa, ka) || !faceOf(source, cb, fb, kb))
            continue;
        const auto &va = tpl.faces[fa].verts;
        const auto it = ia.edge.find(key(va[ka], va[(ka + 1) % va.size()]));
        if (it == ia.edge.end() || tpl.edges[it->second].kind != EKind::Boundary)
            continue;
        const int side = tpl.edges[it->second].boundary_side;
        const size_t na = boundaryNeighbour(tpl, ia, fa, ka, side);
        const size_t nb = boundaryNeighbour(source, ib, fb, kb, side);
        if (na == none || nb == none)
            continue;
        if (!assign(fa, ka, na, fb, kb, nb))
            return fail("the templates differ at a corner");
        seeded = true;
    }
    if (!seeded)
        return fail("the templates have no corner vertex in common");

    // From face to face across the shared edges.
    while (!queue.empty()) {
        const size_t fa = queue.front();
        queue.pop();
        const auto &va = tpl.faces[fa].verts;
        for (size_t k = 0; k < va.size(); ++k) {
            const size_t u = va[k], v = va[(k + 1) % va.size()];
            const auto &at_a = ia.faces.at(key(u, v));
            const auto found = ib.faces.find(key(map[u], map[v]));
            if (found == ib.faces.end() || found->second.size() != at_a.size())
                return fail("the templates differ in structure");
            if (at_a.size() < 2)
                continue;
            const size_t ga = at_a[0] == fa ? at_a[1] : at_a[0];
            const size_t fb = face_map[fa];
            const size_t gb = found->second[0] == fb ? found->second[1] : found->second[0];
            // Where the edge is in the two neighbouring faces.
            const auto locate = [&](const std::vector<size_t> &vs, size_t p, size_t q,
                                    size_t &ip, size_t &iq) {
                const size_t n = vs.size();
                for (size_t m = 0; m < n; ++m) {
                    if (vs[m] != p)
                        continue;
                    if (vs[(m + 1) % n] == q) {
                        ip = m;
                        iq = (m + 1) % n;
                        return true;
                    }
                    if (vs[(m + n - 1) % n] == q) {
                        ip = m;
                        iq = (m + n - 1) % n;
                        return true;
                    }
                }
                return false;
            };
            size_t a0 = 0, a1 = 0, b0 = 0, b1 = 0;
            if (!locate(tpl.faces[ga].verts, u, v, a0, a1) ||
                !locate(source.faces[gb].verts, map[u], map[v], b0, b1) ||
                !assign(ga, a0, a1, gb, b0, b1))
                return fail("the templates differ in structure");
        }
    }
    for (size_t v = 0; v < nv; ++v)
        if (map[v] == none)
            return fail("the templates differ in structure (a vertex has no counterpart)");
    for (size_t f = 0; f < nf; ++f)
        if (face_map[f] == none)
            return fail("the templates differ in structure (a face has no counterpart)");
    // Every edge has its counterpart, of the same kind and side.
    std::vector<size_t> edge_map(tpl.edges.size(), none);
    for (size_t e = 0; e < tpl.edges.size(); ++e) {
        const auto &edge = tpl.edges[e];
        const auto it = ib.edge.find(key(map[edge.a], map[edge.b]));
        if (it == ib.edge.end())
            return fail("the templates differ in structure (an edge has no counterpart)");
        const auto &other = source.edges[it->second];
        if (other.kind != edge.kind || other.boundary_side != edge.boundary_side)
            return fail("the templates differ in the kinds of their edges");
        edge_map[e] = it->second;
    }

    for (size_t v = 0; v < nv; ++v) {
        tpl.vertices[v].uv = source.vertices[map[v]].uv;
        tpl.vertices[v].world = source.vertices[map[v]].world;
    }
    for (size_t e = 0; e < tpl.edges.size(); ++e) {
        auto &edge = tpl.edges[e];
        const auto &other = source.edges[edge_map[e]];
        edge.polyline = other.polyline;
        edge.world = other.world;
        if (other.a != map[edge.a]) {
            std::reverse(edge.polyline.begin(), edge.polyline.end());
            std::reverse(edge.world.begin(), edge.world.end());
        }
    }
    return true;
}

} // namespace libcdgbs
