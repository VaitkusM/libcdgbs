// Regression test: the medial-axis quad templates (MedialTemplate.hpp).
//
// The test domains are planar polygons with straight cubic Bezier sides,
// run through SurfGBS up to the local parameters; SurfGBS::template_domain
// then gives the input of the template code.
//
// Checked: the exact dominance cells on one triangle; that every template
// is a valid cell complex of a disc with the domain corners among its
// vertices; the known structures of the regular polygons (the square is
// the Bezier control net topology at every depth); the dual refinement;
// the per-side discrete distances; manual edits; an irregular pentagon
// with both metrics; the rejected inputs; the lift onto the surface; and
// domains with holes at depth 2 (closed ribbons in both directions, C1
// Bezier loops, holes with corners, two holes), including the rules that
// keep the cycle around a hole simple and around the hole, and what is
// refused there (higher depths by dual refinement, the Euclidean variant);
// and the lattice refinement of both template types at depths 3 to 6, with
// and without holes (structure against the dual refinement, columns along
// the sides, side-edges, positions inside the domain, the Bezier control
// net on the square); and the rows and columns of the templates with the
// blending functions of both types (partition of unity and vanishing on the
// boundary, the tensor-product Bezier patch on the square, knot vectors,
// the reparameterization of h); and the control points and the patch
// (exact exterior for Bezier data, a bicubic surface reproduced through the
// guide fit, affine reproduction of the smoothing, depth elevation, a patch
// with a periodic hole); and the Hybrid GBS patch (the GBS exterior with
// the template's interior: exact interpolation of the ribbons), also through
// the single call of TemplatePatch.hpp.

#include "libcdgbs/MedialTemplate.hpp"
#include "libcdgbs/SurfGBS.hpp"
#include "libcdgbs/TemplatePatch.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace {

using libcdgbs::MedialTemplate;
using libcdgbs::MedialTemplateOptions;
using libcdgbs::SurfGBS;
using libcdgbs::TemplateDomain;

const double kPi = 3.14159265358979323846;
int failures = 0;

void check(bool ok, const std::string& what) {
    if (!ok) {
        ++failures;
        std::cerr << "FAILED: " << what << std::endl;
    }
}

void checkBelow(double value, double bound, const std::string& what) {
    if (!(value <= bound)) {
        ++failures;
        std::cerr << "FAILED: " << what << ": " << value << " > " << bound << std::endl;
    }
}

// A straight cubic ribbon from (x0, y0) to (x1, y1) in the plane z = 0, the
// cross derivative pointing to the left of the direction of travel.
SurfGBS::Ribbon straightRibbon(double x0, double y0, double x1, double y1) {
    const double dx = x1 - x0, dy = y1 - y0;
    const double len = std::sqrt(dx * dx + dy * dy);
    const double nx = -dy / len, ny = dx / len;
    Geometry::PointVector cpts;
    for (size_t c = 0; c < 4; ++c) {
        const double u = double(c) / 3.0;
        cpts.push_back({x0 + u * dx, y0 + u * dy, 0.0});
        cpts.push_back({x0 + u * dx + 0.3 * nx, y0 + u * dy + 0.3 * ny, 0.0});
    }
    const Geometry::DoubleVector knots_u{0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0};
    const Geometry::DoubleVector knots_v{0.0, 0.0, 1.0, 1.0};
    return SurfGBS::Ribbon(3, 1, knots_u, knots_v, cpts);
}

// The closed polygon through the given points (counter-clockwise).
std::vector<SurfGBS::Ribbon> polygonLoop(const std::vector<std::array<double, 2>>& pts) {
    std::vector<SurfGBS::Ribbon> loop;
    for (size_t i = 0; i < pts.size(); ++i) {
        const auto& a = pts[i];
        const auto& b = pts[(i + 1) % pts.size()];
        loop.push_back(straightRibbon(a[0], a[1], b[0], b[1]));
    }
    return loop;
}

std::vector<std::array<double, 2>> regularPolygon(size_t n, double radius) {
    std::vector<std::array<double, 2>> pts;
    for (size_t i = 0; i < n; ++i) {
        const double a = 2.0 * kPi * double(i) / double(n);
        pts.push_back({radius * std::cos(a), radius * std::sin(a)});
    }
    return pts;
}

// Loads the loops and computes the domain and the local parameters.
bool prepare(SurfGBS& surf, const std::vector<std::vector<SurfGBS::Ribbon>>& loops,
             double target_length) {
    SurfGBS::InputParams params;
    params.target_length = target_length;
    return surf.load_ribbons(loops, params) && surf.compute_domain_boundary() &&
           surf.compute_domain_mesh() && surf.compute_local_parameters();
}

bool polygonDomain(const std::vector<std::array<double, 2>>& pts, double target_length,
                   TemplateDomain& domain) {
    SurfGBS surf;
    return prepare(surf, {polygonLoop(pts)}, target_length) && surf.template_domain(domain);
}

// Number of faces with each vertex count.
std::map<size_t, int> ngonCounts(const MedialTemplate& tpl) {
    std::map<size_t, int> ngons;
    for (const auto& f : tpl.faces) {
        ++ngons[f.verts.size()];
    }
    return ngons;
}

// The template is a cell complex of the domain: every edge of the edge list
// is a face side used once (boundary) or twice (interior), every face side
// is in the edge list, V - E + F = 1 - holes, and the domain corners are
// vertices.
void checkComplex(const MedialTemplate& tpl, const std::string& label,
                  size_t expected_corners = size_t(-1)) {
    check(!tpl.faces.empty(), label + ": has faces");
    std::map<std::pair<size_t, size_t>, int> use;
    bool faces_ok = true;
    for (const auto& face : tpl.faces) {
        faces_ok = faces_ok && face.verts.size() >= 3;
        for (size_t k = 0; k < face.verts.size(); ++k) {
            const size_t a = face.verts[k], b = face.verts[(k + 1) % face.verts.size()];
            faces_ok = faces_ok && a < tpl.vertices.size() && b < tpl.vertices.size();
            ++use[{std::min(a, b), std::max(a, b)}];
        }
    }
    check(faces_ok, label + ": faces are valid vertex loops");
    bool edges_ok = true;
    size_t boundary = 0;
    for (const auto& edge : tpl.edges) {
        const auto it = use.find({std::min(edge.a, edge.b), std::max(edge.a, edge.b)});
        edges_ok = edges_ok && it != use.end() && (it->second == 1 || it->second == 2);
        if (it != use.end() && it->second == 1) {
            ++boundary;
            edges_ok = edges_ok && edge.kind == MedialTemplate::Edge::Kind::Boundary &&
                       edge.boundary_side >= 0;
        }
    }
    check(edges_ok, label + ": every edge is a face side, used once or twice");
    check(use.size() == tpl.edges.size(), label + ": every face side is an edge");
    check(long(tpl.vertices.size()) - long(tpl.edges.size()) + long(tpl.faces.size()) ==
              1 - long(tpl.holes),
          label + ": Euler characteristic");
    // Depth d has at least d boundary edges per side (more where several
    // skeleton edges send feet to the side).
    if (tpl.holes == 0) {
        check(boundary >= size_t(tpl.depth) * tpl.sides, label + ": boundary edge count");
    }
    size_t corners = 0;
    for (const auto& v : tpl.vertices) {
        corners += v.kind == MedialTemplate::Vertex::Kind::Corner ? 1 : 0;
    }
    check(corners == (expected_corners == size_t(-1) ? tpl.sides : expected_corners),
          label + ": one corner vertex per cornered side");
}

// A field can own an interior cell of a triangle without being the minimum
// at any vertex.
void testTriangleCells() {
    const std::array<Geometry::Point2D, 3> tri = {
        Geometry::Point2D(0, 0), Geometry::Point2D(1, 0), Geometry::Point2D(0.5, 1)};
    const std::vector<std::array<double, 3>> values = {
        {0.0, 1.2, 1.2}, {1.2, 0.0, 1.2}, {1.2, 1.2, 0.0}, {0.6, 0.6, 0.6}};
    const auto cells = libcdgbs::medialCellsOnTriangle(tri, values);
    std::vector<double> area(4, 0.0);
    for (const auto& cell : cells) {
        const auto& poly = cell.second;
        double a = 0.0;
        for (size_t k = 0; k < poly.size(); ++k) {
            const auto& p = poly[k];
            const auto& q = poly[(k + 1) % poly.size()];
            a += (p[0] * q[1] - q[0] * p[1]) / 2.0;
        }
        if (cell.first < 4) {
            area[cell.first] += std::abs(a);
        }
    }
    check(area[0] > 0 && area[1] > 0 && area[2] > 0, "triangle cells: the three vertex cells");
    // The constant field wins where the others exceed 0.6: the middle
    // quarter of the triangle (area 0.5).
    check(std::abs(area[3] - 0.125) < 1e-12, "triangle cells: the interior cell");
    check(std::abs(area[0] + area[1] + area[2] + area[3] - 0.5) < 1e-12,
          "triangle cells: the cells partition the triangle");
}

// Regular polygons: one n-valent centre, n corner quads at depth 2; the
// square is the Bezier control net topology at every depth.
void testRegularPolygons() {
    for (size_t n : {size_t(3), size_t(4), size_t(5), size_t(6)}) {
        TemplateDomain domain;
        const std::string name = std::to_string(n) + "-gon";
        if (!polygonDomain(regularPolygon(n, 10.0), 0.8, domain)) {
            check(false, name + ": domain");
            continue;
        }
        check(domain.sides() == n && domain.boundary.size() == n, name + ": side count");
        for (int depth = 2; depth <= 5; ++depth) {
            const std::string label = name + " depth " + std::to_string(depth);
            MedialTemplateOptions options;
            options.depth = depth;
            std::string error;
            const auto tpl = libcdgbs::buildMedialTemplate(domain, options, &error);
            if (!tpl) {
                check(false, label + ": " + error);
                continue;
            }
            check(tpl->depth == depth && tpl->sides == n, label + ": depth and sides");
            checkComplex(*tpl, label);
            // floor(d/2) * ceil(d/2) quads per corner sector, and at odd
            // depths the centre vertex has become an n-gon face.
            const size_t d = size_t(depth);
            const size_t sector = (d / 2) * ((d + 1) / 2);
            auto ngons = ngonCounts(*tpl);
            if (n == 4) {
                check(tpl->faces.size() == d * d && tpl->vertices.size() == (d + 1) * (d + 1) &&
                          ngons.size() == 1 && ngons.count(4) == 1,
                      label + ": Bezier control net topology");
            }
            else {
                check(ngons[4] == int(n * sector), label + ": quad count");
                check(ngons[n] == (d % 2 == 1 ? 1 : 0), label + ": centre face at odd depths");
                check(tpl->faces.size() == n * sector + d % 2, label + ": face count");
                size_t boundary_edges = 0;
                for (const auto& e : tpl->edges) {
                    boundary_edges += e.kind == MedialTemplate::Edge::Kind::Boundary ? 1 : 0;
                }
                check(boundary_edges == n * d, label + ": d boundary edges per side");
            }

            // One dual refinement step from the depth below gives the same
            // structure.
            if (depth > 2) {
                MedialTemplateOptions below = options;
                below.depth = depth - 1;
                const auto base = libcdgbs::buildMedialTemplate(domain, below, &error);
                if (!base) {
                    check(false, label + ": depth below: " + error);
                    continue;
                }
                const MedialTemplate up = libcdgbs::elevateTemplate(*base);
                bool same = up.depth == depth && up.vertices.size() == tpl->vertices.size() &&
                            up.edges.size() == tpl->edges.size() &&
                            up.faces.size() == tpl->faces.size();
                for (size_t f = 0; same && f < up.faces.size(); ++f) {
                    same = up.faces[f].verts == tpl->faces[f].verts;
                }
                for (size_t v = 0; same && v < up.vertices.size(); ++v) {
                    same = (up.vertices[v].uv - tpl->vertices[v].uv).norm() < 1e-12;
                }
                check(same, label + ": elevateTemplate of the depth below");
            }

            // Without a surface mesh the lifted positions are the domain
            // positions (up to the clamping of boundary vertices that lie
            // marginally outside the tessellation, about 1e-7 here).
            double lift_error = 0.0;
            for (const auto& v : tpl->vertices) {
                lift_error = std::max(lift_error, std::abs(v.world[0] - v.uv[0]) +
                                                      std::abs(v.world[1] - v.uv[1]) +
                                                      std::abs(v.world[2]));
            }
            check(lift_error < 1e-5, label + ": lifted positions");
        }
    }
}

// The discrete distances of the square at depth 3 are the row indices of
// the cubic Bezier net: per side 4 vertices each at distance 0, 1 and 2
// (the half up to and including the far side of the centre face), and the
// row beyond it is out of the side's reach.
// Bisectors that run along the edges of the mesh. A mesh with the symmetry
// of its domain has them: the two triangles of such an edge are each one
// whole cell, and no cut inside a triangle shows the bisector. The domains
// are built by hand, a rectangle of unit squares whose diagonals are the
// bisectors of its corners, with Euclidean distances: every tie is exact.
// `nudge` moves the vertices by that much, alternately up and down: the
// bisectors are then within rounding of the edges, on either side of them.
void testBisectorsAlongEdges() {
    struct Case {
        const char* name;
        size_t nx, ny;
        double nudge;
        size_t branches, edges;
    };
    for (const Case& c : {Case{"square on its diagonals", 4, 4, 0.0, 1, 4},
                          Case{"square within rounding of its diagonals", 4, 4, 3e-11, 1, 4},
                          Case{"rectangle on its bisectors", 8, 4, 0.0, 2, 5},
                          Case{"rectangle within rounding of its bisectors", 8, 4, 3e-11, 2, 5}}) {
        const std::string name = std::string("along edges, ") + c.name;
        const double w = double(c.nx), h = double(c.ny);
        TemplateDomain domain;
        const auto vertex = [&](size_t i, size_t j) { return j * (c.nx + 1) + i; };
        for (size_t j = 0; j <= c.ny; ++j)
            for (size_t i = 0; i <= c.nx; ++i) {
                const bool inside = i > 0 && i < c.nx && j > 0 && j < c.ny;
                const double dy = inside ? ((i + j) % 2 ? c.nudge : -c.nudge) : 0.0;
                domain.points.push_back({double(i), double(j) + dy});
                domain.world.push_back({double(i), double(j) + dy, 0.0});
            }
        // The diagonal of a square: "/" where i + j is even, "\" where odd.
        for (size_t j = 0; j < c.ny; ++j)
            for (size_t i = 0; i < c.nx; ++i) {
                const size_t a = vertex(i, j), b = vertex(i + 1, j), d = vertex(i, j + 1),
                             e = vertex(i + 1, j + 1);
                if ((i + j) % 2 == 0) {
                    domain.tris.push_back({a, b, e});
                    domain.tris.push_back({a, e, d});
                } else {
                    domain.tris.push_back({a, b, d});
                    domain.tris.push_back({b, e, d});
                }
            }
        // Sides: bottom, right, top, left; side i ends at the corner it
        // shares with side i + 1.
        domain.boundary = {{{0, 0}, {w, 0}}, {{w, 0}, {w, h}}, {{w, h}, {0, h}}, {{0, h}, {0, 0}}};
        domain.s.assign(4, std::vector<double>(domain.points.size(), 0.0));
        domain.h.assign(4, std::vector<double>(domain.points.size(), 0.0));
        for (size_t v = 0; v < domain.points.size(); ++v) {
            const double x = domain.points[v][0], y = domain.points[v][1];
            domain.s[0][v] = x / w, domain.h[0][v] = y;
            domain.s[1][v] = y / h, domain.h[1][v] = w - x;
            domain.s[2][v] = 1.0 - x / w, domain.h[2][v] = h - y;
            domain.s[3][v] = 1.0 - y / h, domain.h[3][v] = x;
        }
        std::string error;
        const auto tree = libcdgbs::extractMedialTree(domain, /*euclidean=*/true, &error);
        check(tree.has_value(), name + ": " + error);
        if (!tree)
            continue;
        size_t branches = 0, corners = 0, spurs = 0;
        for (const auto& v : tree->vertices) {
            branches += v.is_corner ? 0 : 1;
            corners += v.is_corner ? 1 : 0;
        }
        double length = 0;
        for (const auto& e : tree->edges) {
            spurs += e.spur ? 1 : 0;
            length += e.length;
        }
        check(branches == c.branches && corners == 4 && spurs == 4 &&
                  tree->edges.size() == c.edges,
              name + ": the branch points, the corners and the edges");
        // Four diagonals of the 2 x 2 corner squares, and what is between.
        checkBelow(std::abs(length - (4.0 * std::sqrt(2.0) * h / 2.0 + (w - h))), 1e-6,
                   name + ": the length of the bisectors");
    }
}

void testSideDistances() {
    TemplateDomain domain;
    if (!polygonDomain(regularPolygon(4, 10.0), 0.8, domain)) {
        check(false, "distances: domain");
        return;
    }
    for (int depth = 2; depth <= 5; ++depth) {
        const std::string label = "distances depth " + std::to_string(depth);
        MedialTemplateOptions options;
        options.depth = depth;
        std::string error;
        const auto tpl = libcdgbs::buildMedialTemplate(domain, options, &error);
        if (!tpl) {
            check(false, label + ": " + error);
            continue;
        }
        const auto dist = libcdgbs::templateSideDistances(*tpl);
        check(dist.size() == 4, label + ": one list per side");
        for (size_t i = 0; i < dist.size(); ++i) {
            std::map<int, int> count;
            for (int r : dist[i]) {
                ++count[r];
            }
            // Rows 0 .. depth - 1 are within reach (the last full row
            // before the opposite side), depth + 1 vertices each.
            bool ok = dist[i].size() == tpl->vertices.size();
            for (int r = 0; r < depth; ++r) {
                ok = ok && count[r] == depth + 1;
            }
            ok = ok && count[-1] == depth + 1 && count.size() == size_t(depth) + 1;
            check(ok, label + ": rows of side " + std::to_string(i));
        }
    }
}

// The Euclidean medial axis of a 2 : 1 rectangle has two branch vertices
// joined by one interior edge between the long sides (0 and 2): six quads.
// Subdividing that edge adds two side quads, collapsing it gives the
// structure of the square; an edit that matches no edge is skipped and
// reported.
void testEdits() {
    TemplateDomain domain;
    if (!polygonDomain({{0, 0}, {20, 0}, {20, 10}, {0, 10}}, 0.7, domain)) {
        check(false, "edits: domain");
        return;
    }
    MedialTemplateOptions options;
    options.euclidean = true;
    std::vector<std::string> messages;
    options.log = [&messages](const std::string& m) { messages.push_back(m); };
    std::string error;
    auto tpl = libcdgbs::buildMedialTemplate(domain, options, &error);
    check(tpl && tpl->faces.size() == 6, "edits: rectangle has six quads " + error);
    if (tpl) {
        checkComplex(*tpl, "edits: rectangle");
    }

    MedialTemplateOptions::Edit edit;
    edit.op = MedialTemplateOptions::Edit::Op::Subdivide;
    edit.sides = {0, 2};
    edit.index = 0;
    edit.t = 0.5;
    options.edits = {edit};
    tpl = libcdgbs::buildMedialTemplate(domain, options, &error);
    check(tpl && tpl->faces.size() == 8, "edits: subdivided edge " + error);
    if (tpl) {
        checkComplex(*tpl, "edits: subdivided");
    }
    check(messages.empty(), "edits: no message for a matching edit");

    options.edits[0].index = 7;
    tpl = libcdgbs::buildMedialTemplate(domain, options, &error);
    check(tpl && tpl->faces.size() == 6, "edits: unmatched edit is skipped " + error);
    check(messages.size() == 1, "edits: unmatched edit is reported");

    options.edits[0] = MedialTemplateOptions::Edit();
    options.edits[0].op = MedialTemplateOptions::Edit::Op::Collapse;
    options.edits[0].sides = {0, 2};
    tpl = libcdgbs::buildMedialTemplate(domain, options, &error);
    check(tpl && tpl->faces.size() == 4, "edits: collapsed edge " + error);
    if (tpl) {
        checkComplex(*tpl, "edits: collapsed");
    }

    // The parametric h is normalized per side, so the parametric template
    // of the rectangle is that of the square.
    MedialTemplateOptions parametric;
    tpl = libcdgbs::buildMedialTemplate(domain, parametric, &error);
    check(tpl && tpl->faces.size() == 4, "edits: parametric rectangle " + error);
}

// An irregular convex pentagon: valid complexes at every depth and with
// both metrics, 3n - 6 = 9 or fewer quads at depth 2 (fewer when short
// skeleton edges are collapsed by the simplification).
void testIrregular() {
    TemplateDomain domain;
    if (!polygonDomain({{0, 0}, {14, -1}, {19, 7}, {9, 14}, {-2, 8}}, 0.7, domain)) {
        check(false, "irregular: domain");
        return;
    }
    for (bool euclidean : {false, true}) {
        for (int depth = 2; depth <= 5; ++depth) {
            const std::string label = std::string("irregular pentagon ") +
                                      (euclidean ? "Euclidean" : "parametric") + " depth " +
                                      std::to_string(depth);
            MedialTemplateOptions options;
            options.depth = depth;
            options.euclidean = euclidean;
            std::string error;
            const auto tpl = libcdgbs::buildMedialTemplate(domain, options, &error);
            if (!tpl) {
                check(false, label + ": " + error);
                continue;
            }
            checkComplex(*tpl, label);
            if (depth == 2) {
                auto ngons = ngonCounts(*tpl);
                check(ngons.size() == 1 && ngons[4] >= 5 && ngons[4] <= 9,
                      label + ": quads only");
            }
        }
    }
}

// Non-uniform knots of a period with m spans.
Geometry::DoubleVector testKnots(size_t m) {
    Geometry::DoubleVector knots{3.0};
    for (size_t j = 0; j < m; ++j) {
        knots.push_back(knots.back() + 1.0 + 0.6 * std::sin(1.7 * double(j) + 0.4));
    }
    return knots;
}

// A closed cubic ribbon around (cx, cy): m control columns on a circle, the
// second row further out (into the domain).
SurfGBS::Ribbon circleRibbon(size_t m, double cx, double cy, double radius, bool clockwise) {
    Geometry::PointVector cpts;
    for (size_t j = 0; j < m; ++j) {
        const double a = (clockwise ? -1.0 : 1.0) * 2.0 * kPi * double(j) / double(m);
        const double c = std::cos(a), s = std::sin(a);
        cpts.push_back({cx + radius * c, cy + radius * s, 0.0});
        cpts.push_back({cx + (radius + 0.3) * c, cy + (radius + 0.3) * s, 0.0});
    }
    return SurfGBS::makePeriodicRibbon(3, testKnots(m), cpts, 2);
}

struct HoledDomain {
    SurfGBS surf;
    TemplateDomain domain;
    bool ok = false;
};

// Loads the loops (`closed`: per loop, one closed ribbon; `c1`: the inner
// loops of Bezier ribbons are C1 loops) and fills the template domain.
void holedDomain(HoledDomain& out, const std::vector<std::vector<SurfGBS::Ribbon>>& loops,
                 const std::vector<bool>& closed, bool c1 = false, double target_length = 0.35) {
    SurfGBS::InputParams params;
    params.target_length = target_length;
    params.merge_inner_c1 = c1;
    out.ok = out.surf.load_ribbons(loops, params, {}, nullptr, closed) &&
             out.surf.compute_domain_boundary() && out.surf.compute_domain_mesh() &&
             out.surf.compute_local_parameters() && out.surf.template_domain(out.domain);
}

double polylineLength(const std::vector<Geometry::Point2D>& poly) {
    double len = 0.0;
    for (size_t k = 0; k + 1 < poly.size(); ++k) {
        len += (poly[k + 1] - poly[k]).norm();
    }
    return len;
}

// The s of a side at a point of the domain, interpolated within the point's
// triangle; a periodic s is unwrapped there and returned mod 1.
double sideParameter(const TemplateDomain& domain, const libcdgbs::DomainLocator& locator,
                     size_t side, bool periodic, const Geometry::Point2D& p) {
    size_t tri = 0;
    double bary[3];
    if (!locator.locate(p, tri, bary)) {
        return -1.0;
    }
    const double s0 = domain.s[side][domain.tris[tri][0]];
    double value = 0.0;
    for (int k = 0; k < 3; ++k) {
        double sk = domain.s[side][domain.tris[tri][k]];
        if (periodic) {
            sk = s0 + (sk - s0) - std::round(sk - s0);
        }
        else {
            sk = std::min(1.0, std::max(0.0, sk));
        }
        value += bary[k] * sk;
    }
    return periodic ? value - std::floor(value) : value;
}

// No edge leaves the domain: every sample of every edge polyline is its own
// nearest point of the tessellation (up to a tenth of a mesh edge), and
// every polyline joins the positions of its two vertices.
void checkInside(const MedialTemplate& tpl, const TemplateDomain& domain,
                 const std::string& label) {
    const libcdgbs::DomainLocator locator(domain.points, domain.tris);
    double mesh_edge = 0.0, scale = 0.0;
    for (const auto& tri : domain.tris) {
        mesh_edge += (domain.points[tri[0]] - domain.points[tri[1]]).norm();
    }
    mesh_edge /= double(domain.tris.size());
    for (const auto& p : domain.points) {
        scale = std::max(scale, (p - domain.points[0]).norm());
    }
    double worst_outside = 0.0;
    bool ends = true;
    for (const auto& e : tpl.edges) {
        ends = ends && e.polyline.size() >= 2 &&
               (e.polyline.front() - tpl.vertices[e.a].uv).norm() < 1e-6 * scale &&
               (e.polyline.back() - tpl.vertices[e.b].uv).norm() < 1e-6 * scale;
        for (size_t k = 0; k + 1 < e.polyline.size(); ++k) {
            for (int m = 0; m <= 8; ++m) {
                const Geometry::Point2D p =
                    e.polyline[k] + (e.polyline[k + 1] - e.polyline[k]) * (double(m) / 8.0);
                size_t tri = 0;
                double b[3];
                if (!locator.locate(p, tri, b)) {
                    worst_outside = 1e30;
                    continue;
                }
                const Geometry::Point2D q = domain.points[domain.tris[tri][0]] * b[0] +
                                            domain.points[domain.tris[tri][1]] * b[1] +
                                            domain.points[domain.tris[tri][2]] * b[2];
                worst_outside = std::max(worst_outside, (q - p).norm());
            }
        }
    }
    check(ends, label + ": edge polylines join their vertices");
    checkBelow(worst_outside, 0.1 * mesh_edge, label + ": edges stay inside the domain");
}

// The geometry of a depth-2 template: quads, counter-clockwise; every edge
// polyline joins its two vertices; the boundary edges of a side add up to
// the side; and (parametric templates only) every foot lies at the s of its
// skeleton vertex, joined to it by a traced curve of constant s.
void checkGeometry(const MedialTemplate& tpl, const TemplateDomain& domain, bool euclidean,
                   const std::string& label) {
    const libcdgbs::DomainLocator locator(domain.points, domain.tris);
    double scale = 0.0;
    for (const auto& p : domain.points) {
        scale = std::max(scale, (p - domain.points[0]).norm());
    }
    bool quads = true, ccw = true;
    for (const auto& face : tpl.faces) {
        quads = quads && face.verts.size() == 4;
        double area = 0.0;
        for (size_t k = 0; k < face.verts.size(); ++k) {
            const auto& a = tpl.vertices[face.verts[k]].uv;
            const auto& b = tpl.vertices[face.verts[(k + 1) % face.verts.size()]].uv;
            area += a[0] * b[1] - b[0] * a[1];
        }
        ccw = ccw && area > 0.0;
    }
    check(quads, label + ": depth-2 faces are quads");
    check(ccw, label + ": faces are counter-clockwise");

    bool ends = true;
    std::vector<double> side_length(tpl.sides, 0.0);
    std::vector<int> side_of_vertex(tpl.vertices.size(), -1);
    for (const auto& e : tpl.edges) {
        ends = ends && e.polyline.size() >= 2 &&
               (e.polyline.front() - tpl.vertices[e.a].uv).norm() < 1e-6 * scale &&
               (e.polyline.back() - tpl.vertices[e.b].uv).norm() < 1e-6 * scale;
        if (e.kind == MedialTemplate::Edge::Kind::Boundary) {
            side_length[size_t(e.boundary_side)] += polylineLength(e.polyline);
            for (size_t v : {e.a, e.b}) {
                if (tpl.vertices[v].kind == MedialTemplate::Vertex::Kind::Foot) {
                    side_of_vertex[v] = e.boundary_side;
                }
            }
        }
    }
    check(ends, label + ": edge polylines join their vertices");

    checkInside(tpl, domain, label);
    for (size_t i = 0; i < tpl.sides; ++i) {
        const double expected = polylineLength(domain.boundary[i]);
        check(std::abs(side_length[i] - expected) < 0.02 * expected,
              label + ": boundary edges cover side " + std::to_string(i));
    }

    if (euclidean) {
        return;
    }
    double worst = 0.0, worst_along = 0.0;
    size_t feet = 0, traced = 0;
    for (const auto& e : tpl.edges) {
        if (e.kind != MedialTemplate::Edge::Kind::Foot || side_of_vertex[e.a] < 0) {
            continue;
        }
        const size_t side = size_t(side_of_vertex[e.a]);
        bool periodic = false;
        for (const auto& lp : domain.loops) {
            periodic = periodic || (lp.periodic && lp.first == side);
        }
        const double s_foot = sideParameter(domain, locator, side, periodic, tpl.vertices[e.a].uv);
        const double s_skel = sideParameter(domain, locator, side, periodic, tpl.vertices[e.b].uv);
        double diff = s_foot - s_skel;
        if (periodic) {
            diff -= std::round(diff);
        }
        worst = std::max(worst, std::abs(diff));
        ++feet;
        // The foot edge follows the curve of constant s in between.
        traced += e.polyline.size() > 2 ? 1 : 0;
        for (size_t k = 1; k + 1 < e.polyline.size(); ++k) {
            double along = sideParameter(domain, locator, side, periodic, e.polyline[k]) - s_skel;
            if (periodic) {
                along -= std::round(along);
            }
            worst_along = std::max(worst_along, std::abs(along));
        }
    }
    check(feet > 0, label + ": has feet");
    checkBelow(worst, 0.02, label + ": feet lie at the s of their skeleton vertices");
    checkBelow(worst_along, 0.02, label + ": foot edges follow constant s");
    // (A foot edge falls back to a straight segment when the tracing
    // fails; on these domains none does.)
    check(traced == feet, label + ": every foot edge is traced");
}

// Number of boundary edges of each side.
std::vector<int> boundaryCounts(const MedialTemplate& tpl) {
    std::vector<int> count(tpl.sides, 0);
    for (const auto& e : tpl.edges) {
        if (e.kind == MedialTemplate::Edge::Kind::Boundary) {
            ++count[size_t(e.boundary_side)];
        }
    }
    return count;
}

struct HoleCounts {
    bool ok = false;
    size_t vertices = 0, edges = 0, faces = 0;
};

// Builds the depth-2 template of a holed domain and checks it; returns its
// counts. Higher depths and the Euclidean variant are refused on holed
// domains.
HoleCounts checkHoledTemplates(const HoledDomain& hd, size_t corners, const std::string& name) {
    HoleCounts counts;
    const TemplateDomain& domain = hd.domain;
    std::vector<int> base_boundary;
    {
        MedialTemplateOptions refused;
        refused.depth = 3;
        std::string why;
        check(!libcdgbs::buildMedialTemplate(domain, refused, &why) &&
                  why.find("depths above 2") != std::string::npos,
              name + ": depth 3 by dual refinement is refused");
        refused.depth = 2;
        refused.euclidean = true;
        why.clear();
        check(!libcdgbs::buildMedialTemplate(domain, refused, &why) &&
                  why.find("Euclidean") != std::string::npos,
              name + ": the Euclidean variant is refused");
    }
    const bool euclidean = false;
    for (int depth = 2; depth <= 2; ++depth) {
        const std::string label = name + " depth " + std::to_string(depth);
        MedialTemplateOptions options;
        options.depth = depth;
        std::string error;
        const auto tpl = libcdgbs::buildMedialTemplate(domain, options, &error);
        if (!tpl) {
            check(false, label + ": " + error);
            return counts;
        }
        check(tpl->holes == domain.holes() && tpl->sides == domain.sides(),
              label + ": holes and sides");
        checkComplex(*tpl, label, corners);
        const auto boundary = boundaryCounts(*tpl);
        if (depth == 2) {
            checkGeometry(*tpl, domain, euclidean, label);
            counts.ok = true;
            counts.vertices = tpl->vertices.size();
            counts.edges = tpl->edges.size();
            counts.faces = tpl->faces.size();
            base_boundary = boundary;
            // One corner quad per corner, two side quads per interior
            // skeleton edge.
            size_t corner_quads = 0, skeleton_edges = 0;
            for (const auto& f : tpl->faces) {
                corner_quads += f.region.size() == 2 ? 1 : 0;
            }
            for (const auto& e : tpl->edges) {
                skeleton_edges += e.kind == MedialTemplate::Edge::Kind::Skeleton ? 1 : 0;
            }
            check(corner_quads == corners, label + ": one corner quad per corner");
            check(tpl->faces.size() == corners + 2 * skeleton_edges,
                  label + ": two side quads per skeleton edge");
        }
        // A periodic side has no corners: at least three boundary edges.
        for (const auto& lp : domain.loops) {
            if (lp.periodic) {
                check(boundary[lp.first] >= 3,
                      label + ": boundary edges of periodic side " + std::to_string(lp.first));
            }
        }
    }
    return counts;
}

// Domains with holes: closed (periodic) ribbons in both directions, C1
// loops of Bezier ribbons, holes with corners, several holes.
void testHoles() {
    const std::vector<std::array<double, 2>> square{{0, 0}, {10, 0}, {10, 10}, {0, 10}};
    const std::vector<std::array<double, 2>> rect{{0, 0}, {20, 0}, {20, 10}, {0, 10}};
    const std::vector<std::array<double, 2>> penta{{0, 0}, {14, -1}, {19, 7}, {9, 14}, {-2, 8}};

    // One closed ribbon, clockwise or counter-clockwise: the same structure.
    HoleCounts by_direction[2];
    for (int cw = 0; cw < 2; ++cw) {
        HoledDomain hd;
        holedDomain(hd, {polygonLoop(square), {circleRibbon(8, 5, 5, 2, cw == 1)}}, {false, true});
        const std::string name = std::string("round hole ") + (cw ? "cw" : "ccw");
        check(hd.ok, name + ": domain");
        if (!hd.ok) {
            continue;
        }
        check(hd.domain.loops.size() == 2 && hd.domain.loops[1].periodic &&
                  hd.domain.loops[1].first == 4 && hd.domain.loops[1].count == 1 &&
                  hd.domain.sides() == 5 && hd.domain.holes() == 1,
              name + ": loop table");
        check((hd.domain.boundary[4].front() - hd.domain.boundary[4].back()).norm() < 1e-12,
              name + ": closed boundary polyline");
        by_direction[cw] = checkHoledTemplates(hd, 4, name);
    }
    check(by_direction[0].ok && by_direction[1].ok &&
              by_direction[0].vertices == by_direction[1].vertices &&
              by_direction[0].edges == by_direction[1].edges &&
              by_direction[0].faces == by_direction[1].faces,
          "round hole: same structure for both directions");

    // Off-centre and near a side.
    {
        HoledDomain hd;
        holedDomain(hd, {polygonLoop(square), {circleRibbon(8, 3.5, 6, 1.5, true)}}, {false, true});
        check(hd.ok, "off-centre hole: domain");
        if (hd.ok) {
            checkHoledTemplates(hd, 4, "off-centre hole");
        }
    }
    {
        HoledDomain hd;
        holedDomain(hd, {polygonLoop(square), {circleRibbon(8, 5, 1.6, 0.8, true)}}, {false, true});
        check(hd.ok, "hole near a side: domain");
        if (hd.ok) {
            checkHoledTemplates(hd, 4, "hole near a side");
        }
    }

    // A rectangle and an irregular pentagon; two holes.
    {
        HoledDomain one, two, five;
        holedDomain(one, {polygonLoop(rect), {circleRibbon(8, 8, 5.5, 2, true)}}, {false, true});
        holedDomain(two, {polygonLoop(rect), {circleRibbon(8, 5, 5.2, 2, true)},
                          {circleRibbon(8, 14, 4.6, 2.2, false)}}, {false, true, true});
        holedDomain(five, {polygonLoop(penta), {circleRibbon(8, 8, 6, 2.5, true)}}, {false, true});
        check(one.ok && two.ok && five.ok, "rectangle and pentagon with holes: domains");
        if (one.ok) {
            checkHoledTemplates(one, 4, "rectangle, one hole");
        }
        if (two.ok) {
            check(two.domain.holes() == 2 && two.domain.sides() == 6, "two holes: loop table");
            checkHoledTemplates(two, 4, "rectangle, two holes");
        }
        if (five.ok) {
            checkHoledTemplates(five, 5, "pentagon, one hole");
        }
    }

    // A C1 loop of four cubic Bezier arcs is one periodic side as well.
    {
        std::vector<SurfGBS::Ribbon> arcs;
        const double k = 0.5522847498; // cubic circle-arc handle length
        const double cx = 5.0, cy = 4.8, r = 1.8;
        for (size_t q = 0; q < 4; ++q) {
            const double a0 = 0.5 * kPi * double(q), a1 = a0 + 0.5 * kPi;
            const double p0[2] = {std::cos(a0), std::sin(a0)}, p3[2] = {std::cos(a1), std::sin(a1)};
            const double unit[4][2] = {{p0[0], p0[1]},
                                       {p0[0] - k * p0[1], p0[1] + k * p0[0]},
                                       {p3[0] + k * p3[1], p3[1] - k * p3[0]},
                                       {p3[0], p3[1]}};
            Geometry::PointVector cpts;
            for (const auto& u : unit) {
                cpts.push_back({cx + r * u[0], cy + r * u[1], 0.0});
                cpts.push_back({cx + (r + 0.3) * u[0], cy + (r + 0.3) * u[1], 0.0});
            }
            arcs.emplace_back(3, 1, Geometry::DoubleVector{0, 0, 0, 0, 1, 1, 1, 1},
                              Geometry::DoubleVector{0, 0, 1, 1}, cpts);
        }
        HoledDomain hd;
        holedDomain(hd, {polygonLoop(square), arcs}, {false, false}, true);
        check(hd.ok, "Bezier loop: domain");
        if (hd.ok) {
            check(hd.domain.loops.size() == 2 && hd.domain.loops[1].periodic &&
                      hd.domain.sides() == 5,
                  "Bezier loop: one periodic side");
            checkHoledTemplates(hd, 4, "Bezier loop");
        }
    }

    // A hole with corners, its sides given clockwise or counter-clockwise.
    HoleCounts by_order[2];
    for (int cw = 0; cw < 2; ++cw) {
        const std::vector<std::array<double, 2>> hole =
            cw ? std::vector<std::array<double, 2>>{{4, 6}, {6, 6}, {6, 4}, {4, 4}}
               : std::vector<std::array<double, 2>>{{4, 4}, {6, 4}, {6, 6}, {4, 6}};
        HoledDomain hd;
        holedDomain(hd, {polygonLoop(square), polygonLoop(hole)}, {false, false});
        const std::string name = std::string("square hole ") + (cw ? "cw" : "ccw");
        check(hd.ok, name + ": domain");
        if (!hd.ok) {
            continue;
        }
        check(hd.domain.loops.size() == 2 && !hd.domain.loops[1].periodic &&
                  hd.domain.loops[1].count == 4 && hd.domain.sides() == 8,
              name + ": loop table");
        by_order[cw] = checkHoledTemplates(hd, 8, name);
    }
    check(by_order[0].ok && by_order[1].ok && by_order[0].vertices == by_order[1].vertices &&
              by_order[0].edges == by_order[1].edges && by_order[0].faces == by_order[1].faces,
          "square hole: same structure for both orders");
    {
        HoledDomain hd;
        holedDomain(hd, {polygonLoop(penta), polygonLoop({{6, 8}, {10, 8}, {10, 4}, {6, 4}})},
                    {false, false});
        check(hd.ok, "pentagon, square hole: domain");
        if (hd.ok) {
            checkHoledTemplates(hd, 9, "pentagon, square hole");
        }
    }

    // A hole between the long sides of a slender rectangle is enclosed by
    // two skeleton edges joining the same two branch vertices. They are
    // subdivided, since the template identifies an edge with its vertices.
    {
        HoledDomain hd;
        holedDomain(hd, {polygonLoop({{0, 0}, {30, 0}, {30, 8}, {0, 8}}),
                         {circleRibbon(8, 15, 4, 1.5, true)}}, {false, true});
        check(hd.ok, "slender rectangle: domain");
        if (hd.ok) {
            std::string error;
            const auto tree = libcdgbs::extractMedialTree(hd.domain, false, &error);
            check(tree.has_value(), "slender rectangle: " + error);
            if (tree) {
                // Two branch vertices {bottom, top, hole}, and one inserted
                // vertex on each of the two edges around the hole.
                size_t branch = 0, on_bottom = 0, on_top = 0;
                for (const auto& v : tree->vertices) {
                    branch += v.sides == std::vector<size_t>{0, 2, 4} ? 1 : 0;
                    on_bottom += v.sides == std::vector<size_t>{0, 4} ? 1 : 0;
                    on_top += v.sides == std::vector<size_t>{2, 4} ? 1 : 0;
                }
                check(branch == 2 && on_bottom == 1 && on_top == 1,
                      "slender rectangle: parallel edges subdivided");
                bool simple = true;
                for (size_t e = 0; e < tree->edges.size(); ++e) {
                    simple = simple && tree->edges[e].a != tree->edges[e].b;
                    for (size_t f = e + 1; f < tree->edges.size(); ++f) {
                        simple = simple &&
                                 !(std::min(tree->edges[e].a, tree->edges[e].b) ==
                                       std::min(tree->edges[f].a, tree->edges[f].b) &&
                                   std::max(tree->edges[e].a, tree->edges[e].b) ==
                                       std::max(tree->edges[f].a, tree->edges[f].b));
                    }
                }
                check(simple, "slender rectangle: simple graph");
            }
            checkHoledTemplates(hd, 4, "slender rectangle");

            // A manual collapse on the cycle keeps the template valid: the
            // edges at the collapsed one keep their traced shape around the
            // hole (straight chords would cut through it).
            MedialTemplateOptions options;
            options.auto_simplify = false;
            MedialTemplateOptions::Edit edit;
            edit.op = MedialTemplateOptions::Edit::Op::Collapse;
            edit.sides = {0, 4}; // a part of the cycle, between the hole and the bottom
            options.edits = {edit};
            const auto collapsed = libcdgbs::buildMedialTemplate(hd.domain, options, &error);
            check(collapsed.has_value(), "slender rectangle, collapsed: " + error);
            if (collapsed) {
                checkComplex(*collapsed, "slender rectangle, collapsed", 4);
                checkGeometry(*collapsed, hd.domain, false, "slender rectangle, collapsed");
            }
        }
    }
}

// Simplification on a structure with a cycle: an edge is not collapsed if
// that would leave a double edge.
void testCycleSimplification() {
    using libcdgbs::MedialTree;
    const auto cycle = [](size_t m) {
        MedialTree tree;
        for (size_t k = 0; k < m; ++k) {
            const double a = 2.0 * kPi * double(k) / double(m);
            MedialTree::Vertex v;
            v.uv = Geometry::Point2D(std::cos(a), std::sin(a));
            v.sides = {k, (k + 1) % m, m};
            tree.vertices.push_back(v);
        }
        for (size_t k = 0; k < m; ++k) {
            MedialTree::Edge e;
            e.a = k;
            e.b = (k + 1) % m;
            e.sides = {k, m};
            e.polyline = {tree.vertices[e.a].uv, tree.vertices[e.b].uv};
            e.length = (e.polyline[1] - e.polyline[0]).norm();
            e.width = 10.0; // every edge is far below the collapse threshold
            tree.edges.push_back(e);
        }
        return tree;
    };
    MedialTemplateOptions options;
    {
        MedialTree tree = cycle(3);
        libcdgbs::simplifyMedialTree(tree, options);
        check(tree.vertices.size() == 3 && tree.edges.size() == 3,
              "cycle simplification: a triangle is kept");
    }
    {
        MedialTree tree = cycle(6);
        libcdgbs::simplifyMedialTree(tree, options);
        check(tree.vertices.size() == 3 && tree.edges.size() == 3,
              "cycle simplification: a hexagon collapses to a triangle");
    }
    {
        // A manual collapse of a triangle edge is skipped and reported.
        MedialTree tree = cycle(3);
        std::vector<std::string> messages;
        options.auto_simplify = false;
        options.log = [&messages](const std::string& m) { messages.push_back(m); };
        MedialTemplateOptions::Edit edit;
        edit.op = MedialTemplateOptions::Edit::Op::Collapse;
        edit.sides = {0, 3};
        options.edits = {edit};
        libcdgbs::simplifyMedialTree(tree, options);
        check(tree.edges.size() == 3 && messages.size() == 1,
              "cycle simplification: manual collapse of a triangle edge is refused");
    }
    {
        // Without a cycle every short edge is collapsed, as before.
        MedialTree tree = cycle(4);
        tree.edges.pop_back(); // a path of three edges
        MedialTemplateOptions plain;
        libcdgbs::simplifyMedialTree(tree, plain);
        check(tree.edges.empty(), "cycle simplification: a path collapses to a point");
    }
}

// What identifies the structure of a template up to the numbering of its
// elements, as far as counts can: vertices, edges, faces, the faces by their
// number of sides, the boundary edges per side, the vertices by degree.
std::string signature(const MedialTemplate& t) {
    std::string s = std::to_string(t.vertices.size()) + " vertices, " +
                    std::to_string(t.edges.size()) + " edges, " +
                    std::to_string(t.faces.size()) + " faces:";
    for (const auto& c : ngonCounts(t)) {
        s += " " + std::to_string(c.second) + "x" + std::to_string(c.first);
    }
    s += "; boundary";
    for (int c : boundaryCounts(t)) {
        s += " " + std::to_string(c);
    }
    std::vector<int> degree(t.vertices.size(), 0);
    for (const auto& e : t.edges) {
        ++degree[e.a];
        ++degree[e.b];
    }
    std::map<int, int> by_degree;
    for (int d : degree) {
        ++by_degree[d];
    }
    s += "; degrees";
    for (const auto& c : by_degree) {
        s += " " + std::to_string(c.second) + "x" + std::to_string(c.first);
    }
    return s;
}

MedialTemplateOptions latticeOptions(int depth, bool bspline) {
    MedialTemplateOptions options;
    options.depth = depth;
    options.refinement = MedialTemplateOptions::Refinement::Lattice;
    options.type = bspline ? MedialTemplateOptions::Type::BSpline
                           : MedialTemplateOptions::Type::Bezier;
    return options;
}

// Faces counter-clockwise (by the polygon of their vertices) and the lifted
// positions set.
void checkOrientation(const MedialTemplate& tpl, const std::string& label) {
    bool ccw = true, lifted = true;
    for (const auto& face : tpl.faces) {
        double area = 0.0;
        for (size_t k = 0; k < face.verts.size(); ++k) {
            const auto& a = tpl.vertices[face.verts[k]].uv;
            const auto& b = tpl.vertices[face.verts[(k + 1) % face.verts.size()]].uv;
            area += a[0] * b[1] - b[0] * a[1];
        }
        ccw = ccw && area > 0.0;
    }
    for (const auto& e : tpl.edges) {
        lifted = lifted && e.world.size() == e.polyline.size();
    }
    check(ccw, label + ": faces are counter-clockwise");
    check(lifted, label + ": edges are lifted");
}

// Number of side-edges (foot edges between two side quads) ending on each
// side of a depth-2 template, and the positions of their feet.
void sideEdges(const MedialTemplate& base, std::vector<int>& count,
               std::vector<std::vector<Geometry::Point2D>>& feet) {
    count.assign(base.sides, 0);
    feet.assign(base.sides, {});
    for (const auto& e : base.edges) {
        if (e.kind != MedialTemplate::Edge::Kind::Foot) {
            continue;
        }
        size_t side_quads = 0, faces = 0;
        int side = -1;
        for (const auto& f : base.faces) {
            bool has_a = false, has_b = false;
            for (size_t v : f.verts) {
                has_a = has_a || v == e.a;
                has_b = has_b || v == e.b;
            }
            if (has_a && has_b) {
                ++faces;
                if (f.region.size() == 1) {
                    ++side_quads;
                    side = int(f.region[0]);
                }
            }
        }
        if (faces == 2 && side_quads == 2) {
            ++count[size_t(side)];
            feet[size_t(side)].push_back(base.vertices[e.a].uv);
        }
    }
}

// The lattice refinement: subdivision of the depth-2 quads with positions by
// arc length and Coons interpolation.
void testLattice() {
    struct Case {
        std::string name;
        TemplateDomain domain;
        size_t corners = 0;
        int max_depth = 6;
    };
    std::vector<Case> cases;
    const auto addPolygon = [&](const std::string& name,
                                const std::vector<std::array<double, 2>>& pts, int max_depth) {
        Case c;
        c.name = name;
        c.corners = pts.size();
        c.max_depth = max_depth;
        check(polygonDomain(pts, 0.6, c.domain), "lattice, " + name + ": domain");
        cases.push_back(c);
    };
    const auto addHoled = [&](const std::string& name,
                              const std::vector<std::vector<SurfGBS::Ribbon>>& loops,
                              const std::vector<bool>& closed, size_t corners, int max_depth) {
        HoledDomain hd;
        holedDomain(hd, loops, closed);
        check(hd.ok, "lattice, " + name + ": domain");
        Case c;
        c.name = name;
        c.domain = hd.domain;
        c.corners = corners;
        c.max_depth = max_depth;
        cases.push_back(c);
    };
    const std::vector<std::array<double, 2>> square{{0, 0}, {10, 0}, {10, 10}, {0, 10}};
    const std::vector<std::array<double, 2>> rect{{0, 0}, {20, 0}, {20, 10}, {0, 10}};
    const std::vector<std::array<double, 2>> penta{{0, 0}, {14, -1}, {19, 7}, {9, 14}, {-2, 8}};
    addPolygon("square", regularPolygon(4, 10.0), 6);
    addPolygon("triangle", regularPolygon(3, 10.0), 6);
    addPolygon("pentagon", regularPolygon(5, 10.0), 6);
    addPolygon("irregular pentagon", penta, 6);
    addPolygon("slender rectangle", {{0, 0}, {30, 0}, {30, 8}, {0, 8}}, 6);
    // An L: the corner quad at the reflex corner is a sliver whose Coons
    // patch folds next to the corner. From depth 5 on its innermost points
    // lie outside the domain (marginally at 5; depth 6 is refused).
    addPolygon("L", {{0, 0}, {20, 0}, {20, 8}, {8, 8}, {8, 20}, {0, 20}}, 4);
    addHoled("round hole", {polygonLoop(square), {circleRibbon(8, 5, 5, 2, true)}},
             {false, true}, 4, 6);
    addHoled("rectangle, hole", {polygonLoop(rect), {circleRibbon(8, 8, 5.5, 2, true)}},
             {false, true}, 4, 6);
    addHoled("two holes", {polygonLoop(rect), {circleRibbon(8, 5, 5.2, 2, true)},
                           {circleRibbon(8, 14, 4.6, 2.2, false)}},
             {false, true, true}, 4, 6);
    addHoled("pentagon, square hole",
             {polygonLoop(penta), polygonLoop({{6, 8}, {10, 8}, {10, 4}, {6, 4}})},
             {false, false}, 9, 4); // reflex corners, as for the L

    for (const Case& c : cases) {
        if (c.domain.points.empty()) {
            continue;
        }
        std::string error;
        const auto base = libcdgbs::buildMedialTemplate(c.domain, MedialTemplateOptions(), &error);
        if (!base) {
            check(false, "lattice, " + c.name + ": depth 2: " + error);
            continue;
        }
        std::vector<int> side_edges;
        std::vector<std::vector<Geometry::Point2D>> side_edge_feet;
        sideEdges(*base, side_edges, side_edge_feet);
        const auto base_boundary = boundaryCounts(*base);
        std::vector<char> periodic(c.domain.sides(), 0);
        for (const auto& lp : c.domain.loops) {
            periodic[lp.first] = lp.periodic ? 1 : 0;
        }

        // Medial-axis vertices with three feet, all of them side-edges (a
        // foot edge between two side quads): around such a vertex the
        // B-spline type has a triangle of the last vertices on the three
        // side-edges, where the Bezier type has a hexagon.
        size_t three_side_edges = 0;
        {
            using EdgeKind = MedialTemplate::Edge::Kind;
            std::map<std::pair<size_t, size_t>, int> side_quads, quads;
            for (const auto& face : base->faces) {
                for (size_t k = 0; k < face.verts.size(); ++k) {
                    const size_t p = face.verts[k], q = face.verts[(k + 1) % face.verts.size()];
                    const std::pair<size_t, size_t> key{std::min(p, q), std::max(p, q)};
                    ++quads[key];
                    side_quads[key] += face.region.size() == 2 ? 0 : 1;
                }
            }
            std::vector<int> feet(base->vertices.size(), 0), side_feet(base->vertices.size(), 0);
            for (const auto& edge : base->edges) {
                if (edge.kind != EdgeKind::Foot) {
                    continue;
                }
                const std::pair<size_t, size_t> key{std::min(edge.a, edge.b),
                                                    std::max(edge.a, edge.b)};
                const bool side_edge = quads[key] == 2 && side_quads[key] == 2;
                for (size_t v : {edge.a, edge.b}) {
                    ++feet[v];
                    side_feet[v] += side_edge ? 1 : 0;
                }
            }
            for (size_t v = 0; v < base->vertices.size(); ++v) {
                if (base->vertices[v].kind == MedialTemplate::Vertex::Kind::Skeleton &&
                    feet[v] == 3 && side_feet[v] == 3) {
                    ++three_side_edges;
                }
            }
        }

        for (int depth = 3; depth <= c.max_depth; ++depth) {
            const std::string label = "lattice, " + c.name + " depth " + std::to_string(depth);
            const bool odd = depth % 2 == 1;
            const auto bezier =
                libcdgbs::buildMedialTemplate(c.domain, latticeOptions(depth, false), &error);
            if (!bezier) {
                check(false, label + " Bezier: " + error);
                continue;
            }
            const auto bspline =
                libcdgbs::buildMedialTemplate(c.domain, latticeOptions(depth, true), &error);
            if (!bspline) {
                check(false, label + " B-spline: " + error);
                continue;
            }
            for (const auto* tpl : {&*bezier, &*bspline}) {
                const std::string which = label + (tpl == &*bezier ? " Bezier" : " B-spline");
                check(tpl->depth == depth && tpl->holes == c.domain.holes(), which + ": depth");
                checkComplex(*tpl, which, c.corners);
                checkInside(*tpl, c.domain, which);
                checkOrientation(*tpl, which);
            }

            // No triangle but the polygon around the medial-axis vertex of
            // a three-sided region, which both types have: the last vertex
            // on a side-edge is a corner of the polygon around its
            // medial-axis vertex (Fig. 5 of the paper). And no edge has a
            // corner where it passes from one MAT-quad into the next.
            const auto triangles = [](const MedialTemplate& t) {
                size_t n = 0;
                for (const auto& face : t.faces) {
                    n += face.verts.size() == 3 ? 1 : 0;
                }
                return n;
            };
            const auto sharpestBend = [](const MedialTemplate& t) {
                const double pi = 3.14159265358979323846;
                double worst = 0.0;
                for (const auto& edge : t.edges) {
                    if (edge.kind == MedialTemplate::Edge::Kind::Boundary) {
                        continue;
                    }
                    const auto& pl = edge.polyline;
                    for (size_t k = 1; k + 1 < pl.size(); ++k) {
                        const Geometry::Vector2D u = pl[k] - pl[k - 1], w = pl[k + 1] - pl[k];
                        if (u.norm() < 1e-9 || w.norm() < 1e-9) {
                            continue;
                        }
                        worst = std::max(worst, std::abs(std::atan2(u[0] * w[1] - u[1] * w[0],
                                                                    u[0] * w[0] + u[1] * w[1])) *
                                                    180.0 / pi);
                    }
                }
                return worst;
            };
            check(triangles(*bspline) == triangles(*bezier) + (odd ? three_side_edges : 0),
                  label + ": the side-edge columns of the B-spline type make no triangles (" +
                      std::to_string(triangles(*bspline)) + " against " +
                      std::to_string(triangles(*bezier)) + " and " +
                      std::to_string(three_side_edges) + ")");
            checkBelow(std::max(sharpestBend(*bezier), sharpestBend(*bspline)), 20.0,
                       label + ": no corner inside an edge (degrees)");

            // The Bezier type has the structure of the dual refinement
            // (which is available without holes).
            if (c.domain.holes() == 0) {
                MedialTemplateOptions dual;
                dual.depth = depth;
                const auto reference = libcdgbs::buildMedialTemplate(c.domain, dual, &error);
                check(reference && signature(*reference) == signature(*bezier),
                      label + ": Bezier type has the structure of the dual refinement");
            }
            // Both types coincide at even depths.
            if (!odd) {
                check(signature(*bezier) == signature(*bspline),
                      label + ": the types coincide at even depths");
            }

            // Columns along the sides. With m = depth / 2 a side has m edges
            // in each of its two corner quads. Between them: at even depths
            // one edge per side quad; at odd depths one column per side quad
            // (Bezier), or the side-edges and the two outer middle columns
            // (B-spline), which is one column more if there is a side-edge.
            // A periodic side has one edge per side quad at every depth.
            const auto bz = boundaryCounts(*bezier);
            const auto bs = boundaryCounts(*bspline);
            const int m = depth / 2;
            bool columns = true;
            for (size_t i = 0; i < c.domain.sides(); ++i) {
                if (periodic[i]) {
                    columns = columns && bz[i] == base_boundary[i] && bs[i] == base_boundary[i];
                    continue;
                }
                const int quads = base_boundary[i] - 2; // side quads along the side
                const int expected = 2 * m + quads + (odd ? 1 : 0);
                columns = columns && bz[i] == expected &&
                          bs[i] == expected + (odd && side_edges[i] > 0 ? 1 : 0);
            }
            check(columns, label + ": columns along the sides");

            // B-spline type: the feet of the side-edges are vertices at every
            // depth. Bezier type: at even depths only.
            const auto hasVertexAt = [](const MedialTemplate& t, const Geometry::Point2D& p) {
                for (const auto& v : t.vertices) {
                    if ((v.uv - p).norm() < 1e-9) {
                        return true;
                    }
                }
                return false;
            };
            bool kept = true, absent = true;
            size_t feet = 0;
            for (const auto& list : side_edge_feet) {
                for (const auto& p : list) {
                    ++feet;
                    kept = kept && hasVertexAt(*bspline, p);
                    absent = absent && !hasVertexAt(*bezier, p);
                }
            }
            check(kept, label + ": side-edges are columns of the B-spline type");
            if (odd && feet > 0) {
                check(absent, label + ": no side-edge columns in the Bezier type at odd depths");
            }
        }
    }

    // On the square the vertices are the points (i / d, j / d) of the square:
    // the control net of a Bezier patch of degree d.
    {
        TemplateDomain domain;
        check(polygonDomain(regularPolygon(4, 10.0), 0.6, domain), "lattice grid: domain");
        std::string error;
        for (int depth = 3; depth <= 6; ++depth) {
            const auto tpl =
                libcdgbs::buildMedialTemplate(domain, latticeOptions(depth, false), &error);
            if (!tpl) {
                check(false, "lattice grid depth " + std::to_string(depth) + ": " + error);
                continue;
            }
            // The corners in the order of the sides: side i ends at corner i.
            std::vector<Geometry::Point2D> corner;
            for (const auto& b : domain.boundary) {
                corner.push_back(b.back());
            }
            double worst = 0.0;
            for (int i = 0; i <= depth; ++i) {
                for (int j = 0; j <= depth; ++j) {
                    const double u = double(i) / depth, v = double(j) / depth;
                    const Geometry::Point2D p =
                        corner[3] * ((1 - u) * (1 - v)) + corner[0] * (u * (1 - v)) +
                        corner[1] * (u * v) + corner[2] * ((1 - u) * v);
                    double nearest = 1e30;
                    for (const auto& vert : tpl->vertices) {
                        nearest = std::min(nearest, (vert.uv - p).norm());
                    }
                    worst = std::max(worst, nearest);
                }
            }
            check(tpl->vertices.size() == size_t((depth + 1) * (depth + 1)),
                  "lattice grid depth " + std::to_string(depth) + ": vertex count");
            // Side length 14.1; the feet and the centre come from the
            // tessellation (mesh edge 0.6).
            checkBelow(worst, 0.05, "lattice grid depth " + std::to_string(depth) +
                                        ": vertices on the Bezier control net");
        }

        // The refinement function itself.
        const auto base = libcdgbs::buildMedialTemplate(domain, MedialTemplateOptions(), &error);
        if (base) {
            const auto same = libcdgbs::refineTemplateLattice(
                *base, 2, MedialTemplateOptions::Type::Bezier, &error);
            check(same && same->vertices.size() == base->vertices.size(),
                  "refineTemplateLattice: depth 2 is the template itself");
            check(!libcdgbs::refineTemplateLattice(*base, 1, MedialTemplateOptions::Type::Bezier,
                                                   &error),
                  "refineTemplateLattice: depth below 2");
            const MedialTemplate deeper = libcdgbs::elevateTemplate(*base);
            error.clear();
            check(!libcdgbs::refineTemplateLattice(deeper, 4, MedialTemplateOptions::Type::Bezier,
                                                   &error) &&
                      !error.empty(),
                  "refineTemplateLattice: input that is not of depth 2");
        }
        else {
            check(false, "refineTemplateLattice: depth 2: " + error);
        }
    }
}

// The columns of every side are in the order of increasing s at every depth
// and for both refinements, including sides with only three columns.
void testLayerOrder() {
    std::vector<std::pair<std::string, TemplateDomain>> cases;
    const auto addPolygon = [&](const std::string& name,
                                const std::vector<std::array<double, 2>>& pts) {
        TemplateDomain domain;
        check(polygonDomain(pts, 0.6, domain), "layer order, " + name + ": domain");
        cases.push_back({name, domain});
    };
    addPolygon("triangle", regularPolygon(3, 10.0));
    addPolygon("square", regularPolygon(4, 10.0));
    addPolygon("pentagon", regularPolygon(5, 10.0));
    addPolygon("irregular pentagon", {{0, 0}, {14, -1}, {19, 7}, {9, 14}, {-2, 8}});
    addPolygon("slender rectangle", {{0, 0}, {30, 0}, {30, 8}, {0, 8}});
    for (int cw = 0; cw < 2; ++cw) {
        HoledDomain hd;
        holedDomain(hd, {polygonLoop({{0, 0}, {10, 0}, {10, 10}, {0, 10}}),
                         {circleRibbon(8, 5, 5, 2, cw == 1)}}, {false, true});
        check(hd.ok, "layer order, hole: domain");
        cases.push_back({cw ? "hole cw" : "hole ccw", hd.domain});
    }
    for (const auto& c : cases) {
        const TemplateDomain& domain = c.second;
        if (domain.points.empty()) {
            continue;
        }
        const libcdgbs::DomainLocator locator(domain.points, domain.tris);
        std::vector<char> periodic(domain.sides(), 0);
        for (const auto& lp : domain.loops) {
            periodic[lp.first] = lp.periodic ? 1 : 0;
        }
        for (int depth = 2; depth <= 5; ++depth) {
            for (int kind = 0; kind < 3; ++kind) { // dual, lattice Bezier, lattice B-spline
                if (kind == 0 && domain.holes() > 0 && depth > 2) {
                    continue;
                }
                MedialTemplateOptions options = latticeOptions(depth, kind == 2);
                if (kind == 0) {
                    options.refinement = MedialTemplateOptions::Refinement::Dual;
                }
                const std::string label = "layer order, " + c.first + " depth " +
                                          std::to_string(depth) + " kind " + std::to_string(kind);
                std::string error;
                const auto tpl = libcdgbs::buildMedialTemplate(domain, options, &error);
                const auto layers =
                    tpl ? libcdgbs::templateLayers(*tpl, domain, &error) : std::nullopt;
                if (!layers) {
                    check(false, label + ": " + error);
                    continue;
                }
                bool increasing = true;
                for (size_t i = 0; i < domain.sides(); ++i) {
                    const auto& row = layers->rows[i][0];
                    std::vector<double> sv;
                    for (size_t v : row) {
                        sv.push_back(sideParameter(domain, locator, i, periodic[i] != 0,
                                                   tpl->vertices[v].uv));
                    }
                    for (size_t j = 0; j + 1 < sv.size(); ++j) {
                        increasing = increasing && sv[j] < sv[j + 1];
                    }
                    if (!periodic[i]) {
                        increasing = increasing && sv.front() < 1e-6 && sv.back() > 1.0 - 1e-6;
                    }
                }
                check(increasing, label + ": columns at increasing s");
            }
        }
    }
}

// The rows and columns of a template and the blending functions of its
// vertices.
void testBlends() {
    struct Case {
        std::string name;
        TemplateDomain domain;
        double mesh_edge = 0.6;
    };
    std::vector<Case> cases;
    const auto addPolygon = [&](const std::string& name,
                                const std::vector<std::array<double, 2>>& pts) {
        Case c;
        c.name = name;
        check(polygonDomain(pts, 0.6, c.domain), "blends, " + name + ": domain");
        cases.push_back(c);
    };
    const auto addHoled = [&](const std::string& name,
                              const std::vector<std::vector<SurfGBS::Ribbon>>& loops,
                              const std::vector<bool>& closed) {
        HoledDomain hd;
        holedDomain(hd, loops, closed);
        check(hd.ok, "blends, " + name + ": domain");
        cases.push_back({name, hd.domain, 0.35});
    };
    const std::vector<std::array<double, 2>> rect{{0, 0}, {20, 0}, {20, 10}, {0, 10}};
    addPolygon("square", regularPolygon(4, 10.0));
    addPolygon("pentagon", regularPolygon(5, 10.0));
    addPolygon("irregular pentagon", {{0, 0}, {14, -1}, {19, 7}, {9, 14}, {-2, 8}});
    addPolygon("slender rectangle", {{0, 0}, {30, 0}, {30, 8}, {0, 8}});
    addHoled("round hole", {polygonLoop({{0, 0}, {10, 0}, {10, 10}, {0, 10}}),
                            {circleRibbon(8, 5, 5, 2, true)}}, {false, true});
    addHoled("two holes", {polygonLoop(rect), {circleRibbon(8, 5, 5.2, 2, true)},
                           {circleRibbon(8, 14, 4.6, 2.2, false)}}, {false, true, true});

    double argmax_plain = 0.0, argmax_reparameterized = 0.0;
    size_t argmax_count = 0;
    for (const Case& c : cases) {
        if (c.domain.points.empty()) {
            continue;
        }
        const size_t n = c.domain.sides(), np = c.domain.points.size();
        std::vector<char> periodic(n, 0);
        std::vector<size_t> prev(n), next(n);
        for (size_t i = 0; i < n; ++i) {
            next[i] = (i + 1) % n;
            prev[i] = (i + n - 1) % n;
        }
        for (const auto& lp : c.domain.loops) {
            periodic[lp.first] = lp.periodic ? 1 : 0;
            for (size_t k = 0; k < lp.count; ++k) {
                next[lp.first + k] = lp.first + (k + 1) % lp.count;
                prev[lp.first + k] = lp.first + (k + lp.count - 1) % lp.count;
            }
        }
        for (int depth = 4; depth <= 6; ++depth) {
            for (int type = 0; type < 2; ++type) {
                const bool bspline = type == 1;
                if (!bspline && c.domain.holes() > 0) {
                    continue; // periodic sides need the B-spline type
                }
                const std::string label = "blends, " + c.name + " depth " +
                                          std::to_string(depth) +
                                          (bspline ? " B-spline" : " Bezier");
                std::string error;
                const auto tpl =
                    libcdgbs::buildMedialTemplate(c.domain, latticeOptions(depth, bspline), &error);
                if (!tpl) {
                    check(false, label + ": template: " + error);
                    continue;
                }
                const auto layers = libcdgbs::templateLayers(*tpl, c.domain, &error);
                if (!layers) {
                    check(false, label + ": layers: " + error);
                    continue;
                }

                // Rows and columns.
                const auto boundary = boundaryCounts(*tpl);
                bool grid = layers->rows.size() == n, ends = true;
                for (size_t i = 0; grid && i < n; ++i) {
                    const auto& rows = layers->rows[i];
                    grid = rows.size() == size_t(depth / 2 + 1);
                    const size_t cols = size_t(boundary[i]) + (periodic[i] ? 0 : 1);
                    for (const auto& row : rows) {
                        grid = grid && row.size() == cols;
                    }
                    if (!grid || periodic[i]) {
                        continue;
                    }
                    // The first and last columns are the boundary rows of the
                    // two adjacent sides, read from the common corner.
                    for (size_t k = 0; k < rows.size(); ++k) {
                        const auto& before = layers->rows[prev[i]][0];
                        const auto& after = layers->rows[next[i]][0];
                        ends = ends && rows[k].front() == before[before.size() - 1 - k] &&
                               rows[k].back() == after[k];
                    }
                }
                check(grid, label + ": rows and columns");
                check(ends, label + ": end columns lie on the adjacent sides");
                size_t interior = 0;
                for (int l : layers->layer) {
                    interior += l >= 2 ? 1 : 0;
                }
                if (c.name == "square") {
                    check(interior == size_t((depth - 3) * (depth - 3)),
                          label + ": interior vertices of the square");
                }
                check(interior > 0, label + ": has interior vertices");
                // The dual refinement has the same rows and columns.
                if (c.domain.holes() == 0 && !bspline) {
                    MedialTemplateOptions dual;
                    dual.depth = depth;
                    const auto reference = libcdgbs::buildMedialTemplate(c.domain, dual, &error);
                    const auto ref_layers =
                        reference ? libcdgbs::templateLayers(*reference, c.domain, &error)
                                  : std::nullopt;
                    bool same = ref_layers.has_value();
                    for (size_t i = 0; same && i < n; ++i) {
                        same = ref_layers->rows[i].size() == layers->rows[i].size() &&
                               ref_layers->rows[i][0].size() == layers->rows[i][0].size();
                    }
                    check(same, label + ": the dual refinement has the same rows and columns");
                }

                libcdgbs::TemplateBlendOptions options;
                options.type = latticeOptions(depth, bspline).type;
                const auto blends =
                    libcdgbs::templateBlendFunctions(*tpl, *layers, c.domain, options, &error);
                if (!blends) {
                    check(false, label + ": blends: " + error);
                    continue;
                }
                // Knots: clamped cubic with the columns' s inside, or one
                // knot per column of a periodic side.
                bool knots = true;
                for (size_t i = 0; i < n; ++i) {
                    const size_t cols = layers->rows[i][0].size();
                    const auto& u = blends->knots[i];
                    if (!bspline) {
                        knots = knots && u.empty();
                    }
                    else if (periodic[i]) {
                        knots = knots && u.size() == cols + 1 &&
                                std::abs(u.back() - u.front() - 1.0) < 1e-12;
                    }
                    else {
                        knots = knots && u.size() == cols + 4 && u[3] == 0.0 && u[cols] == 1.0;
                    }
                    for (size_t k = 0; knots && k + 1 < u.size(); ++k) {
                        knots = u[k] <= u[k + 1];
                    }
                }
                check(knots, label + ": knot vectors");
                // The basis along a side: a partition of unity; on a side
                // with corners the end columns interpolate.
                double basis_error = 0.0;
                for (size_t i = 0; i < n; ++i) {
                    const size_t cols = layers->rows[i][0].size();
                    for (double t : {0.0, 0.013, 0.37, 0.5, 0.92, 1.0}) {
                        const auto basis = libcdgbs::templateSideBasis(*blends, i, t);
                        double sum = 0.0;
                        for (double x : basis) {
                            sum += x;
                        }
                        basis_error = std::max(basis_error, std::abs(sum - 1.0) +
                                                               std::abs(double(basis.size()) -
                                                                        double(cols)));
                    }
                    if (!periodic[i]) {
                        basis_error = std::max(
                            basis_error,
                            std::abs(libcdgbs::templateSideBasis(*blends, i, 0.0).front() - 1.0) +
                                std::abs(libcdgbs::templateSideBasis(*blends, i, 1.0).back() - 1.0));
                    }
                }
                checkBelow(basis_error, 1e-12, label + ": basis along the sides");

                // Non-negative; the sums are those of the functions; on the
                // boundary the exterior functions sum to 1 and the interior
                // ones vanish; on a side only its own row 0 is nonzero (apart
                // from its two corners).
                double lowest = 0.0, sum_error = 0.0, on_boundary = 0.0, foreign = 0.0;
                double highest_sum = 0.0;
                std::vector<double> exterior(np, 0.0), inner(np, 0.0);
                for (size_t i = 0; i < n; ++i) {
                    for (size_t k = 0; k < 2; ++k) {
                        for (size_t j = 0; j < layers->rows[i][k].size(); ++j) {
                            const auto& f = blends->exterior[i][k][j];
                            for (size_t p = 0; p < np; ++p) {
                                lowest = std::min(lowest, f[p]);
                                exterior[p] += f[p];
                                for (size_t o = 0; o < n; ++o) {
                                    const bool corner = c.domain.h[prev[o]][p] < 1e-9 ||
                                                        c.domain.h[next[o]][p] < 1e-9;
                                    if (c.domain.h[o][p] < 1e-9 && (o != i || k == 1) &&
                                        (periodic[o] || !corner)) {
                                        foreign = std::max(foreign, f[p]);
                                    }
                                }
                            }
                        }
                    }
                }
                for (size_t v = 0; v < tpl->vertices.size(); ++v) {
                    check(blends->interior[v].empty() == (layers->layer[v] < 2),
                          label + ": interior functions belong to the interior vertices");
                    for (size_t p = 0; p < blends->interior[v].size(); ++p) {
                        lowest = std::min(lowest, blends->interior[v][p]);
                        inner[p] += blends->interior[v][p];
                    }
                }
                for (size_t p = 0; p < np; ++p) {
                    sum_error = std::max(sum_error, std::abs(exterior[p] - blends->exterior_sum[p]) +
                                                        std::abs(inner[p] - blends->interior_sum[p]));
                    highest_sum = std::max(highest_sum, exterior[p]);
                    bool boundary_vertex = false;
                    for (size_t i = 0; i < n; ++i) {
                        boundary_vertex = boundary_vertex || c.domain.h[i][p] < 1e-9;
                    }
                    if (boundary_vertex) {
                        on_boundary = std::max(on_boundary,
                                               std::abs(exterior[p] - 1.0) + std::abs(inner[p]));
                    }
                }
                checkBelow(-lowest, 1e-12, label + ": non-negative");
                checkBelow(sum_error, 1e-12, label + ": sums");
                checkBelow(on_boundary, 1e-9, label + ": partition of unity on the boundary");
                checkBelow(foreign, 1e-9, label + ": only a side's own row 0 on its boundary");
                if (!bspline) {
                    // With the piecewise weights of the Bezier type the
                    // exterior functions never exceed a partition of unity.
                    checkBelow(highest_sum, 1.0 + 1e-9, label + ": exterior sum at most 1");
                }

                // On the square the Bezier type is the tensor-product Bezier
                // patch of degree `depth`, whose control net (the lattice)
                // reproduces the identity map.
                if (c.name == "square" && !bspline) {
                    double worst = 0.0;
                    for (size_t p = 0; p < np; ++p) {
                        Geometry::Point2D outer(0, 0), middle(0, 0);
                        for (size_t i = 0; i < n; ++i) {
                            for (size_t k = 0; k < 2; ++k) {
                                for (size_t j = 0; j < layers->rows[i][k].size(); ++j) {
                                    outer += tpl->vertices[layers->rows[i][k][j]].uv *
                                             blends->exterior[i][k][j][p];
                                }
                            }
                        }
                        for (size_t v = 0; v < tpl->vertices.size(); ++v) {
                            if (!blends->interior[v].empty()) {
                                middle += tpl->vertices[v].uv * blends->interior[v][p];
                            }
                        }
                        if (blends->interior_sum[p] > 1e-12) {
                            outer += middle * ((1.0 - blends->exterior_sum[p]) /
                                               blends->interior_sum[p]);
                        }
                        worst = std::max(worst, (outer - c.domain.points[p]).norm());
                    }
                    // Side 14.1; the parameters and the lattice come from the
                    // tessellation (mesh edge 0.6).
                    checkBelow(worst, 0.02, label + ": tensor-product Bezier patch on the square");
                }

                // B-spline type: the maximum of an interior function lies
                // near its vertex, and the reparameterization of h brings it
                // nearer.
                if (bspline) {
                    libcdgbs::TemplateBlendOptions plain = options;
                    plain.reparameterize_h = false;
                    const auto unshifted =
                        libcdgbs::templateBlendFunctions(*tpl, *layers, c.domain, plain, &error);
                    check(unshifted.has_value(), label + ": blends without reparameterization");
                    double mean = 0.0;
                    size_t count = 0;
                    for (size_t v = 0; unshifted && v < tpl->vertices.size(); ++v) {
                        if (blends->interior[v].empty()) {
                            continue;
                        }
                        size_t best = 0, best_plain = 0;
                        for (size_t p = 0; p < np; ++p) {
                            if (blends->interior[v][p] > blends->interior[v][best]) {
                                best = p;
                            }
                            if (unshifted->interior[v][p] > unshifted->interior[v][best_plain]) {
                                best_plain = p;
                            }
                        }
                        const double d = (c.domain.points[best] - tpl->vertices[v].uv).norm();
                        mean += d;
                        argmax_reparameterized += d;
                        argmax_plain +=
                            (c.domain.points[best_plain] - tpl->vertices[v].uv).norm();
                        ++count;
                        ++argmax_count;
                    }
                    checkBelow(mean / double(std::max<size_t>(count, 1)), 2.0 * c.mesh_edge,
                               label + ": maxima near the vertices");
                }
            }
        }
    }
    check(argmax_count > 0 && argmax_reparameterized < 0.9 * argmax_plain,
          "blends: the reparameterization of h moves the maxima towards the vertices");

    // What is refused.
    {
        TemplateDomain domain;
        check(polygonDomain(regularPolygon(5, 10.0), 0.6, domain), "blends, refusals: domain");
        std::string error;
        const auto shallow = libcdgbs::buildMedialTemplate(domain, latticeOptions(3, false), &error);
        const auto shallow_layers =
            shallow ? libcdgbs::templateLayers(*shallow, domain, &error) : std::nullopt;
        check(shallow_layers.has_value(), "blends, refusals: layers at depth 3");
        if (shallow_layers) {
            error.clear();
            check(!libcdgbs::templateBlendFunctions(*shallow, *shallow_layers, domain,
                                                    libcdgbs::TemplateBlendOptions(), &error) &&
                      error.find("depth 4") != std::string::npos,
                  "blends, refusals: depth below 4");
        }
        const auto deep = libcdgbs::buildMedialTemplate(domain, latticeOptions(4, false), &error);
        if (deep && shallow_layers) {
            error.clear();
            check(!libcdgbs::templateBlendFunctions(*deep, *shallow_layers, domain,
                                                    libcdgbs::TemplateBlendOptions(), &error) &&
                      !error.empty(),
                  "blends, refusals: layers of another template");
        }
        HoledDomain hd;
        holedDomain(hd, {polygonLoop({{0, 0}, {10, 0}, {10, 10}, {0, 10}}),
                         {circleRibbon(8, 5, 5, 2, true)}}, {false, true});
        const auto holed =
            hd.ok ? libcdgbs::buildMedialTemplate(hd.domain, latticeOptions(4, true), &error)
                  : std::nullopt;
        const auto holed_layers =
            holed ? libcdgbs::templateLayers(*holed, hd.domain, &error) : std::nullopt;
        check(holed_layers.has_value(), "blends, refusals: holed layers");
        if (holed_layers) {
            error.clear();
            check(!libcdgbs::templateBlendFunctions(*holed, *holed_layers, hd.domain,
                                                    libcdgbs::TemplateBlendOptions(), &error) &&
                      error.find("B-spline") != std::string::npos,
                  "blends, refusals: periodic side with the Bezier type");
        }
    }
}

// The cross derivative of an evaluated patch against the boundary data, by
// one-sided differences: for the mesh vertices close to side i (and away
// from its corners), (S - C(s)) / h should be T(s) up to O(h). Returns the
// largest error relative to the size of T; `count` receives the number of
// vertices used.
double crossDerivativeError(const TemplateDomain& domain, const Geometry::PointVector& surface,
                            const libcdgbs::TemplateBoundary& boundary, size_t i,
                            bool periodic, size_t& count) {
    double worst = 0.0;
    count = 0;
    for (size_t p = 0; p < surface.size(); ++p) {
        const double h = domain.h[i][p], s = domain.s[i][p];
        if (!(h > 1e-6 && h < 0.06) || (!periodic && (s < 0.2 || s > 0.8))) {
            continue;
        }
        const Geometry::Vector3D expected = boundary.cross(i, s);
        const Geometry::Vector3D measured = (surface[p] - boundary.point(i, s)) / h;
        worst = std::max(worst, (measured - expected).norm() / expected.norm());
        ++count;
    }
    return worst;
}

// The patch pipeline of a prepared SurfGBS: template, layers, blending
// functions.
struct Pipeline {
    TemplateDomain domain;
    MedialTemplate tpl;
    libcdgbs::TemplateLayers layers;
    libcdgbs::TemplateBlendFunctions blends;
    bool ok = false;
};
void buildPipeline(Pipeline& out, const SurfGBS& surf, int depth, bool bspline,
                   const std::string& label) {
    out.ok = false;
    std::string error;
    if (!surf.template_domain(out.domain)) {
        check(false, label + ": domain");
        return;
    }
    const auto tpl = libcdgbs::buildMedialTemplate(out.domain, latticeOptions(depth, bspline), &error);
    const auto layers = tpl ? libcdgbs::templateLayers(*tpl, out.domain, &error) : std::nullopt;
    libcdgbs::TemplateBlendOptions options;
    options.type = latticeOptions(depth, bspline).type;
    const auto blends =
        layers ? libcdgbs::templateBlendFunctions(*tpl, *layers, out.domain, options, &error)
               : std::nullopt;
    if (!blends) {
        check(false, label + ": " + error);
        return;
    }
    out.tpl = *tpl;
    out.layers = *layers;
    out.blends = *blends;
    out.ok = true;
}

// The control points of the patch (exterior by approximation of the
// boundary data, interior by smoothing or by fitting a guide surface) and
// its evaluation.
void testControlPoints() {
    // A bicubic Bezier surface over the square [0, 10]^2 with straight
    // boundaries and a bulge inside, given by its four ribbons (the two
    // outer rows of its control net on each side).
    const double size = 10.0;
    Geometry::Point3D net[4][4];
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            const bool inside = i > 0 && i < 3 && j > 0 && j < 3;
            net[i][j] = Geometry::Point3D(size * i / 3.0, size * j / 3.0,
                                          inside ? 2.0 + 1.5 * i - 0.8 * j : 0.0);
        }
    }
    const auto ribbonOf = [&](int side) {
        Geometry::PointVector cpts;
        for (int c = 0; c < 4; ++c) {
            // Outer and second row of the net along the side, in the
            // direction of travel (counter-clockwise).
            const int along = side < 2 ? c : 3 - c;
            const int outer = (side == 0 || side == 3) ? 0 : 3;
            const int second = (side == 0 || side == 3) ? 1 : 2;
            const bool horizontal = side == 0 || side == 2;
            cpts.push_back(horizontal ? net[along][outer] : net[outer][along]);
            cpts.push_back(horizontal ? net[along][second] : net[second][along]);
        }
        return SurfGBS::Ribbon(3, 1, Geometry::DoubleVector{0, 0, 0, 0, 1, 1, 1, 1},
                               Geometry::DoubleVector{0, 0, 1, 1}, cpts);
    };
    const auto bernstein3 = [](int k, double t) {
        const double c[4] = {1, 3, 3, 1};
        return c[k] * std::pow(t, k) * std::pow(1 - t, 3 - k);
    };
    {
        SurfGBS surf;
        check(prepare(surf, {{ribbonOf(0), ribbonOf(1), ribbonOf(2), ribbonOf(3)}}, 0.5),
              "bicubic patch: prepare");
        const libcdgbs::TemplateBoundary boundary = surf.template_boundary();
        // The boundary data: the curves of the net, cross derivative 3 x
        // the row difference; adjacent sides meet in the corners.
        const Geometry::Point3D mid = boundary.point(0, 0.5);
        const Geometry::Vector3D across = boundary.cross(0, 0.5);
        Geometry::Point3D expected(0, 0, 0), expected_across(0, 0, 0);
        for (int i = 0; i < 4; ++i) {
            expected += net[i][0] * bernstein3(i, 0.5);
            expected_across += (net[i][1] - net[i][0]) * (3.0 * bernstein3(i, 0.5));
        }
        checkBelow((mid - expected).norm() + (across - expected_across).norm(), 1e-12,
                   "bicubic patch: boundary data");
        checkBelow((boundary.point(0, 1.0) - boundary.point(1, 0.0)).norm() +
                       (boundary.point(3, 1.0) - boundary.point(0, 0.0)).norm(),
                   1e-12, "bicubic patch: sides meet in the corners");

        double elevation_at_4 = 0.0;
        for (int depth = 4; depth <= 6; ++depth) {
            const std::string label = "bicubic patch depth " + std::to_string(depth);
            Pipeline pl;
            buildPipeline(pl, surf, depth, false, label);
            if (!pl.ok) {
                continue;
            }
            // The exterior control points reproduce the cubic boundary data
            // exactly (degree elevation).
            libcdgbs::TemplateControlPoints cps;
            libcdgbs::TemplateExteriorFit report;
            std::string error;
            if (!libcdgbs::fitTemplateExterior(pl.layers, pl.blends, boundary, cps, &report,
                                               &error)) {
                check(false, label + ": exterior: " + error);
                continue;
            }
            for (size_t i = 0; i < 4; ++i) {
                checkBelow(report.position_error[i], 1e-9, label + ": exact boundary curve");
                checkBelow(report.cross_error[i], 1e-9, label + ": exact cross derivative");
                check(report.cross_size[i] > 1.0, label + ": cross derivative size reported");
            }
            // The surface itself at the domain vertices. Its parameters are
            // the distance parameters of the sides x = 0 (side 3) and y = 0
            // (side 0), which are linear on the square. (The side parameter
            // s is not: it is left free on the opposite side.)
            Geometry::PointVector truth;
            for (size_t p = 0; p < pl.domain.points.size(); ++p) {
                const double u = pl.domain.h[3][p], v = pl.domain.h[0][p];
                Geometry::Point3D q(0, 0, 0);
                for (int i = 0; i < 4; ++i) {
                    for (int j = 0; j < 4; ++j) {
                        q += net[i][j] * (bernstein3(i, u) * bernstein3(j, v));
                    }
                }
                truth.push_back(q);
            }
            // Smoothed interior: a patch through the boundary, but not the
            // surface (the smoothing knows nothing of the bulge's size).
            check(libcdgbs::placeTemplateInterior(pl.tpl, pl.layers, pl.blends, pl.domain,
                                                  libcdgbs::TemplateInteriorOptions(), cps,
                                                  &error),
                  label + ": smoothing: " + error);
            Geometry::PointVector surface =
                libcdgbs::evaluateTemplatePatch(pl.layers, pl.blends, cps);
            check(surface.size() == truth.size(), label + ": evaluation");
            double on_boundary = 0.0, smoothed = 0.0;
            for (size_t p = 0; p < surface.size(); ++p) {
                bool boundary_vertex = false;
                for (size_t i = 0; i < 4; ++i) {
                    boundary_vertex = boundary_vertex || pl.domain.h[i][p] < 1e-9;
                }
                const double d = (surface[p] - truth[p]).norm();
                smoothed = std::max(smoothed, d);
                if (boundary_vertex) {
                    on_boundary = std::max(on_boundary, d);
                }
            }
            checkBelow(on_boundary, 1e-9, label + ": the patch interpolates the boundary");
            const libcdgbs::TemplateControlPoints smoothed_cps = cps;
            // The cross derivative of the patch is the one asked for, for
            // both types (first-order differences on a mesh of edge 0.5).
            for (int type = 0; type < 2; ++type) {
                Pipeline other;
                buildPipeline(other, surf, depth, type == 1, label);
                libcdgbs::TemplateControlPoints c2;
                if (!other.ok ||
                    !libcdgbs::fitTemplateExterior(other.layers, other.blends, boundary, c2,
                                                   nullptr, &error) ||
                    !libcdgbs::placeTemplateInterior(other.tpl, other.layers, other.blends,
                                                     other.domain,
                                                     libcdgbs::TemplateInteriorOptions(), c2,
                                                     &error)) {
                    check(false, label + ": cross-derivative pipeline: " + error);
                    continue;
                }
                const auto patch = libcdgbs::evaluateTemplatePatch(other.layers, other.blends, c2);
                for (size_t i = 0; i < 4; ++i) {
                    size_t used = 0;
                    const double e =
                        crossDerivativeError(other.domain, patch, boundary, i, false, used);
                    check(used > 0, label + ": vertices near side " + std::to_string(i));
                    checkBelow(e, 0.25, label + (type ? " B-spline" : " Bezier") +
                                            ": cross derivative on side " + std::to_string(i));
                }
            }
            // Fitted to the surface as the guide, without regularization:
            // the Bezier-type patch of this depth contains the bicubic
            // surface, so it is reproduced (up to the accuracy of the
            // harmonic parameters on the mesh, edge 0.5).
            check(libcdgbs::fitTemplateInteriorToGuide(pl.layers, pl.blends, truth, 0.0, cps,
                                                       &error),
                  label + ": guide fit: " + error);
            surface = libcdgbs::evaluateTemplatePatch(pl.layers, pl.blends, cps);
            double fitted = 0.0;
            for (size_t p = 0; p < surface.size(); ++p) {
                fitted = std::max(fitted, (surface[p] - truth[p]).norm());
            }
            checkBelow(fitted, 0.01, label + ": the bicubic surface is reproduced");
            // (The smoothing alone is within 0.02 to 0.08 of it: all of a
            // bicubic net lies in the two outer rows of its ribbons.)
            checkBelow(smoothed, 0.2, label + ": the smoothed patch is near the surface");
            check(fitted < 0.5 * smoothed, label + ": the guide fit improves on the smoothing");
            // A strong regularization keeps the control points where they
            // were (the smoothed ones, which the plain fit moved).
            libcdgbs::TemplateControlPoints kept = smoothed_cps;
            check(libcdgbs::fitTemplateInteriorToGuide(pl.layers, pl.blends, truth, 1e9, kept,
                                                       &error),
                  label + ": regularized guide fit");
            double moved = 0.0, apart = 0.0;
            for (size_t v = 0; v < kept.interior.size(); ++v) {
                moved = std::max(moved, (kept.interior[v] - smoothed_cps.interior[v]).norm());
                apart = std::max(apart, (cps.interior[v] - smoothed_cps.interior[v]).norm());
            }
            checkBelow(moved, 1e-6, label + ": strong regularization keeps the control points");
            check(apart > 1e-3, label + ": the plain fit moves the control points");
            // A moderate weight: the result minimizes
            //   mean |S - guide|^2 + weight * mean |C - C_start|^2,
            // so it is no worse than the start and than the plain fit.
            const double weight = 0.05;
            libcdgbs::TemplateControlPoints balanced = smoothed_cps;
            check(libcdgbs::fitTemplateInteriorToGuide(pl.layers, pl.blends, truth, weight,
                                                       balanced, &error),
                  label + ": balanced guide fit");
            const auto objective = [&](const libcdgbs::TemplateControlPoints& c) {
                const auto at = libcdgbs::evaluateTemplatePatch(pl.layers, pl.blends, c);
                double deviation = 0.0, displacement = 0.0;
                size_t interior = 0;
                for (size_t p = 0; p < at.size(); ++p) {
                    deviation += (at[p] - truth[p]).normSqr();
                }
                for (size_t v = 0; v < c.interior.size(); ++v) {
                    if (pl.layers.layer[v] >= 2) {
                        displacement += (c.interior[v] - smoothed_cps.interior[v]).normSqr();
                        ++interior;
                    }
                }
                return deviation / double(at.size()) + weight * displacement / double(interior);
            };
            const double best = objective(balanced);
            check(best <= objective(smoothed_cps) * (1.0 + 1e-9) &&
                      best <= objective(cps) * (1.0 + 1e-9) && best < objective(smoothed_cps),
                  label + ": the balanced fit minimizes its objective");
            // ... also against small changes of one control point.
            bool minimal = true;
            for (size_t v = 0; v < balanced.interior.size() && minimal; ++v) {
                if (pl.layers.layer[v] < 2) {
                    continue;
                }
                for (int c = 0; c < 3; ++c) {
                    for (double step : {-1e-3, 1e-3}) {
                        libcdgbs::TemplateControlPoints moved_cps = balanced;
                        moved_cps.interior[v][c] += step;
                        minimal = minimal && objective(moved_cps) >= best * (1.0 - 1e-12);
                    }
                }
                break; // one control point is enough
            }
            check(minimal, label + ": the balanced fit is a minimum");

            // Progressive depth elevation of the control points: the same
            // exterior, and a patch near the surface (exact up to the
            // medial-axis vertices, which are not degree-elevated).
            {
                libcdgbs::TemplateControlPoints elevated;
                const auto base =
                    libcdgbs::buildMedialTemplate(pl.domain, MedialTemplateOptions(), &error);
                if (!base || !libcdgbs::elevateTemplateControlPoints(*base, pl.tpl, pl.layers,
                                                                     pl.domain, boundary,
                                                                     elevated, &error)) {
                    check(false, label + ": depth elevation: " + error);
                }
                else {
                    double exterior_gap = 0.0;
                    for (size_t i = 0; i < 4; ++i) {
                        for (size_t k = 0; k < 2; ++k) {
                            for (size_t j = 0; j < elevated.exterior[i][k].size(); ++j) {
                                exterior_gap = std::max(
                                    exterior_gap, (elevated.exterior[i][k][j] -
                                                   smoothed_cps.exterior[i][k][j]).norm());
                            }
                        }
                    }
                    checkBelow(exterior_gap, 1e-9, label + ": depth elevation: same exterior");
                    const auto patch =
                        libcdgbs::evaluateTemplatePatch(pl.layers, pl.blends, elevated);
                    double deviation = 0.0;
                    for (size_t p = 0; p < patch.size(); ++p) {
                        deviation = std::max(deviation, (patch[p] - truth[p]).norm());
                    }
                    // Depth 4 is off by the medial-axis vertex (0.27 here);
                    // depth 5 is its exact degree elevation, the same patch.
                    checkBelow(deviation, 0.5, label + ": depth elevation: near the surface");
                    if (depth == 4) {
                        elevation_at_4 = deviation;
                        // (The centroid alone would be the exact elevation
                        // here, with a deviation of about 0.002.)
                        check(deviation > 0.05, label + ": depth elevation: the medial-axis "
                                                        "vertex is the mean with depth 2");
                    }
                    if (depth == 5) {
                        checkBelow(std::abs(deviation - elevation_at_4), 0.01,
                                   label + ": depth elevation: depth 5 is the patch of depth 4");
                    }
                }
            }
        }
    }

    // Smoothing reproduces affine maps: with the exterior control points at
    // an affine image of their vertices and the weights computed at the
    // vertex positions, the interior ones land on the same image, for every
    // order. Also on a domain with a hole.
    const auto affine = [](const Geometry::Point2D& p) {
        return Geometry::Point3D(2.0 * p[0] + 0.3 * p[1] + 1.0, -0.5 * p[0] + 1.5 * p[1],
                                 0.2 * p[0] - 0.1 * p[1] + 3.0);
    };
    for (int holed = 0; holed < 2; ++holed) {
        SurfGBS surf;
        SurfGBS::InputParams params;
        params.target_length = 0.5;
        const std::vector<std::vector<SurfGBS::Ribbon>> loops =
            holed ? std::vector<std::vector<SurfGBS::Ribbon>>{
                        polygonLoop({{0, 0}, {20, 0}, {20, 10}, {0, 10}}),
                        {circleRibbon(8, 8, 5.5, 2, true)}}
                  : std::vector<std::vector<SurfGBS::Ribbon>>{
                        polygonLoop({{0, 0}, {14, -1}, {19, 7}, {9, 14}, {-2, 8}})};
        const std::string name = holed ? "affine, hole" : "affine, pentagon";
        const bool loaded = surf.load_ribbons(loops, params, {}, nullptr,
                                              holed ? std::vector<bool>{false, true}
                                                    : std::vector<bool>{}) &&
                            surf.compute_domain_boundary() && surf.compute_domain_mesh() &&
                            surf.compute_local_parameters();
        check(loaded, name + ": prepare");
        if (!loaded) {
            continue;
        }
        for (int depth = 4; depth <= 5; ++depth) {
            const std::string label = name + " depth " + std::to_string(depth);
            Pipeline pl;
            buildPipeline(pl, surf, depth, true, label);
            if (!pl.ok) {
                continue;
            }
            libcdgbs::TemplateControlPoints cps;
            cps.interior.assign(pl.tpl.vertices.size(), Geometry::Point3D(0, 0, 0));
            for (const auto& rows : pl.layers.rows) {
                cps.exterior.emplace_back();
                for (size_t k = 0; k < 2; ++k) {
                    cps.exterior.back().emplace_back();
                    for (size_t v : rows[k]) {
                        cps.exterior.back().back().push_back(affine(pl.tpl.vertices[v].uv));
                    }
                }
            }
            for (int order = 1; order <= 3; ++order) {
                libcdgbs::TemplateInteriorOptions options;
                options.order = order;
                options.at_maxima = false;
                std::string error;
                if (!libcdgbs::placeTemplateInterior(pl.tpl, pl.layers, pl.blends, pl.domain,
                                                     options, cps, &error)) {
                    check(false, label + " order " + std::to_string(order) + ": " + error);
                    continue;
                }
                double worst = 0.0;
                size_t interior = 0;
                for (size_t v = 0; v < pl.tpl.vertices.size(); ++v) {
                    if (pl.layers.layer[v] >= 2) {
                        ++interior;
                        worst = std::max(worst,
                                         (cps.interior[v] - affine(pl.tpl.vertices[v].uv)).norm());
                    }
                }
                check(interior > 0, label + ": has interior vertices");
                checkBelow(worst, 1e-7, label + " order " + std::to_string(order) +
                                            ": affine maps are reproduced");
            }
        }
    }

    // A domain with a periodic hole, B-spline type: the straight cubic sides
    // are reproduced, the circle is approximated in the periodic basis of
    // the template; the patch is planar, finite and through the boundary
    // within the accuracy of that approximation.
    {
        SurfGBS surf;
        SurfGBS::InputParams params;
        params.target_length = 0.35;
        const bool loaded =
            surf.load_ribbons({polygonLoop({{0, 0}, {10, 0}, {10, 10}, {0, 10}}),
                               {circleRibbon(8, 5, 5, 2, true)}},
                              params, {}, nullptr, {false, true}) &&
            surf.compute_domain_boundary() && surf.compute_domain_mesh() &&
            surf.compute_local_parameters();
        check(loaded, "hole patch: prepare");
        const libcdgbs::TemplateBoundary boundary = surf.template_boundary();
        if (loaded) {
            checkBelow((boundary.point(4, 0.3) - boundary.point(4, 1.3)).norm() +
                           (boundary.point(4, 0.0) - boundary.point(4, 1.0)).norm(),
                       1e-9, "hole patch: periodic boundary data");
        }
        for (int depth = 4; loaded && depth <= 6; ++depth) {
            const std::string label = "hole patch depth " + std::to_string(depth);
            Pipeline pl;
            buildPipeline(pl, surf, depth, true, label);
            if (!pl.ok) {
                continue;
            }
            libcdgbs::TemplateControlPoints cps;
            libcdgbs::TemplateExteriorFit report;
            std::string error;
            if (!libcdgbs::fitTemplateExterior(pl.layers, pl.blends, boundary, cps, &report,
                                               &error)) {
                check(false, label + ": exterior: " + error);
                continue;
            }
            for (size_t i = 0; i < 4; ++i) {
                checkBelow(report.position_error[i], 1e-9, label + ": straight sides are exact");
            }
            // Radius 2: within 1% of it.
            checkBelow(report.position_error[4], 0.02, label + ": circle approximated");
            check(libcdgbs::placeTemplateInterior(pl.tpl, pl.layers, pl.blends, pl.domain,
                                                  libcdgbs::TemplateInteriorOptions(), cps,
                                                  &error),
                  label + ": smoothing: " + error);
            const Geometry::PointVector surface =
                libcdgbs::evaluateTemplatePatch(pl.layers, pl.blends, cps);
            double off_plane = 0.0, outer = 0.0, hole = 0.0;
            bool finite = surface.size() == pl.domain.points.size();
            for (size_t p = 0; p < surface.size(); ++p) {
                finite = finite && std::isfinite(surface[p][0]) && std::isfinite(surface[p][1]);
                off_plane = std::max(off_plane, std::abs(surface[p][2]));
                for (size_t i = 0; i < 5; ++i) {
                    if (pl.domain.h[i][p] > 1e-9) {
                        continue;
                    }
                    const double d =
                        (surface[p] - boundary.point(i, pl.domain.s[i][p])).norm();
                    (i == 4 ? hole : outer) = std::max(i == 4 ? hole : outer, d);
                }
            }
            check(finite, label + ": finite");
            checkBelow(off_plane, 1e-9, label + ": planar data gives a planar patch");
            checkBelow(outer, 1e-9, label + ": through the straight sides");
            checkBelow(hole, report.position_error[4] + 1e-9, label + ": through the hole curve");
            // The cross derivative on the hole. (Differences cannot show it
            // here: the first ring of mesh vertices around the hole is at h
            // of about 0.15, where the interior control points already have
            // a tenth of the weight.) Instead, exactly: the exterior
            // functions of a row of the periodic side add up to the
            // Bernstein polynomial of that row in the side's own h, so the
            // patch has the curve sum N_j E_j0 and the cross derivative
            // depth * sum N_j (E_j1 - E_j0) there, and the fit reproduces
            // the given cross derivative in that form.
            double row_sums = 0.0;
            for (size_t p = 0; p < pl.domain.points.size(); ++p) {
                const double h = std::min(1.0, std::max(0.0, pl.domain.h[4][p]));
                double sum0 = 0.0, sum1 = 0.0;
                for (size_t j = 0; j < pl.layers.rows[4][0].size(); ++j) {
                    sum0 += pl.blends.exterior[4][0][j][p];
                    sum1 += pl.blends.exterior[4][1][j][p];
                }
                row_sums = std::max(row_sums,
                                    std::abs(sum0 - std::pow(1.0 - h, depth)) +
                                        std::abs(sum1 - depth * h * std::pow(1.0 - h, depth - 1)));
            }
            checkBelow(row_sums, 1e-12, label + ": rows of the periodic side are Bernstein in h");
            checkBelow(report.cross_error[4], 0.05 * report.cross_size[4],
                       label + ": cross derivative of the hole approximated");
        }
    }

    // A C1 loop of four cubic Bezier arcs: its boundary data are those of
    // the periodic spline it is blended as (through the two middle control
    // columns of every arc), which is what the library's own GBS surface
    // has on that loop.
    {
        std::vector<SurfGBS::Ribbon> arcs;
        const double k = 0.5522847498, cx = 5.0, cy = 4.8, r = 1.8;
        for (size_t q = 0; q < 4; ++q) {
            const double a0 = 0.5 * kPi * double(q), a1 = a0 + 0.5 * kPi;
            const double p0[2] = {std::cos(a0), std::sin(a0)}, p3[2] = {std::cos(a1), std::sin(a1)};
            const double unit[4][2] = {{p0[0], p0[1]},
                                       {p0[0] - k * p0[1], p0[1] + k * p0[0]},
                                       {p3[0] + k * p3[1], p3[1] - k * p3[0]},
                                       {p3[0], p3[1]}};
            Geometry::PointVector cpts;
            for (const auto& u : unit) {
                cpts.push_back({cx + r * u[0], cy + r * u[1], 0.0});
                cpts.push_back({cx + (r + 0.3) * u[0], cy + (r + 0.3) * u[1], 0.0});
            }
            arcs.emplace_back(3, 1, Geometry::DoubleVector{0, 0, 0, 0, 1, 1, 1, 1},
                              Geometry::DoubleVector{0, 0, 1, 1}, cpts);
        }
        SurfGBS surf;
        SurfGBS::InputParams params;
        params.target_length = 0.35;
        params.merge_inner_c1 = true;
        libcdgbs::Mesh mesh;
        const bool loaded =
            surf.load_ribbons({polygonLoop({{0, 0}, {10, 0}, {10, 10}, {0, 10}}), arcs}, params) &&
            surf.compute_domain_boundary() && surf.compute_domain_mesh() &&
            surf.compute_local_parameters() && surf.compute_blend_functions() &&
            surf.evaluate_mesh(mesh);
        check(loaded, "C1 loop patch: prepare");
        Pipeline pl;
        if (loaded) {
            buildPipeline(pl, surf, 4, true, "C1 loop patch");
        }
        if (pl.ok) {
            const libcdgbs::TemplateBoundary boundary = surf.template_boundary();
            checkBelow((boundary.point(4, 0.2) - boundary.point(4, 1.2)).norm(), 1e-12,
                       "C1 loop patch: periodic boundary data");
            // The library's surface on the loop is this curve.
            double on_loop = 0.0;
            size_t used = 0;
            for (size_t p = 0; p < pl.domain.points.size(); ++p) {
                if (pl.domain.h[4][p] > 1e-9) {
                    continue;
                }
                const auto& q = mesh.point(mesh.vertex_handle(static_cast<unsigned int>(p)));
                on_loop = std::max(on_loop, (Geometry::Point3D(q[0], q[1], q[2]) -
                                             boundary.point(4, pl.domain.s[4][p])).norm());
                ++used;
            }
            check(used > 8, "C1 loop patch: boundary vertices");
            checkBelow(on_loop, 1e-9, "C1 loop patch: boundary data match the GBS surface");
            libcdgbs::TemplateControlPoints cps;
            libcdgbs::TemplateExteriorFit report;
            std::string error;
            check(libcdgbs::fitTemplateExterior(pl.layers, pl.blends, boundary, cps, &report,
                                                &error),
                  "C1 loop patch: exterior: " + error);
            if (report.position_error.size() == 5) {
                checkBelow(report.position_error[4], 0.02, "C1 loop patch: loop approximated");
            }
        }
    }

    // A side with several spans: the library deforms its h for the GBS
    // blends, and the template domain carries that same h, so that the
    // boundary data are the cross derivatives of the library's GBS surface
    // with respect to the template's h.
    {
        // The bottom side as a cubic B-spline with three spans, lifted in
        // the cross direction so that the cross derivative is not planar.
        Geometry::PointVector cpts;
        const double greville[6] = {0.0, 1.0 / 9.0, 1.0 / 3.0, 2.0 / 3.0, 8.0 / 9.0, 1.0};
        for (double g : greville) {
            cpts.push_back({10.0 * g, 0.0, 0.0});
            cpts.push_back({10.0 * g, 0.3, 0.4 * std::sin(3.0 * g)});
        }
        const SurfGBS::Ribbon spans(
            3, 1, Geometry::DoubleVector{0, 0, 0, 0, 1.0 / 3.0, 2.0 / 3.0, 1, 1, 1, 1},
            Geometry::DoubleVector{0, 0, 1, 1}, cpts);
        SurfGBS surf;
        SurfGBS::InputParams params;
        params.target_length = 0.25;
        libcdgbs::Mesh mesh;
        const bool loaded =
            surf.load_ribbons({{spans, straightRibbon(10, 0, 10, 10), straightRibbon(10, 10, 0, 10),
                                straightRibbon(0, 10, 0, 0)}}, params) &&
            surf.compute_domain_boundary() && surf.compute_domain_mesh() &&
            surf.compute_local_parameters() && surf.compute_blend_functions() &&
            surf.evaluate_mesh(mesh);
        check(loaded, "deformed side: prepare");
        TemplateDomain domain;
        if (loaded && surf.template_domain(domain, &mesh)) {
            check(surf.side_deformed[0][0] && !surf.side_deformed[0][1],
                  "deformed side: the library deforms the side with several spans");
            double same = 0.0, changed = 0.0;
            for (size_t p = 0; p < domain.points.size(); ++p) {
                same = std::max(same, std::abs(domain.h[0][p] - surf.h_coords_deformed[p][0][0]) +
                                          std::abs(domain.h[1][p] - surf.h_coords[p][0][1]));
                changed = std::max(changed, std::abs(domain.h[0][p] - surf.h_coords[p][0][0]));
            }
            checkBelow(same, 0.0, "deformed side: the template domain has the deformed h");
            check(changed > 0.05, "deformed side: which differs from the h as computed");
            // The h that the library's blends of the side were evaluated at,
            // recovered from the blends themselves: rows 0 and 1 of a column
            // are mu N_j B^3_0(h) and mu N_j B^3_1(h), so their ratio is
            // 3 h / (1 - h) whatever mu and N_j are. It is the h of the
            // template domain, and not the h as computed.
            double used_h = 0.0, raw_h = 0.0;
            size_t compared = 0;
            for (size_t p = 0; p < domain.points.size(); ++p) {
                const auto& rows = surf.blend_functions[p][0][0];
                for (size_t col = 0; col < rows[0].size(); ++col) {
                    if (rows[0][col] < 1e-6) {
                        continue;
                    }
                    const double ratio = rows[1][col] / rows[0][col];
                    const double h = ratio / (3.0 + ratio);
                    used_h = std::max(used_h, std::abs(h - domain.h[0][p]));
                    raw_h = std::max(raw_h, std::abs(h - surf.h_coords[p][0][0]));
                    ++compared;
                }
            }
            check(compared > 100, "deformed side: blend values to compare");
            checkBelow(used_h, 1e-9, "deformed side: the h of the library's blends");
            check(raw_h > 0.05, "deformed side: which is not the h as computed");
            const libcdgbs::TemplateBoundary boundary = surf.template_boundary();
            // The template patch on that domain.
            Pipeline pl;
            buildPipeline(pl, surf, 4, true, "deformed side");
            libcdgbs::TemplateControlPoints cps;
            std::string error;
            if (pl.ok) {
                check(libcdgbs::fitTemplateExterior(pl.layers, pl.blends, boundary, cps, nullptr,
                                                    &error) &&
                          libcdgbs::placeTemplateInterior(pl.tpl, pl.layers, pl.blends, pl.domain,
                                                          libcdgbs::TemplateInteriorOptions(), cps,
                                                          &error),
                      "deformed side: template patch: " + error);
                const auto patch = libcdgbs::evaluateTemplatePatch(pl.layers, pl.blends, cps);
                check(patch.size() == pl.domain.points.size(),
                      "deformed side: template patch evaluated");
            }
        }
        else {
            check(false, "deformed side: domain");
        }
    }

    // Depth elevation on planar data: the ribbons of the bicubic net of a
    // parallelogram, an affine image of the unit square's. Every control
    // net of the hierarchy is then the affine image of a tensor-product
    // net: the control points of depth d are the points (i / d, j / d) of
    // the parallelogram, also at the medial-axis vertex.
    {
        const std::vector<std::array<double, 2>> corners{{0, 0}, {12, 2}, {15, 11}, {3, 9}};
        Geometry::Point3D flat[4][4];
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) {
                const double u = i / 3.0, w = j / 3.0;
                flat[i][j] = Geometry::Point3D(corners[0][0] + u * (corners[1][0] - corners[0][0]) +
                                                   w * (corners[3][0] - corners[0][0]),
                                               corners[0][1] + u * (corners[1][1] - corners[0][1]) +
                                                   w * (corners[3][1] - corners[0][1]),
                                               0.0);
            }
        }
        const auto flatRibbon = [&](int side) {
            Geometry::PointVector cpts;
            for (int c = 0; c < 4; ++c) {
                const int along = side < 2 ? c : 3 - c;
                const int outer = (side == 0 || side == 3) ? 0 : 3;
                const int second = (side == 0 || side == 3) ? 1 : 2;
                const bool horizontal = side == 0 || side == 2;
                cpts.push_back(horizontal ? flat[along][outer] : flat[outer][along]);
                cpts.push_back(horizontal ? flat[along][second] : flat[second][along]);
            }
            return SurfGBS::Ribbon(3, 1, Geometry::DoubleVector{0, 0, 0, 0, 1, 1, 1, 1},
                                   Geometry::DoubleVector{0, 0, 1, 1}, cpts);
        };
        SurfGBS surf;
        check(prepare(surf, {{flatRibbon(0), flatRibbon(1), flatRibbon(2), flatRibbon(3)}}, 0.5),
              "elevation, parallelogram: prepare");
        const libcdgbs::TemplateBoundary boundary = surf.template_boundary();
        for (int depth = 4; depth <= 7; ++depth) {
            const std::string label = "elevation, parallelogram depth " + std::to_string(depth);
            Pipeline pl;
            buildPipeline(pl, surf, depth, false, label);
            std::string error;
            const auto base = pl.ok ? libcdgbs::buildMedialTemplate(pl.domain,
                                                                    MedialTemplateOptions(), &error)
                                    : std::nullopt;
            libcdgbs::TemplateControlPoints cps;
            if (!base || !libcdgbs::elevateTemplateControlPoints(*base, pl.tpl, pl.layers, pl.domain,
                                                                 boundary, cps, &error)) {
                check(false, label + ": " + error);
                continue;
            }
            // Every interior control point is a point (i / d, j / d), each
            // of them once.
            std::vector<int> hits(size_t((depth + 1) * (depth + 1)), 0);
            double worst = 0.0;
            size_t interior = 0;
            for (size_t v = 0; v < pl.tpl.vertices.size(); ++v) {
                if (pl.layers.layer[v] < 2) {
                    continue;
                }
                ++interior;
                double nearest = 1e30;
                size_t which = 0;
                for (int i = 0; i <= depth; ++i) {
                    for (int j = 0; j <= depth; ++j) {
                        const double u = double(i) / depth, w = double(j) / depth;
                        const Geometry::Point3D q(
                            (1 - u) * (1 - w) * corners[0][0] + u * (1 - w) * corners[1][0] +
                                u * w * corners[2][0] + (1 - u) * w * corners[3][0],
                            (1 - u) * (1 - w) * corners[0][1] + u * (1 - w) * corners[1][1] +
                                u * w * corners[2][1] + (1 - u) * w * corners[3][1],
                            0.0);
                        const double d = (cps.interior[v] - q).norm();
                        if (d < nearest) {
                            nearest = d;
                            which = size_t(i * (depth + 1) + j);
                        }
                    }
                }
                worst = std::max(worst, nearest);
                ++hits[which];
            }
            bool once = true;
            for (int h : hits) {
                once = once && h <= 1;
            }
            check(interior == size_t((depth - 3) * (depth - 3)) && once,
                  label + ": one control point per interior lattice point");
            checkBelow(worst, 1e-9, label + ": control points on the lattice of the parallelogram");
        }
    }

    // Depth elevation on other domains: defined, in the plane of planar
    // data, and refused where it does not apply.
    {
        SurfGBS surf;
        check(prepare(surf, {polygonLoop({{0, 0}, {14, -1}, {19, 7}, {9, 14}, {-2, 8}})}, 0.6),
              "elevation, pentagon: prepare");
        const libcdgbs::TemplateBoundary boundary = surf.template_boundary();
        for (int depth = 4; depth <= 6; ++depth) {
            const std::string label = "elevation, pentagon depth " + std::to_string(depth);
            Pipeline pl;
            buildPipeline(pl, surf, depth, false, label);
            std::string error;
            const auto base = pl.ok ? libcdgbs::buildMedialTemplate(pl.domain,
                                                                    MedialTemplateOptions(), &error)
                                    : std::nullopt;
            libcdgbs::TemplateControlPoints cps;
            if (!base || !libcdgbs::elevateTemplateControlPoints(*base, pl.tpl, pl.layers, pl.domain,
                                                                 boundary, cps, &error)) {
                check(false, label + ": " + error);
                continue;
            }
            const auto patch = libcdgbs::evaluateTemplatePatch(pl.layers, pl.blends, cps);
            double off_plane = 0.0, off_domain = 0.0;
            for (size_t p = 0; p < patch.size(); ++p) {
                off_plane = std::max(off_plane, std::abs(patch[p][2]));
            }
            // The planar patch stays near the identity map of the domain
            // (ribbon coordinates), within a tenth of its size.
            libcdgbs::TemplateControlPoints smooth = cps;
            check(libcdgbs::placeTemplateInterior(pl.tpl, pl.layers, pl.blends, pl.domain,
                                                  libcdgbs::TemplateInteriorOptions(), smooth,
                                                  &error),
                  label + ": smoothing for comparison");
            const auto reference = libcdgbs::evaluateTemplatePatch(pl.layers, pl.blends, smooth);
            for (size_t p = 0; p < patch.size(); ++p) {
                off_domain = std::max(off_domain, (patch[p] - reference[p]).norm());
            }
            checkBelow(off_plane, 1e-9, label + ": planar");
            checkBelow(off_domain, 2.0, label + ": near the smoothed patch");
            if (depth == 4) {
                // Not for the dual refinement's numbering, a base that is not
                // of depth 2, or a template without interior.
                MedialTemplateOptions dual;
                dual.depth = depth;
                const auto other = libcdgbs::buildMedialTemplate(pl.domain, dual, &error);
                const auto other_layers =
                    other ? libcdgbs::templateLayers(*other, pl.domain, &error) : std::nullopt;
                libcdgbs::TemplateControlPoints none;
                error.clear();
                check(other_layers && !libcdgbs::elevateTemplateControlPoints(
                                          *base, *other, *other_layers, pl.domain, boundary, none,
                                          &error) &&
                          !error.empty(),
                      label + ": refused for another numbering");
                check(!libcdgbs::elevateTemplateControlPoints(pl.tpl, pl.tpl, pl.layers, pl.domain,
                                                              boundary, none, &error),
                      label + ": refused for a base that is not of depth 2");
            }
        }
        // Periodic sides are refused.
        HoledDomain hd;
        holedDomain(hd, {polygonLoop({{0, 0}, {10, 0}, {10, 10}, {0, 10}}),
                         {circleRibbon(8, 5, 5, 2, true)}}, {false, true});
        std::string error;
        const auto base =
            hd.ok ? libcdgbs::buildMedialTemplate(hd.domain, MedialTemplateOptions(), &error)
                  : std::nullopt;
        const auto deep =
            hd.ok ? libcdgbs::buildMedialTemplate(hd.domain, latticeOptions(4, true), &error)
                  : std::nullopt;
        const auto deep_layers =
            deep ? libcdgbs::templateLayers(*deep, hd.domain, &error) : std::nullopt;
        libcdgbs::TemplateControlPoints none;
        error.clear();
        check(base && deep_layers &&
                  !libcdgbs::elevateTemplateControlPoints(*base, *deep, *deep_layers, hd.domain,
                                                          hd.surf.template_boundary(), none,
                                                          &error) &&
                  error.find("periodic") != std::string::npos,
              "elevation: refused with a periodic side");
    }

    // What is refused.
    {
        SurfGBS surf;
        check(prepare(surf, {polygonLoop(regularPolygon(5, 10.0))}, 0.6), "control refusals: prepare");
        Pipeline pl;
        buildPipeline(pl, surf, 4, false, "control refusals");
        if (pl.ok) {
            libcdgbs::TemplateControlPoints cps;
            std::string error;
            check(!libcdgbs::fitTemplateExterior(pl.layers, pl.blends, libcdgbs::TemplateBoundary(),
                                                 cps, nullptr, &error) &&
                      !error.empty(),
                  "control refusals: no boundary data");
            check(libcdgbs::evaluateTemplatePatch(pl.layers, pl.blends, cps).empty(),
                  "control refusals: evaluation without control points");
            check(libcdgbs::fitTemplateExterior(pl.layers, pl.blends, surf.template_boundary(), cps,
                                                nullptr, &error),
                  "control refusals: exterior");
            libcdgbs::TemplateInteriorOptions options;
            options.order = 4;
            error.clear();
            check(!libcdgbs::placeTemplateInterior(pl.tpl, pl.layers, pl.blends, pl.domain, options,
                                                   cps, &error) &&
                      !error.empty(),
                  "control refusals: order 4");
            error.clear();
            check(!libcdgbs::fitTemplateInteriorToGuide(pl.layers, pl.blends,
                                                        Geometry::PointVector(3), 1.0, cps,
                                                        &error) &&
                      !error.empty(),
                  "control refusals: guide of the wrong size");
        }
    }
}

// The Hybrid GBS patch: the exterior of the library's GBS patch (the input
// ribbons with their blends at a cross-degree equal to the template depth)
// and the interior of the template.
void testHybrid() {
    struct Case {
        std::string name;
        std::vector<std::vector<SurfGBS::Ribbon>> loops;
        std::vector<bool> closed;
        bool c1 = false;
        bool planar = true;
    };
    std::vector<Case> cases;
    const auto squareLoop = polygonLoop({{0, 0}, {10, 0}, {10, 10}, {0, 10}});
    cases.push_back({"hole", {squareLoop, {circleRibbon(8, 5, 5, 2, true)}}, {false, true}});
    {
        // A side of three spans, lifted across (the library deforms its h).
        Geometry::PointVector cpts;
        const double greville[6] = {0.0, 1.0 / 9.0, 1.0 / 3.0, 2.0 / 3.0, 8.0 / 9.0, 1.0};
        for (double g : greville) {
            cpts.push_back({10.0 * g, 0.0, 0.0});
            cpts.push_back({10.0 * g, 0.3, 0.4 * std::sin(3.0 * g)});
        }
        const SurfGBS::Ribbon spans(
            3, 1, Geometry::DoubleVector{0, 0, 0, 0, 1.0 / 3.0, 2.0 / 3.0, 1, 1, 1, 1},
            Geometry::DoubleVector{0, 0, 1, 1}, cpts);
        Case c;
        c.name = "several spans";
        c.loops = {{spans, straightRibbon(10, 0, 10, 10), straightRibbon(10, 10, 0, 10),
                    straightRibbon(0, 10, 0, 0)}};
        c.planar = false;
        cases.push_back(c);
    }
    {
        std::vector<SurfGBS::Ribbon> arcs;
        const double k = 0.5522847498, cx = 5.0, cy = 4.8, r = 1.8;
        for (size_t q = 0; q < 4; ++q) {
            const double a0 = 0.5 * kPi * double(q), a1 = a0 + 0.5 * kPi;
            const double p0[2] = {std::cos(a0), std::sin(a0)}, p3[2] = {std::cos(a1), std::sin(a1)};
            const double unit[4][2] = {{p0[0], p0[1]},
                                       {p0[0] - k * p0[1], p0[1] + k * p0[0]},
                                       {p3[0] + k * p3[1], p3[1] - k * p3[0]},
                                       {p3[0], p3[1]}};
            Geometry::PointVector cpts;
            for (const auto& u : unit) {
                cpts.push_back({cx + r * u[0], cy + r * u[1], 0.0});
                cpts.push_back({cx + (r + 0.3) * u[0], cy + (r + 0.3) * u[1], 0.0});
            }
            arcs.emplace_back(3, 1, Geometry::DoubleVector{0, 0, 0, 0, 1, 1, 1, 1},
                              Geometry::DoubleVector{0, 0, 1, 1}, cpts);
        }
        Case c;
        c.name = "C1 loop";
        c.loops = {squareLoop, arcs};
        c.c1 = true;
        cases.push_back(c);
    }

    for (const Case& c : cases) {
        for (int depth = 4; depth <= 5; ++depth) {
            const std::string label = "hybrid, " + c.name + " depth " + std::to_string(depth);
            // The ribbons at the cross-degree of the template.
            SurfGBS surf;
            SurfGBS::InputParams params;
            params.target_length = 0.35;
            params.merge_inner_c1 = c.c1;
            params.cross_degree = size_t(depth);
            libcdgbs::Mesh mesh;
            const bool loaded =
                surf.load_ribbons(c.loops, params, {}, nullptr, c.closed) &&
                surf.compute_domain_boundary() && surf.compute_domain_mesh() &&
                surf.compute_local_parameters() && surf.compute_blend_functions() &&
                surf.evaluate_mesh(mesh);
            check(loaded, label + ": prepare");
            if (!loaded) {
                continue;
            }
            bool degrees = true;
            for (const auto& loop : surf.deg_h) {
                for (size_t d : loop) {
                    degrees = degrees && d == size_t(depth);
                }
            }
            check(degrees, label + ": cross-degree of the blends is the depth");

            Pipeline pl;
            buildPipeline(pl, surf, depth, true, label);
            if (!pl.ok) {
                continue;
            }
            const size_t np = pl.domain.points.size(), n = pl.domain.sides();
            const libcdgbs::TemplateBoundary boundary = surf.template_boundary();
            libcdgbs::TemplateExteriorPart exterior;
            check(surf.gbs_exterior_part(exterior) && exterior.points.size() == np,
                  label + ": exterior part");
            if (exterior.points.size() != np) {
                continue;
            }
            // It is the GBS patch before normalization.
            double gbs_gap = 0.0;
            for (size_t p = 0; p < np; ++p) {
                const auto& q = mesh.point(mesh.vertex_handle(static_cast<unsigned int>(p)));
                gbs_gap = std::max(gbs_gap, (exterior.points[p] / exterior.sum[p] -
                                             Geometry::Point3D(q[0], q[1], q[2])).norm());
            }
            checkBelow(gbs_gap, 1e-12, label + ": exterior part of the GBS patch");

            // Interior control points: smoothed with the template's own
            // exterior as the frame.
            libcdgbs::TemplateControlPoints cps;
            std::string error;
            if (!libcdgbs::fitTemplateExterior(pl.layers, pl.blends, boundary, cps, nullptr, &error) ||
                !libcdgbs::placeTemplateInterior(pl.tpl, pl.layers, pl.blends, pl.domain,
                                                 libcdgbs::TemplateInteriorOptions(), cps, &error)) {
                check(false, label + ": control points: " + error);
                continue;
            }
            const Geometry::PointVector hybrid =
                libcdgbs::evaluateHybridPatch(pl.blends, cps.interior, exterior);
            check(hybrid.size() == np, label + ": evaluation");
            if (hybrid.size() != np) {
                continue;
            }
            // The boundary is interpolated exactly (the template patch only
            // approximates curved or multi-span boundaries); there the
            // exterior functions sum to 1, and the weight deficiency grows
            // slowly away from it.
            double on_boundary = 0.0, sum_on_boundary = 0.0, off_plane = 0.0, near_deficiency = 0.0;
            double from_gbs = 0.0;
            bool finite = true;
            for (size_t p = 0; p < np; ++p) {
                finite = finite && std::isfinite(hybrid[p][0]) && std::isfinite(hybrid[p][1]) &&
                         std::isfinite(hybrid[p][2]);
                off_plane = std::max(off_plane, std::abs(hybrid[p][2]));
                double nearest = 1.0;
                for (size_t i = 0; i < n; ++i) {
                    nearest = std::min(nearest, pl.domain.h[i][p]);
                    if (pl.domain.h[i][p] < 1e-9) {
                        on_boundary = std::max(
                            on_boundary,
                            (hybrid[p] - boundary.point(i, pl.domain.s[i][p])).norm());
                        sum_on_boundary =
                            std::max(sum_on_boundary, std::abs(exterior.sum[p] - 1.0));
                    }
                }
                if (nearest < 0.03) {
                    near_deficiency = std::max(near_deficiency, std::abs(1.0 - exterior.sum[p]));
                }
                const auto& q = mesh.point(mesh.vertex_handle(static_cast<unsigned int>(p)));
                from_gbs = std::max(from_gbs, (hybrid[p] - Geometry::Point3D(q[0], q[1], q[2])).norm());
            }
            check(finite, label + ": finite");
            checkBelow(on_boundary, 1e-9, label + ": the ribbons' curves are interpolated");
            checkBelow(sum_on_boundary, 1e-12, label + ": exterior functions sum to 1 on the boundary");
            checkBelow(near_deficiency, 0.05, label + ": small weight deficiency near the boundary");
            if (c.planar) {
                checkBelow(off_plane, 1e-9, label + ": planar data gives a planar patch");
            }
            // Fitted to the library's GBS surface as the guide, the hybrid
            // patch comes closer to it than with the smoothed interior.
            Geometry::PointVector fitted;
            Geometry::PointVector guide;
            for (size_t p = 0; p < np; ++p) {
                const auto& q = mesh.point(mesh.vertex_handle(static_cast<unsigned int>(p)));
                guide.push_back(Geometry::Point3D(q[0], q[1], q[2]));
            }
            fitted = cps.interior;
            check(libcdgbs::fitHybridInteriorToGuide(pl.blends, exterior, guide, 0.02, fitted,
                                                     &error),
                  label + ": guide fit: " + error);
            const Geometry::PointVector closer =
                libcdgbs::evaluateHybridPatch(pl.blends, fitted, exterior);
            double from_gbs_fitted = 0.0;
            for (size_t p = 0; p < closer.size(); ++p) {
                from_gbs_fitted = std::max(from_gbs_fitted, (closer[p] - guide[p]).norm());
            }
            check(closer.size() == np && from_gbs_fitted < from_gbs,
                  label + ": the guide fit brings the patch closer to the guide");
            // Diagonal 14: the hybrid patch is a surface of the same kind.
            checkBelow(from_gbs, 1.5, label + ": near the GBS patch");

            // With every interior control point at one point Q the patch is
            // the exterior part plus the weight deficiency times Q.
            const Geometry::Point3D q_point(3.0, -2.0, 5.0);
            const Geometry::PointVector at_q = libcdgbs::evaluateHybridPatch(
                pl.blends, Geometry::PointVector(cps.interior.size(), q_point), exterior);
            double identity = 0.0;
            for (size_t p = 0; p < at_q.size(); ++p) {
                const double deficiency =
                    pl.blends.interior_sum[p] > 1e-14 ? 1.0 - exterior.sum[p] : 0.0;
                identity = std::max(
                    identity, (at_q[p] - (exterior.points[p] + q_point * deficiency)).norm());
            }
            checkBelow(identity, 1e-12, label + ": the interior shares out the weight deficiency");

            // Arguments that do not belong together.
            check(libcdgbs::evaluateHybridPatch(pl.blends, Geometry::PointVector(3), exterior)
                      .empty(),
                  label + ": refused: interior of the wrong size");
            libcdgbs::TemplateExteriorPart wrong = exterior;
            wrong.sum.pop_back();
            check(libcdgbs::evaluateHybridPatch(pl.blends, cps.interior, wrong).empty(),
                  label + ": refused: exterior of the wrong size");
        }
    }
    // Without blend functions there is no exterior part.
    SurfGBS early;
    libcdgbs::TemplateExteriorPart none;
    check(!early.gbs_exterior_part(none) && none.points.empty(), "hybrid: no blend functions yet");
}

// The face loops of the dual refinement all run the same way round (no
// directed edge is used by two faces), also where the centroid positions
// of the refined faces fold, which happens in non-convex domains.
void testDualOrientation() {
    struct Case {
        std::string name;
        std::vector<std::array<double, 2>> pts;
    };
    const std::vector<Case> cases = {
        {"pentagon", regularPolygon(5, 8.0)},
        {"L", {{0, 0}, {20, 0}, {20, 8}, {8, 8}, {8, 20}, {0, 20}}},
        {"U", {{0, 0}, {30, 0}, {30, 20}, {22, 20}, {22, 7}, {8, 7}, {8, 20}, {0, 20}}},
    };
    size_t folded_total = 0;
    for (const Case& c : cases) {
        TemplateDomain domain;
        check(polygonDomain(c.pts, 0.6, domain), "dual orientation, " + c.name + ": domain");
        for (int depth = 2; depth <= 8; ++depth) {
            const std::string label =
                "dual orientation, " + c.name + ", depth " + std::to_string(depth);
            MedialTemplateOptions options;
            options.depth = depth;
            std::string error;
            const auto tpl = libcdgbs::buildMedialTemplate(domain, options, &error);
            check(bool(tpl), label + ": " + error);
            if (!tpl) {
                continue;
            }
            std::set<std::pair<size_t, size_t>> directed;
            bool consistent = true;
            for (const auto& face : tpl->faces) {
                double area = 0.0;
                for (size_t k = 0; k < face.verts.size(); ++k) {
                    const size_t u = face.verts[k], v = face.verts[(k + 1) % face.verts.size()];
                    consistent = directed.insert({u, v}).second && consistent;
                    area += tpl->vertices[u].uv[0] * tpl->vertices[v].uv[1] -
                            tpl->vertices[v].uv[0] * tpl->vertices[u].uv[1];
                }
                folded_total += area < 0.0 ? 1 : 0;
            }
            check(consistent, label + ": every face loop runs the same way round");
            // A boundary edge is walked with the domain on its left.
            bool boundary_ok = true;
            for (const auto& e : tpl->edges) {
                if (e.kind == MedialTemplate::Edge::Kind::Boundary) {
                    boundary_ok = boundary_ok &&
                                  (directed.count({e.a, e.b}) + directed.count({e.b, e.a}) == 1);
                }
            }
            check(boundary_ok, label + ": boundary edges in one face");
        }
    }
    // The cases must include folded faces, or the test does not test.
    check(folded_total > 0, "dual orientation: the cases include folded centroid faces");
}

// The dual refinement with the positions of the lattice
// (Refinement::DualOnLattice, adoptTemplateGeometry).
void testDualOnLattice() {
    using Refinement = MedialTemplateOptions::Refinement;
    const auto sortedPositions = [](const MedialTemplate& t) {
        std::vector<std::array<double, 2>> out;
        for (const auto& v : t.vertices) {
            out.push_back({v.uv[0], v.uv[1]});
        }
        std::sort(out.begin(), out.end());
        return out;
    };
    const auto sameStructure = [](const MedialTemplate& a, const MedialTemplate& b) {
        bool same = a.vertices.size() == b.vertices.size() && a.edges.size() == b.edges.size() &&
                    a.faces.size() == b.faces.size() && a.depth == b.depth;
        for (size_t v = 0; same && v < a.vertices.size(); ++v) {
            same = a.vertices[v].kind == b.vertices[v].kind;
        }
        for (size_t e = 0; same && e < a.edges.size(); ++e) {
            same = a.edges[e].a == b.edges[e].a && a.edges[e].b == b.edges[e].b &&
                   a.edges[e].kind == b.edges[e].kind &&
                   a.edges[e].boundary_side == b.edges[e].boundary_side &&
                   a.edges[e].skeleton_sides == b.edges[e].skeleton_sides &&
                   a.edges[e].skeleton_index == b.edges[e].skeleton_index;
        }
        for (size_t f = 0; same && f < a.faces.size(); ++f) {
            same = a.faces[f].verts == b.faces[f].verts && a.faces[f].region == b.faces[f].region;
        }
        return same;
    };
    const auto largestMove = [](const MedialTemplate& a, const MedialTemplate& b) {
        double worst = 0.0;
        for (size_t v = 0; v < a.vertices.size() && v < b.vertices.size(); ++v) {
            worst = std::max(worst, (a.vertices[v].uv - b.vertices[v].uv).norm());
        }
        return worst;
    };

    struct Case {
        std::string name;
        std::vector<std::array<double, 2>> pts;
    };
    const std::vector<Case> cases = {
        {"triangle", regularPolygon(3, 8.0)},
        {"pentagon", regularPolygon(5, 8.0)},
        {"hexagon", regularPolygon(6, 8.0)},
        {"oblong", {{0, 0}, {30, 0}, {30, 8}, {0, 8}}},
        {"trapezoid", {{0, 0}, {24, 0}, {17, 9}, {4, 9}}},
    };
    for (const Case& c : cases) {
        TemplateDomain domain;
        check(polygonDomain(c.pts, 0.6, domain), "dual on lattice, " + c.name + ": domain");
        for (int depth = 3; depth <= 7; ++depth) {
            const std::string label =
                "dual on lattice, " + c.name + ", depth " + std::to_string(depth);
            MedialTemplateOptions options;
            options.depth = depth;
            std::string error, logged;
            options.log = [&](const std::string& message) { logged += message; };
            const auto dual = libcdgbs::buildMedialTemplate(domain, options, &error);
            options.refinement = Refinement::Lattice;
            const auto lattice = libcdgbs::buildMedialTemplate(domain, options, &error);
            options.refinement = Refinement::DualOnLattice;
            const auto both = libcdgbs::buildMedialTemplate(domain, options, &error);
            check(dual && lattice && both, label + ": built: " + error);
            if (!dual || !lattice || !both) {
                continue;
            }
            check(logged.empty(), label + ": no fallback: " + logged);
            check(sameStructure(*dual, *both), label + ": numbering and labels of the dual");
            check(sortedPositions(*both) == sortedPositions(*lattice),
                  label + ": positions of the lattice");
            check(largestMove(*dual, *both) > 1e-3, label + ": not the positions of the dual");
            // The edge paths are those of the lattice, from a to b, lifted.
            double gap = 0.0, lattice_gap = 0.0;
            bool lifted = true;
            for (const auto& e : both->edges) {
                lifted = lifted && e.polyline.size() >= 2 && e.world.size() == e.polyline.size();
                if (e.polyline.size() >= 2) {
                    gap = std::max({gap, (e.polyline.front() - both->vertices[e.a].uv).norm(),
                                    (e.polyline.back() - both->vertices[e.b].uv).norm()});
                }
            }
            for (const auto& e : lattice->edges) {
                lattice_gap =
                    std::max({lattice_gap, (e.polyline.front() - lattice->vertices[e.a].uv).norm(),
                              (e.polyline.back() - lattice->vertices[e.b].uv).norm()});
            }
            check(lifted, label + ": edge paths lifted");
            checkBelow(gap, std::max(lattice_gap, 1e-12), label + ": edge paths run from a to b");
        }
    }

    // A renumbered copy of a template gets its geometry back: vertices
    // permuted, faces and edges reordered, face loops rotated and reversed,
    // edges turned around.
    {
        TemplateDomain domain;
        check(polygonDomain(regularPolygon(5, 8.0), 0.6, domain), "adopt: domain");
        MedialTemplateOptions options;
        options.depth = 5;
        options.refinement = Refinement::Lattice;
        std::string error;
        const auto source = libcdgbs::buildMedialTemplate(domain, options, &error);
        check(bool(source), "adopt: template: " + error);
        if (source) {
            const size_t nv = source->vertices.size();
            std::vector<size_t> perm(nv);
            for (size_t v = 0; v < nv; ++v) {
                perm[v] = (v * 7 + 3) % nv; // 7 and nv coprime below
            }
            check(nv % 7 != 0, "adopt: permutation");
            MedialTemplate copy = *source;
            for (size_t v = 0; v < nv; ++v) {
                copy.vertices[perm[v]] = source->vertices[v];
                if (source->vertices[v].kind != MedialTemplate::Vertex::Kind::Corner) {
                    copy.vertices[perm[v]].uv = Geometry::Point2D(1e3, -1e3);
                    copy.vertices[perm[v]].world = Geometry::Point3D(0, 0, 0);
                }
            }
            for (size_t e = 0; e < copy.edges.size(); ++e) {
                auto& edge = copy.edges[e];
                edge.a = perm[source->edges[e].a];
                edge.b = perm[source->edges[e].b];
                if (e % 2 == 1) {
                    std::swap(edge.a, edge.b);
                }
                edge.polyline.clear();
                edge.world.clear();
            }
            std::reverse(copy.edges.begin(), copy.edges.end());
            for (size_t f = 0; f < copy.faces.size(); ++f) {
                auto& verts = copy.faces[f].verts;
                for (size_t& v : verts) {
                    v = perm[v];
                }
                std::rotate(verts.begin(), verts.begin() + long(f % verts.size()), verts.end());
                if (f % 3 == 0) {
                    std::reverse(verts.begin(), verts.end());
                }
            }
            std::reverse(copy.faces.begin(), copy.faces.end());
            const MedialTemplate before = copy;
            check(libcdgbs::adoptTemplateGeometry(copy, *source, &error), "adopt: " + error);
            double worst = 0.0, ends = 0.0;
            for (size_t v = 0; v < nv; ++v) {
                worst = std::max({worst,
                                  (copy.vertices[perm[v]].uv - source->vertices[v].uv).norm(),
                                  (copy.vertices[perm[v]].world - source->vertices[v].world).norm()});
            }
            for (size_t e = 0; e < copy.edges.size(); ++e) {
                const auto& edge = copy.edges[e];
                const auto& original = source->edges[copy.edges.size() - 1 - e];
                const bool turned = edge.a != perm[original.a];
                check(edge.polyline.size() == original.polyline.size() &&
                          edge.world.size() == original.world.size() && !edge.polyline.empty(),
                      "adopt: edge path sizes");
                if (edge.polyline.size() == original.polyline.size() && !edge.polyline.empty()) {
                    ends = std::max(
                        {ends,
                         (edge.polyline.front() -
                          (turned ? original.polyline.back() : original.polyline.front()))
                             .norm(),
                         (edge.world.front() - (turned ? original.world.back() : original.world.front()))
                             .norm()});
                }
            }
            checkBelow(worst, 0.0, "adopt: vertex positions recovered");
            checkBelow(ends, 0.0, "adopt: edge paths recovered, in the edge's direction");
            // Numbering and labels of the copy stay.
            bool kept = true;
            for (size_t f = 0; f < copy.faces.size(); ++f) {
                kept = kept && copy.faces[f].verts == before.faces[f].verts;
            }
            for (size_t e = 0; e < copy.edges.size(); ++e) {
                kept = kept && copy.edges[e].a == before.edges[e].a &&
                       copy.edges[e].b == before.edges[e].b;
            }
            check(kept, "adopt: numbering kept");

            // What does not correspond is refused, and nothing is changed.
            options.depth = 4;
            const auto other = libcdgbs::buildMedialTemplate(domain, options, &error);
            MedialTemplate untouched = before;
            error.clear();
            check(other && !libcdgbs::adoptTemplateGeometry(untouched, *other, &error) &&
                      !error.empty(),
                  "adopt: another depth refused");
            MedialTemplate cornerless = before;
            for (auto& v : cornerless.vertices) {
                v.kind = MedialTemplate::Vertex::Kind::Elevated;
            }
            check(!libcdgbs::adoptTemplateGeometry(cornerless, *source, &error),
                  "adopt: no corner refused");
            // One edge of another kind.
            MedialTemplate relabelled = before;
            for (auto& e : relabelled.edges) {
                if (e.kind == MedialTemplate::Edge::Kind::Elevated) {
                    e.kind = MedialTemplate::Edge::Kind::Skeleton;
                    break;
                }
            }
            check(!libcdgbs::adoptTemplateGeometry(relabelled, *source, &error),
                  "adopt: other edge kinds refused");
            // Two vertices exchanged in one face: no longer the same structure.
            MedialTemplate twisted = before;
            std::swap(twisted.faces[2].verts[0], twisted.faces[2].verts[1]);
            const MedialTemplate twisted_before = twisted;
            check(!libcdgbs::adoptTemplateGeometry(twisted, *source, &error),
                  "adopt: another structure refused");
            bool same = true;
            for (size_t v = 0; v < nv; ++v) {
                same = same && (twisted.vertices[v].uv - twisted_before.vertices[v].uv).norm() == 0.0;
            }
            check(same, "adopt: nothing changed on refusal");
        }
    }

    // Where the lattice cannot be used (an L at depth 6: the Coons patch at
    // the reflex corner leaves the domain), the positions of the dual stay
    // and the reason is reported.
    {
        TemplateDomain domain;
        check(polygonDomain({{0, 0}, {20, 0}, {20, 8}, {8, 8}, {8, 20}, {0, 20}}, 0.6, domain),
              "dual on lattice, L: domain");
        MedialTemplateOptions options;
        options.depth = 6;
        std::string error, logged;
        options.log = [&](const std::string& message) { logged += message; };
        const auto dual = libcdgbs::buildMedialTemplate(domain, options, &error);
        options.refinement = Refinement::Lattice;
        const auto lattice = libcdgbs::buildMedialTemplate(domain, options, &error);
        options.refinement = Refinement::DualOnLattice;
        logged.clear();
        const auto both = libcdgbs::buildMedialTemplate(domain, options, &error);
        check(dual && both, "dual on lattice, L at depth 6: built");
        if (dual && both) {
            if (!lattice) {
                check(!logged.empty(), "dual on lattice, L at depth 6: fallback reported");
                check(sameStructure(*dual, *both), "dual on lattice, L at depth 6: structure");
                checkBelow(largestMove(*dual, *both), 0.0,
                           "dual on lattice, L at depth 6: the positions of the dual");
            }
            else {
                check(false, "dual on lattice: the L at depth 6 was expected to have no lattice");
            }
        }
        // At depth 4 the lattice of the L exists and is used.
        options.depth = 4;
        logged.clear();
        const auto shallow = libcdgbs::buildMedialTemplate(domain, options, &error);
        check(shallow && logged.empty(), "dual on lattice, L at depth 4: lattice used");
    }

    // On a domain with a hole the dual refinement alone is refused; with
    // the positions of the lattice it has the lattice's vertices.
    {
        HoledDomain hd;
        holedDomain(hd, {polygonLoop({{0, 0}, {10, 0}, {10, 10}, {0, 10}}),
                         {circleRibbon(8, 5, 5, 2, true)}},
                    {false, true});
        check(hd.ok, "dual on lattice, hole: domain");
        if (hd.ok) {
            MedialTemplateOptions options;
            options.depth = 4;
            std::string error, logged;
            options.log = [&](const std::string& message) { logged += message; };
            check(!libcdgbs::buildMedialTemplate(hd.domain, options, &error),
                  "dual on lattice, hole: the dual alone is refused");
            options.refinement = Refinement::Lattice;
            const auto lattice = libcdgbs::buildMedialTemplate(hd.domain, options, &error);
            options.refinement = Refinement::DualOnLattice;
            const auto both = libcdgbs::buildMedialTemplate(hd.domain, options, &error);
            check(lattice && both && logged.empty(), "dual on lattice, hole: built: " + error);
            if (lattice && both) {
                check(sortedPositions(*both) == sortedPositions(*lattice),
                      "dual on lattice, hole: positions of the lattice");
            }
        }
    }
}

// The whole pipeline in one call (TemplatePatch.hpp) gives what the steps
// give one by one.
void testPatchCall() {
    using Options = libcdgbs::TemplatePatchOptions;
    const auto squareLoop = polygonLoop({{0, 0}, {10, 0}, {10, 10}, {0, 10}});
    const auto meshPoints = [](const libcdgbs::Mesh& mesh) {
        Geometry::PointVector points;
        for (const auto v : mesh.vertices()) {
            const auto& q = mesh.point(v);
            points.push_back(Geometry::Point3D(q[0], q[1], q[2]));
        }
        return points;
    };
    const auto largest = [](const Geometry::PointVector& a, const Geometry::PointVector& b) {
        double worst = a.size() == b.size() ? 0.0 : 1e30;
        for (size_t p = 0; p < a.size() && p < b.size(); ++p) {
            worst = std::max(worst, (a[p] - b[p]).norm());
        }
        return worst;
    };

    for (int hybrid = 0; hybrid < 2; ++hybrid) {
        const std::string label = hybrid ? "patch call, hybrid" : "patch call, template";
        SurfGBS surf;
        SurfGBS::InputParams params;
        params.target_length = 0.35;
        if (hybrid) {
            params.cross_degree = 4;
            params.base_refined_mu = true;
        }
        libcdgbs::Mesh gbs_mesh;
        const bool loaded =
            surf.load_ribbons({squareLoop, {circleRibbon(8, 5, 5, 2, true)}}, params, {}, nullptr,
                              {false, true}) &&
            surf.compute_domain_boundary() && surf.compute_domain_mesh() &&
            surf.compute_local_parameters() && surf.compute_blend_functions() &&
            surf.evaluate_mesh(gbs_mesh);
        check(loaded, label + ": prepare");
        if (!loaded) {
            continue;
        }
        check(libcdgbs::templateTypeFor(surf) == MedialTemplateOptions::Type::BSpline,
              label + ": a hole makes it the B-spline type");
        Options options;
        options.depth = 4;
        options.kind = hybrid ? Options::Kind::Hybrid : Options::Kind::Template;
        libcdgbs::Mesh mesh;
        libcdgbs::TemplatePatch patch;
        std::string error;
        if (!libcdgbs::evaluateTemplatePatchMesh(surf, options, mesh, &patch, &error)) {
            check(false, label + ": " + error);
            continue;
        }
        // The steps one by one.
        Pipeline pl;
        buildPipeline(pl, surf, 4, true, label);
        libcdgbs::TemplateControlPoints cps;
        if (!pl.ok ||
            !libcdgbs::fitTemplateExterior(pl.layers, pl.blends, surf.template_boundary(), cps,
                                           nullptr, &error) ||
            !libcdgbs::placeTemplateInterior(pl.tpl, pl.layers, pl.blends, pl.domain,
                                             libcdgbs::TemplateInteriorOptions(), cps, &error)) {
            check(false, label + ": steps: " + error);
            continue;
        }
        Geometry::PointVector expected;
        if (hybrid) {
            libcdgbs::TemplateExteriorPart exterior;
            surf.gbs_exterior_part(exterior);
            expected = libcdgbs::evaluateHybridPatch(pl.blends, cps.interior, exterior);
        }
        else {
            expected = libcdgbs::evaluateTemplatePatch(pl.layers, pl.blends, cps);
        }
        checkBelow(largest(patch.points, expected), 1e-12, label + ": the same patch");
        checkBelow(largest(meshPoints(mesh), expected), 1e-12, label + ": written to the mesh");
        check(patch.type == MedialTemplateOptions::Type::BSpline &&
                  patch.tpl.vertices.size() == pl.tpl.vertices.size() &&
                  patch.exterior_fit.position_error.size() == 5,
              label + ": details");
        // The template is lifted onto the patch: a corner of the square.
        double corner_gap = 1e30;
        for (const auto& v : patch.tpl.vertices) {
            if (v.kind == MedialTemplate::Vertex::Kind::Corner) {
                corner_gap = std::min(corner_gap, (v.world - Geometry::Point3D(0, 0, 0)).norm());
            }
        }
        checkBelow(corner_gap, 1e-6, label + ": template lifted onto the patch");

        // A guide fit brings the patch closer to the GBS surface.
        const Geometry::PointVector gbs_points = meshPoints(gbs_mesh);
        Options guided = options;
        guided.interior = Options::Interior::GuideGBS;
        libcdgbs::Mesh guided_mesh;
        check(libcdgbs::evaluateTemplatePatchMesh(surf, guided, guided_mesh, nullptr, &error),
              label + ": guide fit: " + error);
        check(largest(meshPoints(guided_mesh), gbs_points) < largest(expected, gbs_points),
              label + ": the guide fit brings the patch closer to the GBS surface");

        // The guide fit with some control points fixed: fixing one at the
        // place the free fit gives it must give the free fit again.
        {
            libcdgbs::TemplateExteriorPart exterior;
            if (hybrid) {
                surf.gbs_exterior_part(exterior);
            }
            else {
                exterior = libcdgbs::templateExteriorPart(pl.layers, pl.blends, cps);
            }
            Geometry::PointVector free_fit = cps.interior, partly = cps.interior;
            std::vector<char> flags(pl.tpl.vertices.size(), 0);
            size_t held = 0;
            for (size_t v = 0; v < flags.size(); ++v) {
                if (pl.layers.layer[v] >= 2) {
                    held = v;
                }
            }
            flags[held] = 1;
            const bool fitted =
                libcdgbs::fitHybridInteriorToGuide(pl.blends, exterior, gbs_points, 0.02, free_fit,
                                                   &error);
            partly[held] = free_fit[held];
            check(fitted && libcdgbs::fitHybridInteriorToGuide(pl.blends, exterior, gbs_points, 0.02,
                                                              partly, &error, &flags),
                  label + ": guide fit with a fixed point: " + error);
            check((free_fit[held] - cps.interior[held]).norm() > 1e-6,
                  label + ": the free guide fit moves the point");
            checkBelow(largest(partly, free_fit), 1e-9,
                       label + ": fixed at the free fit's place, the fit is the free one");
            std::vector<char> wrong(flags.size() + 1, 0);
            check(!libcdgbs::fitHybridInteriorToGuide(pl.blends, exterior, gbs_points, 0.02, partly,
                                                      &error, &wrong),
                  label + ": flags of another size refused");
        }

        // Given interior control points: they stay where they are put, in
        // the smoothing and in the guide fit, and the others follow.
        {
            size_t moved = patch.tpl.vertices.size(), other = moved, outer = moved;
            for (size_t v = 0; v < patch.tpl.vertices.size(); ++v) {
                if (patch.layers.layer[v] >= 2) {
                    (moved == patch.tpl.vertices.size() ? moved : other) = v;
                }
                else {
                    outer = v;
                }
            }
            const Geometry::Point3D target = patch.cps.interior[moved] + Geometry::Vector3D(0, 0, 3);
            for (int guide = 0; guide < 2; ++guide) {
                const std::string what = label + (guide ? ": given point, guide fit" : ": given point");
                Options given = guide ? guided : options;
                given.fixed_interior = {{moved, target},
                                        {outer, Geometry::Point3D(9, 9, 9)},
                                        {patch.tpl.vertices.size() + 7, Geometry::Point3D(1, 1, 1)}};
                libcdgbs::Mesh given_mesh, free_mesh;
                libcdgbs::TemplatePatch with, without;
                const bool built =
                    libcdgbs::evaluateTemplatePatchMesh(surf, given, given_mesh, &with, &error) &&
                    libcdgbs::evaluateTemplatePatchMesh(surf, guide ? guided : options, free_mesh,
                                                        &without, &error);
                check(built, what + ": " + error);
                if (!built) {
                    continue;
                }
                checkBelow((with.cps.interior[moved] - target).norm(), 0.0, what + ": kept");
                check((with.cps.interior[other] - without.cps.interior[other]).norm() > 1e-3,
                      what + ": the others follow");
                check(largest(with.points, without.points) > 1e-2, what + ": the patch follows");
                // Entries of exterior or missing vertices change nothing.
                double exterior_change = 0.0;
                for (size_t side = 0; side < with.cps.exterior.size(); ++side) {
                    for (size_t row = 0; row < with.cps.exterior[side].size(); ++row) {
                        exterior_change = std::max(exterior_change,
                                                   largest(with.cps.exterior[side][row],
                                                           without.cps.exterior[side][row]));
                    }
                }
                checkBelow(exterior_change, 0.0, what + ": exterior untouched");
            }
        }

        // The two files of the template: polylines, and the control net.
        const std::string lines = "medial_template_test_lines.obj";
        const std::string net = "medial_template_test_net.obj";
        check(libcdgbs::writeTemplateOBJ(patch, lines, false) &&
                  libcdgbs::writeTemplateOBJ(patch, net, true),
              label + ": OBJ files written");
        size_t net_vertices = 0, net_lines = 0, polylines = 0;
        {
            std::ifstream file(net);
            std::string line;
            while (std::getline(file, line)) {
                net_vertices += line.rfind("v ", 0) == 0 ? 1 : 0;
                net_lines += line.rfind("l ", 0) == 0 ? 1 : 0;
            }
            std::ifstream other(lines);
            while (std::getline(other, line)) {
                polylines += line.rfind("l ", 0) == 0 ? 1 : 0;
            }
        }
        check(net_vertices == patch.tpl.vertices.size() && net_lines == patch.tpl.edges.size() &&
                  polylines == patch.tpl.edges.size(),
              label + ": OBJ contents");
        std::remove(lines.c_str());
        std::remove(net.c_str());

        // What is refused; the mesh is left as it was.
        Options shallow = options;
        shallow.depth = 3;
        libcdgbs::Mesh untouched;
        untouched.add_vertex(libcdgbs::Mesh::Point(1, 2, 3));
        error.clear();
        check(!libcdgbs::evaluateTemplatePatchMesh(surf, shallow, untouched, nullptr, &error) &&
                  !error.empty() && untouched.n_vertices() == 1,
              label + ": depth 3 refused");
        Options elevated = options;
        elevated.interior = Options::Interior::Elevation;
        check(!libcdgbs::evaluateTemplatePatchMesh(surf, elevated, untouched, nullptr, &error),
              label + ": depth elevation refused for the B-spline type");
        if (!hybrid) {
            Options wrong = options;
            wrong.kind = Options::Kind::Hybrid; // the ribbons have cross-degree 3
            error.clear();
            check(!libcdgbs::evaluateTemplatePatchMesh(surf, wrong, untouched, nullptr, &error) &&
                      error.find("cross-degree") != std::string::npos,
                  label + ": Hybrid refused at another cross-degree");
        }
    }

    // Bezier ribbons without a hole: the Bezier type, and depth elevation.
    {
        SurfGBS surf;
        check(prepare(surf, {squareLoop}, 0.5), "patch call, Bezier: prepare");
        check(libcdgbs::templateTypeFor(surf) == MedialTemplateOptions::Type::Bezier,
              "patch call, Bezier: type");
        Options options;
        options.depth = 5;
        options.interior = Options::Interior::Elevation;
        libcdgbs::Mesh mesh;
        libcdgbs::TemplatePatch patch;
        std::string error;
        check(libcdgbs::evaluateTemplatePatchMesh(surf, options, mesh, &patch, &error) &&
                  patch.type == MedialTemplateOptions::Type::Bezier,
              "patch call, Bezier: depth elevation: " + error);
        // Straight sides with normal cross derivatives: a planar patch.
        double off_plane = 0.0;
        for (const auto& q : patch.points) {
            off_plane = std::max(off_plane, std::abs(q[2]));
        }
        checkBelow(off_plane, 1e-9, "patch call, Bezier: planar");
        // Without local parameters there is nothing to build on.
        SurfGBS early;
        error.clear();
        check(!libcdgbs::evaluateTemplatePatchMesh(early, options, mesh, nullptr, &error) &&
                  !error.empty(),
              "patch call: refused before the parameters exist");
    }
}

// The rule of the weights mu of the template's blending functions, and mu
// on the interior rows (TemplateBlendOptions::mu, interior_mu).
void testBlendWeights() {
    using Mu = libcdgbs::TemplateBlendOptions::Mu;
    SurfGBS surf;
    check(prepare(surf, {polygonLoop(regularPolygon(5, 8.0))}, 0.5), "blend weights: prepare");
    for (int bspline = 0; bspline < 2; ++bspline) {
        for (int depth = 5; depth <= 6; ++depth) {
            const std::string label = std::string("blend weights, ") +
                                      (bspline ? "B-spline" : "Bezier") + " depth " +
                                      std::to_string(depth);
            Pipeline pl;
            buildPipeline(pl, surf, depth, bspline == 1, label);
            if (!pl.ok) {
                continue;
            }
            const size_t np = pl.domain.points.size(), n = pl.layers.rows.size();
            const auto build = [&](Mu mu, bool interior_mu) {
                libcdgbs::TemplateBlendOptions options;
                options.type = latticeOptions(depth, bspline == 1).type;
                options.mu = mu;
                options.interior_mu = interior_mu;
                std::string error;
                auto blends =
                    libcdgbs::templateBlendFunctions(pl.tpl, pl.layers, pl.domain, options, &error);
                check(bool(blends), label + ": " + error);
                return blends ? *blends : libcdgbs::TemplateBlendFunctions();
            };
            const auto fallback = build(Mu::Default, true);
            const auto corner = build(Mu::Corner, true);
            const auto refined = build(Mu::BaseRefined, true);
            const auto bare = build(Mu::BaseRefined, false);
            if (fallback.exterior.size() != n || corner.exterior.size() != n ||
                refined.exterior.size() != n || bare.exterior.size() != n) {
                continue;
            }
            // The default: the corner rule for the Bezier type, the
            // base-refined one for the B-spline type.
            const auto& natural = bspline ? refined : corner;
            check(fallback.mu == (bspline ? Mu::BaseRefined : Mu::Corner) &&
                      corner.mu == Mu::Corner && refined.mu == Mu::BaseRefined &&
                      !bare.interior_mu && refined.interior_mu,
                  label + ": the rule as resolved");
            double same = 0.0;
            for (size_t p = 0; p < np; ++p) {
                same = std::max(same, std::abs(fallback.exterior_sum[p] - natural.exterior_sum[p]) +
                                          std::abs(fallback.interior_sum[p] - natural.interior_sum[p]));
            }
            checkBelow(same, 0.0, label + ": the default is the type's own rule");

            // Base-refined: the columns of a row add up to what the four of
            // the cubic Bezier base would, (alpha (B0 + B1) + beta (B2 + B3))
            // (s) B^D_k(h). Corner: more inside the side.
            double base_error = 0.0, excess = 0.0;
            const double eps = 1e-10;
            for (size_t p = 0; p < np; ++p) {
                for (size_t i = 0; i < n; ++i) {
                    const auto clamp = [](double x) { return std::min(1.0, std::max(0.0, x)); };
                    const double s = clamp(pl.domain.s[i][p]), h = clamp(pl.domain.h[i][p]);
                    const double hm = clamp(pl.domain.h[(i + n - 1) % n][p]);
                    const double hp = clamp(pl.domain.h[(i + 1) % n][p]);
                    const double alpha = (hm < eps && h < eps) ? 0.5 : hm * hm / (hm * hm + h * h);
                    const double beta = (hp < eps && h < eps) ? 0.5 : hp * hp / (hp * hp + h * h);
                    const double first = (1 - s) * (1 - s) * (1 - s) + 3 * s * (1 - s) * (1 - s);
                    for (size_t k = 0; k < 2; ++k) {
                        double sum_refined = 0.0, sum_corner = 0.0;
                        for (size_t j = 0; j < refined.exterior[i][k].size(); ++j) {
                            sum_refined += refined.exterior[i][k][j][p];
                            sum_corner += corner.exterior[i][k][j][p];
                        }
                        // B^D_k(h), k = 0 or 1.
                        const double across = k == 0 ? std::pow(1 - h, depth)
                                                     : depth * h * std::pow(1 - h, depth - 1);
                        const double expected = (alpha * first + beta * (1.0 - first)) * across;
                        base_error = std::max(base_error, std::abs(sum_refined - expected));
                        excess = std::max(excess, sum_corner - expected);
                    }
                }
            }
            checkBelow(base_error, 1e-12, label + ": base-refined columns add up to the base's");
            check(excess > 0.05, label + ": the corner rule gives more inside a side");
            double refined_max = 0.0, corner_max = 0.0;
            for (size_t p = 0; p < np; ++p) {
                refined_max = std::max(refined_max, refined.exterior_sum[p]);
                corner_max = std::max(corner_max, corner.exterior_sum[p]);
            }
            checkBelow(refined_max, 1.0 + 1e-9, label + ": base-refined exterior sum within 1");
            // (In total the corner rule stays close to 1 here, 1.01 at
            // most: rows 0 and 1 of a template of this depth decay fast
            // in h. The excess is within the rows, as checked above.)
            check(corner_max >= refined_max, label + ": corner exterior sum not below the base-refined one");

            // mu on the interior rows: without it the exterior functions
            // are the same, the interior ones not, and they still vanish on
            // the boundary of the domain.
            double exterior_change = 0.0, interior_change = 0.0, on_boundary = 0.0;
            for (size_t p = 0; p < np; ++p) {
                exterior_change = std::max(exterior_change,
                                           std::abs(bare.exterior_sum[p] - refined.exterior_sum[p]));
                interior_change = std::max(interior_change,
                                           std::abs(bare.interior_sum[p] - refined.interior_sum[p]));
                bool boundary = false;
                for (size_t i = 0; i < n; ++i) {
                    boundary = boundary || pl.domain.h[i][p] < 1e-9;
                }
                if (boundary) {
                    on_boundary = std::max(on_boundary, std::abs(bare.interior_sum[p]));
                }
            }
            checkBelow(exterior_change, 0.0, label + ": interior mu leaves the exterior alone");
            check(interior_change > 1e-3, label + ": interior mu changes the interior functions");
            checkBelow(on_boundary, 1e-12, label + ": interior functions vanish on the boundary");
        }
    }
    // Through the one-call pipeline.
    {
        check(surf.compute_blend_functions(), "blend weights, patch call: blends");
        libcdgbs::TemplatePatchOptions options;
        options.depth = 5;
        options.type = libcdgbs::TemplatePatchOptions::Type::BSpline;
        libcdgbs::Mesh mesh_default, mesh_corner, mesh_bare;
        libcdgbs::TemplatePatch patch_default, patch_corner, patch_bare;
        std::string error;
        bool ok = libcdgbs::evaluateTemplatePatchMesh(surf, options, mesh_default, &patch_default, &error);
        options.mu = Mu::Corner;
        ok = ok && libcdgbs::evaluateTemplatePatchMesh(surf, options, mesh_corner, &patch_corner, &error);
        options.mu = Mu::Default;
        options.interior_mu = false;
        ok = ok && libcdgbs::evaluateTemplatePatchMesh(surf, options, mesh_bare, &patch_bare, &error);
        check(ok, "blend weights, patch call: " + error);
        if (ok) {
            check(patch_default.blends.mu == Mu::BaseRefined && patch_corner.blends.mu == Mu::Corner &&
                      !patch_bare.blends.interior_mu,
                  "blend weights, patch call: options reach the blending functions");
        }
    }
}

// Catmull-Clark subdivision of the control net (TemplateSubdivision.cpp).
void testSubdivision() {
    using Geometry::Point3D;
    using Geometry::Vector3D;
    // A polygon lifted to z = f(x, y): cubic Bezier ribbons whose two rows
    // lie on the graph of f (the second row 0.3 inwards).
    const auto lifted = [](const std::vector<std::array<double, 2>>& pts, double bend) {
        const auto f = [bend](double x, double y) { return bend * (x * x - y * y) + 0.05 * bend * x * y; };
        std::vector<SurfGBS::Ribbon> loop;
        for (size_t i = 0; i < pts.size(); ++i) {
            const auto& a = pts[i];
            const auto& b = pts[(i + 1) % pts.size()];
            const double dx = b[0] - a[0], dy = b[1] - a[1];
            const double len = std::sqrt(dx * dx + dy * dy);
            const double nx = -dy / len, ny = dx / len;
            Geometry::PointVector cpts;
            for (size_t c = 0; c < 4; ++c) {
                const double u = double(c) / 3.0;
                const double x = a[0] + u * dx, y = a[1] + u * dy;
                cpts.push_back({x, y, f(x, y)});
                cpts.push_back({x + 0.3 * nx, y + 0.3 * ny, f(x + 0.3 * nx, y + 0.3 * ny)});
            }
            loop.push_back(SurfGBS::Ribbon(3, 1, Geometry::DoubleVector{0, 0, 0, 0, 1, 1, 1, 1},
                                           Geometry::DoubleVector{0, 0, 1, 1}, cpts));
        }
        return loop;
    };
    // The refined mesh is a manifold of quads all turning the same way,
    // whose one-quad edges are exactly the steps of the side chains.
    const auto checkMesh = [](const libcdgbs::TemplateSubdivision& sub,
                              const std::vector<char>& closed, const std::string& label) {
        std::map<std::pair<size_t, size_t>, int> undirected;
        std::set<std::pair<size_t, size_t>> directed;
        bool oriented = true;
        for (const auto& q : sub.quads) {
            for (size_t k = 0; k < 4; ++k) {
                const size_t u = q[k], v = q[(k + 1) % 4];
                oriented = directed.insert({u, v}).second && oriented;
                undirected[std::minmax(u, v)]++;
            }
        }
        check(oriented, label + ": the quads turn the same way round");
        std::set<std::pair<size_t, size_t>> rim;
        for (size_t side = 0; side < sub.side_points.size(); ++side) {
            const auto& chain = sub.side_points[side];
            const size_t steps = closed[side] ? chain.size() : chain.size() - 1;
            for (size_t k = 0; k < steps; ++k) {
                rim.insert(std::minmax(chain[k], chain[(k + 1) % chain.size()]));
            }
        }
        bool manifold = true;
        size_t one = 0;
        for (const auto& e : undirected) {
            manifold = manifold && e.second <= 2 && (e.second == 2) != (rim.count(e.first) > 0);
            one += e.second == 1 ? 1 : 0;
        }
        check(manifold && one == rim.size(), label + ": a manifold whose rim is the side chains");
    };

    // A flat pentagon: straight sides and the plane are reproduced.
    {
        SurfGBS surf;
        check(prepare(surf, {polygonLoop(regularPolygon(5, 8.0))}, 0.5), "subdivision, flat: prepare");
        for (int bspline = 0; bspline < 2; ++bspline) {
            for (int depth = 5; depth <= 6; ++depth) {
                const std::string label = std::string("subdivision, flat ") +
                                          (bspline ? "B-spline" : "Bezier") + " depth " +
                                          std::to_string(depth);
                Pipeline pl;
                buildPipeline(pl, surf, depth, bspline == 1, label);
                if (!pl.ok) {
                    continue;
                }
                const auto boundary = surf.template_boundary();
                Geometry::PointVector net;
                libcdgbs::TemplateSubdivision sub;
                std::string error;
                const libcdgbs::TemplateSubdivisionOptions options;
                const bool ok = libcdgbs::fitSubdivisionNet(pl.tpl, pl.layers, pl.blends, pl.domain,
                                                            boundary, options, net, &error) &&
                                libcdgbs::subdivideTemplateNet(pl.tpl, pl.layers, pl.domain, net,
                                                               options, sub, &error);
                check(ok, label + ": " + error);
                if (!ok) {
                    continue;
                }
                double off_plane = 0.0;
                for (const auto& p : sub.points) {
                    off_plane = std::max(off_plane, std::abs(p[2]));
                }
                checkBelow(off_plane, 1e-9, label + ": planar");
                checkBelow(libcdgbs::subdivisionBoundaryError(sub, boundary), 1e-9,
                           label + ": straight sides reproduced");
                checkMesh(sub, std::vector<char>(5, 0), label);
                // The first round makes one quad per corner of every face,
                // every further one four of each.
                size_t corners = 0;
                for (const auto& face : pl.tpl.faces) {
                    corners += face.verts.size();
                }
                size_t expected = corners;
                for (int r = 1; r < sub.rounds; ++r) {
                    expected *= 4;
                }
                check(sub.rounds >= 2 && sub.quads.size() == expected, label + ": number of quads");
                // The corners of the domain are interpolated.
                for (size_t side = 0; side < 5; ++side) {
                    const Point3D corner = boundary.point(side, 0.0);
                    checkBelow((sub.points[sub.side_points[side].front()] - corner).norm(), 1e-12,
                               label + ": corner interpolated");
                    check(sub.side_points[side].back() ==
                              sub.side_points[(side + 1) % 5].front(),
                          label + ": the sides share their corners");
                }
            }
        }
    }

    // A curved pentagon: the boundary is approximated, the better the more
    // columns the template has; the mesh converges; the tangent plane along
    // the boundary is that of the ribbons; given control points are kept.
    {
        SurfGBS surf;
        check(prepare(surf, {lifted(regularPolygon(5, 8.0), 0.03)}, 0.5), "subdivision, curved: prepare");
        const auto boundary = surf.template_boundary();
        double previous_error = 1e30, size = 0.0;
        for (int depth = 5; depth <= 7; ++depth) {
            const std::string label = "subdivision, curved depth " + std::to_string(depth);
            Pipeline pl;
            buildPipeline(pl, surf, depth, false, label);
            if (!pl.ok) {
                continue;
            }
            Geometry::PointVector net;
            libcdgbs::TemplateSubdivision sub;
            std::string error;
            libcdgbs::TemplateSubdivisionOptions options;
            const bool ok = libcdgbs::fitSubdivisionNet(pl.tpl, pl.layers, pl.blends, pl.domain,
                                                        boundary, options, net, &error) &&
                            libcdgbs::subdivideTemplateNet(pl.tpl, pl.layers, pl.domain, net,
                                                           options, sub, &error);
            check(ok, label + ": " + error);
            if (!ok) {
                continue;
            }
            for (const auto& p : sub.points) {
                size = std::max(size, (p - sub.points.front()).norm());
            }
            checkMesh(sub, std::vector<char>(5, 0), label);
            const double boundary_error = libcdgbs::subdivisionBoundaryError(sub, boundary);
            checkBelow(boundary_error, 2e-3 * size, label + ": boundary close to the curves");
            check(boundary_error < previous_error, label + ": closer than at the depth before");
            previous_error = boundary_error;

            // The net: corners exact; row 1 leaves row 0 along the cross
            // derivative, halfway to row 2.
            double corner_error = 0.0, direction = 0.0, spacing = 0.0;
            size_t strips = 0;
            for (size_t side = 0; side < 5; ++side) {
                const auto& row0 = pl.layers.rows[side][0];
                corner_error = std::max({corner_error,
                                         (net[row0.front()] - boundary.point(side, 0.0)).norm(),
                                         (net[row0.back()] - boundary.point(side, 1.0)).norm()});
                const auto& row1 = pl.layers.rows[side][1];
                const auto& row2 = pl.layers.rows[side][2];
                if (row1.size() != row0.size() || row2.size() != row0.size()) {
                    continue;
                }
                for (size_t j = 2; j + 2 < row0.size(); ++j) {
                    const Vector3D step = net[row1[j]] - net[row0[j]];
                    // (Column j is at the node j / (m - 1) of the side.)
                    const double t = double(j) / double(row0.size() - 1);
                    Vector3D cross = boundary.cross(side, t);
                    direction = std::max(direction,
                                         std::acos(std::min(1.0, (step * cross) /
                                                                     (step.norm() * cross.norm()))));
                    spacing = std::max(spacing,
                                       std::abs(step.norm() -
                                                (net[row2[j]] - net[row0[j]]).norm() / 2.0) /
                                           step.norm());
                    ++strips;
                }
            }
            checkBelow(corner_error, 1e-12, label + ": corners of the net exact");
            check(strips > 0, label + ": rows of equal length to compare");
            checkBelow(direction, 1e-6, label + ": row 1 along the cross derivative");
            // The refined boundary is the curve the fit assumes: the uniform
            // cubic B-spline of row 0 with natural ends. Refined vertex k of
            // N lies near its point at k / (N - 1) (the more so the more
            // rounds), and far closer to it than to the clamped B-spline of
            // the same polygon.
            {
                const auto cubic = [](double x) {
                    x = std::abs(x);
                    return x >= 2 ? 0.0 : x >= 1 ? (2 - x) * (2 - x) * (2 - x) / 6 : 2.0 / 3 - x * x + x * x * x / 2;
                };
                double off_curve = 0.0;
                for (size_t side = 0; side < 5; ++side) {
                    const auto& row0 = pl.layers.rows[side][0];
                    const auto& chain = sub.side_points[side];
                    const size_t m = row0.size();
                    for (size_t k = 0; k < chain.size(); ++k) {
                        const double x = double(k) / double(chain.size() - 1) * double(m - 1);
                        Point3D p(0, 0, 0);
                        for (size_t j = 0; j < m; ++j) {
                            p += net[row0[j]] * cubic(x - double(j));
                        }
                        p += (net[row0[0]] * 2.0 - net[row0[1]]) * cubic(x + 1.0);
                        p += (net[row0[m - 1]] * 2.0 - net[row0[m - 2]]) * cubic(x - double(m));
                        off_curve = std::max(off_curve, (p - sub.points[chain[k]]).norm());
                    }
                }
                checkBelow(off_curve, 1e-4 * size, label + ": the refined boundary is the fitted curve");
            }
            // (Approximately: the last smoothing moves row 2 once more.)
            checkBelow(spacing, 0.25, label + ": row 1 about halfway to row 2");

            // One more round moves the boundary vertices only a little: the
            // refined chains converge.
            libcdgbs::TemplateSubdivision finer;
            options.rounds = sub.rounds + 1;
            check(libcdgbs::subdivideTemplateNet(pl.tpl, pl.layers, pl.domain, net, options, finer,
                                                 &error),
                  label + ": one more round: " + error);
            double moved = 0.0;
            for (size_t side = 0; side < 5; ++side) {
                const auto& coarse = sub.side_points[side];
                const auto& fine = finer.side_points[side];
                check(fine.size() == 2 * coarse.size() - 1, label + ": refined chain length");
                for (size_t k = 0; k < coarse.size() && 2 * k < fine.size(); ++k) {
                    moved = std::max(moved, (sub.points[coarse[k]] - finer.points[fine[2 * k]]).norm());
                }
            }
            checkBelow(moved, 1e-3 * size, label + ": boundary vertices settle");

            // The tangent plane along the boundary: the normals of the quads
            // at the boundary against those of the ribbons there.
            if (depth == 6) {
                std::map<std::pair<size_t, size_t>, size_t> quad_of;
                for (size_t q = 0; q < sub.quads.size(); ++q) {
                    for (size_t k = 0; k < 4; ++k) {
                        quad_of[std::minmax(sub.quads[q][k], sub.quads[q][(k + 1) % 4])] = q;
                    }
                }
                std::vector<double> angles;
                for (size_t side = 0; side < 5; ++side) {
                    const auto& chain = sub.side_points[side];
                    for (size_t k = chain.size() / 8; k + 1 < chain.size() - chain.size() / 8; ++k) {
                        const auto& q = sub.quads[quad_of.at(std::minmax(chain[k], chain[k + 1]))];
                        const Vector3D normal = (sub.points[q[2]] - sub.points[q[0]]) ^
                                                (sub.points[q[3]] - sub.points[q[1]]);
                        // The ribbon's normal at the nearest of many samples.
                        const Point3D mid = (sub.points[chain[k]] + sub.points[chain[k + 1]]) / 2.0;
                        double best = 1e30, best_t = 0.0;
                        for (int i = 0; i <= 400; ++i) {
                            const double d = (boundary.point(side, i / 400.0) - mid).norm();
                            if (d < best) {
                                best = d;
                                best_t = i / 400.0;
                            }
                        }
                        const Vector3D tangent = boundary.point(side, std::min(1.0, best_t + 1e-4)) -
                                                 boundary.point(side, std::max(0.0, best_t - 1e-4));
                        const Vector3D ribbon = tangent ^ boundary.cross(side, best_t);
                        const double c = std::abs(normal * ribbon) / (normal.norm() * ribbon.norm());
                        angles.push_back(std::acos(std::min(1.0, c)) * 180.0 / kPi);
                    }
                }
                std::sort(angles.begin(), angles.end());
                check(!angles.empty(), label + ": boundary quads found");
                if (!angles.empty()) {
                    checkBelow(angles[angles.size() / 2], 1.0,
                               label + ": median angle to the ribbon planes (degrees)");
                    checkBelow(angles.back(), 6.0,
                               label + ": largest angle to the ribbon planes (degrees)");
                }

                // A given control point of row >= 2 is kept, and the surface
                // follows it.
                size_t inner = pl.tpl.vertices.size();
                for (size_t v = 0; v < pl.tpl.vertices.size(); ++v) {
                    if (pl.layers.layer[v] >= 2) {
                        inner = v;
                    }
                }
                libcdgbs::TemplateSubdivisionOptions given;
                const Point3D target = net[inner] + Vector3D(0, 0, 1.5);
                given.fixed = {{inner, target}};
                Geometry::PointVector moved_net;
                libcdgbs::TemplateSubdivision moved_sub;
                const bool moved_ok =
                    libcdgbs::fitSubdivisionNet(pl.tpl, pl.layers, pl.blends, pl.domain, boundary,
                                                given, moved_net, &error) &&
                    libcdgbs::subdivideTemplateNet(pl.tpl, pl.layers, pl.domain, moved_net, given,
                                                   moved_sub, &error);
                check(moved_ok, label + ": given point: " + error);
                if (moved_ok) {
                    checkBelow((moved_net[inner] - target).norm(), 0.0, label + ": given point kept");
                    double change = 0.0;
                    for (size_t p = 0; p < sub.points.size() && p < moved_sub.points.size(); ++p) {
                        change = std::max(change, (sub.points[p] - moved_sub.points[p]).norm());
                    }
                    check(change > 0.1, label + ": the surface follows a given point");
                    checkBelow(std::abs(libcdgbs::subdivisionBoundaryError(moved_sub, boundary) -
                                        boundary_error),
                               1e-9, label + ": the boundary does not");
                }
            }
        }
        // A template that is too shallow is refused.
        Pipeline shallow;
        buildPipeline(shallow, surf, 4, false, "subdivision, depth 4");
        if (shallow.ok) {
            Geometry::PointVector net;
            std::string error;
            check(!libcdgbs::fitSubdivisionNet(shallow.tpl, shallow.layers, shallow.blends,
                                               shallow.domain, boundary,
                                               libcdgbs::TemplateSubdivisionOptions(), net, &error) &&
                      !error.empty(),
                  "subdivision: depth 4 refused");
        }
    }

    // A square with a round hole: the hole is a closed chain, a closed
    // cubic B-spline.
    {
        HoledDomain hd;
        holedDomain(hd, {polygonLoop({{0, 0}, {10, 0}, {10, 10}, {0, 10}}),
                         {circleRibbon(8, 5, 5, 2, true)}},
                    {false, true});
        check(hd.ok, "subdivision, hole: domain");
        if (hd.ok) {
            for (int depth = 5; depth <= 6; ++depth) {
                const std::string label = "subdivision, hole depth " + std::to_string(depth);
                Pipeline pl;
                buildPipeline(pl, hd.surf, depth, true, label);
                if (!pl.ok) {
                    continue;
                }
                const auto boundary = hd.surf.template_boundary();
                Geometry::PointVector net;
                libcdgbs::TemplateSubdivision sub;
                std::string error;
                const libcdgbs::TemplateSubdivisionOptions options;
                const bool ok = libcdgbs::fitSubdivisionNet(pl.tpl, pl.layers, pl.blends, pl.domain,
                                                            boundary, options, net, &error) &&
                                libcdgbs::subdivideTemplateNet(pl.tpl, pl.layers, pl.domain, net,
                                                               options, sub, &error);
                check(ok, label + ": " + error);
                if (!ok) {
                    continue;
                }
                checkMesh(sub, {0, 0, 0, 0, 1}, label);
                double off_plane = 0.0;
                for (const auto& p : sub.points) {
                    off_plane = std::max(off_plane, std::abs(p[2]));
                }
                checkBelow(off_plane, 1e-9, label + ": planar");
                // The hole's chain: closed, every column doubled per round.
                size_t expected = pl.layers.rows[4][0].size();
                for (int r = 0; r < sub.rounds; ++r) {
                    expected *= 2;
                }
                check(sub.side_points[4].size() == expected, label + ": closed chain length");
                // On the hole's curve (the closed B-spline of eight points
                // on the circle of radius 2 about (5, 5)), nearly.
                double lo = 1e30, hi = 0.0, radius_error = 0.0;
                for (int k = 0; k < 400; ++k) {
                    const auto q = boundary.point(4, k / 400.0);
                    lo = std::min(lo, std::hypot(q[0] - 5.0, q[1] - 5.0));
                    hi = std::max(hi, std::hypot(q[0] - 5.0, q[1] - 5.0));
                }
                for (size_t v : sub.side_points[4]) {
                    const auto& p = sub.points[v];
                    const double r = std::hypot(p[0] - 5.0, p[1] - 5.0);
                    radius_error = std::max({radius_error, lo - r, r - hi});
                }
                // (Eight columns, whose knots are not those of the ribbon:
                // an approximation, to about half a percent of the radius.)
                checkBelow(radius_error, 0.02, label + ": the hole is its curve");
                checkBelow(libcdgbs::subdivisionBoundaryError(sub, boundary), 0.03,
                           label + ": boundary close to the curves");
                // The straight sides are exact as before.
                double straight = 0.0;
                for (size_t side = 0; side < 4; ++side) {
                    for (size_t v : sub.side_points[side]) {
                        const auto& p = sub.points[v];
                        straight = std::max(straight,
                                            std::min({std::abs(p[0]), std::abs(p[1]),
                                                      std::abs(p[0] - 10.0), std::abs(p[1] - 10.0)}));
                    }
                }
                checkBelow(straight, 1e-9, label + ": straight sides reproduced");
            }
        }
    }

    // The rules themselves, on a regular 5 x 5 grid with arbitrary heights
    // after one round: the masks of the uniform bicubic B-spline in the
    // interior, those of the cubic B-spline along a side, the corners kept.
    {
        const size_t n = 5;
        MedialTemplate grid;
        grid.depth = 5;
        grid.sides = 4;
        Geometry::PointVector net;
        const auto id = [n](size_t i, size_t j) { return i * n + j; };
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j < n; ++j) {
                MedialTemplate::Vertex vertex;
                vertex.uv = Geometry::Point2D(double(i), double(j));
                if ((i == 0 || i == n - 1) && (j == 0 || j == n - 1)) {
                    vertex.kind = MedialTemplate::Vertex::Kind::Corner;
                }
                grid.vertices.push_back(vertex);
                net.push_back(Point3D(double(i) + 0.1 * std::sin(1.7 * double(j)),
                                      double(j) + 0.1 * std::cos(2.3 * double(i)),
                                      std::sin(1.3 * double(i) + 0.7) * std::cos(0.9 * double(j))));
            }
        }
        for (size_t i = 0; i + 1 < n; ++i) {
            for (size_t j = 0; j + 1 < n; ++j) {
                MedialTemplate::Face face;
                face.verts = {id(i, j), id(i + 1, j), id(i + 1, j + 1), id(i, j + 1)};
                grid.faces.push_back(face);
            }
        }
        libcdgbs::TemplateLayers layers;
        layers.rows.resize(4);
        for (size_t k = 0; k < n; ++k) {
            layers.rows[0].resize(1);
            layers.rows[1].resize(1);
            layers.rows[2].resize(1);
            layers.rows[3].resize(1);
            layers.rows[0][0].push_back(id(k, 0));
            layers.rows[1][0].push_back(id(n - 1, k));
            layers.rows[2][0].push_back(id(n - 1 - k, n - 1));
            layers.rows[3][0].push_back(id(0, n - 1 - k));
        }
        TemplateDomain domain; // one loop of all the sides
        libcdgbs::TemplateSubdivisionOptions options;
        options.rounds = 1;
        libcdgbs::TemplateSubdivision sub;
        std::string error;
        const bool ok = libcdgbs::subdivideTemplateNet(grid, layers, domain, net, options, sub, &error);
        check(ok, "subdivision rules: " + error);
        if (ok) {
            const auto nearest = [&](const Point3D& p) {
                double best = 1e30;
                for (const auto& q : sub.points) {
                    best = std::min(best, (q - p).norm());
                }
                return best;
            };
            const auto at = [&](size_t i, size_t j) { return net[id(i, j)]; };
            // Interior vertex (2, 2): (36 P + 6 edge neighbours + diagonal ones) / 64.
            const Point3D vertex =
                (at(2, 2) * 36.0 + (at(1, 2) + at(3, 2) + at(2, 1) + at(2, 3)) * 6.0 +
                 (at(1, 1) + at(3, 1) + at(1, 3) + at(3, 3))) /
                64.0;
            checkBelow(nearest(vertex), 1e-13, "subdivision rules: interior vertex mask");
            // Interior edge (2, 2)-(3, 2): (6 ends + the four beside) / 16.
            const Point3D edge = ((at(2, 2) + at(3, 2)) * 6.0 + at(2, 1) + at(3, 1) + at(2, 3) +
                                  at(3, 3)) /
                                 16.0;
            checkBelow(nearest(edge), 1e-13, "subdivision rules: interior edge mask");
            // Face (1, 1): the mean of its four vertices.
            checkBelow(nearest((at(1, 1) + at(2, 1) + at(2, 2) + at(1, 2)) / 4.0), 1e-13,
                       "subdivision rules: face point");
            // Along side 0 (j = 0): the cubic B-spline of the boundary
            // polygon, whatever the interior.
            checkBelow(nearest((at(1, 0) + at(2, 0) * 6.0 + at(3, 0)) / 8.0), 1e-13,
                       "subdivision rules: boundary vertex mask");
            checkBelow(nearest((at(2, 0) + at(3, 0)) / 2.0), 1e-13,
                       "subdivision rules: boundary edge mask");
            checkBelow(nearest(at(0, 0)), 0.0, "subdivision rules: corner kept");
            check(sub.quads.size() == 4 * 16 && sub.side_points[0].size() == 2 * n - 1,
                  "subdivision rules: sizes");
            // An edge next to the boundary, (2, 1)-(3, 1): an interior mask
            // too (the phantom row is not involved).
            checkBelow(nearest(((at(2, 1) + at(3, 1)) * 6.0 + at(2, 0) + at(3, 0) + at(2, 2) +
                                at(3, 2)) /
                               16.0),
                       1e-13, "subdivision rules: edge next to the boundary");
        }
    }

    // Through the one-call pipeline.
    {
        SurfGBS surf;
        check(prepare(surf, {lifted(regularPolygon(5, 8.0), 0.03)}, 0.5) &&
                  surf.compute_blend_functions(),
              "subdivision, patch call: prepare");
        libcdgbs::TemplatePatchOptions options;
        options.kind = libcdgbs::TemplatePatchOptions::Kind::Subdivision;
        options.depth = 6;
        libcdgbs::Mesh mesh;
        libcdgbs::TemplatePatch patch;
        std::string error;
        const bool ok = libcdgbs::evaluateTemplatePatchMesh(surf, options, mesh, &patch, &error);
        check(ok, "subdivision, patch call: " + error);
        if (ok) {
            check(mesh.n_vertices() == patch.subdivision.points.size() &&
                      mesh.n_faces() == 2 * patch.subdivision.quads.size(),
                  "subdivision, patch call: the mesh is the refined net");
            check(patch.net.size() == patch.tpl.vertices.size() &&
                      patch.points.size() == surf.meshDomain.n_vertices(),
                  "subdivision, patch call: net and lift of the domain");
            check(patch.subdivision_boundary_error > 0.0 &&
                      patch.subdivision_boundary_error < 0.05,
                  "subdivision, patch call: boundary error reported");
            // The interior control points are those of the net.
            double same = 0.0;
            for (size_t v = 0; v < patch.net.size(); ++v) {
                if (patch.layers.layer[v] >= 2) {
                    same = std::max(same, (patch.cps.interior[v] - patch.net[v]).norm());
                }
            }
            checkBelow(same, 0.0, "subdivision, patch call: control points");
        }
        options.depth = 4;
        libcdgbs::Mesh untouched;
        untouched.add_vertex(libcdgbs::Mesh::Point(1, 2, 3));
        check(!libcdgbs::evaluateTemplatePatchMesh(surf, options, untouched, nullptr, &error) &&
                  untouched.n_vertices() == 1,
              "subdivision, patch call: depth 4 refused");
    }
}

// Inputs that are refused.
void testRejections() {
    // Fewer than three sides, or missing fields.
    TemplateDomain empty;
    std::string error;
    check(!libcdgbs::buildMedialTemplate(empty, MedialTemplateOptions(), &error) &&
              !error.empty(),
          "rejections: empty domain");

    TemplateDomain domain;
    if (!polygonDomain(regularPolygon(5, 10.0), 0.8, domain)) {
        check(false, "rejections: domain");
        return;
    }
    TemplateDomain broken = domain;
    broken.h.pop_back();
    error.clear();
    check(!libcdgbs::buildMedialTemplate(broken, MedialTemplateOptions(), &error) &&
              !error.empty(),
          "rejections: missing h field");

    // Before the local parameters exist there is no template domain.
    SurfGBS early;
    SurfGBS::InputParams params;
    params.target_length = 0.8;
    early.load_ribbons({polygonLoop(regularPolygon(5, 10.0))}, params);
    TemplateDomain none;
    check(!early.template_domain(none) && none.points.empty(),
          "rejections: no parameters yet");

    // A surface mesh over other vertices is refused.
    SurfGBS surf;
    check(prepare(surf, {polygonLoop(regularPolygon(5, 10.0))}, 0.8), "rejections: prepare");
    libcdgbs::Mesh other;
    other.add_vertex(libcdgbs::Mesh::Point(0, 0, 0));
    check(!surf.template_domain(none, &other), "rejections: surface with other vertices");

    // A loop table that does not match the sides.
    const std::string table_error = "the loops of the domain do not match its sides";
    TemplateDomain mismatched = domain;
    mismatched.loops = {{0, 3, false}, {3, 1, true}}; // five sides, four listed
    error.clear();
    check(!libcdgbs::buildMedialTemplate(mismatched, MedialTemplateOptions(), &error) &&
              error == table_error,
          "rejections: loop table");
    mismatched.loops = {{0, 3, false}, {3, 2, true}}; // a periodic loop of two sides
    error.clear();
    check(!libcdgbs::buildMedialTemplate(mismatched, MedialTemplateOptions(), &error) &&
              error == table_error,
          "rejections: periodic loop with two sides");
    // More loops in the table than boundaries of the mesh.
    mismatched.loops = {{0, 4, false}, {4, 1, false}};
    error.clear();
    check(!libcdgbs::buildMedialTemplate(mismatched, MedialTemplateOptions(), &error) &&
              !error.empty(),
          "rejections: more loops than mesh boundaries");

    // A periodic side whose s does not wind once around its loop.
    HoledDomain hd;
    holedDomain(hd, {polygonLoop({{0, 0}, {10, 0}, {10, 10}, {0, 10}}),
                     {circleRibbon(8, 5, 5, 2, true)}}, {false, true});
    check(hd.ok, "rejections: holed domain");
    if (hd.ok) {
        TemplateDomain flat = hd.domain;
        for (double& value : flat.s[4]) {
            value = 0.25;
        }
        error.clear();
        check(!libcdgbs::buildMedialTemplate(flat, MedialTemplateOptions(), &error) &&
                  error.find("does not change by 1") != std::string::npos,
              "rejections: periodic s that does not wind");
        // The same domain with the hole declared as a cornered side: its
        // corner has no bisector.
        TemplateDomain cornered = hd.domain;
        cornered.loops[1].periodic = false;
        error.clear();
        check(!libcdgbs::buildMedialTemplate(cornered, MedialTemplateOptions(), &error) &&
                  !error.empty(),
              "rejections: closed side declared with a corner");
    }
}

// With the evaluated surface the template is lifted onto it.
void testLift() {
    SurfGBS surf;
    if (!prepare(surf, {polygonLoop(regularPolygon(5, 10.0))}, 0.8)) {
        check(false, "lift: prepare");
        return;
    }
    libcdgbs::Mesh mesh;
    check(surf.compute_blend_functions() && surf.evaluate_mesh(mesh), "lift: evaluation");
    TemplateDomain domain;
    if (!surf.template_domain(domain, &mesh)) {
        check(false, "lift: domain");
        return;
    }
    std::string error;
    const auto tpl = libcdgbs::buildMedialTemplate(domain, MedialTemplateOptions(), &error);
    if (!tpl) {
        check(false, "lift: " + error);
        return;
    }
    // The ribbons are planar and so is the surface: the corner vertices
    // are lifted to the polygon's corners.
    const auto corners = regularPolygon(5, 10.0);
    size_t matched = 0;
    for (const auto& v : tpl->vertices) {
        if (v.kind != MedialTemplate::Vertex::Kind::Corner) {
            continue;
        }
        for (const auto& c : corners) {
            if (std::abs(v.world[0] - c[0]) + std::abs(v.world[1] - c[1]) +
                    std::abs(v.world[2]) < 1e-6) {
                ++matched;
            }
        }
    }
    check(matched == 5, "lift: corner vertices on the surface corners");
}

} // namespace

int main() {
    testTriangleCells();
    testRegularPolygons();
    testBisectorsAlongEdges();
    testSideDistances();
    testEdits();
    testIrregular();
    testRejections();
    testLift();
    testHoles();
    testCycleSimplification();
    testLattice();
    testLayerOrder();
    testBlends();
    testControlPoints();
    testHybrid();
    testPatchCall();
    testDualOrientation();
    testDualOnLattice();
    testBlendWeights();
    testSubdivision();

    if (failures == 0) {
        std::cout << "medial_template_test: all checks passed" << std::endl;
        return 0;
    }
    std::cerr << "medial_template_test: " << failures << " check(s) failed" << std::endl;
    return 1;
}
