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
// with both metrics; the rejected inputs; and the lift onto the surface.

#include "libcdgbs/MedialTemplate.hpp"
#include "libcdgbs/SurfGBS.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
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

// The template is a cell complex of a disc: every edge of the edge list is
// a face side used once (boundary) or twice (interior), every face side is
// in the edge list, V - E + F = 1, and the domain corners are vertices.
void checkComplex(const MedialTemplate& tpl, const std::string& label) {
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
    check(long(tpl.vertices.size()) - long(tpl.edges.size()) + long(tpl.faces.size()) == 1,
          label + ": Euler characteristic of a disc");
    // Depth d has at least d boundary edges per side (more where several
    // skeleton edges send feet to the side).
    check(boundary >= size_t(tpl.depth) * tpl.sides, label + ": boundary edge count");
    size_t corners = 0;
    for (const auto& v : tpl.vertices) {
        corners += v.kind == MedialTemplate::Vertex::Kind::Corner ? 1 : 0;
    }
    check(corners == tpl.sides, label + ": one corner vertex per side");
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

    // Domains with holes are not handled yet.
    SurfGBS holed;
    const std::vector<std::array<double, 2>> outer{{0, 0}, {10, 0}, {10, 10}, {0, 10}};
    const std::vector<std::array<double, 2>> inner{{4, 6}, {6, 6}, {6, 4}, {4, 4}};
    if (prepare(holed, {polygonLoop(outer), polygonLoop(inner)}, 0.5)) {
        check(!holed.template_domain(none) && none.points.empty(), "rejections: hole");
    }
    else {
        check(false, "rejections: holed domain");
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
    testSideDistances();
    testEdits();
    testIrregular();
    testRejections();
    testLift();

    if (failures == 0) {
        std::cout << "medial_template_test: all checks passed" << std::endl;
        return 0;
    }
    std::cerr << "medial_template_test: " << failures << " check(s) failed" << std::endl;
    return 1;
}
