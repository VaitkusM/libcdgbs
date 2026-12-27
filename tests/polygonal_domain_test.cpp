// Polygonal domains (SurfGBS::domain_type POLYGONAL and REGULAR): the two
// constructions on their own (PolygonalDomain.hpp), then on planar patches
// whose polygon is known, then on the examples.
//
// Run from the tests directory (the examples are read as ../examples/...).

#include "libcdgbs/PolygonalDomain.hpp"
#include "libcdgbs/SurfGBS.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <string>
#include <vector>

namespace {

using libcdgbs::SurfGBS;
using Vec2 = libcdgbs::PolygonalDomain::Vec2;
namespace Poly = libcdgbs::PolygonalDomain;

const double kPi = 3.14159265358979323846;

int failures = 0;

void check(bool ok, const std::string& what) {
    if (!ok) {
        ++failures;
        std::cerr << "FAILED: " << what << std::endl;
    }
}

void checkNear(double value, double expected, double tol, const std::string& what) {
    if (!(std::abs(value - expected) <= tol)) {
        ++failures;
        std::cerr << "FAILED: " << what << ": " << value << ", expected " << expected << std::endl;
    }
}

double area(const std::vector<Vec2>& p) {
    double a = 0.0;
    for (size_t k = 0; k < p.size(); ++k) {
        const Vec2& u = p[k];
        const Vec2& v = p[(k + 1) % p.size()];
        a += 0.5 * (u.x() * v.y() - u.y() * v.x());
    }
    return a;
}

// The interior angle at corner k of a counter-clockwise polygon, in (0, 2 pi).
double interior(const std::vector<Vec2>& p, size_t k) {
    const size_t n = p.size();
    const Vec2 out = p[(k + 1) % n] - p[k];
    const Vec2 back = p[(k + n - 1) % n] - p[k];
    double a = std::atan2(out.x() * back.y() - out.y() * back.x(), out.dot(back));
    return a < 0.0 ? a + 2.0 * kPi : a;
}

void constructions() {
    // Regular polygons.
    for (size_t n = 3; n <= 9; ++n) {
        const std::string name = "regular " + std::to_string(n);
        const double perimeter = 7.0 * double(n);
        const auto p = Poly::regular(n, perimeter);
        check(p.size() == n, name + ": corners");
        if (p.size() != n) { continue; }
        std::string why;
        check(Poly::simple(p, &why), name + ": simple (" + why + ")");
        Vec2 mean(0.0, 0.0);
        for (size_t k = 0; k < n; ++k) {
            checkNear((p[(k + 1) % n] - p[k]).norm(), 7.0, 1e-12, name + ": side " + std::to_string(k));
            checkNear(interior(p, k), kPi * double(n - 2) / double(n), 1e-12, name + ": angle " + std::to_string(k));
            mean += p[k];
        }
        checkNear(mean.norm(), 0.0, 1e-12, name + ": centred");
        check(area(p) > 0.0, name + ": counter-clockwise");
        checkNear(p[0].y(), 0.0, 0.0, name + ": corner 0 on the x axis");
        check(p[0].x() > 0.0, name + ": corner 0 on the positive x axis");
    }
    check(Poly::regular(2, 1.0).empty(), "regular: two sides");
    check(Poly::regular(4, 0.0).empty(), "regular: no perimeter");
    check(Poly::regular(4, -1.0).empty(), "regular: negative perimeter");

    // Angular: a polygon that closes is reproduced.
    {
        const auto p = Poly::angular({9.0, 1.0, 9.0, 1.0}, {kPi / 2, kPi / 2, kPi / 2, kPi / 2});
        check(p.size() == 4, "rectangle: corners");
        if (p.size() == 4) {
            const Vec2 expected[4] = {{0, 0}, {9, 0}, {9, 1}, {0, 1}};
            for (size_t k = 0; k < 4; ++k) { checkNear((p[k] - expected[k]).norm(), 0.0, 1e-12, "rectangle: corner " + std::to_string(k)); }
            check(Poly::simple(p), "rectangle: simple");
        }
    }
    // The angles are scaled to the sum a polygon has: four equal angles of any size give a square.
    {
        const auto p = Poly::angular({2.0, 2.0, 2.0, 2.0}, {1.9, 1.9, 1.9, 1.9});
        check(p.size() == 4, "scaled angles: corners");
        if (p.size() == 4) {
            const Vec2 expected[4] = {{0, 0}, {2, 0}, {2, 2}, {0, 2}};
            for (size_t k = 0; k < 4; ++k) { checkNear((p[k] - expected[k]).norm(), 0.0, 1e-12, "scaled angles: corner " + std::to_string(k)); }
        }
    }
    // An angle above pi: the L of a 3 x 3 square without its upper right 2 x 2.
    {
        const auto p = Poly::angular({3.0, 1.0, 2.0, 2.0, 1.0, 3.0}, {kPi / 2, kPi / 2, 3 * kPi / 2, kPi / 2, kPi / 2, kPi / 2});
        check(p.size() == 6, "L: corners");
        if (p.size() == 6) {
            const Vec2 expected[6] = {{0, 0}, {3, 0}, {3, 1}, {1, 1}, {1, 3}, {0, 3}};
            for (size_t k = 0; k < 6; ++k) { checkNear((p[k] - expected[k]).norm(), 0.0, 1e-12, "L: corner " + std::to_string(k)); }
            std::string why;
            check(Poly::simple(p, &why), "L: simple (" + why + ")");
            checkNear(area(p), 5.0, 1e-12, "L: area");
        }
    }
    // Sides that do not close: the gap is spread along the perimeter, as in
    // transfinite's DomainAngular -- here worked out by hand. Right angles,
    // sides 1, 1, 1, 2: the open polygon ends at (0, -1); corner k moves by
    // (0, 1) times the length before it over 5.
    {
        const auto p = Poly::angular({1.0, 1.0, 1.0, 2.0}, {kPi / 2, kPi / 2, kPi / 2, kPi / 2});
        check(p.size() == 4, "open: corners");
        if (p.size() == 4) {
            const Vec2 expected[4] = {{0, 0}, {1, 0.2}, {1, 1.4}, {0, 1.6}};
            for (size_t k = 0; k < 4; ++k) { checkNear((p[k] - expected[k]).norm(), 0.0, 1e-12, "open: corner " + std::to_string(k)); }
            check(Poly::simple(p), "open: simple");
        }
    }
    // Refusals.
    check(Poly::angular({1.0, 1.0}, {1.0, 1.0}).empty(), "angular: two sides");
    check(Poly::angular({1.0, 1.0, 1.0}, {1.0, 1.0}).empty(), "angular: lists of different sizes");
    check(Poly::angular({1.0, 0.0, 1.0}, {1.0, 1.0, 1.0}).empty(), "angular: a side of no length");
    check(Poly::angular({1.0, 1.0, 1.0}, {0.0, 0.0, 0.0}).empty(), "angular: no angles");

    // simple().
    {
        std::string why;
        check(!Poly::simple({{0, 0}, {1, 0}}, &why) && why.find("three") != std::string::npos, "simple: two corners (" + why + ")");
        check(!Poly::simple({{0, 0}, {10, 10}, {10, 0}, {0, 12}}, &why) && why.find("intersects itself") != std::string::npos,
              "simple: a bow tie (" + why + ")");
        check(!Poly::simple({{0, 0}, {0, 1}, {1, 1}, {1, 0}}, &why) && why.find("area") != std::string::npos,
              "simple: clockwise (" + why + ")");
        check(!Poly::simple({{0, 0}, {1, 0}, {1, 0}, {0, 1}}, &why) && why.find("no length") != std::string::npos,
              "simple: a side of no length (" + why + ")");
        check(!Poly::simple({{0, 0}, {2, 0}, {1, 0}, {1, 1}}, &why), "simple: a side folded back (" + why + ")");
        // A corner that touches another side.
        check(!Poly::simple({{0, 0}, {4, 0}, {4, 4}, {2, 0}, {0, 4}}, &why) && why.find("intersects itself") != std::string::npos,
              "simple: a corner on a side (" + why + ")");
        // A straight angle is allowed.
        check(Poly::simple({{0, 0}, {1, 0}, {2, 0}, {2, 2}, {0, 2}}, &why), "simple: a straight angle (" + why + ")");
    }
}

// A straight cubic ribbon from (x0, y0) to (x1, y1) in the plane z = 0,
// uniformly parameterized, with the cross derivative pointing to the left
// of the direction of travel (into a counter-clockwise loop).
SurfGBS::Ribbon straightRibbon(double x0, double y0, double x1, double y1) {
    const double dx = x1 - x0, dy = y1 - y0;
    const double len = std::sqrt(dx * dx + dy * dy);
    const double nx = -dy / len, ny = dx / len;
    const double depth = 0.3;
    Geometry::PointVector cpts;
    for (size_t c = 0; c < 4; ++c) {
        const double u = double(c) / 3.0;
        const double x = x0 + u * dx, y = y0 + u * dy;
        cpts.push_back({x, y, 0.0});
        cpts.push_back({x + depth * nx, y + depth * ny, 0.0});
    }
    const Geometry::DoubleVector knots_u{0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0};
    const Geometry::DoubleVector knots_v{0.0, 0.0, 1.0, 1.0};
    return SurfGBS::Ribbon(3, 1, knots_u, knots_v, cpts);
}

// The planar patch whose perimeter is the polygon `corners` (counter-clockwise).
bool planar(SurfGBS& surf, const std::vector<Vec2>& corners, SurfGBS::DomainType type, bool implicit = false) {
    std::vector<std::vector<SurfGBS::Ribbon>> ribbons(1);
    for (size_t k = 0; k < corners.size(); ++k) {
        const Vec2& a = corners[k];
        const Vec2& b = corners[(k + 1) % corners.size()];
        ribbons[0].push_back(straightRibbon(a.x(), a.y(), b.x(), b.y()));
    }
    SurfGBS::InputParams params;
    params.target_length = 0.26;
    params.merge_smooth_corners = false;
    params.domain_type = type;
    params.implicit_parameters = implicit;
    return surf.load_ribbons(ribbons, params) && surf.compute_domain_boundary();
}

bool evaluate(SurfGBS& surf) {
    return surf.compute_domain_mesh() && surf.compute_local_parameters() && surf.compute_blend_functions() &&
           surf.evaluate_mesh(surf.meshSurface, true, SurfGBS::GBS);
}

// What every polygonal domain must have: straight sides between the
// corners of domain_polygon, the samples in order along them at the
// fractions of the 3D length (within `tolerance` of the size: the
// simplified domain places them again, at uniform parameters of its
// lines), neighbours sharing their corner.
void checkPolygon(const SurfGBS& surf, const std::string& name, double tolerance = 1e-9) {
    const auto& curves = surf.domain_boundary_curves[0];
    const size_t n = curves.size();
    check(surf.domain_polygon.size() == n, name + ": one corner per side");
    if (surf.domain_polygon.size() != n) { return; }
    double size = 0.0;
    for (const auto& c : surf.domain_polygon) { size = std::max(size, c.norm()); }
    double worst_line = 0.0, worst_fraction = 0.0;
    for (size_t side = 0; side < n; ++side) {
        const Eigen::Vector3d& a = surf.domain_polygon[side];
        const Eigen::Vector3d& b = surf.domain_polygon[(side + 1) % n];
        const auto& curve = curves[side];
        const auto& points = surf.boundary_points[0][side];
        check(curve.size() == points.size(), name + ": the samples keep their number");
        check(curve.front() == a && curve.back() == b, name + ": side " + std::to_string(side) + " runs from corner to corner");
        double length = 0.0;
        for (size_t i = 1; i < points.size(); ++i) { length += (points[i] - points[i - 1]).norm(); }
        double along = 0.0;
        for (size_t i = 0; i < curve.size(); ++i) {
            if (i > 0) { along += (points[i] - points[i - 1]).norm(); }
            const Eigen::Vector3d expected = a + (along / length) * (b - a);
            worst_fraction = std::max(worst_fraction, (curve[i] - expected).norm());
            worst_line = std::max(worst_line, std::abs(curve[i].z()));
        }
    }
    checkNear(worst_fraction, 0.0, tolerance * size, name + ": samples at the fractions of the 3D length");
    checkNear(worst_line, 0.0, 0.0, name + ": in the plane");
}

void planarPatches() {
    const std::vector<Vec2> rectangle = {{0, 1}, {0, 0}, {9, 0}, {9, 1}};
    const std::vector<Vec2> ell = {{0, 0}, {3, 0}, {3, 1}, {1, 1}, {1, 3}, {0, 3}};
    const std::vector<Vec2> triangle = {{0, 0}, {4, 0}, {0, 3}};
    const std::vector<Vec2> pentagon = {{0, 0}, {4, 0}, {5, 2}, {2, 4}, {-1, 2}};
    struct Case { const char* name; const std::vector<Vec2>* corners; };
    const Case cases[] = {{"rectangle", &rectangle}, {"L", &ell}, {"triangle", &triangle}, {"pentagon", &pentagon}};
    for (const Case& c : cases) {
        const std::vector<Vec2>& corners = *c.corners;
        const size_t n = corners.size();
        double perimeter = 0.0;
        for (size_t k = 0; k < n; ++k) { perimeter += (corners[(k + 1) % n] - corners[k]).norm(); }

        SurfGBS curved;
        check(planar(curved, corners, SurfGBS::CURVED), std::string(c.name) + ": curved");
        check(curved.domain_type_applied == SurfGBS::CURVED && curved.domain_polygon.empty() && curved.domain_type_problem.empty(),
              std::string(c.name) + ": curved by default");

        // Polygonal: a planar polygon is its own domain, up to a rigid motion.
        {
            const std::string name = std::string(c.name) + ", polygonal";
            SurfGBS surf;
            check(planar(surf, corners, SurfGBS::POLYGONAL), name + ": built");
            check(surf.domain_type_applied == SurfGBS::POLYGONAL && surf.domain_type_problem.empty(), name + ": applied (" + surf.domain_type_problem + ")");
            checkPolygon(surf, name);
            if (surf.domain_polygon.size() == n) {
                for (size_t i = 0; i < n; ++i) {
                    for (size_t j = i + 1; j < n; ++j) {
                        checkNear((surf.domain_polygon[i] - surf.domain_polygon[j]).norm(), (corners[i] - corners[j]).norm(), 1e-9,
                                  name + ": distance of corners " + std::to_string(i) + " and " + std::to_string(j));
                    }
                }
                // It runs the way the developed perimeter does and lies on it:
                // for a planar patch the two are the same polygon.
                check(surf.inward_sign(0) == curved.inward_sign(0), name + ": runs the way the curved domain does");
                for (size_t k = 0; k < n; ++k) {
                    checkNear((surf.domain_polygon[k] - curved.domain_boundary_curves[0][k].front()).norm(), 0.0, 1e-6,
                              name + ": corner " + std::to_string(k) + " on the curved domain's");
                }
            }
            check(evaluate(surf), name + ": evaluated");
            double worst = 0.0;
            for (auto v : surf.meshSurface.vertices()) {
                const auto p = surf.meshSurface.point(v);
                worst = std::max(worst, std::abs(p[2]));
                if (!std::isfinite(p[0]) || !std::isfinite(p[1]) || !std::isfinite(p[2])) { worst = 1e300; }
            }
            checkNear(worst, 0.0, 1e-9, name + ": the surface is the plane");
        }

        // Regular.
        {
            const std::string name = std::string(c.name) + ", regular";
            SurfGBS surf;
            check(planar(surf, corners, SurfGBS::REGULAR), name + ": built");
            check(surf.domain_type_applied == SurfGBS::REGULAR && surf.domain_type_problem.empty(), name + ": applied (" + surf.domain_type_problem + ")");
            checkPolygon(surf, name);
            if (surf.domain_polygon.size() == n) {
                Eigen::Vector3d centre(0.0, 0.0, 0.0), curved_centre(0.0, 0.0, 0.0);
                for (size_t k = 0; k < n; ++k) {
                    centre += surf.domain_polygon[k] / double(n);
                    curved_centre += curved.domain_boundary_curves[0][k].front() / double(n);
                }
                checkNear((centre - curved_centre).norm(), 0.0, 1e-9 * perimeter, name + ": centred on the corners of the curved domain");
                for (size_t k = 0; k < n; ++k) {
                    checkNear((surf.domain_polygon[(k + 1) % n] - surf.domain_polygon[k]).norm(), perimeter / double(n), 1e-9 * perimeter,
                              name + ": side " + std::to_string(k));
                    checkNear((surf.domain_polygon[k] - centre).norm(), perimeter / double(n) / (2.0 * std::sin(kPi / double(n))),
                              1e-9 * perimeter, name + ": corner " + std::to_string(k) + " on the circle");
                }
                check(surf.inward_sign(0) == curved.inward_sign(0), name + ": runs the way the curved domain does");
            }
            check(evaluate(surf), name + ": evaluated");
            double worst = 0.0;
            for (auto v : surf.meshSurface.vertices()) {
                const auto p = surf.meshSurface.point(v);
                worst = std::max(worst, std::abs(p[2]));
                if (!std::isfinite(p[0]) || !std::isfinite(p[1]) || !std::isfinite(p[2])) { worst = 1e300; }
            }
            checkNear(worst, 0.0, 1e-9, name + ": the surface is in the plane");
        }

        // With implicit parameters the simplified domain of a polygon is the polygon.
        for (const SurfGBS::DomainType type : {SurfGBS::POLYGONAL, SurfGBS::REGULAR}) {
            const std::string name = std::string(c.name) + (type == SurfGBS::REGULAR ? ", regular" : ", polygonal") + ", implicit";
            SurfGBS surf;
            check(planar(surf, corners, type, true), name + ": built");
            check(surf.domain_type_applied == type, name + ": applied (" + surf.domain_type_problem + ")");
            check(surf.simple_domain_applied, name + ": simplified (" + surf.simple_domain_problem + ")");
            check(surf.simple_domain_shape.sides.size() == n, name + ": sides");
            bool lines = true;
            for (const auto& side : surf.simple_domain_shape.sides) { lines = lines && !side.parabola; }
            check(lines, name + ": every side a straight line");
            checkPolygon(surf, name, 1e-5);
            check(evaluate(surf) && surf.implicit_parameters_applied, name + ": evaluated");
        }
    }

    // Two sides: no polygon, the curved domain stays and says why.
    {
        // (A lens: two arcs between (0, 0) and (4, 0).)
        const auto arc = [](double x0, double x1, double bulge) {
            Geometry::PointVector cpts;
            const double dir = x1 > x0 ? 1.0 : -1.0;
            for (size_t c = 0; c < 4; ++c) {
                const double u = double(c) / 3.0;
                const double x = x0 + u * (x1 - x0);
                const double y = bulge * 4.0 * u * (1.0 - u);
                cpts.push_back({x, y, 0.0});
                cpts.push_back({x, y + 0.3 * dir, 0.0});
            }
            return SurfGBS::Ribbon(3, 1, Geometry::DoubleVector{0, 0, 0, 0, 1, 1, 1, 1}, Geometry::DoubleVector{0, 0, 1, 1}, cpts);
        };
        std::vector<std::vector<SurfGBS::Ribbon>> ribbons(1);
        ribbons[0].push_back(arc(0.0, 4.0, -1.0));
        ribbons[0].push_back(arc(4.0, 0.0, 1.0));
        SurfGBS::InputParams params;
        params.target_length = 0.26;
        params.merge_smooth_corners = false;
        SurfGBS curved, surf;
        check(curved.load_ribbons(ribbons, params) && curved.compute_domain_boundary(), "lens: curved");
        params.domain_type = SurfGBS::REGULAR;
        check(surf.load_ribbons(ribbons, params) && surf.compute_domain_boundary(), "lens: built");
        check(surf.domain_type == SurfGBS::REGULAR && surf.domain_type_applied == SurfGBS::CURVED && surf.domain_polygon.empty(),
              "lens: the curved domain stays");
        check(surf.domain_type_problem.find("three sides") != std::string::npos, "lens: why (" + surf.domain_type_problem + ")");
        check(surf.domain_boundary_curves == curved.domain_boundary_curves, "lens: the very curves of the curved domain");
    }
}

bool read(SurfGBS& surf, const std::string& name, const SurfGBS::InputParams& params) {
    const std::string file = "../examples/" + name;
    const auto ends = [&](const std::string& ext) {
        return name.size() >= ext.size() && name.compare(name.size() - ext.size(), ext.size(), ext) == 0;
    };
    if (ends(".mgbs")) { return surf.readMGBS(file, params); }
    if (ends(".ngbs")) { return surf.readNGBS(file, params); }
    if (ends(".gbs")) { return surf.readGBS(file, params); }
    if (ends(".cgb")) { return surf.readCGB(file, params); }
    if (ends(".gbp")) { return surf.readGBP(file, params); }
    if (ends(".mlp")) { return surf.readMLP(file, params); }
    return false;
}

void examples() {
    const char* names[] = {"DoubleVB.gbs", "H1_CBP_MLP71.mgbs", "Palack_V3.mgbs", "Pocket.cgb", "Pocket6.gbp",
                           "VShape.ngbs", "VShape_hole.mgbs", "patch-1.mgbs", "pd-pocket.mgbs", "threeloops.mlp"};
    size_t applied = 0, refused = 0;
    for (const char* example : names) {
        SurfGBS::InputParams params;
        params.target_length = 6.0;
        SurfGBS curved;
        if (!read(curved, example, params)) { check(false, std::string(example) + ": read"); continue; }
        check(curved.compute_domain_boundary(), std::string(example) + ": curved");
        for (const SurfGBS::DomainType type : {SurfGBS::POLYGONAL, SurfGBS::REGULAR}) {
            const std::string name = std::string(example) + (type == SurfGBS::REGULAR ? ", regular" : ", polygonal");
            params.domain_type = type;
            SurfGBS surf;
            check(read(surf, example, params) && surf.compute_domain_boundary(), name + ": built");
            const bool possible = surf.num_loops == 1 && surf.num_sides[0] >= 3;
            if (!possible || surf.domain_type_applied == SurfGBS::CURVED) {
                // No polygon: the curved domain, untouched, and the reason.
                // (REGULAR never fails where a polygon is possible.)
                check(!possible || type == SurfGBS::POLYGONAL, name + ": a regular polygon wherever one is possible (" + surf.domain_type_problem + ")");
                check(surf.domain_type_applied == SurfGBS::CURVED && surf.domain_polygon.empty() && !surf.domain_type_problem.empty(),
                      name + ": refused with a reason");
                check(surf.domain_boundary_curves == curved.domain_boundary_curves, name + ": the curves of the curved domain");
                if (surf.num_loops > 1) { check(surf.domain_type_problem.find("holes") != std::string::npos, name + ": why (" + surf.domain_type_problem + ")"); }
                std::cout << name << ": curved (" << surf.domain_type_problem << ")" << std::endl;
                ++refused;
                continue;
            }
            ++applied;
            check(surf.domain_type_applied == type, name + ": applied");
            checkPolygon(surf, name);
            check(surf.inward_sign(0) == curved.inward_sign(0), name + ": runs the way the curved domain does");
            // Polygonal: the sides have the lengths of the boundary but for the closing of the gap.
            double perimeter3d = 0.0, perimeter2d = 0.0;
            const size_t n = surf.num_sides[0];
            for (size_t side = 0; side < n; ++side) {
                const auto& points = surf.boundary_points[0][side];
                for (size_t i = 1; i < points.size(); ++i) { perimeter3d += (points[i] - points[i - 1]).norm(); }
                perimeter2d += (surf.domain_polygon[(side + 1) % n] - surf.domain_polygon[side]).norm();
            }
            if (type == SurfGBS::REGULAR) { checkNear(perimeter2d, perimeter3d, 1e-9 * perimeter3d, name + ": perimeter"); }
            std::cout << name << ": " << n << " sides, perimeter " << perimeter2d << " (boundary " << perimeter3d << ")" << std::endl;
            // The patch over it interpolates the boundary.
            const bool ok = evaluate(surf);
            check(ok, name + ": evaluated");
            if (!ok) { continue; }
            double worst = 0.0;
            for (size_t side = 0; side < n; ++side) {
                const auto& vertices = surf.domain_boundary_vertices[0][side];
                const auto& points = surf.boundary_points[0][side];
                check(vertices.size() == points.size(), name + ": boundary vertices");
                for (size_t i = 0; i < vertices.size() && i < points.size(); ++i) {
                    const auto p = surf.meshSurface.point(vertices[i]);
                    worst = std::max(worst, (Eigen::Vector3d(p[0], p[1], p[2]) - points[i]).norm());
                }
            }
            checkNear(worst, 0.0, 1e-6 * perimeter3d, name + ": the surface interpolates the boundary");
            bool finite = true;
            for (auto v : surf.meshSurface.vertices()) {
                const auto p = surf.meshSurface.point(v);
                finite = finite && std::isfinite(p[0]) && std::isfinite(p[1]) && std::isfinite(p[2]);
            }
            check(finite, name + ": finite");
        }
    }
    check(applied >= 4, "examples: polygons were made (" + std::to_string(applied) + ")");
    check(refused >= 2, "examples: patches with holes were refused (" + std::to_string(refused) + ")");
}

} // namespace

int main() {
    constructions();
    planarPatches();
    examples();
    if (failures) {
        std::cerr << failures << " check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "polygonal domain test passed" << std::endl;
    return 0;
}
