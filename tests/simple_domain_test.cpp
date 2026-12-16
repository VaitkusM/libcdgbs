// Regression test: the simplified domain (SimpleDomain.hpp).
//
//  1. The fit on loops with known answers: sides that curve into the domain,
//     away from it, or too little; perimeters and holes running either way.
//  2. Results that are not a domain are refused and the loops left alone.
//  3. The examples through SurfGBS with InputParams::simple_domain: the
//     samples lie on the fitted curves, keep their number and order, and the
//     patch still interpolates the boundary.
//
// Run from the tests directory (the examples are read as ../examples/...).

#include "libcdgbs/SimpleDomain.hpp"
#include "libcdgbs/SurfGBS.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

namespace {

using libcdgbs::SimpleDomain;
using libcdgbs::isValidDomain;
using libcdgbs::simplifyDomain;
using libcdgbs::SurfGBS;
using Vec3 = SimpleDomain::Vec3;
using Edge = SimpleDomain::Edge;
using Loop = SimpleDomain::Loop;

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

// n + 1 samples of the quadratic Bezier curve a, b, c at uniform parameters.
Edge bezier(const Vec3& a, const Vec3& b, const Vec3& c, std::size_t n) {
    Edge edge;
    for (std::size_t i = 0; i <= n; ++i) {
        const double u = double(i) / double(n);
        edge.push_back(a * (1 - u) * (1 - u) + b * 2 * (1 - u) * u + c * u * u);
    }
    edge.front() = a;
    edge.back() = c;
    return edge;
}

Edge line(const Vec3& a, const Vec3& c, std::size_t n) { return bezier(a, (a + c) / 2, c, n); }

// The square [0, 10]^2, counter-clockwise from the origin, whose bottom side
// is the parabola with middle control point (5, bulge): into the square for
// a positive bulge.
std::vector<Loop> square(double bulge) {
    const Vec3 a(0, 0, 0), b(10, 0, 0), c(10, 10, 0), d(0, 10, 0);
    return {{bezier(a, Vec3(5, bulge, 0), b, 20), line(b, c, 10), line(c, d, 10), line(d, a, 10)}};
}

// The loop run the other way: the sides in reverse order, each reversed.
Loop reversed(const Loop& loop) {
    Loop result;
    for (std::size_t side = loop.size(); side-- > 0;) {
        result.emplace_back(loop[side].rbegin(), loop[side].rend());
    }
    return result;
}

// A hole of `sides` sides with `per_side` + 1 samples each, on the ellipse
// with half-axes rx and ry around (cx, cy); turn = +1 counter-clockwise.
Loop ellipse(double cx, double cy, double rx, double ry, std::size_t sides, std::size_t per_side,
             double turn, double start = 0.3) {
    Loop loop(sides);
    const std::size_t n = sides * per_side;
    for (std::size_t side = 0; side < sides; ++side) {
        for (std::size_t i = 0; i <= per_side; ++i) {
            const std::size_t k = (side * per_side + i) % n;
            const double phi = start + turn * 2 * kPi * double(k) / double(n);
            loop[side].push_back(Vec3(cx + rx * std::cos(phi), cy + ry * std::sin(phi), 0));
        }
    }
    return loop;
}

double area(const Loop& loop) {
    std::vector<Vec3> q;
    for (const Edge& edge : loop) {
        for (std::size_t i = 0; i + 1 < edge.size(); ++i) { q.push_back(edge[i]); }
    }
    double a = 0;
    for (std::size_t i = 0; i < q.size(); ++i) {
        const Vec3& u = q[i];
        const Vec3& v = q[(i + 1) % q.size()];
        a += 0.5 * (u[0] * v[1] - u[1] * v[0]);
    }
    return a;
}

void testSides() {
    // Into the domain: a parabola, close to the one sampled (the fit uses
    // centripetal parameters, the samples are uniform: not the same curve).
    for (int direction = 0; direction < 2; ++direction) {
        const std::string name = direction == 0 ? "counter-clockwise square" : "clockwise square";
        std::vector<Loop> loops = square(4.0);
        if (direction == 1) { loops[0] = reversed(loops[0]); }
        const std::size_t curved = direction == 0 ? 0 : 3;
        const std::vector<Loop> before = loops;
        SimpleDomain shape;
        std::string why;
        check(simplifyDomain(loops, shape, SimpleDomain::Options(), &why), name + ": simplified (" + why + ")");
        check(shape.sides.size() == 4 && shape.holes.empty(), name + ": four sides, no holes");
        if (shape.sides.size() != 4) { continue; }
        for (std::size_t side = 0; side < 4; ++side) {
            check(shape.sides[side].parabola == (side == curved), name + ": only the curved side is a parabola");
            check(loops[0][side].size() == before[0][side].size(), name + ": the number of samples is kept");
            check(loops[0][side].front() == before[0][side].front() && loops[0][side].back() == before[0][side].back(),
                  name + ": the ends of the sides are kept exactly");
            const std::size_t n = loops[0][side].size() - 1;
            for (std::size_t i = 1; i < n; ++i) {
                checkNear((loops[0][side][i] - shape.sides[side].eval(double(i) / double(n))).norm(), 0.0, 0.0,
                          name + ": a sample is the curve at its uniform parameter");
            }
        }
        checkNear((shape.sides[curved].points[1] - Vec3(5, 4, 0)).norm(), 0.0, 0.05, name + ": the fitted control point");
        check((area(loops[0]) > 0) == (area(before[0]) > 0), name + ": the direction of the loop is kept");
        for (std::size_t side = 0; side < 4; ++side) {
            if (side == curved) { continue; }
            for (std::size_t i = 0; i < loops[0][side].size(); ++i) {
                checkNear((loops[0][side][i] - before[0][side][i]).norm(), 0.0, 1e-12, name + ": a straight side stays");
            }
        }
    }

    // Away from the domain, or by less than the threshold: a straight line.
    for (const double bulge : {-4.0, 0.9}) {
        std::vector<Loop> loops = square(bulge);
        SimpleDomain shape;
        check(simplifyDomain(loops, shape), "square with bulge " + std::to_string(bulge) + ": simplified");
        check(shape.sides.size() == 4 && !shape.sides[0].parabola,
              "square with bulge " + std::to_string(bulge) + ": the side is a straight line");
        for (std::size_t i = 0; i < loops[0][0].size(); ++i) {
            checkNear(loops[0][0][i][1], 0.0, 0.0, "the straightened side lies on its chord");
            checkNear(loops[0][0][i][0], 10.0 * double(i) / 20.0, 1e-12, "the straightened side is sampled uniformly");
        }
    }
    // Just over the threshold of 0.1 chord lengths: a parabola; and the
    // threshold is an option.
    {
        std::vector<Loop> loops = square(1.2);
        SimpleDomain shape;
        check(simplifyDomain(loops, shape) && shape.sides[0].parabola, "a bulge of 0.12 chords is a parabola");
        loops = square(1.2);
        SimpleDomain::Options options;
        options.min_bulge = 0.2;
        check(simplifyDomain(loops, shape, options) && !shape.sides[0].parabola,
              "a bulge of 0.12 chords is a line under a threshold of 0.2");
        options.min_bulge = -1.0;
        std::string why;
        check(!simplifyDomain(loops, shape, options, &why) && !why.empty(), "a negative threshold is refused");
    }
}

void testHoles() {
    for (const double turn : {1.0, -1.0}) {
        for (const std::size_t sides : {std::size_t(1), std::size_t(4)}) {
            const std::string name = std::string(turn > 0 ? "counter-clockwise" : "clockwise") + " hole of " +
                                     std::to_string(sides) + " side(s)";
            // Samples of a circle are reproduced; of an ellipse, moved onto
            // the circle of its mean radius.
            for (const double ry : {2.0, 1.5}) {
                std::vector<Loop> loops = square(0.0);
                loops.push_back(ellipse(5.0, 6.0, 2.0, ry, sides, 24 / sides, turn));
                const std::vector<Loop> before = loops;
                SimpleDomain shape;
                std::string why;
                check(simplifyDomain(loops, shape, SimpleDomain::Options(), &why), name + ": simplified (" + why + ")");
                check(shape.holes.size() == 1, name + ": one circle");
                if (shape.holes.size() != 1) { continue; }
                const SimpleDomain::Circle& circle = shape.holes[0];
                checkNear((circle.center - Vec3(5, 6, 0)).norm(), 0.0, 1e-12, name + ": centre");
                check(circle.turn == turn, name + ": the circle runs the way the loop did");
                check(circle.samples == 24, name + ": number of samples");
                check((area(loops[1]) > 0) == (area(before[1]) > 0), name + ": the direction of the loop is kept");
                check(loops[1].size() == sides, name + ": number of sides");
                check(loops[1].back().back() == loops[1].front().front(), name + ": the loop closes exactly");
                std::size_t index = 0;
                for (std::size_t side = 0; side < loops[1].size(); ++side) {
                    check(loops[1][side].size() == before[1][side].size(), name + ": the number of samples is kept");
                    check(loops[1][side].back() == loops[1][(side + 1) % sides].front(), name + ": the sides join exactly");
                    for (std::size_t i = 0; i < loops[1][side].size(); ++i, ++index) {
                        const Vec3& p = loops[1][side][i];
                        checkNear((p - circle.center).norm(), circle.radius, 1e-12, name + ": a sample is on the circle");
                        checkNear((p - circle.eval(double(index) / 24.0)).norm(), 0.0, 1e-12,
                                  name + ": a sample is at its uniform angle");
                        if (ry == 2.0) {
                            checkNear((p - before[1][side][i]).norm(), 0.0, 1e-12, name + ": samples of a circle stay");
                        }
                    }
                    --index;
                }
                if (ry == 2.0) { checkNear(circle.radius, 2.0, 1e-12, name + ": radius"); }
                else { check(circle.radius > 1.5 && circle.radius < 2.0, name + ": mean radius of the ellipse"); }
            }
        }
    }
}

void testRefused() {
    // Two sides that both curve away from the domain: two chords, no area.
    {
        const Vec3 a(0, 0, 0), b(10, 0, 0);
        std::vector<Loop> loops = {{bezier(a, Vec3(5, -6, 0), b, 16), bezier(b, Vec3(5, 6, 0), a, 16)}};
        const std::vector<Loop> before = loops;
        SimpleDomain shape;
        shape.sides.resize(3);
        std::string why;
        check(isValidDomain(loops), "the lens is a valid domain");
        check(!simplifyDomain(loops, shape, SimpleDomain::Options(), &why), "the lens of two chords is refused");
        check(!why.empty(), "... with a reason");
        check(loops == before, "... and the loops are left as they were");
        check(shape.sides.empty() && shape.holes.empty(), "... with an empty shape");
    }
    // A flat hole near the perimeter: its circle crosses the perimeter.
    {
        std::vector<Loop> loops = square(0.0);
        loops.push_back(ellipse(5.0, 1.0, 4.0, 0.5, 4, 8, 1.0));
        const std::vector<Loop> before = loops;
        SimpleDomain shape;
        std::string why;
        check(isValidDomain(loops), "the square with a flat hole is a valid domain");
        check(!simplifyDomain(loops, shape, SimpleDomain::Options(), &why), "a circle through the perimeter is refused");
        check(why.find("intersect") != std::string::npos, "... because they intersect (" + why + ")");
        check(loops == before, "... and the loops are left as they were");
    }
    // Two flat holes side by side: their circles overlap.
    {
        std::vector<Loop> loops = {{line(Vec3(0, 0, 0), Vec3(30, 0, 0), 10), line(Vec3(30, 0, 0), Vec3(30, 30, 0), 10),
                                    line(Vec3(30, 30, 0), Vec3(0, 30, 0), 10), line(Vec3(0, 30, 0), Vec3(0, 0, 0), 10)}};
        loops.push_back(ellipse(15.0, 12.0, 8.0, 1.0, 1, 32, 1.0));
        loops.push_back(ellipse(15.0, 18.0, 8.0, 1.0, 1, 32, -1.0));
        const std::vector<Loop> before = loops;
        SimpleDomain shape;
        std::string why;
        check(isValidDomain(loops), "the square with two flat holes is a valid domain");
        check(!simplifyDomain(loops, shape, SimpleDomain::Options(), &why), "overlapping circles are refused");
        check(loops == before, "... and the loops are left as they were");
    }
    // Loops that cannot be fitted at all.
    {
        SimpleDomain shape;
        std::string why;
        std::vector<Loop> none;
        check(!simplifyDomain(none, shape, SimpleDomain::Options(), &why) && !why.empty(), "no loops are refused");
        std::vector<Loop> open = square(0.0);
        open[0][1].back() = Vec3(11, 11, 0);
        check(!simplifyDomain(open, shape, SimpleDomain::Options(), &why), "sides that do not join are refused");
        std::vector<Loop> nan = square(0.0);
        nan[0][2][3][0] = std::nan("");
        check(!simplifyDomain(nan, shape, SimpleDomain::Options(), &why), "samples that are not finite are refused");
        // One side from a point back to itself.
        std::vector<Loop> closed = {ellipse(0, 0, 3, 2, 1, 24, 1.0)};
        check(!simplifyDomain(closed, shape, SimpleDomain::Options(), &why) && why.find("closed") != std::string::npos,
              "a closed side of the perimeter is refused (" + why + ")");
    }
    // isValidDomain on its own.
    {
        std::string why;
        std::vector<Loop> outside = square(0.0);
        outside.push_back(ellipse(20.0, 5.0, 2.0, 2.0, 1, 16, 1.0));
        check(!isValidDomain(outside, &why) && why.find("outside") != std::string::npos, "a hole outside the perimeter (" + why + ")");
        std::vector<Loop> nested = square(0.0);
        nested.push_back(ellipse(5.0, 5.0, 3.0, 3.0, 1, 16, 1.0));
        nested.push_back(ellipse(5.0, 5.0, 1.0, 1.0, 1, 16, 1.0));
        check(!isValidDomain(nested, &why) && why.find("inside") != std::string::npos, "a hole inside a hole (" + why + ")");
        // A bow tie.
        std::vector<Loop> bow = {{line(Vec3(0, 0, 0), Vec3(10, 10, 0), 4), line(Vec3(10, 10, 0), Vec3(10, 0, 0), 4),
                                  line(Vec3(10, 0, 0), Vec3(0, 12, 0), 4), line(Vec3(0, 12, 0), Vec3(0, 0, 0), 4)}};
        check(!isValidDomain(bow, &why) && why.find("intersects itself") != std::string::npos, "a bow tie (" + why + ")");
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

// Largest distance of the patch from the boundary samples it should pass
// through, over the boundary vertices of the domain mesh.
double boundaryError(const SurfGBS& surf) {
    double error = 0.0;
    for (std::size_t loop = 0; loop < surf.domain_boundary_vertices.size(); ++loop) {
        for (std::size_t side = 0; side < surf.domain_boundary_vertices[loop].size(); ++side) {
            for (std::size_t i = 0; i < surf.domain_boundary_vertices[loop][side].size(); ++i) {
                const auto q = surf.meshSurface.point(surf.domain_boundary_vertices[loop][side][i]);
                const Vec3 p(q[0], q[1], q[2]);
                if (!p.allFinite()) { return std::numeric_limits<double>::infinity(); }
                error = std::max(error, (p - surf.boundary_points[loop][side][i]).norm());
            }
        }
    }
    return error;
}

void testExamples() {
    struct Example {
        const char* name;
        bool simplified;      // false: the simplified loops would intersect
        std::size_t parabolas;
        std::size_t holes;
    };
    const Example examples[] = {
        {"DoubleVB.gbs", true, 4, 0},      {"H1_CBP_MLP71.mgbs", true, 2, 1}, {"Palack_V3.mgbs", false, 0, 0},
        {"Pocket.cgb", true, 3, 0},        {"Pocket6.gbp", true, 3, 0},       {"VShape.ngbs", true, 1, 0},
        {"VShape_hole.mgbs", true, 1, 1},  {"patch-1.mgbs", true, 0, 0},      {"pd-pocket.mgbs", true, 1, 0},
        {"threeloops.mlp", true, 0, 2},
    };
    for (const Example& example : examples) {
        const std::string name = example.name;
        SurfGBS::InputParams params;
        SurfGBS plain;
        check(read(plain, name, params), name + ": read");
        plain.compute_domain_boundary();
        check(!plain.simple_domain_applied && plain.simple_domain_shape.sides.empty(), name + ": not simplified unless asked");

        params.simple_domain = true;
        SurfGBS simple;
        check(read(simple, name, params), name + ": read");
        simple.compute_domain_boundary();
        check(simple.simple_domain_applied == example.simplified, name + ": simplified or not as expected");
        check(simple.simple_domain_problem.empty() == example.simplified, name + ": a reason exactly when refused");
        const auto& before = plain.domain_boundary_curves;
        const auto& after = simple.domain_boundary_curves;
        if (!example.simplified) {
            check(after == before, name + ": the developed domain is kept");
            check(simple.h_widths == plain.h_widths, name + ": and its h-widths");
            continue;
        }
        const SimpleDomain& shape = simple.simple_domain_shape;
        std::size_t parabolas = 0;
        for (const auto& side : shape.sides) { parabolas += side.parabola ? 1 : 0; }
        check(shape.sides.size() == simple.num_sides[0] && parabolas == example.parabolas, name + ": lines and parabolas");
        check(shape.holes.size() == example.holes && shape.holes.size() + 1 == simple.num_loops, name + ": circles");
        check(after.size() == before.size(), name + ": number of loops");
        check(isValidDomain(after), name + ": the simplified domain is valid");
        check(simple.loop_inward == plain.loop_inward, name + ": the loops run as before");
        check(simple.domain_boundary_params == plain.domain_boundary_params && simple.boundary_points == plain.boundary_points,
              name + ": the boundary in 3D and its parameters are untouched");
        for (std::size_t loop = 0; loop < after.size() && loop < before.size(); ++loop) {
            check(after[loop].size() == before[loop].size(), name + ": number of sides");
            std::size_t index = 0;
            for (std::size_t side = 0; side < after[loop].size() && side < before[loop].size(); ++side) {
                const Edge& edge = after[loop][side];
                check(edge.size() == before[loop][side].size(), name + ": number of samples");
                const std::size_t n = edge.size() - 1;
                for (std::size_t i = 0; i < edge.size(); ++i, ++index) {
                    if (loop == 0) {
                        if (i == 0 || i == n) { check(edge[i] == before[loop][side][i], name + ": corners stay"); }
                        checkNear((edge[i] - shape.sides[side].eval(double(i) / double(n))).norm(), 0.0, 1e-9,
                                  name + ": a perimeter sample is on its line or parabola");
                    } else {
                        const SimpleDomain::Circle& circle = shape.holes[loop - 1];
                        checkNear((edge[i] - circle.eval(double(index) / double(circle.samples))).norm(), 0.0, 1e-9,
                                  name + ": a hole sample is on its circle");
                    }
                }
                --index;
            }
        }

        // The patch over the simplified domain: defined everywhere, and
        // through the boundary as well as the one over the developed domain.
        for (SurfGBS* surf : {&plain, &simple}) {
            const bool ok = surf->compute_domain_mesh() && surf->compute_local_parameters() &&
                            surf->compute_blend_functions() && surf->evaluate_mesh(surf->meshSurface, true, SurfGBS::GBS);
            check(ok, name + ": the patch is evaluated");
        }
        bool finite = true;
        for (auto v : simple.meshSurface.vertices()) {
            const auto q = simple.meshSurface.point(v);
            finite = finite && std::isfinite(q[0]) && std::isfinite(q[1]) && std::isfinite(q[2]);
        }
        check(finite, name + ": the patch over the simplified domain is finite");
        const double plain_error = boundaryError(plain), simple_error = boundaryError(simple);
        check(simple_error <= std::max(2.0 * plain_error, 1e-4),
              name + ": boundary interpolation, " + std::to_string(simple_error) + " against " + std::to_string(plain_error));

        // simplify_domain on its own gives the same curves.
        SurfGBS manual;
        params.simple_domain = false;
        check(read(manual, name, params), name + ": read");
        manual.compute_domain_boundary();
        std::string why;
        check(manual.simplify_domain(&why) && manual.simple_domain_applied, name + ": simplify_domain (" + why + ")");
        check(manual.domain_boundary_curves == after, name + ": simplify_domain gives the same curves");
    }
}

} // namespace

int main() {
    testSides();
    testHoles();
    testRefused();
    testExamples();
    if (failures > 0) {
        std::cerr << failures << " check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "simple domain: all checks passed" << std::endl;
    return 0;
}
