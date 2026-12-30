// Regression test: the simplified domain (SimpleDomain.hpp).
//
//  1. The fit on loops with known answers: sides that curve into the domain,
//     away from it, or too little; perimeters and holes running either way.
//  2. Results that are not a domain are refused and the loops left alone.
//  3. The examples through SurfGBS with InputParams::simple_domain: the
//     samples lie on the fitted curves, keep their number and order, and the
//     patch still interpolates the boundary.
//
//  4. The implicit local parameters: values with known answers, the limits
//     on the boundary, perimeters running either way, h-widths and pullback;
//     and the examples through SurfGBS with InputParams::implicit_parameters.
//
// Run from the tests directory (the examples are read as ../examples/...).

#include "libcdgbs/SimpleDomain.hpp"
#include "libcdgbs/SurfGBS.hpp"

#include "../src/SmoothStep.hpp"
#include "../src/StraightenedArc.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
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

// The tests of this file were written for the holes as circles, with the
// weight 1 / d^2 of a hole (and the root in its h) and with the far sides
// brought nearer by the pullback: the options that say so. The first two
// are no longer the defaults. (The elliptic holes, the weight with a
// partner and the far sides by depth: hole_test.cpp.)
SimpleDomain::ParameterOptions formerOptions() {
    SimpleDomain::ParameterOptions options;
    options.hole_weight = SimpleDomain::HoleWeight::Square;
    options.far_sides = SimpleDomain::FarSides::Pullback;
    return options;
}

SimpleDomain::Options formerDomain() {
    SimpleDomain::Options options;
    options.min_ellipse = std::numeric_limits<double>::infinity();
    return options;
}

SurfGBS::InputParams formerParams() {
    SurfGBS::InputParams params;
    params.simple_domain_min_ellipse = std::numeric_limits<double>::infinity();
    params.implicit_hole_weight = SimpleDomain::HoleWeight::Square;
    params.implicit_far_sides = SimpleDomain::FarSides::Pullback;
    return params;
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
        check(simplifyDomain(loops, shape, formerDomain(), &why), name + ": simplified (" + why + ")");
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

    // Out of the domain by enough: a reversed parabola (testReversed has more).
    {
        std::vector<Loop> loops = square(-4.0);
        SimpleDomain shape;
        check(simplifyDomain(loops, shape) && shape.sides.size() == 4 && shape.sides[0].parabola && shape.sides[0].reversed(shape.perimeter_inward) &&
                  shape.repairs.empty(),
              "square with bulge -4: the side is a reversed parabola, as it is");
        checkNear((shape.sides[0].points[1] - Vec3(5, -4, 0)).norm(), 0.0, 0.1, "... with the control point of the side, as the fit gives it");
    }
    // Into the domain by less than the threshold, or out of it by very little: a straight line.
    for (const double bulge : {-0.05, 0.9}) {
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
        SimpleDomain::Options options = formerDomain();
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
                check(simplifyDomain(loops, shape, formerDomain(), &why), name + ": simplified (" + why + ")");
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
        // (Without reversed parabolas. With them it is two of those: testReversed.)
        SimpleDomain::Options straight = formerDomain();
        straight.min_reverse_bulge = std::numeric_limits<double>::infinity();
        check(!simplifyDomain(loops, shape, straight, &why), "the lens of two chords is refused");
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
        check(!simplifyDomain(loops, shape, formerDomain(), &why), "a circle through the perimeter is refused");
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
        check(!simplifyDomain(loops, shape, formerDomain(), &why), "overlapping circles are refused");
        check(loops == before, "... and the loops are left as they were");
    }
    // Loops that cannot be fitted at all.
    {
        SimpleDomain shape;
        std::string why;
        std::vector<Loop> none;
        check(!simplifyDomain(none, shape, formerDomain(), &why) && !why.empty(), "no loops are refused");
        std::vector<Loop> open = square(0.0);
        open[0][1].back() = Vec3(11, 11, 0);
        check(!simplifyDomain(open, shape, formerDomain(), &why), "sides that do not join are refused");
        std::vector<Loop> nan = square(0.0);
        nan[0][2][3][0] = std::nan("");
        check(!simplifyDomain(nan, shape, formerDomain(), &why), "samples that are not finite are refused");
        // One side from a point back to itself.
        std::vector<Loop> closed = {ellipse(0, 0, 3, 2, 1, 24, 1.0)};
        check(!simplifyDomain(closed, shape, formerDomain(), &why) && why.find("closed") != std::string::npos,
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
        std::size_t reversed;  // of them: bulging out of the domain
        std::size_t holes;
    };
    // (Every example is simplified: Palack_V3, whose sides would cross as straight lines,
    // with two reversed parabolas.)
    const Example examples[] = {
        {"DoubleVB.gbs", true, 7, 3, 0},      {"H1_CBP_MLP71.mgbs", true, 3, 1, 1}, {"Palack_V3.mgbs", true, 3, 2, 1},
        {"Pocket.cgb", true, 4, 1, 0},        {"Pocket6.gbp", true, 3, 0, 0},       {"VShape.ngbs", true, 4, 3, 0},
        {"VShape_hole.mgbs", true, 4, 3, 1},  {"patch-1.mgbs", true, 4, 4, 0},      {"pd-pocket.mgbs", true, 6, 5, 0},
        {"threeloops.mlp", true, 0, 0, 2},
    };
    for (const Example& example : examples) {
        const std::string name = example.name;
        SurfGBS::InputParams params = formerParams();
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
        std::size_t parabolas = 0, turned = 0;
        for (const auto& side : shape.sides) {
            parabolas += side.parabola ? 1 : 0;
            turned += side.reversed(shape.perimeter_inward) ? 1 : 0;
        }
        check(shape.sides.size() == simple.num_sides[0] && parabolas == example.parabolas && turned == example.reversed,
              name + ": lines and parabolas (" + std::to_string(parabolas) + ", " + std::to_string(turned) + " reversed)");
        check(shape.repairs.empty(), name + ": no reversed parabola needs a repair");
        for (std::size_t side = 0; side < shape.sides.size(); ++side) { check(shape.acceptable(side), name + ": every side is acceptable"); }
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

using Params = std::vector<std::vector<double> >;
using Distance = SimpleDomain::Distance;

void testParameters() {
    const std::vector<SimpleDomain::HWidth> none;
    // The square [0, 10]^2 of straight sides: every distance is elementary.
    for (int direction = 0; direction < 2; ++direction) {
        const std::string name = direction == 0 ? "square" : "clockwise square";
        std::vector<Loop> loops = square(0.0);
        if (direction == 1) { loops[0] = reversed(loops[0]); }
        SimpleDomain shape;
        check(shape.fit(loops), name + ": fitted");
        check(shape.perimeter_inward == (direction == 0 ? 1.0 : -1.0), name + ": which side the domain is on");
        // Side k of the counter-clockwise square is side 3 - k of the other.
        const auto side = [&](std::size_t k) { return direction == 0 ? k : 3 - k; };
        for (const Distance distance : {Distance::Euclidean, Distance::Algebraic, Distance::Radial}) {
            SimpleDomain::ParameterOptions options = formerOptions();
            options.distance = distance;
            Params s, h;
            check(shape.computeParameters(Vec3(5, 5, 0), none, {}, options, s, h), name + ": parameters at the centre");
            check(s.size() == 1 && h.size() == 1 && s[0].size() == 4 && h[0].size() == 4, name + ": four pairs");
            for (std::size_t i = 0; i < 4 && s[0].size() == 4; ++i) {
                checkNear(s[0][i], 0.5, 1e-15, name + ": s at the centre");
                checkNear(h[0][i], 0.5, 1e-15, name + ": h at the centre");
            }
            // (2, 3): distances 3 (bottom), 8 (right), 7 (top), 2 (left).
            check(shape.computeParameters(Vec3(2, 3, 0), none, {}, options, s, h), name + ": parameters at (2, 3)");
            const double d[4] = {3, 8, 7, 2};
            double w[4], sum = 0;
            for (int j = 0; j < 4; ++j) { w[j] = 1 / (d[(j + 3) % 4] * d[j]); sum += w[j]; }
            for (std::size_t k = 0; k < 4 && s[0].size() == 4; ++k) {
                // Along its own direction: s from the previous towards the next
                // side; reversed, previous and next change places.
                const double forward = d[(k + 3) % 4] / (d[(k + 3) % 4] + d[(k + 1) % 4]);
                checkNear(s[0][side(k)], direction == 0 ? forward : 1 - forward, 1e-14, name + ": s at (2, 3)");
                checkNear(h[0][side(k)], 1 - (w[k] + w[(k + 1) % 4]) / sum, 1e-14, name + ": h at (2, 3)");
            }
            // On the bottom side, at x = 4: h is 0 there, the neighbours have
            // s and 1 - s of it, the far side 1.
            SimpleDomain::On on;
            on.side = side(0);
            on.u = direction == 0 ? 0.4 : 0.6;
            check(shape.computeParameters(Vec3(4, 0, 0), none, {}, options, s, h, &on), name + ": on a side");
            if (s[0].size() == 4) {
                check(h[0][side(0)] == 0.0, name + ": h is exactly 0 on the side");
                checkNear(s[0][side(0)], direction == 0 ? 0.4 : 0.6, 1e-15, name + ": s on the side");
                checkNear(h[0][side(3)], 0.4, 1e-15, name + ": h of the previous side");
                checkNear(h[0][side(1)], 0.6, 1e-15, name + ": h of the next side");
                checkNear(h[0][side(2)], 1.0, 1e-15, name + ": h of the far side");
            }
            // The same without being told: the distance is zero anyway here.
            Params s2, h2;
            check(shape.computeParameters(Vec3(4, 0, 0), none, {}, options, s2, h2) && s2 == s && h2 == h,
                  name + ": the same without the hint, on an exact zero");
            // At the corner (0, 0), where the bottom side begins.
            on.u = direction == 0 ? 0.0 : 1.0;
            check(shape.computeParameters(Vec3(0, 0, 0), none, {}, options, s, h, &on), name + ": at a corner");
            if (s[0].size() == 4) {
                check(h[0][side(0)] == 0.0 && h[0][side(3)] == 0.0, name + ": h of both sides is 0 at their corner");
                check(h[0][side(1)] == 1.0 && h[0][side(2)] == 1.0, name + ": h of the others is 1");
                check(s[0][side(0)] == (direction == 0 ? 0.0 : 1.0) && s[0][side(3)] == (direction == 0 ? 1.0 : 0.0),
                      name + ": s at the corner");
            }
        }
        // Arguments that do not fit.
        Params s, h;
        check(!shape.computeParameters(Vec3(5, 5, 0), {{1.0, 1.0}}, {}, {}, s, h), name + ": too few h-widths are refused");
        check(!shape.computeParameters(Vec3(5, 5, 0), none, {1}, {}, s, h), name + ": sides of a hole that is not there");
        SimpleDomain::ParameterOptions negative = formerOptions();
        negative.pullback = -1.0;
        check(!shape.computeParameters(Vec3(5, 5, 0), none, {}, negative, s, h), name + ": a negative pullback is refused");
    }

    // A parabola: h is 0 on it and grows away from it, whichever way the
    // distance is measured; near the arc the three are alike.
    {
        std::vector<Loop> loops = square(4.0);
        SimpleDomain shape;
        check(shape.fit(loops) && shape.sides[0].parabola, "square with a parabola: fitted");
        const Vec3 apex = shape.sides[0].eval(0.5);
        double previous[3] = {0, 0, 0};
        for (const double step : {0.0, 0.01, 0.5, 2.0}) {
            int k = 0;
            for (const Distance distance : {Distance::Euclidean, Distance::Algebraic, Distance::Radial}) {
                SimpleDomain::ParameterOptions options = formerOptions();
                options.distance = distance;
                Params s, h;
                SimpleDomain::On on;
                on.u = 0.5;
                check(shape.computeParameters(apex + Vec3(0, step, 0), none, {}, options, s, h, step == 0 ? &on : nullptr),
                      "parabola: parameters above the apex");
                if (h[0].size() != 4) { continue; }
                if (step == 0) { check(h[0][0] == 0.0, "parabola: h is 0 on the arc"); }
                else { check(h[0][0] > previous[k] && h[0][0] < 1.0, "parabola: h grows away from the arc"); }
                checkNear(s[0][0], 0.5, 0.02, "parabola: s above the apex");
                previous[k++] = h[0][0];
            }
            if (step == 0.01) {
                // (The implicit equation is scaled to 1 at unit distance on
                // average over three points of the arc, not at each.)
                checkNear(previous[1], previous[0], 0.3 * previous[0], "parabola: algebraic and Euclidean are alike near the arc");
                checkNear(previous[2], previous[0], 0.05 * previous[0], "parabola: radial and Euclidean agree near the arc");
            }
        }
        // h-widths and pullback. On a four-sided perimeter the only side
        // that is neither the side nor a neighbour is the opposite one.
        const Vec3 p(3, 6, 0);
        Params s, h, sw, hw, sp, hp;
        SimpleDomain::ParameterOptions options = formerOptions();
        check(options.distance == Distance::Radial && options.pullback == 2.0, "the defaults: radial, pullback 2");
        check(SurfGBS::InputParams().implicit_distance == Distance::Radial && SurfGBS::InputParams().implicit_pullback == 2.0,
              "the defaults of InputParams: radial, pullback 2");
        options.distance = Distance::Algebraic;
        options.pullback = 0.0;
        std::vector<SimpleDomain::HWidth> widths(4, SimpleDomain::HWidth{1.0, 1.0});
        check(shape.computeParameters(p, none, {}, options, s, h) && shape.computeParameters(p, widths, {}, options, sw, hw),
              "widths of 1");
        check(s == sw && h == hw, "widths of 1 are no widths");
        options.pullback = 2.0;
        check(shape.computeParameters(p, widths, {}, options, sp, hp) && hp == h, "pullback has no effect without a width below 1");
        options.pullback = 0.0;
        widths[1] = {0.5, 0.25};
        check(shape.computeParameters(p, widths, {}, options, sw, hw), "a width below 1");
        check(sw == s, "h-widths do not change s");
        check(hw[0][0] == h[0][0] && hw[0][2] == h[0][2] && hw[0][3] == h[0][3], "nor the h of the other sides");
        check(hw[0][1] != h[0][1] && hw[0][1] > 0 && hw[0][1] < 1, "but the h of their side");
        options.pullback = 2.0;
        check(shape.computeParameters(p, widths, {}, options, sp, hp), "pullback");
        check(sp == s && hp[0][0] == h[0][0] && hp[0][2] == h[0][2] && hp[0][3] == h[0][3], "pullback: only the side with a width");
        check(hp[0][1] > hw[0][1] && hp[0][1] < 1, "pullback: h of that side is larger");
        // The same with what the parameters are formed from.
        {
            Params sd, hd, s0, h0;
            SimpleDomain::ParameterDetails pulled, plain;
            check(shape.computeParameters(p, widths, {}, options, sd, hd, nullptr, &pulled) && sd == sp && hd == hp,
                  "details: the parameters are the same with them");
            options.pullback = 0.0;
            check(shape.computeParameters(p, widths, {}, options, s0, h0, nullptr, &plain), "details without pullback");
            options.pullback = 2.0;
            check(pulled.distance.size() == 4 && pulled.distance == plain.distance, "details: four plain distances, whatever the pullback");
            check(pulled.views.size() == 1 && pulled.views[0].size() == 4, "details: a view per side");
            if (pulled.views.size() == 1 && pulled.views[0].size() == 4 && plain.views.size() == 1 && plain.views[0].size() == 4) {
                // Side 0 has no width below 1: the four sides from itself on.
                const auto& whole = pulled.views[0][0];
                bool same = whole.size() == 4;
                for (std::size_t k = 0; same && k < 4; ++k) {
                    same = whole[k].loop == 0 && whole[k].side == k && whole[k].from == 0 && whole[k].to == 1 &&
                           whole[k].distance == pulled.distance[k];
                }
                check(same, "details: an uncut view has the plain distances");
                // Side 1, widths {0.5, 0.25}: side 2 cut at 0.25, side 0 at 0.5.
                const auto& view = pulled.views[0][1];
                const auto& without = plain.views[0][1];
                const std::size_t sides[6] = {1, 2, 2, 3, 0, 0};
                const double from[6] = {0, 0, 0.25, 0, 0, 0.5}, to[6] = {1, 0.25, 1, 1, 0.5, 1};
                bool pieces = view.size() == 6 && without.size() == 6;
                for (std::size_t k = 0; pieces && k < 6; ++k) {
                    pieces = view[k].side == sides[k] && view[k].from == from[k] && view[k].to == to[k];
                }
                check(pieces, "details: the neighbours are cut at the widths");
                if (pieces) {
                    double sum = 0;
                    for (const auto& entry : view) { sum += entry.weight; }
                    checkNear(sum, 1.0, 1e-12, "details: the weights add up to 1");
                    checkNear(1 - (view[0].weight + view[1].weight), hp[0][1], 1e-12, "details: h from the first two weights");
                    checkNear(view[1].weight, 1 / (view[0].distance * view[1].distance) /
                              (1 / (view[5].distance * view[0].distance) + 1 / (view[0].distance * view[1].distance) +
                               1 / (view[1].distance * view[2].distance) + 1 / (view[2].distance * view[3].distance) +
                               1 / (view[3].distance * view[4].distance) + 1 / (view[4].distance * view[5].distance)),
                              1e-12, "details: a weight is 1 / (d before * d), as a share");
                    // Only the opposite side is pulled back.
                    bool only = true;
                    for (std::size_t k = 0; k < 6; ++k) { only = only && (k == 3 || view[k].distance == without[k].distance); }
                    check(only && view[3].distance < without[3].distance && without[3].distance == pulled.distance[3],
                          "details: the pullback shortens the distance of the far side only");
                }
            }
        }
        // The point on the next side of side 1, beyond its width: h of side 1
        // is 1 there, within it between 0 and 1.
        SimpleDomain::On on;
        on.side = 2;
        on.u = 0.5;
        check(shape.computeParameters(shape.sides[2].eval(0.5), widths, {}, options, sp, hp, &on), "beyond the width");
        check(hp[0][2] == 0.0, "beyond the width: on its own side");
        checkNear(hp[0][1], 1.0, 1e-15, "beyond the width: h of the side with the width is 1");
        on.u = 0.125;
        check(shape.computeParameters(shape.sides[2].eval(0.125), widths, {}, options, sp, hp, &on), "within the width");
        checkNear(hp[0][1], 0.5, 1e-12, "within the width: h rises from 0 to 1 over it");
    }

    // A hole: one pair for all its sides, s by the angle the way the loop runs.
    for (const double turn : {1.0, -1.0}) {
        const std::string name = turn > 0 ? "counter-clockwise hole" : "clockwise hole";
        std::vector<Loop> loops = square(0.0);
        loops.push_back(ellipse(5.0, 5.0, 2.0, 2.0, 2, 12, turn, 0.0));
        SimpleDomain shape;
        check(shape.fit(loops), name + ": fitted");
        Params s, h;
        // A quarter turn counter-clockwise from the start, 1 away from the circle.
        check(shape.computeParameters(Vec3(5, 8, 0), {}, {2}, formerOptions(), s, h), name + ": parameters");
        check(s.size() == 2 && s[1].size() == 2 && h[1].size() == 2, name + ": a pair per side of the hole");
        if (s.size() == 2 && s[1].size() == 2) {
            check(s[1][0] == s[1][1] && h[1][0] == h[1][1], name + ": the same pair for all its sides");
            checkNear(s[1][0], turn > 0 ? 0.25 : 0.75, 1e-12, name + ": s by the angle");
            // d = 2 from three sides... distances: bottom 8, right 5, top 2, left 5; hole 1.
            const double d[4] = {8, 5, 2, 5};
            double sum = 1.0;  // the hole: 1 / 1^2
            for (int j = 0; j < 4; ++j) { sum += 1 / (d[(j + 3) % 4] * d[j]); }
            checkNear(h[1][0], std::sqrt(1 - 1 / sum), 1e-14, name + ": h of the hole");
        }
        SimpleDomain::On on;
        on.loop = 1;
        check(shape.computeParameters(Vec3(7, 5, 0), {}, {2}, formerOptions(), s, h, &on), name + ": on the hole");
        if (h.size() == 2 && h[1].size() == 2) {
            check(h[1][0] == 0.0, name + ": h is 0 on the hole");
            check(s[1][0] == 0.0, name + ": s is 0 at the start of the hole");
            for (double value : h[0]) { check(value == 1.0, name + ": h of the perimeter is 1 on the hole"); }
        }
    }

    // A triangle: at a corner the s of the opposite side has no limit.
    {
        const Vec3 a(0, 0, 0), b(10, 0, 0), c(0, 10, 0);
        std::vector<Loop> loops = {{line(a, b, 8), line(b, c, 8), line(c, a, 8)}};
        SimpleDomain shape;
        check(shape.fit(loops), "triangle: fitted");
        Params s, h;
        SimpleDomain::On on;
        check(shape.computeParameters(a, {}, {}, {}, s, h, &on), "triangle: at a corner");
        check(s[0].size() == 3 && s[0][0] == 0.0 && s[0][2] == 1.0 && s[0][1] == 0.5, "triangle: s at the corner");
        check(h[0].size() == 3 && h[0][0] == 0.0 && h[0][2] == 0.0 && h[0][1] == 1.0, "triangle: h at the corner");
        // Two sides: no implicit parameters.
        std::vector<Loop> lens = {{bezier(a, Vec3(5, -6, 0), b, 16), bezier(b, Vec3(5, 6, 0), a, 16)}};
        SimpleDomain two;
        check(two.fit(lens) && !two.computeParameters(Vec3(5, 0, 0), {}, {}, {}, s, h), "two sides: refused");
    }
}

// SideParameter::Foot: s mixed with the parameter of the foot point.
void testFootParameter() {
    using Side = SimpleDomain::SideParameter;
    const std::vector<SimpleDomain::HWidth> none;
    {
        SimpleDomain::ParameterOptions options = formerOptions();
        check(options.side_parameter == Side::Blended && options.foot_softness == 0.5, "the defaults: blended s, softness 0.5");
        check(SurfGBS::InputParams().implicit_side_parameter == Side::Blended && SurfGBS::InputParams().implicit_foot_softness == 0.5,
              "the defaults of InputParams: blended s, softness 0.5");
    }
    // A quadrilateral with two acute corners (at the ends of side 0) and two
    // obtuse ones; and the same with side 2 a parabola that bulges into it.
    const Vec3 a(0, 0, 0), b(10, 0, 0), c(8, 6, 0), d(1, 6, 0);
    for (int kind = 0; kind < 4; ++kind) {
        const bool curved = kind >= 2, clockwise = kind % 2 == 1;
        const std::string name = std::string(curved ? "foot, parabola" : "foot, quadrilateral") + (clockwise ? ", clockwise" : "");
        std::vector<Loop> loops = {{line(a, b, 16), line(b, c, 16),
                                    curved ? bezier(c, Vec3(4.5, 3.5, 0), d, 16) : line(c, d, 16), line(d, a, 16)}};
        if (clockwise) { loops[0] = reversed(loops[0]); }
        SimpleDomain shape;
        check(shape.fit(loops), name + ": fitted");
        if (shape.sides.size() != 4) { continue; }
        const auto side = [&](std::size_t k) { return clockwise ? 3 - k : k; };
        // The parameter of a side at the point that is at u in the counter-clockwise order.
        const auto along = [&](double u) { return clockwise ? 1 - u : u; };
        check(shape.sides[side(2)].parabola == curved, name + ": side 2 is a parabola or not");
        for (const Distance distance : {Distance::Euclidean, Distance::Algebraic, Distance::Radial}) {
            SimpleDomain::ParameterOptions blended = formerOptions(), foot = formerOptions();
            blended.distance = foot.distance = distance;
            foot.side_parameter = Side::Foot;
            const std::string with = name + " (distance " + std::to_string(int(distance)) + ")";
            Params s, h, sb, hb;

            // Inside: h is the same, s is the mix that the details give, in [0, 1].
            bool same_h = true, in_range = true, follows = true, differs = false;
            for (int ix = 1; ix < 20; ++ix) {
                for (int iy = 1; iy < 12; ++iy) {
                    const Vec3 p(0.5 * ix, 0.5 * iy, 0);
                    // Inside the quadrilateral, and below the parabola.
                    if (p[0] <= p[1] / 6 + 0.05 || p[0] >= 10 - p[1] / 3 - 0.05) { continue; }
                    if (curved && p[1] >= 3.3) { continue; }
                    SimpleDomain::ParameterDetails details;
                    for (const double softness : {0.0, 0.5, 2.0}) {
                        foot.foot_softness = softness;
                        const bool ok = shape.computeParameters(p, none, {}, blended, sb, hb) &&
                                        shape.computeParameters(p, none, {}, foot, s, h, nullptr, &details);
                        check(ok, with + ": parameters inside");
                        if (!ok || s[0].size() != 4 || details.foot.size() != 4 || details.foot_weight.size() != 4) {
                            check(false, with + ": details of the foot parameter");
                            continue;
                        }
                        same_h = same_h && h == hb;
                        for (std::size_t i = 0; i < 4; ++i) {
                            const double w = details.foot_weight[i], f = details.foot[i];
                            in_range = in_range && s[0][i] >= 0 && s[0][i] <= 1 && w > 0 && w < 1 && f >= 0 && f <= 1;
                            follows = follows && std::abs((1 - w) * sb[0][i] + w * f - s[0][i]) <= 1e-15;
                            const double before = details.distance[(i + 3) % 4], own = details.distance[i], after = details.distance[(i + 1) % 4];
                            follows = follows && std::abs(w - before * after / (before * after + own * own)) <= 1e-15;
                            differs = differs || std::abs(s[0][i] - sb[0][i]) > 0.01;
                        }
                    }
                    foot.foot_softness = 0.5;
                }
            }
            check(same_h, with + ": h does not depend on the choice of s");
            check(in_range, with + ": s, the foot and its weight are in [0, 1]");
            check(follows, with + ": s is the mix of the blended s and the foot, with the weight of the formula");
            check(differs, with + ": it is not the blended s");

            // On a side: s is the parameter of the side, exactly; the
            // neighbours have 0 and 1, exactly, although the foot of the
            // point on side 0 is inside it (the corners there are acute).
            for (std::size_t k = 0; k < 4; ++k) {
                for (const double u : {0.0, 0.25, 0.5, 0.8125, 1.0}) {
                    SimpleDomain::On on;
                    on.side = side(k);
                    on.u = along(u);
                    const Vec3 p = shape.sides[side(k)].eval(along(u));
                    const bool ok = shape.computeParameters(p, none, {}, foot, s, h, &on) &&
                                    shape.computeParameters(p, none, {}, blended, sb, hb, &on);
                    check(ok && s[0].size() == 4, with + ": parameters on a side");
                    if (!ok || s[0].size() != 4) { continue; }
                    check(s[0][side(k)] == along(u), with + ": on a side s is its parameter, exactly");
                    check(h == hb, with + ": on a side h is the same");
                    const std::size_t next = side((k + 1) % 4), previous = side((k + 3) % 4), opposite = side((k + 2) % 4);
                    // (Counter-clockwise the next side has s = 0 here; clockwise the roles are exchanged.)
                    check(s[0][next] == sb[0][next] && s[0][previous] == sb[0][previous],
                          with + ": on a side the neighbours keep their blended s");
                    if (u > 0 && u < 1) {
                        check(s[0][next] == (clockwise ? 1.0 : 0.0) && s[0][previous] == (clockwise ? 0.0 : 1.0),
                              with + ": which is 0 and 1, exactly");
                        check(s[0][opposite] > 0 && s[0][opposite] < 1, with + ": on a side the opposite side has an s inside (0, 1)");
                    }
                }
            }

            // Next to side 0 (straight): the foot is the projection, which
            // the blended s is not.
            {
                const bool ok = shape.computeParameters(Vec3(4, 0.01, 0), none, {}, foot, s, h) &&
                                shape.computeParameters(Vec3(4, 0.01, 0), none, {}, blended, sb, hb);
                check(ok, with + ": parameters next to side 0");
                if (ok) {
                    checkNear(s[0][side(0)], along(0.4), 1e-5, with + ": next to a straight side s is the projection on it");
                    check(std::abs(sb[0][side(0)] - along(0.4)) > 0.005, with + ": the blended s is not");
                }
            }
            // Next to side 2, on its normal at u = 0.3: s is 0.3 to second order.
            {
                const double u = 0.3, e = 1e-3;
                const Vec3 on_side = shape.sides[side(2)].eval(along(u));
                Vec3 tangent = shape.sides[side(2)].eval(along(u) + 1e-6) - shape.sides[side(2)].eval(along(u) - 1e-6);
                tangent.normalize();
                Vec3 normal(-tangent[1], tangent[0], 0);
                if (normal[1] > 0) { normal = -normal; }  // into the domain: downwards
                const bool ok = shape.computeParameters(on_side + e * normal, none, {}, foot, s, h);
                check(ok, with + ": parameters next to side 2");
                if (ok) { checkNear(s[0][side(2)], along(u), 1e-5, with + ": next to side 2 s is the parameter of the foot"); }
            }
            // Across the normal at the end of side 2 (an obtuse corner),
            // along y = 4 (y = 2.5 under the parabola... its end normal is
            // not vertical, the crossing is searched): clamping leaves a
            // bend in s there, the soft clamp none.
            if (!curved) {
                const auto slopeJump = [&](double softness) {
                    foot.foot_softness = softness;
                    const double step = 1e-4;
                    double values[3] = {0, 0, 0};
                    for (int k = 0; k < 3; ++k) {
                        Params sk, hk;
                        check(shape.computeParameters(Vec3(8 + (k - 1) * step, 4, 0), none, {}, foot, sk, hk), with + ": across the end normal");
                        values[k] = sk[0][side(2)];
                    }
                    foot.foot_softness = 0.5;
                    return std::abs((values[2] - values[1]) - (values[1] - values[0])) / step;
                };
                check(slopeJump(0.0) > 0.03, with + ": clamped, the slope of s jumps on the end normal");
                check(slopeJump(0.5) < 1e-3, with + ": softly clamped, it does not");
            }
            // The softness: not negative, and of no concern to the blended s.
            foot.foot_softness = -0.1;
            check(!shape.computeParameters(Vec3(4, 2, 0), none, {}, foot, s, h), with + ": a negative softness is refused");
            foot.foot_softness = std::numeric_limits<double>::quiet_NaN();
            check(!shape.computeParameters(Vec3(4, 2, 0), none, {}, foot, s, h), with + ": a softness that is not a number is refused");
            blended.foot_softness = -0.1;
            check(shape.computeParameters(Vec3(4, 2, 0), none, {}, blended, s, h), with + ": the blended s has no softness");
        }
    }
    // A triangle: at a corner the opposite side keeps the stand-in value.
    {
        const Vec3 p(0, 0, 0), q(10, 0, 0), r(0, 10, 0);
        std::vector<Loop> loops = {{line(p, q, 8), line(q, r, 8), line(r, p, 8)}};
        SimpleDomain shape;
        check(shape.fit(loops), "foot, triangle: fitted");
        SimpleDomain::ParameterOptions foot = formerOptions();
        foot.side_parameter = Side::Foot;
        Params s, h;
        SimpleDomain::On on;
        check(shape.computeParameters(p, {}, {}, foot, s, h, &on), "foot, triangle: at a corner");
        check(s[0].size() == 3 && s[0][0] == 0.0 && s[0][2] == 1.0 && s[0][1] == 0.5, "foot, triangle: s at the corner");
    }
}

// Distance of p from the polyline through the points.
// The fit of a parabola to the shape of a side, the arc length along a
// side, and the samples at equal arc lengths.
void testFitAndArcLength() {
    using Fit = SimpleDomain::Options::Fit;
    {
        const SimpleDomain::Options options;
        check(options.fit == Fit::Parameter && options.fit_iterations == 200 && !options.arc_length_samples,
              "the defaults: fitted by parameter, samples at uniform parameters");
        const SurfGBS::InputParams params;
        check(params.simple_domain_fit == Fit::Parameter && params.simple_domain_fit_iterations == 200 &&
                  !params.simple_domain_arc_samples && !params.implicit_arc_length && params.implicit_blend_power == 1.0,
              "the defaults of InputParams for the fit, the samples, the arc length and the blend power");
    }
    // The arc length in closed form against a sum over many chords.
    const auto numeric = [](const SimpleDomain::Side& side, double u) {
        const int steps = 20000;
        double part = 0, whole = 0;
        for (int k = 0; k < steps; ++k) {
            const double a = double(k) / steps, b = double(k + 1) / steps;
            const double length = (side.eval(b) - side.eval(a)).norm();
            whole += length;
            if (b <= u + 1e-12) { part += length; }
        }
        return part / whole;
    };
    struct Shape {
        const char* name;
        Vec3 p0, p1, p2;
    };
    const Shape shapes[] = {
        {"a shallow arc", Vec3(0, 0, 0), Vec3(5, 2, 0), Vec3(10, 0, 0)},
        {"a deep U", Vec3(0, 0, 0), Vec3(5, 30, 0), Vec3(10, 0, 0)},
        {"a lopsided arc", Vec3(0, 0, 0), Vec3(1, 12, 0), Vec3(10, 3, 0)},
        {"control points in line, the middle one off centre", Vec3(0, 0, 0), Vec3(2, 0, 0), Vec3(10, 0, 0)},
        {"control points in line, the middle one beyond an end", Vec3(0, 0, 0), Vec3(-2, 0, 0), Vec3(10, 0, 0)},
        {"a straight line as a parabola", Vec3(0, 0, 0), Vec3(5, 0, 0), Vec3(10, 0, 0)},
    };
    for (const Shape& shape : shapes) {
        SimpleDomain::Side side;
        side.parabola = true;
        side.points = {shape.p0, shape.p1, shape.p2};
        const std::string name = std::string("arc length, ") + shape.name;
        check(side.arcFraction(0) == 0 && side.arcFraction(1) == 1 && side.arcFraction(-3) == 0 && side.arcFraction(7) == 1,
              name + ": 0 and 1 at the ends and beyond");
        double worst = 0, inverse = 0, previous = -1;
        bool increasing = true;
        for (int k = 0; k <= 200; ++k) {
            const double u = k / 200.0, f = side.arcFraction(u);
            worst = std::max(worst, std::abs(f - numeric(side, u)));
            increasing = increasing && f >= previous;
            previous = f;
            // (Where the curve stops -- the turning point of the degenerate
            // one -- the fraction does not tell the parameter apart.)
            if (std::string(shape.name).find("beyond") == std::string::npos) {
                inverse = std::max(inverse, std::abs(side.parameterAtArc(f) - u));
            }
        }
        checkNear(worst, 0, 1e-7, name + ": the closed form is the length");
        check(increasing, name + ": increases with the parameter");
        checkNear(inverse, 0, 1e-9, name + ": parameterAtArc is its inverse");
    }
    {
        SimpleDomain::Side straight;
        straight.points = {Vec3(0, 0, 0), Vec3(5, 0, 0), Vec3(10, 0, 0)};
        check(straight.arcFraction(0.3) == 0.3 && straight.parameterAtArc(0.3) == 0.3, "arc length of a straight side: its parameter");
    }

    // A rectangle whose bottom side is a deep parabola (a U) into it, given
    // by samples at equal arc lengths -- as the developed boundary of a
    // patch has them.
    SimpleDomain::Side truth;
    truth.parabola = true;
    truth.points = {Vec3(0, 0, 0), Vec3(5, 30, 0), Vec3(10, 0, 0)};
    const std::size_t n = 40;
    Edge bottom;
    for (std::size_t i = 0; i <= n; ++i) { bottom.push_back(truth.eval(truth.parameterAtArc(double(i) / n))); }
    bottom.front() = truth.points[0];
    bottom.back() = truth.points[2];
    const Vec3 b(10, 0, 0), c(10, 40, 0), d(0, 40, 0), a(0, 0, 0);
    const std::vector<Loop> loops = {{bottom, line(b, c, 10), line(c, d, 10), line(d, a, 10)}};
    const auto deviation = [&](const SimpleDomain::Side& side) {
        double worst = 0;
        for (const Vec3& q : bottom) {
            double best = 1e300;
            for (int k = 0; k <= 4000; ++k) { best = std::min(best, (side.eval(k / 4000.0) - q).norm()); }
            worst = std::max(worst, best);
        }
        return worst;
    };
    SimpleDomain by_parameter, by_distance;
    SimpleDomain::Options options = formerDomain();
    check(by_parameter.fit(loops, options), "fit by parameter: fitted");
    options.fit = Fit::Distance;
    check(by_distance.fit(loops, options), "fit by distance: fitted");
    if (by_parameter.sides.size() == 4 && by_distance.sides.size() == 4) {
        check(by_parameter.sides[0].parabola && by_distance.sides[0].parabola, "the U is a parabola either way");
        const double off_parameter = deviation(by_parameter.sides[0]), off_distance = deviation(by_distance.sides[0]);
        std::cout << "fit of a U: by parameter " << off_parameter << " off its samples, by distance " << off_distance << std::endl;
        check(off_parameter > 0.5, "fit by parameter: the parabola is dragged off a U");
        checkNear(off_distance, 0, 1e-2, "fit by distance: the parabola is the one the samples lie on");
        checkNear((by_distance.sides[0].points[1] - truth.points[1]).norm(), 0, 1e-4, "fit by distance: its control point");
        for (std::size_t side = 1; side < 4; ++side) {
            check(!by_distance.sides[side].parabola && by_distance.sides[side].points == by_parameter.sides[side].points,
                  "fit by distance: a straight side is the same");
        }
        // No rounds of it: the fit by parameter.
        SimpleDomain none;
        options.fit_iterations = 0;
        check(none.fit(loops, options) && none.sides[0].points == by_parameter.sides[0].points, "fit by distance, no iterations: the fit by parameter");
        options.fit_iterations = 200;
    }
    // Samples of a shallow parabola (at its uniform parameters): the fit by
    // parameter, which takes them at centripetal parameters, is near it; the
    // fit by distance finds it.
    {
        const std::vector<Loop> exact = square(3.0);
        SimpleDomain first, second;
        SimpleDomain::Options o = formerDomain();
        check(first.fit(exact, o), "a shallow parabola: fitted by parameter");
        o.fit = Fit::Distance;
        check(second.fit(exact, o), "a shallow parabola: fitted by distance");
        if (first.sides.size() == 4 && second.sides.size() == 4) {
            checkNear((first.sides[0].points[1] - Vec3(5, 3, 0)).norm(), 0, 0.05, "a shallow parabola: by parameter, near it");
            checkNear((second.sides[0].points[1] - Vec3(5, 3, 0)).norm(), 0, 1e-6, "a shallow parabola: by distance, the parabola itself");
        }
    }

    // The samples: at uniform parameters, or at equal arc lengths.
    for (const bool by_arc : {false, true}) {
        const std::string name = by_arc ? "samples by arc length" : "samples at uniform parameters";
        std::vector<Loop> simplified = loops;
        SimpleDomain shape;
        SimpleDomain::Options o = formerDomain();
        o.fit = Fit::Distance;
        o.arc_length_samples = by_arc;
        std::string why;
        check(simplifyDomain(simplified, shape, o, &why), name + ": simplified (" + why + ")");
        if (shape.sides.size() != 4) { continue; }
        check(shape.arc_length_samples == by_arc, name + ": the shape knows");
        double shortest = 1e300, longest = 0, off = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const double step = (simplified[0][0][i + 1] - simplified[0][0][i]).norm();
            shortest = std::min(shortest, step);
            longest = std::max(longest, step);
        }
        for (std::size_t i = 0; i <= n; ++i) {
            const double u = shape.sampleParameter(0, i, n);
            off = std::max(off, (shape.sides[0].eval(u) - simplified[0][0][i]).norm());
            if (!by_arc) { off = std::max(off, std::abs(u - double(i) / n)); }
            else { off = std::max(off, std::abs(shape.sides[0].arcFraction(u) - double(i) / n)); }
        }
        checkNear(off, 0, 1e-9, name + ": sampleParameter tells where the samples are");
        std::cout << name << ": longest / shortest step along the U " << longest / shortest << std::endl;
        // (Steps between the samples are chords: a little shorter where the U turns.)
        if (by_arc) { check(longest < 1.05 * shortest, name + ": evenly spaced"); }
        else { check(longest > 3 * shortest, name + ": uneven on a U"); }
        // The straight sides are the same either way.
        for (std::size_t i = 0; i <= 10; ++i) {
            checkNear(shape.sampleParameter(1, i, 10), double(i) / 10, 0, name + ": a straight side at uniform parameters");
        }
        check(simplified[0][0].front() == loops[0][0].front() && simplified[0][0].back() == loops[0][0].back(), name + ": the ends stay");
    }
}

// SideParameter::Confocal, the parameter along the side by arc length, and
// the exponent of its weight.
void testConfocalParameter() {
    using Side = SimpleDomain::SideParameter;
    const std::vector<SimpleDomain::HWidth> none;
    // A quadrilateral whose side 2 is a parabola that bulges into it (as in
    // testFootParameter), both ways around.
    const Vec3 a(0, 0, 0), b(10, 0, 0), c(8, 6, 0), d(1, 6, 0), middle(4.5, 3.5, 0);
    for (const bool clockwise : {false, true}) {
        const std::string name = std::string("confocal") + (clockwise ? ", clockwise" : "");
        std::vector<Loop> loops = {{line(a, b, 16), line(b, c, 16), bezier(c, middle, d, 16), line(d, a, 16)}};
        if (clockwise) { loops[0] = reversed(loops[0]); }
        SimpleDomain shape;
        check(shape.fit(loops), name + ": fitted");
        if (shape.sides.size() != 4) { continue; }
        const std::size_t curved = clockwise ? 1 : 2;
        check(shape.sides[curved].parabola, name + ": the parabola");
        const SimpleDomain::Side& arc = shape.sides[curved];
        // Into the domain from the arc: across its tangent, on the side the domain is on.
        const auto inward = [&](double t) {
            const Vec3 v = 2 * (1 - t) * (arc.points[1] - arc.points[0]) + 2 * t * (arc.points[2] - arc.points[1]);
            return Vec3((Vec3(-v[1], v[0], 0) * shape.perimeter_inward).normalized());
        };
        for (const Distance distance : {Distance::Euclidean, Distance::Algebraic, Distance::Radial}) {
            const std::string with = name + " (distance " + std::to_string(int(distance)) + ")";
            SimpleDomain::ParameterOptions blended = formerOptions(), foot = formerOptions(), confocal = formerOptions();
            blended.distance = foot.distance = confocal.distance = distance;
            foot.side_parameter = Side::Foot;
            confocal.side_parameter = Side::Confocal;
            foot.foot_softness = confocal.foot_softness = 0;
            Params s, h, sf, hf, sb, hb;
            SimpleDomain::ParameterDetails details, details_foot;

            // Next to the arc the confocal parameter is the foot parameter,
            // and both are the parameter of the arc there: the lines of
            // constant s leave the side at right angles.
            double off_arc = 0, off_foot = 0;
            for (int k = 1; k < 20; ++k) {
                const double t = k / 20.0;
                for (const double eps : {1e-3, 1e-2}) {
                    const Vec3 p = arc.eval(t) + eps * inward(t);
                    const bool ok = shape.computeParameters(p, none, {}, confocal, s, h, nullptr, &details) &&
                                    shape.computeParameters(p, none, {}, foot, sf, hf, nullptr, &details_foot);
                    check(ok && details.foot.size() == 4, with + ": parameters next to the arc");
                    if (!ok || details.foot.size() != 4) { continue; }
                    if (eps == 1e-3) { off_arc = std::max(off_arc, std::abs(details.foot[curved] - t)); }
                    off_foot = std::max(off_foot, std::abs(details.foot[curved] - details_foot.foot[curved]));
                }
            }
            checkNear(off_arc, 0, 1e-5, with + ": next to the arc, the parameter of the arc");
            checkNear(off_foot, 0, 1e-3, with + ": next to the arc, the foot parameter");

            // Inside: h does not depend on it; s is the mix the details give.
            bool same_h = true, follows = true, in_range = true, differs = false, lines_same = true;
            for (int ix = 1; ix < 20; ++ix) {
                for (int iy = 1; iy < 12; ++iy) {
                    const Vec3 p(0.5 * ix, 0.5 * iy, 0);
                    if (p[0] <= p[1] / 6 + 0.05 || p[0] >= 10 - p[1] / 3 - 0.05 || p[1] >= 3.3) { continue; }
                    for (const double softness : {0.0, 0.5}) {
                        for (const double power : {1.0, 0.5, 2.0}) {
                            for (const bool by_arc : {false, true}) {
                                confocal.foot_softness = foot.foot_softness = softness;
                                confocal.blend_power = foot.blend_power = power;
                                confocal.arc_length = foot.arc_length = by_arc;
                                const bool ok = shape.computeParameters(p, none, {}, blended, sb, hb) &&
                                                shape.computeParameters(p, none, {}, confocal, s, h, nullptr, &details) &&
                                                shape.computeParameters(p, none, {}, foot, sf, hf, nullptr, &details_foot);
                                check(ok, with + ": parameters inside");
                                if (!ok) { continue; }
                                same_h = same_h && h == hb;
                                for (std::size_t i = 0; i < 4; ++i) {
                                    const double w = details.foot_weight[i], f = details.foot[i];
                                    in_range = in_range && s[0][i] >= 0 && s[0][i] <= 1 && w > 0 && w < 1 && f >= 0 && f <= 1;
                                    follows = follows && std::abs((1 - w) * sb[0][i] + w * f - s[0][i]) <= 1e-15;
                                    const double before = details.distance[(i + 3) % 4], own = details.distance[i], after = details.distance[(i + 1) % 4];
                                    const double P = before * after;
                                    const double expected = power == 1.0 ? P / (P + own * own) : std::pow(P, power) / (std::pow(P, power) + std::pow(own, 2 * power));
                                    follows = follows && std::abs(w - expected) <= 1e-12;
                                    // A straight side: the projection on its line, as the foot; and its arc length is its parameter.
                                    if (i != curved) { lines_same = lines_same && s[0][i] == sf[0][i]; }
                                    else { differs = differs || std::abs(s[0][i] - sf[0][i]) > 1e-4; }
                                }
                            }
                        }
                    }
                }
            }
            confocal.foot_softness = foot.foot_softness = 0.5;
            confocal.blend_power = foot.blend_power = 1.0;
            confocal.arc_length = foot.arc_length = false;
            check(same_h, with + ": h does not depend on the choice of s");
            check(in_range, with + ": s, the parameter along the side and its weight are in [0, 1]");
            check(follows, with + ": s is the mix of the blended s and the parameter, with the weight of the formula");
            check(lines_same, with + ": on a straight side it is the foot parameter");
            check(differs, with + ": on the parabola, away from it, it is not the foot parameter");

            // On the sides: s is the parameter of the side, or its arc
            // length; the neighbours have 0 and 1, exactly.
            for (const bool by_arc : {false, true}) {
                confocal.arc_length = by_arc;
                double off_own = 0, off_neighbours = 0;
                for (std::size_t side = 0; side < 4; ++side) {
                    for (int k = 1; k < 16; ++k) {
                        const double u = k / 16.0;
                        const SimpleDomain::On on{0, side, u};
                        const bool ok = shape.computeParameters(shape.sides[side].eval(u), none, {}, confocal, s, h, &on);
                        check(ok, with + ": parameters on a side");
                        if (!ok) { continue; }
                        const double expected = by_arc ? shape.sides[side].arcFraction(u) : u;
                        off_own = std::max(off_own, std::abs(s[0][side] - expected));
                        off_neighbours = std::max({off_neighbours, std::abs(s[0][(side + 1) % 4] - 0.0), std::abs(s[0][(side + 3) % 4] - 1.0)});
                    }
                }
                checkNear(off_own, 0, 1e-15, with + (by_arc ? ": on a side, its arc length" : ": on a side, its parameter"));
                checkNear(off_neighbours, 0, 0, with + ": on a side, 0 and 1 for the neighbours");
            }
            confocal.arc_length = false;
            // By arc length the parameter of the parabola is another one in between.
            {
                const SimpleDomain::On on{0, curved, 0.25};
                confocal.arc_length = true;
                check(shape.computeParameters(arc.eval(0.25), none, {}, confocal, s, h, &on) && std::abs(s[0][curved] - 0.25) > 1e-3,
                      with + ": the arc length of the parabola is not its parameter");
                confocal.arc_length = false;
            }
            // A weight exponent that is none is refused.
            for (const double power : {0.0, -1.0, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}) {
                confocal.blend_power = power;
                check(!shape.computeParameters(Vec3(5, 2, 0), none, {}, confocal, s, h), with + ": a blend power that is not above 0 is refused");
            }
            confocal.blend_power = 1.0;
            // ... but does not matter for the blended s.
            blended.blend_power = -1.0;
            check(shape.computeParameters(Vec3(5, 2, 0), none, {}, blended, s, h), with + ": the blended s takes no blend power");
        }
    }
    // The confocal parameter is constant along the parabola that shares the
    // focus and the axis and opens the other way. In parabolic coordinates
    // about the focus (0, 6), x = sigma tau and y = 6 - (tau^2 - sigma^2) / 2,
    // the curves tau = const are parabolas with their hollow above, the
    // curves sigma = const the confocal ones across them. The side is
    // tau = sqrt(2), the parabola y = x^2 / 4 + 5; the domain is below it,
    // tau above sqrt(2), so that the side bulges into it.
    {
        const double tau0 = std::sqrt(2.0);
        const auto at = [](double sigma, double tau) { return Vec3(sigma * tau, 6 - (tau * tau - sigma * sigma) / 2, 0); };
        // Counter-clockwise: the arc from sigma = 2 to sigma = -2, then down and around.
        const Vec3 p0 = at(2, tau0), p2 = at(-2, tau0), apex = at(0, tau0);
        const Vec3 p1 = 2 * apex - (p0 + p2) / 2;  // the Bezier control point of the arc through the apex at t = 1/2
        const Vec3 bl(-12, -10, 0), br(12, -10, 0);
        const std::vector<Loop> loops = {{bezier(p0, p1, p2, 24), line(p2, bl, 8), line(bl, br, 8), line(br, p0, 8)}};
        SimpleDomain shape;
        std::string why;
        const bool fitted = shape.fit(loops, &why) && shape.sides.size() == 4 && shape.sides[0].parabola;
        check(fitted, "confocal family: fitted (" + why + ")");
        if (fitted) {
            // (The very parabola: the fit is to its own samples.)
            shape.sides[0].points = {p0, p1, p2};
            SimpleDomain::ParameterOptions confocal = formerOptions();
            confocal.side_parameter = Side::Confocal;
            confocal.foot_softness = 0;
            double worst = 0;
            for (const double sigma : {-1.5, -0.5, 0.3, 1.2}) {
                for (const double tau : {1.6, 2.0, 2.5, 3.0}) {
                    const Vec3 p = at(sigma, tau);
                    Params s, h;
                    SimpleDomain::ParameterDetails details;
                    const bool ok = shape.computeParameters(p, none, {}, confocal, s, h, nullptr, &details);
                    check(ok && details.foot.size() == 4, "confocal family: parameters");
                    if (!ok || details.foot.size() != 4) { continue; }
                    // The side's point with the same sigma: x = sigma tau0, linear in t, sigma = 2 at t = 0.
                    worst = std::max(worst, std::abs(details.foot[0] - (2 - sigma) / 4));
                }
            }
            checkNear(worst, 0, 1e-12, "confocal family: the same parameter all along a confocal parabola");
        }
    }
}

// SideParameter::ConfocalBezier (after the note "Konfokalis s koordinata", v2.8): the blended s
// with the confocal parameter mixed in, by the weight 2 sA (1 - sA), on the sides whose blended
// s is far from the parameter of the side.
void testConfocalBezier() {
    using Side = SimpleDomain::SideParameter;
    const std::vector<SimpleDomain::HWidth> none;
    // A hairpin: a deep parabolic notch between two short sides of a wide domain -- along most
    // of the notch both short neighbours are far, and the blended s hardly changes.
    const Vec3 a(-2, 0, 0), b(-1, 0, 0), c(1, 0, 0), d(2, 0, 0), e(12, 16, 0), f(-12, 16, 0), top(0, 20, 0);
    for (const bool clockwise : {false, true}) {
        for (const bool with_hole : {false, true}) {
            const std::string name = std::string("confocal Bezier") + (clockwise ? ", clockwise" : "") + (with_hole ? ", with a hole" : "");
            std::vector<Loop> loops = {{line(a, b, 8), bezier(b, top, c, 40), line(c, d, 8), line(d, e, 16), line(e, f, 16), line(f, a, 16)}};
            if (clockwise) { loops[0] = reversed(loops[0]); }
            if (with_hole) { loops.push_back(ellipse(-6.5, 11, 1.5, 1.5, 3, 12, clockwise ? 1.0 : -1.0)); }
            SimpleDomain shape;
            std::string why;
            check(shape.fit(loops, {}, &why), name + ": fitted (" + why + ")");
            const std::size_t n = shape.sides.size();
            if (n != 6) { continue; }
            const std::size_t notch = clockwise ? 4 : 1;
            check(shape.sides[notch].parabola, name + ": the notch is a parabola");
            const std::vector<std::size_t> hole_sides(with_hole ? 1 : 0, 3);
            for (const Distance distance : {Distance::Euclidean, Distance::Algebraic, Distance::Radial}) {
                const std::string with = name + " (distance " + std::to_string(int(distance)) + ")";
                SimpleDomain::ParameterOptions blended = formerOptions(), bezier_s = formerOptions();
                blended.distance = bezier_s.distance = distance;
                bezier_s.side_parameter = Side::ConfocalBezier;
                check(bezier_s.deviation_threshold == 0.2, with + ": the threshold of the note by default");

                // The deviations: by their definition, from the distances the details give.
                const std::vector<double> deviation = shape.sideDeviations(bezier_s);
                check(deviation.size() == n, with + ": a deviation per side");
                if (deviation.size() != n) { continue; }
                double off_definition = 0;
                for (std::size_t i = 0; i < n; ++i) {
                    double delta = 0;
                    for (int k = 1; k <= 15; ++k) {
                        Params s, h;
                        SimpleDomain::ParameterDetails details;
                        const double t = k / 16.0;
                        if (!shape.computeParameters(shape.sides[i].eval(t), none, hole_sides, blended, s, h, nullptr, &details)) {
                            check(false, with + ": parameters on a side");
                            continue;
                        }
                        const double before = details.distance[(i + n - 1) % n], after = details.distance[(i + 1) % n];
                        delta = std::max(delta, std::abs(before / (before + after) - t));
                    }
                    off_definition = std::max(off_definition, std::abs(delta - deviation[i]));
                    check(deviation[i] >= 0 && deviation[i] < 1, with + ": a deviation in [0, 1)");
                }
                checkNear(off_definition, 0, 1e-12, with + ": the deviations are the largest | sA - t | on the sides");
                check(deviation[notch] > 0.2, with + ": (the case) the notch is above the threshold: " + std::to_string(deviation[notch]));
                std::size_t below = 0;
                for (const double delta : deviation) { below += delta <= 0.2 ? 1 : 0; }
                check(below >= 1, with + ": (the case) some side is below it");
                // (The same whichever way the perimeter runs. Not looked at with the Euclidean distance,
                // which takes the root of a parabola with the smallest parameter: it depends on the
                // direction of the side where two points of an arc are equally near.)
                if (clockwise && distance != Distance::Euclidean) {
                    std::vector<Loop> other = loops;
                    other[0] = reversed(loops[0]);
                    SimpleDomain mirrored_shape;
                    if (mirrored_shape.fit(other)) {
                        const std::vector<double> there = mirrored_shape.sideDeviations(bezier_s);
                        double off = 0;
                        for (std::size_t i = 0; i < n && there.size() == n; ++i) { off = std::max(off, std::abs(there[n - 1 - i] - deviation[i])); }
                        checkNear(off, 0, 1e-9, with + ": the same deviations the other way round");
                    }
                }

                // The confocal parameter of the note, from the control points of a parabola:
                //   tau = tV + x / sqrt(2 |a| (r - y)), about the focus, y along the axis.
                const auto tauOf = [&](std::size_t i, const Vec3& X) {
                    const SimpleDomain::Side& side = shape.sides[i];
                    if (!side.parabola) {
                        const Vec3 along = side.points[2] - side.points[0];
                        return (X - side.points[0]).dot(along) / along.squaredNorm();
                    }
                    const Vec3 A = side.points[0] - 2 * side.points[1] + side.points[2], B = 2 * (side.points[1] - side.points[0]);
                    const double tV = -A.dot(B) / (2 * A.squaredNorm());
                    const Vec3 V = side.points[0] + B * tV + A * tV * tV, ah = A.normalized();
                    const double Rv = (B + 2 * tV * A).squaredNorm() / (2 * A.norm());
                    const Vec3 F = V + 0.5 * Rv * ah;
                    Vec3 eh(-ah[1], ah[0], 0);
                    if (eh.dot(B) < 0) { eh = -eh; }
                    const double r = (X - F).norm(), y = (X - F).dot(ah), x = (X - F).dot(eh);
                    return tV + x / std::sqrt(2 * A.norm() * (r - y));
                };

                // Inside the domain, for three thresholds: the default, one that all sides are
                // above, and one that none is.
                for (const double threshold : {0.2, -1.0, 1.0}) {
                    const std::string at = with + ", threshold " + std::to_string(threshold);
                    bezier_s.deviation_threshold = threshold;
                    bezier_s.side_deviation.clear();
                    SimpleDomain::ParameterOptions given = bezier_s;
                    given.side_deviation = deviation;
                    bool same_h = true, formula = true, kept = true, in_range = true, given_same = true, holes_same = true;
                    double off_tau = 0, largest_change = 0;
                    std::size_t points = 0, mixed = 0;
                    for (int ix = -23; ix <= 23; ++ix) {
                        for (int iy = 1; iy <= 31; ++iy) {
                            const Vec3 p(0.5 * ix, 0.5 * iy, 0);
                            Params sb, hb, s, h, sg, hg;
                            SimpleDomain::ParameterDetails details_b, details;
                            if (!shape.computeParameters(p, none, hole_sides, blended, sb, hb, nullptr, &details_b)) { continue; }
                            // (Inside: off every side and the hole.)
                            bool inside = p[1] < 15.9 && std::abs(p[0]) < 2 + 10 * p[1] / 16 - 0.1;
                            // (Not in the notch: under the arc y = 10 (1 - x^2), which is outside the domain.)
                            inside = inside && !(std::abs(p[0]) < 1.1 && p[1] < 10 * (1 - p[0] * p[0]) + 0.3);
                            for (const double dist : details_b.distance) { inside = inside && dist > 0.05; }
                            if (!inside) { continue; }
                            const bool ok = shape.computeParameters(p, none, hole_sides, bezier_s, s, h, nullptr, &details) &&
                                            shape.computeParameters(p, none, hole_sides, given, sg, hg);
                            check(ok && details.foot.size() == n && details.foot_weight.size() == n, at + ": parameters inside");
                            if (!ok || details.foot.size() != n) { continue; }
                            ++points;
                            same_h = same_h && h == hb;
                            given_same = given_same && s == sg && h == hg;
                            if (with_hole) { holes_same = holes_same && s[1] == sb[1]; }
                            for (std::size_t i = 0; i < n; ++i) {
                                const double sA = sb[0][i];
                                in_range = in_range && s[0][i] >= 0 && s[0][i] <= 1;
                                if (!(deviation[i] > threshold)) {
                                    kept = kept && s[0][i] == sA && details.foot_weight[i] == 0 && details.foot[i] == 0;
                                    continue;
                                }
                                ++mixed;
                                const double w = 2 * sA * (1 - sA), tau = details.foot[i];
                                formula = formula && details.foot_weight[i] == w &&
                                          std::abs(std::clamp((1 - w) * sA + w * tau, 0.0, 1.0) - s[0][i]) <= 1e-15;
                                off_tau = std::max(off_tau, std::abs(tau - tauOf(i, p)));
                                largest_change = std::max(largest_change, std::abs(s[0][i] - sA));
                            }
                        }
                    }
                    check(points > 200, at + ": (the case) points inside: " + std::to_string(points));
                    check(same_h, at + ": h is not touched");
                    check(in_range, at + ": s in [0, 1]");
                    check(kept, at + ": the sides at or below the threshold keep the blended s, to the last bit");
                    check(formula, at + ": the sides above it have (1 - w) sA + w tau, w = 2 sA (1 - sA)");
                    checkNear(off_tau, 0, 1e-9, at + ": tau is the confocal parameter of the note (the projection, for a line)");
                    check(given_same, at + ": the same with the deviations given as when they are found");
                    check(holes_same, at + ": the s of a hole is not touched");
                    if (threshold >= 1.0) { check(mixed == 0, at + ": no side takes the confocal form"); }
                    if (threshold < 0.0) { check(mixed == points * n, at + ": every side takes it"); }
                    if (threshold == 0.2) { check(largest_change > 0.05, at + ": (the case) s changes: " + std::to_string(largest_change)); }
                }

                // On the boundary, with every side in the confocal form: 0 on the side before
                // and 1 on the side after, exactly; on the side itself tau is its parameter, and
                // s - t = (1 - w) (sA - t).
                bezier_s.deviation_threshold = -1.0;
                bezier_s.side_deviation.clear();
                bool ends = true, own = true;
                double off_arc = 0;
                for (std::size_t i = 0; i < n; ++i) {
                    for (int k = 0; k <= 16; ++k) {
                        const double u = k / 16.0;
                        SimpleDomain::On on;
                        on.side = i;
                        on.u = u;
                        Params s, h, sb, hb;
                        SimpleDomain::ParameterDetails details;
                        const Vec3 q = shape.sides[i].eval(u);
                        if (!shape.computeParameters(q, none, hole_sides, bezier_s, s, h, &on, &details) ||
                            !shape.computeParameters(q, none, hole_sides, blended, sb, hb, &on)) {
                            check(false, with + ": parameters on the boundary");
                            continue;
                        }
                        // (At a corner the sides before and after it both vanish in their own s: left out.)
                        if (k > 0 && k < 16) {
                            ends = ends && s[0][(i + 1) % n] == 0.0 && s[0][(i + n - 1) % n] == 1.0;
                            const double sA = sb[0][i], w = 2 * sA * (1 - sA);
                            own = own && details.foot[i] == u && std::abs((s[0][i] - u) - (1 - w) * (sA - u)) <= 1e-14;
                        }
                    }
                    // Next to the side tau is the parameter of the side: the confocal parabolas leave it there.
                    for (int k = 1; k < 16; ++k) {
                        const double t = k / 16.0;
                        const SimpleDomain::Side& side = shape.sides[i];
                        const Vec3 v = 2 * (1 - t) * (side.points[1] - side.points[0]) + 2 * t * (side.points[2] - side.points[1]);
                        const Vec3 p = side.eval(t) + 1e-4 * Vec3((Vec3(-v[1], v[0], 0) * shape.perimeter_inward).normalized());
                        Params s, h;
                        SimpleDomain::ParameterDetails details;
                        if (shape.computeParameters(p, none, hole_sides, bezier_s, s, h, nullptr, &details)) { off_arc = std::max(off_arc, std::abs(details.foot[i] - t)); }
                    }
                }
                check(ends, with + ": s is 0 on the side before and 1 on the side after, exactly");
                check(own, with + ": on the side itself tau is its parameter, and s - t = (1 - w)(sA - t)");
                checkNear(off_arc, 0, 1e-6, with + ": next to a side tau is the parameter of the side");

                // Deviations of another size than the sides: refused.
                {
                    SimpleDomain::ParameterOptions wrong = bezier_s;
                    wrong.side_deviation.assign(n + 1, 0.5);
                    Params s, h;
                    check(!shape.computeParameters(Vec3(5, 8, 0), none, hole_sides, wrong, s, h), with + ": deviations of another size are refused");
                }
            }
        }
    }

    // In SurfGBS: the examples are evaluated with it, with the threshold of the note and with
    // every side in the confocal form; the parameters are in [0, 1], and the boundary vertices
    // of a side have the s of their neighbours 1 and 0.
    for (const char* example : {"DoubleVB.gbs", "Pocket.cgb", "VShape_hole.mgbs", "pd-pocket.mgbs", "patch-1.mgbs", "threeloops.mlp"}) {
        for (const double threshold : {0.2, -1.0}) {
            const std::string name = std::string(example) + " (confocal Bezier s, threshold " + std::to_string(threshold) + ")";
            SurfGBS::InputParams params = formerParams();
            params.implicit_parameters = true;
            params.implicit_side_parameter = Side::ConfocalBezier;
            params.implicit_deviation_threshold = threshold;
            SurfGBS surf;
            check(read(surf, example, params), name + ": read");
            const bool ok = surf.compute_domain_boundary() && surf.compute_domain_mesh() && surf.compute_local_parameters() &&
                            surf.compute_blend_functions() && surf.evaluate_mesh(surf.meshSurface, true, SurfGBS::GBS);
            check(ok && surf.implicit_parameters_applied, name + ": the patch is evaluated (" + surf.implicit_parameters_problem + ")");
            if (!ok || !surf.implicit_parameters_applied) { continue; }
            const SimpleDomain::ParameterOptions options = surf.implicit_parameter_options();
            check(options.side_parameter == Side::ConfocalBezier && options.deviation_threshold == threshold &&
                      options.side_deviation.size() == surf.num_sides[0] &&
                      options.side_deviation == surf.simple_domain_shape.sideDeviations(options),
                  name + ": the options have the deviations of the sides");
            bool sound = true, finite = true;
            for (std::size_t v = 0; v < surf.meshDomain.n_vertices(); ++v) {
                for (std::size_t side = 0; side < surf.num_sides[0]; ++side) {
                    const double s = surf.s_coords[v][0][side], h = surf.h_coords[v][0][side];
                    sound = sound && s >= 0 && s <= 1 && h >= 0 && h <= 1;
                }
            }
            for (const auto v : surf.meshSurface.vertices()) {
                const auto q = surf.meshSurface.point(v);
                finite = finite && std::isfinite(q[0]) && std::isfinite(q[1]) && std::isfinite(q[2]);
            }
            check(sound, name + ": all parameters of the perimeter are in [0, 1]");
            check(finite, name + ": the patch is finite");
            bool ends = true;
            const std::size_t n = surf.num_sides[0];
            for (std::size_t side = 0; side < n; ++side) {
                const auto& vertices = surf.domain_boundary_vertices[0][side];
                for (std::size_t i = 1; i + 1 < vertices.size(); ++i) {
                    const std::size_t v = std::size_t(vertices[i].idx());
                    ends = ends && surf.s_coords[v][0][(side + 1) % n] == 0.0 && surf.s_coords[v][0][(side + n - 1) % n] == 1.0;
                }
            }
            check(ends, name + ": on a side, s of the next side is 0 and of the one before 1");
        }
    }
}

// SideParameter::ConfocalShepard: 0, the confocal parameter of the side and 1,
// interpolated by the distances from the three sides to the power -p.
void testConfocalShepard() {
    using Side = SimpleDomain::SideParameter;
    check(SimpleDomain::ParameterOptions().shepard_power == 2.0 && SurfGBS::InputParams().implicit_shepard_power == 2.0,
          "confocal Shepard: the power is 2 by default");
    const std::vector<SimpleDomain::HWidth> none;
    // The square with a parabolic side, and a quadrilateral with a parabolic side that bulges out.
    const Vec3 a(0, 0, 0), b(10, 0, 0), c(8, 6, 0), d(1, 6, 0);
    const std::vector<std::vector<Loop>> shapes = {
        square(3.0), {{line(a, b, 16), line(b, c, 16), bezier(c, Vec3(4.5, 3.5, 0), d, 16), line(d, a, 16)}}};
    for (std::size_t which = 0; which < shapes.size(); ++which) {
        SimpleDomain shape;
        check(shape.fit(shapes[which]), "confocal Shepard: fitted");
        const std::size_t n = shape.sides.size();
        std::vector<Vec3> points;
        for (int ix = 1; ix < 20; ++ix) {
            for (int iy = 1; iy < 20; ++iy) {
                const Vec3 p(0.5 * ix, 0.5 * iy, 0);
                if (which == 0 && p[1] < 2.0) { continue; }
                if (which == 1 && (p[0] <= p[1] / 6 + 0.05 || p[0] >= 10 - p[1] / 3 - 0.05 || p[1] >= 3.3)) { continue; }
                points.push_back(p);
            }
        }
        check(points.size() > 30, "confocal Shepard: points inside");
        for (const Distance distance : {Distance::Euclidean, Distance::Algebraic, Distance::Radial}) {
            for (const double power : {1.0, 2.0, 3.5}) {
                for (const bool arc : {false, true}) {
                    const std::string with = "confocal Shepard, shape " + std::to_string(which) + " (distance " + std::to_string(int(distance)) +
                                             ", power " + std::to_string(power) + (arc ? ", by arc length)" : ")");
                    SimpleDomain::ParameterOptions shepard = formerOptions(), confocal = formerOptions(), blended = formerOptions();
                    shepard.distance = confocal.distance = blended.distance = distance;
                    shepard.side_parameter = Side::ConfocalShepard;
                    shepard.shepard_power = power;
                    shepard.arc_length = arc;
                    // (Every side in the form: which sides take it is tried below.)
                    shepard.deviation_threshold = -1.0;
                    // (The confocal parameter as it is: that of ConfocalBezier, with every side in that form.)
                    confocal.side_parameter = Side::ConfocalBezier;
                    confocal.deviation_threshold = -1.0;
                    // Softness and blend power are not for it.
                    shepard.foot_softness = 1.7;
                    shepard.blend_power = 3.0;
                    // Inside: the formula, with the confocal parameter as it is and the distances.
                    double off = 0, weight_off = 0;
                    bool fine = true, in_range = true, same_h = true, differs = false;
                    for (const Vec3& p : points) {
                        Params s1, h1, s2, h2, s0, h0;
                        SimpleDomain::ParameterDetails mine, theirs;
                        const bool ok = shape.computeParameters(p, none, {}, shepard, s1, h1, nullptr, &mine) &&
                                        shape.computeParameters(p, none, {}, confocal, s2, h2, nullptr, &theirs) &&
                                        shape.computeParameters(p, none, {}, blended, s0, h0);
                        fine = fine && ok;
                        if (!ok) { continue; }
                        same_h = same_h && h1 == h0;
                        for (std::size_t i = 0; i < n; ++i) {
                            const double before = std::pow(theirs.distance[(i + n - 1) % n], -power), own = std::pow(theirs.distance[i], -power),
                                         after = std::pow(theirs.distance[(i + 1) % n], -power);
                            const double f = arc ? shape.sides[i].arcAlong(theirs.foot[i]) : theirs.foot[i];
                            off = std::max(off, std::abs(s1[0][i] - std::clamp((f * own + after) / (before + own + after), 0.0, 1.0)));
                            weight_off = std::max(weight_off, std::abs(mine.foot_weight[i] - own / (before + own + after)) + std::abs(mine.foot[i] - f));
                            in_range = in_range && s1[0][i] >= 0 && s1[0][i] <= 1;
                            differs = differs || std::abs(s1[0][i] - s2[0][i]) > 1e-3;
                        }
                    }
                    check(fine, with + ": parameters at every point");
                    check(off < 1e-12, with + ": s is the interpolation of 0, the confocal parameter and 1 (off by " + std::to_string(off) + ")");
                    check(weight_off < 1e-12, with + ": the details have the parameter along the side and the share of its weight");
                    check(in_range, with + ": s is in [0, 1]");
                    check(same_h, with + ": h is not affected");
                    check(differs, with + ": another s than the Bernstein form");
                    // On the sides: the parameter of the side on it, 0 on the next side and 1 on the one before.
                    bool exact = true;
                    double towards = 0;
                    for (std::size_t side = 0; side < n; ++side) {
                        for (const double u : {0.0, 0.2, 0.5, 0.9, 1.0}) {
                            const SimpleDomain::On on{0, side, u};
                            const Vec3 p = shape.sides[side].eval(u);
                            Params s1, h1;
                            if (!shape.computeParameters(p, none, {}, shepard, s1, h1, &on)) { exact = false; continue; }
                            const double expected = arc ? shape.sides[side].arcFraction(u) : u;
                            exact = exact && s1[0][side] == expected;
                            if (u > 0 && u < 1) { exact = exact && s1[0][(side + 1) % n] == 0.0 && s1[0][(side + n - 1) % n] == 1.0; }
                            // Next to the side s is near that value.
                            if (u > 0 && u < 1) {
                                const Vec3 inner = p + (Vec3(5, which == 0 ? 6 : 1.5, 0) - p).normalized() * 1e-6;
                                Params s2, h2;
                                if (shape.computeParameters(inner, none, {}, shepard, s2, h2)) { towards = std::max(towards, std::abs(s2[0][side] - expected)); }
                            }
                        }
                    }
                    check(exact, with + ": on a side s is its parameter, and 0 and 1 for its neighbours");
                    check(towards < 1e-4, with + ": s is continuous up to the side (" + std::to_string(towards) + ")");
                }
            }
            // With a power above 1 the neighbours do not turn the lines of s where they leave the side:
            // s differs from the parameter along the side by the power p of the distance from the side.
            {
                SimpleDomain::ParameterOptions confocal = formerOptions();
                confocal.distance = distance;
                confocal.side_parameter = Side::ConfocalBezier;
                confocal.deviation_threshold = -1.0;
                const std::size_t side = which == 0 ? 2 : 0;   // a straight side
                const Vec3 on_side = shape.sides[side].eval(0.4);
                const Vec3 inwards = (Vec3(5, which == 0 ? 6 : 1.5, 0) - on_side).normalized();
                std::array<double, 2> gap{};
                for (std::size_t k = 0; k < 2; ++k) {
                    SimpleDomain::ParameterOptions shepard = confocal;
                    shepard.side_parameter = Side::ConfocalShepard;   // (with the threshold of `confocal`: every side)
                    Params s1, h1, s2, h2;
                    SimpleDomain::ParameterDetails theirs;
                    const Vec3 p = on_side + inwards * (k == 0 ? 1e-2 : 1e-3);
                    if (shape.computeParameters(p, none, {}, shepard, s1, h1) && shape.computeParameters(p, none, {}, confocal, s2, h2, nullptr, &theirs)) {
                        gap[k] = std::abs(s1[0][side] - theirs.foot[side]);
                    }
                }
                check(gap[0] > 0 && gap[1] < 0.02 * gap[0], "confocal Shepard, shape " + std::to_string(which) + " (distance " + std::to_string(int(distance)) +
                                                                "): with the power 2, s leaves the side as its parameter does (" + std::to_string(gap[0]) +
                                                                " and " + std::to_string(gap[1]) + ")");
            }
        }
        // Which sides: those whose blended s deviates by more than the threshold, as for the
        // Bernstein form; the others have the blended s. Deviations given with the options
        // must be one per side.
        {
            SimpleDomain::ParameterOptions shepard = formerOptions(), blended = formerOptions(), all = formerOptions();
            shepard.side_parameter = all.side_parameter = Side::ConfocalShepard;
            all.deviation_threshold = -1.0;
            const std::vector<double> deviations = shape.sideDeviations(shepard);
            check(deviations.size() == n, "confocal Shepard: a deviation per side");
            // A threshold between the deviations: some sides in the form, some not.
            std::vector<double> sorted = deviations;
            std::sort(sorted.begin(), sorted.end());
            shepard.deviation_threshold = 0.5 * (sorted[n / 2 - 1] + sorted[n / 2]);
            bool chosen = true, given = true;
            std::size_t in_form = 0;
            for (const Vec3& p : points) {
                Params s1, h1, s0, h0, s2, h2, s3, h3;
                SimpleDomain::ParameterOptions with = shepard;
                with.side_deviation = deviations;
                if (!shape.computeParameters(p, none, {}, shepard, s1, h1) || !shape.computeParameters(p, none, {}, blended, s0, h0) ||
                    !shape.computeParameters(p, none, {}, all, s2, h2) || !shape.computeParameters(p, none, {}, with, s3, h3)) {
                    chosen = false;
                    continue;
                }
                given = given && s3 == s1;
                for (std::size_t i = 0; i < n; ++i) {
                    const bool above = deviations[i] > shepard.deviation_threshold;
                    chosen = chosen && s1[0][i] == (above ? s2[0][i] : s0[0][i]);
                    in_form += above ? 1 : 0;
                }
            }
            check(chosen && in_form > 0 && in_form < n * points.size(), "confocal Shepard, shape " + std::to_string(which) +
                                                                           ": the sides above the threshold take the form, the others the blended s");
            check(given, "confocal Shepard: the deviations given with the options are those computed");
            shepard.deviation_threshold = 1.0;
            Params s1, h1, s0, h0;
            check(shape.computeParameters(points.front(), none, {}, shepard, s1, h1) && shape.computeParameters(points.front(), none, {}, blended, s0, h0) &&
                      s1 == s0,
                  "confocal Shepard: with the threshold 1 it is the blended s");
            shepard.side_deviation = {0.5};
            check(!shape.computeParameters(points.front(), none, {}, shepard, s1, h1), "confocal Shepard: deviations of another number than the sides are refused");
        }
        // A power that is not above 0, or not a number, is refused.
        for (const double power : {0.0, -1.0, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}) {
            SimpleDomain::ParameterOptions shepard = formerOptions();
            shepard.side_parameter = Side::ConfocalShepard;
            shepard.shepard_power = power;
            Params s1, h1;
            check(!shape.computeParameters(points.front(), none, {}, shepard, s1, h1), "confocal Shepard: the power " + std::to_string(power) + " is refused");
            // (It is not looked at with another s.)
            shepard.side_parameter = Side::Blended;
            check(shape.computeParameters(points.front(), none, {}, shepard, s1, h1), "confocal Shepard: the power is not looked at with the blended s");
        }
    }

    // In SurfGBS: the examples are evaluated with it; the parameters are in [0, 1], the boundary
    // vertices of a side have the s of their neighbours 1 and 0 and their own s runs from 0 to 1.
    for (const char* example : {"DoubleVB.gbs", "Pocket.cgb", "VShape_hole.mgbs", "pd-pocket.mgbs", "patch-1.mgbs", "threeloops.mlp"}) {
        for (const double power : {2.0, 1.0}) {
            const std::string name = std::string(example) + " (confocal Shepard s, power " + std::to_string(power) + ")";
            SurfGBS::InputParams params = formerParams();
            params.implicit_parameters = true;
            params.implicit_side_parameter = Side::ConfocalShepard;
            params.implicit_shepard_power = power;
            params.implicit_deviation_threshold = -1.0;   // every side in the form
            SurfGBS surf;
            check(read(surf, example, params), name + ": read");
            const bool ok = surf.compute_domain_boundary() && surf.compute_domain_mesh() && surf.compute_local_parameters() &&
                            surf.compute_blend_functions() && surf.evaluate_mesh(surf.meshSurface, true, SurfGBS::GBS);
            check(ok && surf.implicit_parameters_applied, name + ": the patch is evaluated (" + surf.implicit_parameters_problem + ")");
            if (!ok || !surf.implicit_parameters_applied) { continue; }
            const SimpleDomain::ParameterOptions options = surf.implicit_parameter_options();
            check(options.side_parameter == Side::ConfocalShepard && options.shepard_power == power &&
                      options.side_deviation.size() == surf.num_sides[0] && options.side_deviation == surf.simple_domain_shape.sideDeviations(options),
                  name + ": the options have it, and the deviations of the sides");
            bool sound = true, finite = true;
            for (std::size_t v = 0; v < surf.meshDomain.n_vertices(); ++v) {
                for (std::size_t side = 0; side < surf.num_sides[0]; ++side) {
                    const double s = surf.s_coords[v][0][side], h = surf.h_coords[v][0][side];
                    sound = sound && s >= 0 && s <= 1 && h >= 0 && h <= 1;
                }
            }
            for (const auto v : surf.meshSurface.vertices()) {
                const auto q = surf.meshSurface.point(v);
                finite = finite && std::isfinite(q[0]) && std::isfinite(q[1]) && std::isfinite(q[2]);
            }
            check(sound, name + ": all parameters of the perimeter are in [0, 1]");
            check(finite, name + ": the patch is finite");
            bool ends = true, rising = true;
            const std::size_t n = surf.num_sides[0];
            for (std::size_t side = 0; side < n; ++side) {
                const auto& vertices = surf.domain_boundary_vertices[0][side];
                for (std::size_t i = 1; i + 1 < vertices.size(); ++i) {
                    const std::size_t v = std::size_t(vertices[i].idx());
                    ends = ends && surf.s_coords[v][0][(side + 1) % n] == 0.0 && surf.s_coords[v][0][(side + n - 1) % n] == 1.0;
                    rising = rising && surf.s_coords[v][0][side] > surf.s_coords[std::size_t(vertices[i - 1].idx())][0][side];
                }
            }
            check(ends, name + ": on a side, s of the next side is 0 and of the one before 1");
            check(rising, name + ": along a side its own s rises");
            // On the boundary s is what Confocal has there (the parameter of the side; 0 and 1
            // on the neighbours), and h is the same: the same boundary of the patch.
            SurfGBS::InputParams confocal_params = params;
            confocal_params.implicit_side_parameter = Side::Confocal;
            SurfGBS confocal;
            const bool also = read(confocal, example, confocal_params) && confocal.compute_domain_boundary() && confocal.compute_domain_mesh() &&
                              confocal.compute_local_parameters() && confocal.compute_blend_functions() &&
                              confocal.evaluate_mesh(confocal.meshSurface, true, SurfGBS::GBS) && confocal.implicit_parameters_applied;
            check(also, name + ": the patch with the confocal s");
            if (!also) { continue; }
            double moved = 0;
            bool same = confocal.meshSurface.n_vertices() == surf.meshSurface.n_vertices();
            for (const auto& loop : surf.domain_boundary_vertices) {
                for (const auto& side : loop) {
                    for (const auto& vertex : side) {
                        if (!same) { break; }
                        const auto p1 = surf.meshSurface.point(surf.meshSurface.vertex_handle(static_cast<unsigned int>(vertex.idx())));
                        const auto p2 = confocal.meshSurface.point(confocal.meshSurface.vertex_handle(static_cast<unsigned int>(vertex.idx())));
                        moved = std::max(moved, double((p1 - p2).norm()));
                    }
                }
            }
            check(same && moved < 1e-9, name + ": the boundary of the patch is that with the confocal s (off by " + std::to_string(moved) + ")");
        }
    }
}

// ParameterOptions::reparameterization: s of a side through a spline of one
// variable, fitted so that on the side it is the parameter wanted.
void testReparameterization() {
    using Side = SimpleDomain::SideParameter;
    using Target = SimpleDomain::Reparameterization;
    check(SimpleDomain::ParameterOptions().reparameterization == Target::None &&
              SurfGBS::InputParams().implicit_reparameterization == Target::None,
          "re-parameterization: none by default");
    const std::vector<SimpleDomain::HWidth> none;
    // The square with a parabolic side, and the hairpin (a deep notch between two short sides,
    // along which the blended s stalls).
    const Vec3 a(-2, 0, 0), b(-1, 0, 0), c(1, 0, 0), d(2, 0, 0), e(12, 16, 0), f(-12, 16, 0), top(0, 20, 0);
    const std::vector<std::vector<Loop>> shapes = {
        square(3.0), {{line(a, b, 8), bezier(b, top, c, 40), line(c, d, 8), line(d, e, 16), line(e, f, 16), line(f, a, 16)}}};
    for (std::size_t which = 0; which < shapes.size(); ++which) {
        SimpleDomain shape;
        check(shape.fit(shapes[which]), "re-parameterization: fitted");
        const std::size_t n = shape.sides.size();
        std::vector<Vec3> points;
        if (which == 0) {
            for (int ix = 1; ix < 20; ++ix) {
                for (int iy = 4; iy < 20; ++iy) { points.push_back(Vec3(0.5 * ix, 0.5 * iy, 0)); }
            }
        } else {
            for (const double x : {-9.0, -6.0, -4.0, 4.0, 6.0, 9.0}) {
                for (const double y : {13.5, 12.0, 14.5}) { points.push_back(Vec3(x, y, 0)); }
            }
        }
        check(SimpleDomain().sideSplines({}).empty() && shape.sideSplines({}).empty(), "re-parameterization: no functions without it");
        struct Kind {
            const char* name;
            Side side;
            double threshold;
            bool arc;
        };
        const Kind kinds[] = {{"blended", Side::Blended, 0.2, false}, {"confocal Bezier on every side", Side::ConfocalBezier, -1.0, false},
                              {"confocal Shepard on every side", Side::ConfocalShepard, -1.0, false},
                              {"confocal by arc length", Side::Confocal, 0.2, true}, {"foot", Side::Foot, 0.2, false}};
        for (const Kind& kind : kinds) {
            for (const Target target : {Target::Parabola, Target::ArcLength, Target::Ribbon}) {
                const std::string with = "re-parameterization, shape " + std::to_string(which) + ", " + kind.name + ", target " + std::to_string(int(target));
                SimpleDomain::ParameterOptions plain = formerOptions();
                plain.side_parameter = kind.side;
                plain.deviation_threshold = kind.threshold;
                plain.arc_length = kind.arc;
                SimpleDomain::ParameterOptions options = plain;
                options.reparameterization = target;
                // (The parameter of a boundary curve that runs as the square of the side's own.)
                if (target == Target::Ribbon) {
                    options.ribbon_parameter.assign(n, {});
                    for (std::size_t i = 0; i < n; ++i) {
                        for (int k = 0; k <= 40; ++k) { options.ribbon_parameter[i].push_back({k / 40.0, (k / 40.0) * (k / 40.0)}); }
                    }
                }
                // A side's function is there exactly if the s of the side rises along it -- also for
                // a parameter with bends in it, which the fit as it is would overshoot at.
                if (target == Target::Ribbon) {
                    SimpleDomain::ParameterOptions bent = options;
                    for (auto& pairs : bent.ribbon_parameter) { pairs = {{0.0, 0.0}, {0.3, 0.02}, {0.35, 0.6}, {0.9, 0.62}, {1.0, 1.0}}; }
                    const std::vector<SimpleDomain::SideSpline> bent_splines = shape.sideSplines(bent);
                    const std::vector<SimpleDomain::SideSpline> smooth_splines = shape.sideSplines(options);
                    // (Bends as sharp as these a spline of 16 spans misses by more than is taken: what
                    // counts here is that every fit rises, taken or not.)
                    bool rising = bent_splines.size() == n;
                    double worst = 0;
                    for (std::size_t i = 0; i < n && rising; ++i) {
                        worst = std::max(worst, bent_splines[i].residual);
                        for (int k = 0; k < 400 && bent_splines[i].applied; ++k) {
                            rising = rising && bent_splines[i].eval((k + 1) / 400.0) >= bent_splines[i].eval(k / 400.0) - 1e-12;
                        }
                        rising = rising && (bent_splines[i].applied == (bent_splines[i].residual <= 0.02) || !smooth_splines[i].applied);
                    }
                    check(rising, with + ": a parameter with bends in it: the fits rise, and are taken if they are close (worst " + std::to_string(worst) + ")");
                }
                const auto wanted = [&](std::size_t side, double t) {
                    if (target == Target::Parabola) { return t; }
                    if (target == Target::ArcLength) { return shape.sides[side].arcFraction(t); }
                    // (Between the pairs given the parameter is taken linearly.)
                    const int j = std::min(int(t * 40.0), 39);
                    const double u0 = j / 40.0, u1 = (j + 1) / 40.0;
                    return u0 * u0 + (t - u0) / (u1 - u0) * (u1 * u1 - u0 * u0);
                };
                const std::vector<SimpleDomain::SideSpline> splines = shape.sideSplines(options);
                check(splines.size() == n, with + ": a function per side");
                if (splines.size() != n) { continue; }
                SimpleDomain::ParameterOptions given = options;
                given.side_spline = splines;
                double worst_residual = 0, beyond = 0, between = 0;
                bool rises = true, ends = true, decided = true, exact = true;
                std::size_t applied = 0;
                for (std::size_t i = 0; i < n; ++i) {
                    // Whether the s of the side rises all along it, at the samples the fit takes.
                    bool rising = true;
                    double before = -1;
                    for (int k = 0; k <= 64; ++k) {
                        const SimpleDomain::On on{0, i, k / 64.0};
                        Params s0, h0;
                        if (!shape.computeParameters(shape.sides[i].eval(k / 64.0), none, {}, plain, s0, h0, &on)) { rising = false; break; }
                        rising = rising && s0[0][i] >= before - 1e-12;
                        before = s0[0][i];
                    }
                    decided = decided && (rising || !splines[i].applied) && (splines[i].applied || !rising || splines[i].residual > 0.02);
                    if (!splines[i].applied) {
                        // The side keeps its s.
                        for (const Vec3& p : points) {
                            Params s0, h0, s1, h1;
                            exact = exact && shape.computeParameters(p, none, {}, plain, s0, h0) && shape.computeParameters(p, none, {}, given, s1, h1) &&
                                    s1[0][i] == s0[0][i];
                        }
                        continue;
                    }
                    ++applied;
                    worst_residual = std::max(worst_residual, splines[i].residual);
                    ends = ends && splines[i].eval(0.0) == 0.0 && splines[i].eval(1.0) == 1.0 && splines[i].coefficients.size() >= 4;
                    for (int k = 0; k < 400; ++k) { rises = rises && splines[i].eval((k + 1) / 400.0) >= splines[i].eval(k / 400.0) - 1e-12; }
                    // On the side: the parameter wanted, at the samples of the fit within its residual,
                    // and between them about as near; on the neighbours 0 and 1.
                    for (int k = 0; k <= 128; ++k) {
                        const double t = k / 128.0;
                        const SimpleDomain::On on{0, i, t};
                        Params s1, h1;
                        if (!shape.computeParameters(shape.sides[i].eval(t), none, {}, given, s1, h1, &on)) { exact = false; continue; }
                        const double off = std::abs(s1[0][i] - wanted(i, t));
                        if (k % 2 == 0) { beyond = std::max(beyond, off - splines[i].residual); } else { between = std::max(between, off); }
                        if (k > 0 && k < 128) { exact = exact && s1[0][(i + 1) % n] == 0.0 && s1[0][(i + n - 1) % n] == 1.0; }
                    }
                }
                // Inside: s is the function of the s it was, h is what it was; the functions fitted
                // on the spot are those given.
                double composed = 0;
                bool same_h = true, same = true, in_range = true;
                std::size_t index = 0;
                for (const Vec3& p : points) {
                    // (A fit on the spot is 65 evaluations a side: at every sixteenth point.)
                    const bool on_the_spot = index++ % 16 == 0;
                    Params s0, h0, s1, h1, s2, h2;
                    if (!shape.computeParameters(p, none, {}, plain, s0, h0) || !shape.computeParameters(p, none, {}, given, s1, h1) ||
                        (on_the_spot && !shape.computeParameters(p, none, {}, options, s2, h2))) {
                        exact = false;
                        continue;
                    }
                    same_h = same_h && h1 == h0;
                    if (on_the_spot) { same = same && s2 == s1; }
                    for (std::size_t i = 0; i < n; ++i) {
                        in_range = in_range && s1[0][i] >= 0 && s1[0][i] <= 1;
                        if (splines[i].applied) { composed = std::max(composed, std::abs(s1[0][i] - std::clamp(splines[i].eval(s0[0][i]), 0.0, 1.0))); }
                    }
                }
                check(decided, with + ": a side whose s does not rise along it has no function");
                check(applied > 0, with + ": sides with a function (" + std::to_string(applied) + " of " + std::to_string(n) + ")");
                check(ends && rises, with + ": the functions go from 0 to 1 and rise");
                check(beyond < 1e-9 && exact, with + ": on a side s is the parameter wanted within the residual of the fit, 0 and 1 for the neighbours");
                check(worst_residual < 0.02 && between < 0.03, with + ": the fit is close (residual " + std::to_string(worst_residual) +
                                                                   ", between the samples " + std::to_string(between) + ")");
                check(composed < 1e-14 && in_range, with + ": inside, s is the function of the s it was, within [0, 1]");
                check(same_h, with + ": h is not affected");
                check(same, with + ": the functions fitted on the spot are those given");
                // Functions of another number than the sides are refused.
                SimpleDomain::ParameterOptions wrong = given;
                wrong.side_spline.pop_back();
                Params s1, h1;
                check(!shape.computeParameters(points.front(), none, {}, wrong, s1, h1), with + ": functions of another number than the sides are refused");
            }
        }
    }

    // In SurfGBS: the s of the boundary vertices of a side is the parameter of the boundary curve
    // there (what the harmonic s has), within the residual of the fit, for the sides that have a
    // function; the s of their neighbours is 1 and 0.
    for (const char* example : {"DoubleVB.gbs", "Pocket.cgb", "VShape_hole.mgbs", "pd-pocket.mgbs", "patch-1.mgbs"}) {
        for (const bool arc_samples : {false, true}) {
            const std::string name = std::string(example) + " (s re-parameterized to the ribbon" + (arc_samples ? ", samples by arc length)" : ")");
            SurfGBS::InputParams params = formerParams();
            params.implicit_parameters = true;
            params.implicit_reparameterization = Target::Ribbon;
            params.simple_domain_arc_samples = arc_samples;
            SurfGBS surf;
            check(read(surf, example, params), name + ": read");
            const bool ok = surf.compute_domain_boundary() && surf.compute_domain_mesh() && surf.compute_local_parameters() &&
                            surf.compute_blend_functions() && surf.evaluate_mesh(surf.meshSurface, true, SurfGBS::GBS);
            check(ok && surf.implicit_parameters_applied, name + ": the patch is evaluated (" + surf.implicit_parameters_problem + ")");
            if (!ok || !surf.implicit_parameters_applied) { continue; }
            const SimpleDomain::ParameterOptions options = surf.implicit_parameter_options();
            const std::size_t n = surf.num_sides[0];
            check(options.reparameterization == Target::Ribbon && options.side_spline.size() == n && options.ribbon_parameter.size() == n,
                  name + ": the options have the functions of the sides");
            if (options.side_spline.size() != n) { continue; }
            double off = 0, residual = 0;
            bool ends = true, finite = true;
            std::size_t applied = 0;
            for (std::size_t side = 0; side < n; ++side) {
                const auto& vertices = surf.domain_boundary_vertices[0][side];
                const auto& curve_parameters = surf.domain_boundary_params[0][side];
                if (options.side_spline[side].applied) {
                    ++applied;
                    residual = std::max(residual, options.side_spline[side].residual);
                }
                for (std::size_t i = 1; i + 1 < vertices.size(); ++i) {
                    const std::size_t v = std::size_t(vertices[i].idx());
                    ends = ends && surf.s_coords[v][0][(side + 1) % n] == 0.0 && surf.s_coords[v][0][(side + n - 1) % n] == 1.0;
                    if (options.side_spline[side].applied) { off = std::max(off, std::abs(surf.s_coords[v][0][side] - curve_parameters[i])); }
                }
            }
            for (const auto v : surf.meshSurface.vertices()) {
                const auto q = surf.meshSurface.point(v);
                finite = finite && std::isfinite(q[0]) && std::isfinite(q[1]) && std::isfinite(q[2]);
            }
            std::cout << name << ": " << applied << " of " << n << " sides; s off the curve parameter by " << off << " (residual of the fit " << residual << ")" << std::endl;
            check(applied > 0, name + ": sides with a function");
            check(off < residual + 0.01, name + ": on a side s is the parameter of the boundary curve");
            check(ends, name + ": on a side, s of the next side is 0 and of the one before 1");
            check(finite, name + ": the patch is finite");
        }
    }
}

// SimpleDomainGiven: the lines, parabolas and circles given (set by hand) instead of fitted.
void testGiven() {
    using libcdgbs::SimpleDomainGiven;
    const auto givenOf = [](const SimpleDomain& shape) {
        SimpleDomainGiven given;
        for (const auto& side : shape.sides) { given.sides.push_back({side.parabola, side.points}); }
        for (const auto& hole : shape.holes) { given.holes.push_back({hole.center, hole.radius}); }
        return given;
    };
    const auto original = [] {
        std::vector<Loop> loops = square(3.0);
        loops.push_back(ellipse(5.0, 6.5, 1.2, 1.2, 4, 8, -1.0));
        return loops;
    };
    std::vector<Loop> fitted_loops = original();
    SimpleDomain fitted;
    check(simplifyDomain(fitted_loops, fitted) && fitted.sides.size() == 4 && fitted.holes.size() == 1 && fitted.sides[0].parabola &&
              !fitted.sides[1].parabola,
          "given: the square with a parabolic side and a hole is fitted");

    // The fitted curves given back: the same domain, to the last bit.
    {
        std::vector<Loop> loops = original();
        SimpleDomain shape;
        std::string why;
        const bool ok = simplifyDomain(loops, givenOf(fitted), shape, formerDomain(), &why);
        check(ok && loops == fitted_loops, "given: the fitted curves given back are the fitted domain (" + why + ")");
        bool same = ok && shape.sides.size() == 4 && shape.holes.size() == 1 && shape.perimeter_inward == fitted.perimeter_inward;
        for (std::size_t i = 0; same && i < 4; ++i) {
            same = shape.sides[i].parabola == fitted.sides[i].parabola && shape.sides[i].points == fitted.sides[i].points;
        }
        same = same && shape.holes[0].center == fitted.holes[0].center && shape.holes[0].radius == fitted.holes[0].radius &&
               shape.holes[0].start_angle == fitted.holes[0].start_angle && shape.holes[0].turn == fitted.holes[0].turn &&
               shape.holes[0].samples == fitted.holes[0].samples;
        check(same, "given: ... with the fitted shape");
    }

    // Edited: a corner moved (in both sides that meet there), the parabola's middle point
    // moved, a straight side made a parabola, the hole moved and resized. The samples are on
    // these curves, at the parameters of a fitted domain; the domain is valid.
    SimpleDomainGiven edited = givenOf(fitted);
    const Vec3 corner(11.0, -0.5, 0);
    edited.sides[0].points[2] = corner;
    edited.sides[1].points[0] = corner;
    edited.sides[0].points[1] = Vec3(4.0, 2.0, 0);
    edited.sides[2].parabola = true;
    edited.sides[2].points[1] = Vec3(5.0, 9.0, 0);  // (into the square, from its top side)
    edited.holes[0].center = Vec3(5.5, 5.5, 0);
    edited.holes[0].radius = 1.5;
    for (const bool by_arc : {false, true}) {
        const std::string with = by_arc ? "given, samples by arc: " : "given: ";
        SimpleDomain::Options options = formerDomain();
        options.arc_length_samples = by_arc;
        std::vector<Loop> loops = original();
        SimpleDomain shape;
        std::string why;
        const bool ok = simplifyDomain(loops, edited, shape, options, &why);
        check(ok && isValidDomain(loops), with + "the edited curves are taken (" + why + ")");
        if (!ok) { continue; }
        check(shape.sides[0].points[1] == Vec3(4.0, 2.0, 0) && shape.sides[0].points[2] == corner && shape.sides[1].points[0] == corner &&
                  shape.sides[2].parabola && shape.sides[2].points[1] == Vec3(5.0, 9.0, 0) &&
                  shape.sides[1].points[1] == (shape.sides[1].points[0] + shape.sides[1].points[2]) / 2 && !shape.sides[1].parabola,
              with + "the shape has the control points given, a line its middle");
        check(shape.holes[0].center == Vec3(5.5, 5.5, 0) && shape.holes[0].radius == 1.5 && shape.holes[0].turn == fitted.holes[0].turn &&
                  shape.holes[0].start_angle == fitted.holes[0].start_angle && shape.holes[0].samples == fitted.holes[0].samples,
              with + "the hole has the centre and radius given, and runs as before");
        check(shape.arc_length_samples == by_arc, with + "the samples as the options say");
        double off = 0, round = 0, uneven = 0;
        bool joined = true;
        for (std::size_t i = 0; i < 4; ++i) {
            const Edge& edge = loops[0][i];
            const std::size_t n = edge.size() - 1;
            joined = joined && edge.front() == shape.sides[i].points[0] && edge.back() == shape.sides[i].points[2] &&
                     edge.back() == loops[0][(i + 1) % 4].front();
            double shortest = std::numeric_limits<double>::infinity(), longest = 0;
            for (std::size_t k = 0; k <= n; ++k) {
                off = std::max(off, (edge[k] - shape.sides[i].eval(shape.sampleParameter(i, k, n))).norm());
                if (k > 0) {
                    shortest = std::min(shortest, (edge[k] - edge[k - 1]).norm());
                    longest = std::max(longest, (edge[k] - edge[k - 1]).norm());
                }
            }
            if (shape.sides[i].parabola) { uneven = std::max(uneven, longest / shortest); }
        }
        for (const Edge& edge : loops[1]) {
            for (const Vec3& q : edge) { round = std::max(round, std::abs((q - Vec3(5.5, 5.5, 0)).norm() - 1.5)); }
        }
        check(joined, with + "the sides begin and end at the corners given");
        check(off < 1e-12, with + "the samples are on the curves given (off by " + std::to_string(off) + ")");
        check(round < 1e-12, with + "the samples of the hole are on the circle given");
        check(by_arc ? uneven < 1.05 : uneven > 1.05, with + "spaced by the parameter or by the arc (" + std::to_string(uneven) + ")");
        check(loops[0][0].size() == 21 && loops[0][1].size() == 11 && loops[1][0].size() == 9, with + "the numbers of samples stay");
    }

    // A parabola given may bulge out of the domain (a reversed one); one whose middle control
    // point is on its chord is the straight line.
    {
        SimpleDomainGiven given = givenOf(fitted);
        given.sides[0].points[1] = Vec3(5, -2, 0);
        std::vector<Loop> loops = original();
        SimpleDomain shape;
        std::string why;
        check(simplifyDomain(loops, given, shape, formerDomain(), &why) && shape.sides[0].parabola &&
                  shape.sides[0].reversed(shape.perimeter_inward) && shape.sides[0].points[1] == Vec3(5, -2, 0) && shape.repairs.empty(),
              "given, a parabola bulging outwards: taken as it is, reversed (" + why + ")");
        double off = 0;
        for (std::size_t i = 0; i < loops[0][0].size(); ++i) {
            off = std::max(off, (loops[0][0][i] - shape.sides[0].eval(double(i) / double(loops[0][0].size() - 1))).norm());
        }
        check(off < 1e-12, "given, a parabola bulging outwards: the samples are on it");
        given.sides[0].points[1] = Vec3(3, 0, 0);
        loops = original();
        check(simplifyDomain(loops, given, shape, formerDomain(), &why) && !shape.sides[0].parabola &&
                  shape.sides[0].points[1] == Vec3(5, 0, 0),
              "given, a parabola with its middle point on the chord: the straight line (" + why + ")");
    }

    // Refused, with the loops left as they were and an empty shape.
    {
        struct Case {
            const char* name;
            std::function<void(SimpleDomainGiven&)> spoil;
            const char* reason;  // a part of it
        };
        const std::vector<Case> cases{
            {"a side too few", [](SimpleDomainGiven& g) { g.sides.pop_back(); }, "sides and holes"},
            {"a hole too many", [](SimpleDomainGiven& g) { g.holes.push_back({Vec3(2, 8, 0), 0.5}); }, "sides and holes"},
            {"a corner in two places", [](SimpleDomainGiven& g) { g.sides[1].points[0] += Vec3(0, 1e-9, 0); }, "does not end where"},
            {"a side without length",
             [](SimpleDomainGiven& g) { g.sides[0].points[2] = g.sides[0].points[0]; g.sides[1].points[0] = g.sides[0].points[0]; }, "no length"},
            {"a point that is not a number", [](SimpleDomainGiven& g) { g.sides[0].points[1][0] = std::nan(""); }, "not finite"},
            {"a radius of zero", [](SimpleDomainGiven& g) { g.holes[0].radius = 0.0; }, "radius above 0"},
            {"a radius that is not a number", [](SimpleDomainGiven& g) { g.holes[0].radius = std::nan(""); }, "radius above 0"},
            {"a hole across the perimeter", [](SimpleDomainGiven& g) { g.holes[0].center = Vec3(9.5, 5, 0); }, "intersect"},
            {"a hole outside", [](SimpleDomainGiven& g) { g.holes[0].center = Vec3(20, 5, 0); }, "outside"},
            {"a corner dragged across the square",
             [](SimpleDomainGiven& g) { g.sides[1].points[2] = Vec3(5, -4, 0); g.sides[2].points[0] = Vec3(5, -4, 0); }, "not valid"},
            {"the perimeter run the other way",
             [](SimpleDomainGiven& g) {
                 const Vec3 a(0, 0, 0), b(0, 10, 0), c(10, 10, 0), d(10, 0, 0);
                 g.sides[0] = {false, {a, a, b}};
                 g.sides[1] = {false, {b, b, c}};
                 g.sides[2] = {false, {c, c, d}};
                 g.sides[3] = {false, {d, d, a}};
             },
             "inside out"},
        };
        for (const Case& c : cases) {
            SimpleDomainGiven given = givenOf(fitted);
            c.spoil(given);
            std::vector<Loop> loops = original();
            const std::vector<Loop> before = loops;
            SimpleDomain shape;
            shape.sides.resize(2);
            std::string why;
            const bool ok = simplifyDomain(loops, given, shape, formerDomain(), &why);
            check(!ok && why.find(c.reason) != std::string::npos, std::string("given, ") + c.name + ": refused (" + why + ")");
            check(loops == before && shape.sides.empty() && shape.holes.empty(), std::string("given, ") + c.name + ": nothing is changed");
        }
    }

    // In a patch: SurfGBS::simple_domain_given. The fitted curves given back give the patch
    // of the fitted domain; edited ones another, with implicit parameters all the same; curves
    // that cannot be used leave the domain as it was, with the reason.
    {
        SurfGBS::InputParams params = formerParams();
        params.target_length = 8.0;
        params.implicit_parameters = true;
        const auto run = [&](SurfGBS& surf, const SimpleDomainGiven* given) {
            if (!read(surf, "DoubleVB.gbs", params)) { return false; }
            if (given) { surf.simple_domain_given = *given; }
            return surf.compute_domain_boundary() && surf.compute_domain_mesh() && surf.compute_local_parameters() &&
                   surf.compute_blend_functions() && surf.evaluate_mesh(surf.meshSurface, true, SurfGBS::GBS);
        };
        SurfGBS plain;
        check(run(plain, nullptr) && plain.simple_domain_applied && plain.implicit_parameters_applied, "given, DoubleVB: the fitted patch");
        const SimpleDomainGiven given = givenOf(plain.simple_domain_shape);
        SurfGBS same;
        check(run(same, &given) && same.simple_domain_applied && same.implicit_parameters_applied, "given, DoubleVB: with the fitted curves given");
        bool equal = same.meshSurface.n_vertices() == plain.meshSurface.n_vertices() && same.domain_boundary_curves == plain.domain_boundary_curves;
        for (auto v = plain.meshSurface.vertices_begin(); equal && v != plain.meshSurface.vertices_end(); ++v) {
            equal = plain.meshSurface.point(*v) == same.meshSurface.point(*v);
        }
        check(equal, "given, DoubleVB: ... the same patch, to the last bit");
        // A parabolic side made flatter, and a corner moved.
        SimpleDomainGiven edited = given;
        std::size_t curved = 0;
        while (curved < edited.sides.size() && !edited.sides[curved].parabola) { ++curved; }
        check(curved < edited.sides.size(), "given, DoubleVB: it has a parabolic side");
        if (curved < edited.sides.size()) {
            auto& side = edited.sides[curved];
            side.points[1] = (side.points[1] + (side.points[0] + side.points[2]) / 2) / 2;
            const std::size_t n = edited.sides.size(), next = (curved + 2) % n, before = (next + n - 1) % n;
            const Vec3 moved = edited.sides[next].points[0] + 0.03 * (edited.sides[next].points[2] - edited.sides[next].points[0]);
            edited.sides[next].points[0] = moved;
            edited.sides[before].points[2] = moved;
            SurfGBS other;
            check(run(other, &edited) && other.simple_domain_applied && other.implicit_parameters_applied,
                  "given, DoubleVB: with edited curves (" + other.simple_domain_problem + other.implicit_parameters_problem + ")");
            check(other.simple_domain_shape.sides[curved].points[1] == Vec3(side.points[1][0], side.points[1][1], 0) &&
                      other.simple_domain_shape.sides[next].points[0] == Vec3(moved[0], moved[1], 0),
                  "given, DoubleVB: the domain has the curves given");
            // (With the harmonic parameters a boundary vertex is at the sample of its index.)
            SurfGBS harmonic;
            params.implicit_parameters = false;
            params.simple_domain = true;
            check(run(harmonic, &edited) && harmonic.simple_domain_applied && boundaryError(harmonic) <= 1e-4,  // (as for the fitted domain in testExamples)
                  "given, DoubleVB: over the edited domain the patch still has its boundary (" + std::to_string(boundaryError(harmonic)) + ")");
            params.implicit_parameters = true;
            params.simple_domain = false;
            bool finite = true, differs = other.meshSurface.n_vertices() != plain.meshSurface.n_vertices();
            for (auto v = other.meshSurface.vertices_begin(); v != other.meshSurface.vertices_end(); ++v) {
                const auto q = other.meshSurface.point(*v);
                finite = finite && std::isfinite(q[0]) && std::isfinite(q[1]) && std::isfinite(q[2]);
            }
            for (std::size_t i = 0; !differs && i < other.domain_boundary_curves[0].size(); ++i) {
                differs = other.domain_boundary_curves[0][i] != plain.domain_boundary_curves[0][i];
            }
            check(finite && differs, "given, DoubleVB: a finite patch over another domain");
        }
        // Curves that cannot be used: the domain is not simplified (and the parameters are the harmonic ones).
        SimpleDomainGiven bad = given;
        bad.sides.pop_back();
        SurfGBS refused;
        check(run(refused, &bad) && !refused.simple_domain_applied && !refused.implicit_parameters_applied &&
                  refused.simple_domain_problem.find("sides and holes") != std::string::npos,
              "given, DoubleVB: curves for other sides are not used (" + refused.simple_domain_problem + ")");
        // Loading ribbons again forgets the curves given.
        check(refused.simple_domain_given.has_value() && read(refused, "DoubleVB.gbs", params) && !refused.simple_domain_given.has_value(),
              "given, DoubleVB: curves given are forgotten when ribbons are loaded");
    }
}

// ParameterOptions::cut_fade: the h-widths taken up gradually, so that h
// does not jump when a width drops below 1.
// Reversed parabolas: sides that bulge out of the domain (after the note
// "Forditott parabola elek", v1.3).
// writeDomain: the .dom file of a simplified domain (doc/format_specs/dom_format.txt).
void testWriteDomain() {
    using libcdgbs::writeDomain;
    // What a file says: the two counts and the numbers of every line.
    struct Read {
        bool ok = false;
        std::size_t sides = 0, holes = 0;
        std::vector<std::vector<double> > lines;  // the leading number of each included
    };
    const auto read = [](const std::string& text) {
        Read r;
        std::istringstream in(text);
        std::string line;
        if (!std::getline(in, line)) { return r; }
        std::istringstream head(line);
        if (!(head >> r.sides >> r.holes)) { return r; }
        while (std::getline(in, line)) {
            std::istringstream numbers(line);
            std::vector<double> values;
            for (double x; numbers >> x;) { values.push_back(x); }
            r.lines.push_back(values);
        }
        r.ok = r.lines.size() == r.sides + r.holes && !text.empty() && text.back() == '\n';
        return r;
    };

    // A shape with numbers that are short in decimal: the text itself.
    SimpleDomain shape;
    shape.sides.resize(3);
    shape.sides[0].points = {Vec3(0, 0, 0), Vec3(2, 0, 0), Vec3(4, 0, 0)};
    shape.sides[1].parabola = true;
    shape.sides[1].points = {Vec3(4, 0, 0), Vec3(4, 4, 0), Vec3(0, 4, 0)};
    shape.sides[2].points = {Vec3(0, 4, 0), Vec3(0, 2, 0), Vec3(0, 0, 0)};
    shape.holes.resize(1);
    shape.holes[0].center = Vec3(1, 1, 0);
    shape.holes[0].radius = 0.5;
    {
        std::ostringstream out;
        check(writeDomain(shape, out), "dom: a shape is written");
        check(out.str() == "3 1\n1 0 0 4 0\n2 4 0 4 4 0 4\n1 0 4 0 0\n1 1 1 0.5\n", "dom: lines, a parabola and a circle, as text: " + out.str());
    }

    // An ellipse: its foci and the sum of the distances from them. Along the x axis the numbers are exact.
    shape.holes.resize(2);
    shape.holes[1].center = Vec3(2, 2.5, 0);
    shape.holes[1].ellipse = true;
    shape.holes[1].major = 1.25;
    shape.holes[1].minor = 0.75;  // the foci 1 from the centre
    shape.holes[1].radius = 1.0;  // (the mean radius is not written)
    shape.holes[1].axis_angle = 0.0;
    {
        std::ostringstream out;
        check(writeDomain(shape, out) && out.str() == "3 2\n1 0 0 4 0\n2 4 0 4 4 0 4\n1 0 4 0 0\n1 1 1 0.5\n2 3 2.5 1 2.5 2.5\n",
              "dom: an ellipse along the x axis, as text: " + out.str());
    }
    // ... turned: the first focus is the one in the direction of the major axis, the curve is the one written.
    for (const double angle : {0.7, -1.2, 1.5707963267948966}) {
        shape.holes[1].axis_angle = angle;
        std::ostringstream out;
        const bool ok = writeDomain(shape, out);
        const Read r = read(out.str());
        const std::string what = "dom: an ellipse at the angle " + std::to_string(angle);
        check(ok && r.ok && r.sides == 3 && r.holes == 2 && r.lines[4].size() == 6 && r.lines[4][0] == 2, what + " has two foci");
        if (!(ok && r.ok && r.lines.size() == 5 && r.lines[4].size() == 6)) { continue; }
        const Vec3 f1(r.lines[4][1], r.lines[4][2], 0), f2(r.lines[4][3], r.lines[4][4], 0);
        const double q = r.lines[4][5];
        check(q == 2.5, what + ": the sum of the distances is twice the major semi-axis");
        check(((f1 + f2) / 2 - shape.holes[1].center).norm() < 1e-15 && std::abs((f1 - f2).norm() - 2.0) < 1e-15, what + ": the foci about the centre");
        check(((f1 - f2).normalized() - Vec3(std::cos(angle), std::sin(angle), 0)).norm() < 1e-15, what + ": the first focus along the major axis");
        double worst = 0.0;
        shape.holes[1].samples = 16;
        for (int k = 0; k < 16; ++k) {
            const Vec3 point = shape.holes[1].eval(k / 16.0);
            worst = std::max(worst, std::abs((point - f1).norm() + (point - f2).norm() - q));
        }
        check(worst < 1e-14, what + ": the points of the hole have that sum");
    }

    // Numbers that are not short: 17 digits give every one back to the last bit.
    {
        SimpleDomain odd = shape;
        odd.holes.resize(1);
        odd.sides[0].points[2] = odd.sides[1].points[0] = Vec3(4.0 + 1.0 / 3.0, 1e-9 / 7.0, 0);
        odd.sides[1].points[1] = Vec3(std::sqrt(17.0), 3.9999999999999996, 0);
        odd.holes[0].center = Vec3(0.1 + 0.9, 1.0000000000000002, 0);
        odd.holes[0].radius = 1.0 / 3.0;
        std::ostringstream out;
        const bool ok = writeDomain(odd, out);
        const Read r = read(out.str());
        bool same = ok && r.ok && r.sides == 3 && r.holes == 1;
        for (std::size_t i = 0; same && i < 3; ++i) {
            const auto& side = odd.sides[i];
            const auto& line = r.lines[i];
            same = line.size() == (side.parabola ? 7u : 5u) && line[0] == (side.parabola ? 2 : 1);
            for (std::size_t k = 0, at = 1; same && k < 3; ++k) {
                if (k == 1 && !side.parabola) { continue; }
                same = line[at] == side.points[k][0] && line[at + 1] == side.points[k][1];
                at += 2;
            }
        }
        same = same && r.lines[3] == std::vector<double>{1, odd.holes[0].center[0], odd.holes[0].center[1], odd.holes[0].radius};
        check(same, "dom: the numbers read back are the numbers of the shape, exactly");
    }

    // A hole marked as an ellipse with equal semi-axes is the circle.
    {
        SimpleDomain round = shape;
        round.holes[1].minor = round.holes[1].major;
        round.holes[1].axis_angle = 0.3;
        std::ostringstream out;
        check(writeDomain(round, out) && out.str() == "3 2\n1 0 0 4 0\n2 4 0 4 4 0 4\n1 0 4 0 0\n1 1 1 0.5\n1 2 2.5 1.25\n",
              "dom: an ellipse with equal semi-axes is written as a circle: " + out.str());
    }

    // A fitted domain: the curves that simplifyDomain gave.
    {
        std::vector<Loop> loops = square(3.0);
        loops.push_back(ellipse(5.0, 6.5, 1.2, 1.2, 4, 8, -1.0));
        loops.push_back(ellipse(5.0, 2.5, 2.0, 0.8, 4, 8, -1.0));
        SimpleDomain fitted;
        std::string why;
        const bool fit = simplifyDomain(loops, fitted, SimpleDomain::Options(), &why);
        check(fit && fitted.holes.size() == 2 && !fitted.holes[0].ellipse && fitted.holes[1].ellipse, "dom: a square with a round and a long hole is fitted (" + why + ")");
        std::ostringstream out;
        const bool ok = fit && writeDomain(fitted, out);
        const Read r = read(out.str());
        bool same = ok && r.ok && r.sides == fitted.sides.size() && r.holes == 2;
        for (std::size_t i = 0; same && i < fitted.sides.size(); ++i) {
            const auto& side = fitted.sides[i];
            same = r.lines[i].size() == (side.parabola ? 7u : 5u) && r.lines[i][1] == side.points[0][0] && r.lines[i][2] == side.points[0][1] &&
                   r.lines[i][r.lines[i].size() - 2] == side.points[2][0] && r.lines[i].back() == side.points[2][1];
            // (Every side ends where the next begins, in the file as in the shape.)
            const auto& next = r.lines[(i + 1) % fitted.sides.size()];
            same = same && next.size() >= 5 && next[1] == r.lines[i][r.lines[i].size() - 2] && next[2] == r.lines[i].back();
        }
        check(same, "dom: the sides of the fitted domain, each ending where the next begins");
        if (same) {
            const auto& circle = r.lines[fitted.sides.size()];
            const auto& oval = r.lines[fitted.sides.size() + 1];
            check(circle == std::vector<double>{1, fitted.holes[0].center[0], fitted.holes[0].center[1], fitted.holes[0].radius}, "dom: its circle");
            check(oval.size() == 6 && oval[0] == 2 && oval[5] == 2.0 * fitted.holes[1].major, "dom: its ellipse");
            if (oval.size() == 6) {
                const Vec3 f1(oval[1], oval[2], 0), f2(oval[3], oval[4], 0);
                double worst = 0.0;
                for (int k = 0; k < 32; ++k) {
                    const Vec3 point = fitted.holes[1].eval(k / 32.0);
                    worst = std::max(worst, std::abs((point - f1).norm() + (point - f2).norm() - oval[5]));
                }
                check(worst < 1e-13, "dom: the points of the fitted ellipse have the sum of distances written");
            }
        }
    }

    // What cannot be written is not written in part.
    {
        std::ostringstream out;
        check(!writeDomain(SimpleDomain(), out) && out.str().empty(), "dom: a shape without sides is refused");
        SimpleDomain bad = shape;
        bad.holes[1].center[1] = std::numeric_limits<double>::quiet_NaN();
        check(!writeDomain(bad, out) && out.str().empty(), "dom: a number that is not one is refused, with nothing written");
        bad = shape;
        bad.sides[1].points[1][0] = std::numeric_limits<double>::infinity();
        check(!writeDomain(bad, out) && out.str().empty(), "dom: ... also in a side");
        // (The middle point of a straight line is not written, and not looked at.)
        bad = shape;
        bad.sides[0].points[1][0] = std::numeric_limits<double>::quiet_NaN();
        check(writeDomain(bad, out) && !out.str().empty(), "dom: the middle point of a straight side does not matter");
        std::ostringstream failed;
        failed.setstate(std::ios::failbit);
        check(!writeDomain(shape, failed) && failed.str().empty(), "dom: a stream that has failed is refused");
    }
}

void testReversed() {
    using Side = SimpleDomain::SideParameter;
    const std::vector<SimpleDomain::HWidth> none;
    // Which sides are reversed: by the fit, both ways around, with the threshold an option.
    for (const bool clockwise : {false, true}) {
        const std::string name = std::string("reversed") + (clockwise ? ", clockwise" : "");
        std::vector<Loop> loops = square(-4.0);
        if (clockwise) { loops[0] = reversed(loops[0]); }
        const std::size_t curved = clockwise ? 3 : 0;
        SimpleDomain shape;
        check(simplifyDomain(loops, shape) && shape.sides[curved].parabola && shape.sides[curved].reversed(shape.perimeter_inward),
              name + ": a side that bulges out is a reversed parabola");
        for (std::size_t i = 0; i < 4; ++i) {
            check(i == curved || !shape.sides[i].reversed(shape.perimeter_inward), name + ": a straight side is not reversed");
        }
        check(shape.zoneNodes(curved).empty() && shape.acceptable(curved) && shape.repairs.empty(),
              name + ": a symmetric arc has no zone node, and is acceptable");
        check(shape.contains(Vec3(5, 5, 0)) && shape.contains(Vec3(5, -1.5, 0)) && !shape.contains(Vec3(5, -2.5, 0)) && !shape.contains(Vec3(11, 5, 0)),
              name + ": what the domain contains");
        loops = square(-4.0);
        if (clockwise) { loops[0] = reversed(loops[0]); }
        SimpleDomain::Options options = formerDomain();
        options.min_reverse_bulge = 0.5;
        check(simplifyDomain(loops, shape, options) && !shape.sides[curved].parabola, name + ": a line under a threshold of 0.5");
        options.min_reverse_bulge = -1.0;
        std::string why;
        check(!simplifyDomain(loops, shape, options, &why) && !why.empty(), name + ": a negative threshold is refused");
    }
    // A parabola that bulges into the domain is not reversed.
    {
        std::vector<Loop> loops = square(3.0);
        SimpleDomain shape;
        check(simplifyDomain(loops, shape) && shape.sides[0].parabola && !shape.sides[0].reversed(shape.perimeter_inward) && shape.zoneNodes(0).empty(),
              "reversed: not a parabola that bulges into the domain");
    }
    // The lens of two arcs: two reversed parabolas.
    {
        const Vec3 a(0, 0, 0), b(10, 0, 0);
        std::vector<Loop> loops = {{bezier(a, Vec3(5, -6, 0), b, 16), bezier(b, Vec3(5, 6, 0), a, 16)}};
        SimpleDomain shape;
        check(simplifyDomain(loops, shape) && shape.sides.size() == 2 && shape.sides[0].reversed(1.0) && shape.sides[1].reversed(1.0),
              "reversed: the lens is two reversed parabolas");
    }

    // The acceptance criterion and the repair. A pentagon whose side 0, from (0, 0) to (10, 0),
    // is the arc with the control point (2, -6): its normal at the one end meets its tangent at
    // the other in (18, 6) and in (-8, 24), both in the domain.
    const Vec3 a(0, 0, 0), b(10, 0, 0), c(30, 5, 0), d(30, 30, 0), e(-20, 30, 0), control(2, -6, 0);
    const auto pentagon = [&] {
        return std::vector<Loop>{{bezier(a, control, b, 24), line(b, c, 8), line(c, d, 8), line(d, e, 8), line(e, a, 8)}};
    };
    {
        SimpleDomain raw;
        std::vector<Loop> loops = pentagon();
        check(raw.fit(loops) && raw.sides[0].reversed(1.0), "repair: the arc is reversed");
        // (The arc itself, not what the fit makes of its samples.)
        raw.sides[0].points[1] = control;
        libcdgbs::SimpleDomainGiven given;
        for (const auto& side : raw.sides) { given.sides.push_back({side.parabola, side.points}); }
        const std::vector<Vec3> nodes = raw.zoneNodes(0);
        check(nodes.size() == 2, "repair: two zone nodes");
        if (nodes.size() == 2) {
            checkNear((nodes[0] - Vec3(18, 6, 0)).norm(), 0.0, 1e-9, "repair: where the normal at the start meets the tangent at the end");
            checkNear((nodes[1] - Vec3(-8, 24, 0)).norm(), 0.0, 1e-9, "repair: where the normal at the end meets the tangent at the start");
            check(raw.contains(nodes[0]) && raw.contains(nodes[1]), "repair: both in the domain");
        }
        check(!raw.acceptable(0) && raw.acceptable(1), "repair: the arc is not acceptable as it is; a straight side is");
        check(!raw.behindNormal(0) && raw.acceptable(0, false), "repair: ... for its zone nodes: it does not pass behind its own normals");
        // The zone nodes are repaired on request (for the overlap by quarters): not by default.
        check(!SimpleDomain::Options().repair_zone_nodes, "repair: zone nodes are not repaired by default");
        {
            std::vector<Loop> plain = pentagon();
            SimpleDomain as_given;
            check(simplifyDomain(plain, given, as_given) && as_given.repairs.empty() && as_given.sides[0].points[1] == control,
                  "repair: without the request the arc stays as it is");
        }
        SimpleDomain::Options with_nodes = formerDomain();
        with_nodes.repair_zone_nodes = true;

        SimpleDomain shape;
        std::string why;
        check(simplifyDomain(loops, given, shape, with_nodes, &why), "repair: simplified (" + why + ")");
        check(shape.repairs.size() == 1 && shape.repairs[0].side == 0 && shape.repairs[0].zone_node && !shape.repairs[0].behind_normal,
              "repair: one side repaired, for a zone node");
        if (shape.repairs.size() == 1) {
            const double lambda = shape.repairs[0].lambda;
            check(lambda > 0 && lambda < 1, "repair: pulled towards the chord, not onto it (" + std::to_string(lambda) + ")");
            check(shape.sides[0].parabola && shape.sides[0].reversed(1.0) && shape.acceptable(0), "repair: a reversed parabola still, and acceptable");
            // The middle of the arc went to C + lambda (M - C).
            const Vec3 chord_middle = (a + b) / 2, arc_middle = (a + 2 * control + b) / 4;
            checkNear((shape.sides[0].eval(0.5) - (chord_middle + lambda * (arc_middle - chord_middle))).norm(), 0.0, 1e-12, "repair: the middle of the arc");
            check(shape.sides[0].points[0] == a && shape.sides[0].points[2] == b, "repair: the ends stay");
            // The largest such lambda, to the 24 steps: a little more is not acceptable.
            SimpleDomain more = shape;
            more.sides[0].points[1] = chord_middle + 2 * (lambda + 1e-6) * (arc_middle - chord_middle);
            check(!more.acceptable(0), "repair: a little less pull is not acceptable");
            // The samples are on the arc as repaired.
            double off = 0;
            for (std::size_t i = 0; i < loops[0][0].size(); ++i) {
                off = std::max(off, (loops[0][0][i] - shape.sides[0].eval(double(i) / double(loops[0][0].size() - 1))).norm());
            }
            check(off < 1e-12, "repair: the samples are on the repaired arc");

            // The repaired arc given back is left alone; and the fitted arc is repaired as well.
            given.sides[0].points = shape.sides[0].points;
            std::vector<Loop> again = pentagon();
            SimpleDomain once_more;
            check(simplifyDomain(again, given, once_more, with_nodes) && once_more.repairs.empty() && once_more.sides[0].points == shape.sides[0].points && again == loops,
                  "repair: the repaired arc given back needs no repair");
            again = pentagon();
            check(simplifyDomain(again, once_more, with_nodes) && once_more.repairs.size() == 1 && once_more.repairs[0].side == 0 && once_more.repairs[0].lambda > 0 &&
                      once_more.repairs[0].lambda < 1 && once_more.acceptable(0),
                  "repair: the fitted arc is repaired too");
        }
    }

    // The distance and the parameters. The square whose side 0 bulges out, symmetric (no zone
    // node) and not; and the pentagon as repaired, whose corners at the arc are reflex -- so
    // that the outer quarters beyond the ends of the arc are in the domain.
    struct Shape {
        std::string name;
        std::vector<Loop> loops;
    };
    const std::vector<Shape> shapes{{"square, symmetric", square(-4.0)},
                                    {"square, skew", {{bezier(Vec3(0, 0, 0), Vec3(4, -3, 0), Vec3(10, 0, 0), 20), line(Vec3(10, 0, 0), Vec3(10, 10, 0), 10),
                                                       line(Vec3(10, 10, 0), Vec3(0, 10, 0), 10), line(Vec3(0, 10, 0), Vec3(0, 0, 0), 10)}}},
                                    {"pentagon", pentagon()}};
    using Cap = SimpleDomain::ReversedCap;
    using Overlap = SimpleDomain::ReversedOverlap;
    check(SimpleDomain::ParameterOptions().reversed_cap == Cap::Blend && SurfGBS::InputParams().implicit_reversed_cap == Cap::Blend,
          "reversed distance: the caps are blended by default");
    check(SimpleDomain::ParameterOptions().reversed_overlap == Overlap::Normals && SurfGBS::InputParams().implicit_reversed_overlap == Overlap::Normals,
          "reversed distance: the overlap is by the normals by default");
    using Seam = SimpleDomain::ReversedSeam;
    check(SimpleDomain::ParameterOptions().reversed_seam == Seam::Band && SurfGBS::InputParams().implicit_reversed_seam == Seam::Band &&
              SimpleDomain::ParameterOptions().reversed_band == 6.0 && SurfGBS::InputParams().implicit_reversed_band == 6.0,
          "reversed distance: the seam is closed by a band of 6 degrees by default");
    check(SimpleDomain::ParameterOptions().reversed_delta_power == 4 && SurfGBS::InputParams().implicit_reversed_delta_power == 4,
          "reversed distance: the power, where it is chosen, is 4");
    // The variants: the defaults; the caps of the note; the overlap and the power of the note
    // (with which the domain is repaired for zone nodes); all three, which is the note's distance.
    struct Variant {
        const char* name;
        Cap cap;
        Overlap overlap;
        int power;  // 0: the band
        bool straightened = false;   // ReversedDistance::Straightened, which reads none of the three
    };
    const std::vector<Variant> variants{{"", Cap::Blend, Overlap::Normals, 0},
                                        {", sinus caps, power 6", Cap::Sinus, Overlap::Normals, 6},
                                        {", power 4", Cap::Blend, Overlap::Normals, 4},
                                        {", overlap by quarters, power 2", Cap::Blend, Overlap::Quarters, 2},
                                        {", as in the note", Cap::Sinus, Overlap::Quarters, 2},
                                        {", straightened", Cap::Blend, Overlap::Normals, 0, true}};
    for (const Shape& given_shape : shapes) {
        for (std::size_t pass = 0; pass < 2 * variants.size(); ++pass) {
            const bool clockwise = pass % 2 == 1;
            const Variant& variant = variants[pass / 2];
            const Cap cap = variant.cap;
            const std::string name = "reversed distance, " + given_shape.name + (clockwise ? ", clockwise" : "") + variant.name;
            std::vector<Loop> loops = given_shape.loops;
            if (clockwise) { loops[0] = reversed(loops[0]); }
            SimpleDomain shape;
            SimpleDomain::Options domain_options = formerDomain();
            domain_options.repair_zone_nodes = variant.overlap == Overlap::Quarters;
            check(simplifyDomain(loops, shape, domain_options), name + ": simplified");
            // (The pentagon has zone nodes in the domain: repaired for the overlap by quarters,
            // left as it is for the overlap by the normals, which has no use for them.)
            if (given_shape.name == "pentagon") {
                check(shape.repairs.empty() == (variant.overlap == Overlap::Normals), name + ": repaired exactly for the overlap by quarters");
            }
            const std::size_t n = shape.sides.size(), curved = clockwise ? n - 1 : 0;
            if (n < 4 || !shape.sides[curved].reversed(shape.perimeter_inward)) {
                check(false, name + ": the reversed side");
                continue;
            }
            const SimpleDomain::Side& arc = shape.sides[curved];
            const auto inward = [&](double t) {
                const Vec3 v = 2 * (1 - t) * (arc.points[1] - arc.points[0]) + 2 * t * (arc.points[2] - arc.points[1]);
                return Vec3((Vec3(-v[1], v[0], 0) * shape.perimeter_inward).normalized());
            };
            Vec3 low = arc.points[0], high = arc.points[0];
            for (const Edge& edge : loops[0]) {
                for (const Vec3& q : edge) {
                    low = low.cwiseMin(q);
                    high = high.cwiseMax(q);
                }
            }
            const double size = (high - low).norm();
            const auto distanceOf = [&](const Vec3& p, const SimpleDomain::ParameterOptions& options, bool* ok = nullptr) {
                Params s, h;
                SimpleDomain::ParameterDetails details;
                const bool fine = shape.computeParameters(p, none, {}, options, s, h, nullptr, &details) && details.distance.size() == n;
                if (ok) { *ok = fine; }
                return fine ? details.distance[curved] : std::numeric_limits<double>::quiet_NaN();
            };
            SimpleDomain::ParameterOptions radial = formerOptions(), algebraic = formerOptions(), euclidean = formerOptions();
            radial.reversed_cap = algebraic.reversed_cap = euclidean.reversed_cap = cap;
            radial.reversed_overlap = algebraic.reversed_overlap = euclidean.reversed_overlap = variant.overlap;
            if (variant.power > 0) {
                radial.reversed_seam = algebraic.reversed_seam = euclidean.reversed_seam = Seam::Power;
                radial.reversed_delta_power = algebraic.reversed_delta_power = euclidean.reversed_delta_power = variant.power;
            }
            if (variant.straightened) {
                radial.reversed_distance = algebraic.reversed_distance = euclidean.reversed_distance = SimpleDomain::ReversedDistance::Straightened;
            }
            algebraic.distance = Distance::Algebraic;
            euclidean.distance = Distance::Euclidean;
            check(radial.distance == Distance::Radial, name + ": the radial distance is the default");

            // On the arc the distance is 0; next to it, the distance: f / |grad f| to the first order.
            double on_arc = 0, near_error = 0;
            for (int k = 1; k < 20; ++k) {
                const double t = k / 20.0;
                on_arc = std::max(on_arc, std::abs(distanceOf(arc.eval(t), radial)));
                const double eps = 1e-4 * size;
                near_error = std::max(near_error, std::abs(distanceOf(arc.eval(t) + eps * inward(t), radial) / eps - 1));
            }
            check(on_arc < 1e-12 * size, name + ": 0 on the arc");
            check(near_error < 1e-3, name + ": the distance, next to the arc (off by " + std::to_string(near_error) + ")");

            // Over the domain: finite and above 0 off the arc; the same with the algebraic and
            // the radial distance chosen (another with the Euclidean one); and the parameters
            // are there, s and h in [0, 1].
            double least = std::numeric_limits<double>::infinity(), apart = 0, from_euclidean = 0;
            bool all = true, in_range = true;
            std::size_t inside = 0;
            std::vector<Vec3> interior;
            for (int i = 1; i < 60; ++i) {
                for (int j = 1; j < 60; ++j) {
                    const Vec3 p(low[0] + (high[0] - low[0]) * i / 60.0, low[1] + (high[1] - low[1]) * j / 60.0, 0);
                    if (!shape.contains(p)) { continue; }
                    ++inside;
                    interior.push_back(p);
                    bool ok = false;
                    const double value = distanceOf(p, radial, &ok);
                    all = all && ok && std::isfinite(value);
                    least = std::min(least, value);
                    apart = std::max(apart, std::abs(value - distanceOf(p, algebraic)));
                    from_euclidean = std::max(from_euclidean, std::abs(value - distanceOf(p, euclidean)));
                    Params s, h;
                    if (shape.computeParameters(p, none, {}, radial, s, h)) {
                        for (std::size_t side = 0; side < n; ++side) {
                            in_range = in_range && s[0][side] >= 0 && s[0][side] <= 1 && h[0][side] >= 0 && h[0][side] <= 1;
                        }
                    }
                }
            }
            check(inside > 500 && all, name + ": finite all over the domain (" + std::to_string(inside) + " points)");
            check(least > 0, name + ": above 0 off the arc");
            check(apart == 0, name + ": the same with the algebraic distance chosen");
            check(from_euclidean > 1e-3 * size, name + ": the Euclidean distance is another");
            check(in_range, name + ": s and h in [0, 1]");

            // No jump in the domain: over a step of 1e-6 of the size the distance changes by a
            // step's worth (its slope is of the order of 1), along the axes and both diagonals;
            // nor a jump of its slope: the second difference over 1e-4 of the size is bounded.
            // (An acceptable side: there is no zone node in the domain to break it. One that
            // was repaired has a node ON the boundary of the domain, and next to that the
            // distance is steep: the points near it are left out.)
            double jump = 0, kink = 0;
            const double tiny = 1e-6 * size, small = 1e-4 * size;
            // (By the normals there is no such node: nothing is left out, although the nodes
            // of the pentagon are well inside the domain.)
            const std::vector<Vec3> nodes = variant.overlap == Overlap::Quarters ? shape.zoneNodes(curved) : std::vector<Vec3>();
            for (const Vec3& p : interior) {
                const double value = distanceOf(p, radial);
                if (!(value > 0.02 * size)) { continue; }  // (off the arc, where the distance has its corner)
                bool at_node = false;
                for (const Vec3& node : nodes) { at_node = at_node || (p - node).norm() < 0.1 * size; }
                if (at_node) { continue; }
                for (const Vec3& u : {Vec3(1, 0, 0), Vec3(0, 1, 0), Vec3(0.6, 0.8, 0), Vec3(-0.8, 0.6, 0)}) {
                    jump = std::max(jump, std::abs(distanceOf(p + tiny * u, radial) - value) / tiny);
                    kink = std::max(kink, std::abs(distanceOf(p + small * u, radial) - 2 * value + distanceOf(p - small * u, radial)) / (small * small) * size);
                }
            }
            check(jump < 10, name + ": no jump of the distance in the domain (" + std::to_string(jump) + ")");
            check(kink < 1e3, name + ": no jump of its slope in the domain (" + std::to_string(kink) + ")");

            // Beyond an end of the arc, on the circle about the end: at the normal into the
            // domain the value is that of the distance between the normals, and at the far
            // end of the outer quarter too -- in value and slope (differences across the two
            // lines; an agreement to the second order shows as a difference of the third).
            for (const int end : {0, 2}) {
                const Vec3 v = arc.points[std::size_t(end)];
                const Vec3 normal = inward(end == 0 ? 0.0 : 1.0);
                Vec3 tangent = (end == 0 ? Vec3(arc.points[0] - arc.points[1]) : Vec3(arc.points[2] - arc.points[1])).normalized();
                const double r = 0.07 * size;
                const auto at = [&](double alpha) { return distanceOf(v + r * (std::cos(alpha) * normal + std::sin(alpha) * tangent), radial); };
                for (const double border : {0.0, kPi}) {
                    const double step = 1e-3;
                    const double before = at(border - 2 * step) - 2 * at(border - step) + at(border);
                    const double after = at(border) - 2 * at(border + step) + at(border + 2 * step);
                    checkNear((after - before) / (step * step) / r, 0.0, 0.05,
                              name + ": the cap of end " + std::to_string(end / 2) + " meets what is beside it smoothly at " + (border == 0 ? "the normal" : "the far side"));
                }
                // ... and across the tangent, between the inner and the outer quarter.
                const double step = 1e-3, border = kPi / 2;
                const double before = at(border - 2 * step) - 2 * at(border - step) + at(border);
                const double after = at(border) - 2 * at(border + step) + at(border + 2 * step);
                checkNear((after - before) / (step * step) / r, 0.0, 0.05, name + ": the two quarters of the cap of end " + std::to_string(end / 2) + " meet smoothly");
                // On the tangent beyond the end: the distance from the end with the blended
                // cap, as for every other side; with the sinus cap the distance of the arc at
                // one radian from the normal, which is less.
                if (variant.straightened) {
                    // (The arc goes on along its tangent, to the first order.)
                    checkNear(at(kPi / 2) / r, 1.0, 1e-2, name + ": on the tangent beyond end " + std::to_string(end / 2) + " the distance from the end, nearly");
                } else if (cap == Cap::Blend) {
                    checkNear(at(kPi / 2) / r, 1.0, 1e-12, name + ": on the tangent beyond end " + std::to_string(end / 2) + " the distance from the end");
                } else {
                    check(at(kPi / 2) > 0.3 * r && at(kPi / 2) < 0.9 * r,
                          name + ": on the tangent beyond end " + std::to_string(end / 2) + " less than the distance from the end (" + std::to_string(at(kPi / 2) / r) + ")");
                }
            }

            // s of the reversed side is the blended s, whatever is chosen; and the parameters
            // of the perimeter are there with h-widths below 1 (pieces of the arc are reversed too).
            SimpleDomain::ParameterOptions foot = formerOptions(), confocal = formerOptions(), bezier = formerOptions(), shepard = formerOptions();
            foot.reversed_cap = confocal.reversed_cap = bezier.reversed_cap = shepard.reversed_cap = cap;
            foot.reversed_overlap = confocal.reversed_overlap = bezier.reversed_overlap = shepard.reversed_overlap = variant.overlap;
            foot.reversed_seam = confocal.reversed_seam = bezier.reversed_seam = shepard.reversed_seam = radial.reversed_seam;
            foot.reversed_delta_power = confocal.reversed_delta_power = bezier.reversed_delta_power = shepard.reversed_delta_power = radial.reversed_delta_power;
            foot.reversed_distance = confocal.reversed_distance = bezier.reversed_distance = shepard.reversed_distance = radial.reversed_distance;
            foot.side_parameter = Side::Foot;
            confocal.side_parameter = Side::Confocal;
            bezier.side_parameter = Side::ConfocalBezier;
            shepard.side_parameter = Side::ConfocalShepard;
            bezier.deviation_threshold = shepard.deviation_threshold = 0.0;
            bool blended_s = true, cut = true;
            const std::vector<SimpleDomain::HWidth> narrow(n, SimpleDomain::HWidth{0.6, 0.7});
            for (std::size_t k = 0; k < interior.size(); k += 7) {
                Params s, h, other, other_h;
                if (!shape.computeParameters(interior[k], none, {}, radial, s, h)) { continue; }
                for (const auto* options : {&foot, &confocal, &bezier, &shepard}) {
                    blended_s = blended_s && shape.computeParameters(interior[k], none, {}, *options, other, other_h) && other[0][curved] == s[0][curved];
                }
                cut = cut && shape.computeParameters(interior[k], narrow, {}, radial, other, other_h);
                for (std::size_t side = 0; cut && side < n; ++side) { cut = other_h[0][side] >= 0 && other_h[0][side] <= 1; }
            }
            check(blended_s, name + ": s of the reversed side is the blended s with every side parameter");
            check(cut, name + ": parameters with h-widths below 1");
            // On the boundary: h is 0 on the side and s runs from 0 to 1 along it.
            Params s, h;
            bool on_side = true;
            double previous = -1;
            for (int k = 0; k <= 20; ++k) {
                const SimpleDomain::On on{0, curved, k / 20.0};
                on_side = on_side && shape.computeParameters(arc.eval(k / 20.0), none, {}, radial, s, h, &on) && h[0][curved] == 0.0 && s[0][curved] >= previous;
                if (on_side) { previous = s[0][curved]; }
                if (k == 0) { on_side = on_side && s[0][curved] == 0.0; }
                if (k == 20) { on_side = on_side && s[0][curved] == 1.0; }
            }
            check(on_side, name + ": on the side h is 0 and s runs from 0 to 1");
        }
    }
}

// The variants of the distance from a reversed parabola: the overlap of its two caps by the
// normals or by quarters, the power of its false-zero term, and arcs that pass behind the
// normal at one of their own ends.
void testReversedVariants() {
    using Cap = SimpleDomain::ReversedCap;
    using Overlap = SimpleDomain::ReversedOverlap;
    const std::vector<SimpleDomain::HWidth> none;
    // A domain of straight sides with side 0 the arc from a to b with the control point given.
    const auto domainOf = [](const std::vector<Vec3>& corners, const Vec3& control) {
        SimpleDomain shape;
        shape.perimeter_inward = 1.0;
        shape.sides.resize(corners.size());
        for (std::size_t i = 0; i < corners.size(); ++i) {
            const Vec3& from = corners[i];
            const Vec3& to = corners[(i + 1) % corners.size()];
            shape.sides[i].points = {from, (from + to) / 2, to};
        }
        shape.sides[0].parabola = true;
        shape.sides[0].points[1] = control;
        return shape;
    };
    const auto distanceOf = [&](const SimpleDomain& shape, const Vec3& p, const SimpleDomain::ParameterOptions& options) {
        Params s, h;
        SimpleDomain::ParameterDetails details;
        return shape.computeParameters(p, none, {}, options, s, h, nullptr, &details) && details.distance.size() == shape.sides.size()
                   ? details.distance[0]
                   : std::numeric_limits<double>::quiet_NaN();
    };
    // The largest change of the distance over a step of 1e-6 of the size, per unit, and the
    // largest second difference over 1e-4 of the size, over the points of a grid that are in
    // the domain and off the arc.
    const auto roughness = [&](const SimpleDomain& shape, const SimpleDomain::ParameterOptions& options, double x0, double x1, double y0, double y1) {
        const double size = std::hypot(x1 - x0, y1 - y0), tiny = 1e-6 * size, small = 1e-4 * size;
        std::array<double, 2> worst{0.0, 0.0};
        for (int i = 1; i < 90; ++i) {
            for (int j = 1; j < 90; ++j) {
                const Vec3 p(x0 + (x1 - x0) * i / 90.0, y0 + (y1 - y0) * j / 90.0, 0);
                if (!shape.contains(p)) { continue; }
                const double value = distanceOf(shape, p, options);
                if (!(value > 0.02 * size)) { continue; }
                for (const Vec3& u : {Vec3(1, 0, 0), Vec3(0, 1, 0), Vec3(0.6, 0.8, 0), Vec3(-0.8, 0.6, 0)}) {
                    worst[0] = std::max(worst[0], std::abs(distanceOf(shape, p + tiny * u, options) - value) / tiny);
                    worst[1] = std::max(worst[1], std::abs(distanceOf(shape, p + small * u, options) - 2 * value + distanceOf(shape, p - small * u, options)) /
                                                      (small * small) * size);
                }
            }
        }
        return worst;
    };

    // The overlap. The pentagon of testReversed as it is, NOT repaired: both its zone nodes are
    // in the domain. By quarters the distance jumps along the normals beyond them; by the
    // normals it has no jump, nor has its slope.
    const std::vector<Vec3> pentagon{Vec3(0, 0, 0), Vec3(10, 0, 0), Vec3(30, 5, 0), Vec3(30, 30, 0), Vec3(-20, 30, 0)};
    {
        const SimpleDomain shape = domainOf(pentagon, Vec3(2, -6, 0));
        check(!shape.acceptable(0, true) && shape.acceptable(0, false), "overlap: the pentagon has zone nodes in the domain, and no other fault");
        for (const Cap cap : {Cap::Blend, Cap::Sinus}) {
            const std::string name = std::string("overlap, ") + (cap == Cap::Blend ? "blended caps" : "sinus caps");
            SimpleDomain::ParameterOptions normals = formerOptions(), quarters = formerOptions();
            normals.reversed_cap = quarters.reversed_cap = cap;
            quarters.reversed_overlap = Overlap::Quarters;
            const auto smooth = roughness(shape, normals, -20, 30, -3, 30);
            check(smooth[0] < 10 && smooth[1] < 1e3,
                  name + ": by the normals no jump of the distance or of its slope (" + std::to_string(smooth[0]) + ", " + std::to_string(smooth[1]) + ")");
            // Across the normal at the start of the arc, beyond the zone node on it (18, 6), at
            // (23.4, 7.8) and (27, 9), both in the domain: the two sides of the normal.
            const auto& arc = shape.sides[0].points;
            const Vec3 t0 = arc[1] - arc[0], t1 = arc[2] - arc[1];
            double step_normals = 0, step_quarters = 0;
            for (const double beyond : {1.3, 1.5}) {
                const Vec3 on_normal = beyond * Vec3(18, 6, 0), aside = 1e-7 * t0.normalized();
                check(shape.contains(on_normal), name + ": a point of the normal beyond the node, in the domain");
                step_normals = std::max(step_normals, std::abs(distanceOf(shape, on_normal + aside, normals) - distanceOf(shape, on_normal - aside, normals)));
                step_quarters = std::max(step_quarters, std::abs(distanceOf(shape, on_normal + aside, quarters) - distanceOf(shape, on_normal - aside, quarters)));
            }
            check(step_normals < 1e-5, name + ": by the normals the distance does not jump across the normal beyond the zone node (" + std::to_string(step_normals) + ")");
            check(step_quarters > 0.1, name + ": by quarters, not repaired, it does (" + std::to_string(step_quarters) + ")");
            // The two are one distance wherever the point is not beyond both ends of the arc.
            double apart = 0, apart_in_overlap = 0;
            for (int i = 0; i < 60; ++i) {
                for (int j = 0; j < 60; ++j) {
                    const Vec3 p(-20 + 50 * (i + 0.5) / 60.0, -3 + 33 * (j + 0.5) / 60.0, 0);
                    const double difference = std::abs(distanceOf(shape, p, normals) - distanceOf(shape, p, quarters));
                    const bool both = (p - arc[0]).dot(t0) < 0 && (p - arc[2]).dot(t1) > 0;
                    (both ? apart_in_overlap : apart) = std::max(both ? apart_in_overlap : apart, difference);
                }
            }
            check(apart == 0 && apart_in_overlap > 1e-3, name + ": the two differ where the caps overlap, and nowhere else");
        }
    }

    // The seam. Across the line through an end of the arc along the axis of the parabola,
    // where delta sets in: with the note's sqrt(q^2 + delta^2) (the power 2) the second
    // derivative of the distance jumps; with the band, and with the power 4, it does not.
    // (The arc of the pentagon: that line runs into the domain.) In the strip between the two
    // lines none of them changes anything, and beyond its band the band is the note's.
    {
        using Seam = SimpleDomain::ReversedSeam;
        const SimpleDomain shape = domainOf(pentagon, Vec3(4, -5, 0));
        check(shape.acceptable(0, false), "seam: an arc that does not pass behind its normals");
        const auto& arc = shape.sides[0].points;
        const Vec3 axis = (arc[0] - 2 * arc[1] + arc[2]).normalized(), across(-axis[1], axis[0], 0);
        const auto seamOf = [](Cap cap, int power, double band = 6.0) {
            SimpleDomain::ParameterOptions options = formerOptions();
            options.reversed_cap = cap;
            options.reversed_seam = power > 0 ? Seam::Power : Seam::Band;
            if (power > 0) { options.reversed_delta_power = power; }
            options.reversed_band = band;
            return options;
        };
        for (const Cap cap : {Cap::Blend, Cap::Sinus}) {
            const std::string name = std::string("seam, ") + (cap == Cap::Blend ? "blended caps" : "sinus caps");
            // (For the sinus cap: the place where the point that the cap evaluates crosses the line.)
            // The note's, the band, the powers 4 and 6. Scanned across the line for the largest
            // change of the second difference from one place to the next, with a step and with
            // a quarter of it: a jump of the second derivative shows in full with both; what the
            // second derivative does otherwise shows by the third derivative times the step, a
            // quarter as much with the finer one. (A jump can fall between two places of the
            // scan or on one, so "in full" is between a half and all of it.)
            std::array<std::array<double, 2>, 4> jump{};
            const int powers[4] = {2, 0, 4, 6};
            for (int k = 0; k < 4; ++k) {
                const SimpleDomain::ParameterOptions options = seamOf(cap, powers[k]);
                for (int fine = 0; fine < 2; ++fine) {
                    const double spacing = fine ? 0.001 : 0.004, step = spacing / 2;
                    for (const double along : {6.0, 9.0, 12.0}) {
                        for (const int end : {0, 2}) {
                            const Vec3 on_line = arc[std::size_t(end)] + along * axis;
                            std::vector<double> second;
                            const int count = int(1.2 / spacing);
                            for (int i = -count; i <= count; ++i) {
                                const Vec3 q = on_line + (i * spacing) * across;
                                second.push_back((distanceOf(shape, q + step * across, options) - 2 * distanceOf(shape, q, options) +
                                                  distanceOf(shape, q - step * across, options)) / (step * step));
                            }
                            for (std::size_t i = 0; i + 1 < second.size(); ++i) {
                                jump[std::size_t(k)][std::size_t(fine)] = std::max(jump[std::size_t(k)][std::size_t(fine)], std::abs(second[i + 1] - second[i]));
                            }
                        }
                    }
                }
            }
            const auto text = [&](int k) { return std::to_string(jump[std::size_t(k)][0]) + " / " + std::to_string(jump[std::size_t(k)][1]); };
            const std::string found = " (the note's " + text(0) + ", the band " + text(1) + ", the power 4 " + text(2) + ", 6 " + text(3) + ")";
            check(jump[0][0] > 0.02 && jump[0][1] > 0.4 * jump[0][0], name + ": with the note's distance the second derivative jumps" + found);
            check(jump[1][1] < 0.32 * jump[1][0] && jump[1][1] < 0.3 * jump[0][1], name + ": not with the band" + found);
            check(jump[2][1] < 0.32 * jump[2][0] && jump[2][1] < 0.3 * jump[0][1], name + ": nor with the power 4" + found);
            const SimpleDomain::ParameterOptions note = seamOf(cap, 2), band = seamOf(cap, 0), four = seamOf(cap, 4);
            double inside_band = 0, inside_four = 0, outside_band = 0, outside_four = 0;
            const double low = std::min(across.dot(arc[0]), across.dot(arc[2])), high = std::max(across.dot(arc[0]), across.dot(arc[2]));
            const Vec3 t0 = arc[1] - arc[0], t1 = arc[2] - arc[1];
            for (int i = 0; i < 50; ++i) {
                for (int j = 0; j < 50; ++j) {
                    const Vec3 p(-20 + 50 * (i + 0.5) / 50.0, -3 + 33 * (j + 0.5) / 50.0, 0);
                    const double of_note = distanceOf(shape, p, note);
                    const double by_band = std::abs(distanceOf(shape, p, band) - of_note), by_four = std::abs(distanceOf(shape, p, four) - of_note);
                    // (Between the normals at the two ends and in the strip: the distance of the arc itself.)
                    const bool between = (p - arc[0]).dot(t0) >= 0 && (p - arc[2]).dot(t1) <= 0 && across.dot(p) >= low && across.dot(p) <= high;
                    (between ? inside_band : outside_band) = std::max(between ? inside_band : outside_band, by_band);
                    (between ? inside_four : outside_four) = std::max(between ? inside_four : outside_four, by_four);
                }
            }
            check(inside_band == 0 && inside_four == 0, name + ": nothing changes between the normals, in the strip of the arc");
            check(outside_band > 1e-4 && outside_four > 1e-3, name + ": off the strip the three are three distances");
            // The band changes the note's distance by less than the power does, and less the narrower it is.
            const SimpleDomain::ParameterOptions narrow = seamOf(cap, 0, 2.0), wide = seamOf(cap, 0, 60.0);
            double by_narrow = 0, by_wide = 0;
            for (int i = 0; i < 50; ++i) {
                for (int j = 0; j < 50; ++j) {
                    const Vec3 p(-20 + 50 * (i + 0.5) / 50.0, -3 + 33 * (j + 0.5) / 50.0, 0);
                    const double of_note = distanceOf(shape, p, note);
                    by_narrow = std::max(by_narrow, std::abs(distanceOf(shape, p, narrow) - of_note));
                    by_wide = std::max(by_wide, std::abs(distanceOf(shape, p, wide) - of_note));
                }
            }
            check(by_narrow < outside_band && outside_band < by_wide && outside_band < outside_four,
                  name + ": the narrower the band the nearer the note's distance (" + std::to_string(by_narrow) + ", " + std::to_string(outside_band) + ", " +
                      std::to_string(by_wide) + "; the power 4: " + std::to_string(outside_four) + ")");
        }
        // With the band: at a point of the line itself, the distance is q -- the note's less
        // nothing; at a point well beyond the band it is the note's exactly.
        {
            const SimpleDomain::ParameterOptions note = seamOf(Cap::Blend, 2), band = seamOf(Cap::Blend, 0);
            // (In the cap of the start, on the normal there: the blended cap has the distance itself.)
            const Vec3 t0 = (arc[1] - arc[0]).normalized(), normal(-t0[1], t0[0], 0);
            double beyond = 0;
            std::size_t compared = 0;
            for (const double r : {3.0, 6.0, 12.0}) {
                // Just past the normal, where the cap is the distance to the first orders: far across the strip line.
                const Vec3 p = arc[0] + r * normal - 1e-9 * t0;
                const double x = across.dot(p), low = std::min(across.dot(arc[0]), across.dot(arc[2])), high = std::max(across.dot(arc[0]), across.dot(arc[2]));
                if (x >= low && x <= high) { continue; }  // (in the strip: nothing to compare)
                ++compared;
                beyond = std::max(beyond, std::abs(distanceOf(shape, p, band) - distanceOf(shape, p, note)));
            }
            check(compared == 0 || beyond < 1e-6, "seam: on the normal of an end the band is the note's distance or nearly (" + std::to_string(beyond) + ")");
        }
        // Other values of the power count as the nearest of 2, 4, 6, 8 (an odd one as the even one
        // above it); of the band, as the nearer of 1 and 90 degrees.
        // (The sum over some points off the strip, in and beyond the bands.)
        const auto total = [&](const SimpleDomain::ParameterOptions& options) {
            double sum = 0;
            for (int i = 0; i < 16; ++i) {
                for (int j = 0; j < 16; ++j) { sum += distanceOf(shape, Vec3(-20 + 50 * (i + 0.5) / 16.0, -3 + 33 * (j + 0.5) / 16.0, 0), options); }
            }
            return sum;
        };
        const auto with = [&](int power) { return total(seamOf(Cap::Blend, power)); };
        check(with(4) != with(2) && with(6) != with(4) && with(8) != with(6), "seam: the powers 2, 4, 6 and 8 are four distances");
        check(with(1) == with(2) && with(3) == with(4) && with(5) == with(6) && with(7) == with(8) && with(20) == with(8),
              "seam: other powers count as the nearest of them");
        const auto banded = [&](double degrees) { return total(seamOf(Cap::Blend, 0, degrees)); };
        check(banded(6) != banded(40) && banded(0) == banded(1) && banded(-5) == banded(1) && banded(200) == banded(90) &&
                  banded(std::numeric_limits<double>::quiet_NaN()) == banded(6),
              "seam: a band beyond its range counts as the nearer end of it");
    }

    // An arc that passes behind the normal at one of its own ends: the arc from (0, 0) to
    // (10, 0) with the control point (-3, -6) starts out to the left, and its far part is
    // beyond the normal line at its start.
    {
        const std::vector<Vec3> square{Vec3(0, 0, 0), Vec3(10, 0, 0), Vec3(10, 10, 0), Vec3(0, 10, 0)};
        const SimpleDomain shape = domainOf(square, Vec3(-3, -6, 0));
        check(shape.sides[0].reversed(1.0) && shape.behindNormal(0) && !shape.acceptable(0, false) && !shape.acceptable(0, true),
              "behind its normal: found, and not acceptable either way");
        check(!shape.behindNormal(1) && !domainOf(square, Vec3(5, -4, 0)).behindNormal(0) && !domainOf(square, Vec3(5, 3, 0)).behindNormal(0),
              "behind its normal: not a straight side, a tamer arc or one that bulges in");
        // As it is (no simplifyDomain()), its distance is the one between the normals, without
        // caps: 0 on all of the arc, above 0 off it, whichever variant is chosen.
        for (const Cap cap : {Cap::Blend, Cap::Sinus}) {
            for (const Overlap overlap : {Overlap::Normals, Overlap::Quarters}) {
                SimpleDomain::ParameterOptions options = formerOptions();
                options.reversed_cap = cap;
                options.reversed_overlap = overlap;
                double on_arc = 0, least = std::numeric_limits<double>::infinity();
                for (int k = 1; k < 40; ++k) { on_arc = std::max(on_arc, std::abs(distanceOf(shape, shape.sides[0].eval(k / 40.0), options))); }
                for (int i = 0; i < 40; ++i) {
                    for (int j = 0; j < 40; ++j) {
                        const Vec3 p(-12 + 34 * (i + 0.5) / 40.0, -12 + 34 * (j + 0.5) / 40.0, 0);
                        double off = std::numeric_limits<double>::infinity();
                        for (int k = 0; k <= 200; ++k) { off = std::min(off, (p - shape.sides[0].eval(k / 200.0)).norm()); }
                        if (off > 0.5) { least = std::min(least, distanceOf(shape, p, options)); }
                    }
                }
                check(on_arc < 1e-12 && least > 1e-3, "behind its normal: 0 on all of the arc and only there (" + std::to_string(on_arc) + ", " + std::to_string(least) + ")");
            }
        }
        // simplifyDomain() pulls it towards its chord until it no longer does, whatever is
        // asked of the zone nodes; fitted or given.
        std::vector<Loop> loops = {{bezier(square[0], Vec3(-3, -6, 0), square[1], 24), line(square[1], square[2], 8), line(square[2], square[3], 8),
                                    line(square[3], square[0], 8)}};
        libcdgbs::SimpleDomainGiven given;
        for (const auto& side : shape.sides) { given.sides.push_back({side.parabola, side.points}); }
        for (const bool nodes : {false, true}) {
            SimpleDomain::Options options = formerDomain();
            options.repair_zone_nodes = nodes;
            std::vector<Loop> sampled = loops;
            SimpleDomain repaired;
            std::string why;
            check(simplifyDomain(sampled, given, repaired, options, &why), "behind its normal: simplified (" + why + ")");
            check(repaired.repairs.size() == 1 && repaired.repairs[0].side == 0 && repaired.repairs[0].behind_normal && repaired.repairs[0].lambda > 0 &&
                      repaired.repairs[0].lambda < 1,
                  "behind its normal: the side is pulled towards its chord, and the reason told");
            check(repaired.sides[0].reversed(1.0) && !repaired.behindNormal(0) && repaired.acceptable(0, nodes), "behind its normal: no longer, after the repair");
            if (!nodes && repaired.repairs.size() == 1) {
                // As far as it must be and no farther: the start tangent is across the chord.
                const auto& arc = repaired.sides[0].points;
                const Vec3 t0 = arc[1] - arc[0], chord = arc[2] - arc[0];
                checkNear(t0.dot(chord) / (t0.norm() * chord.norm()), 0.0, 1e-6, "behind its normal: pulled in just as far as it must be");
                // Given back, it is left alone.
                libcdgbs::SimpleDomainGiven again;
                for (const auto& side : repaired.sides) { again.sides.push_back({side.parabola, side.points}); }
                std::vector<Loop> resampled = loops;
                SimpleDomain once_more;
                check(simplifyDomain(resampled, again, once_more, options) && once_more.repairs.empty() && once_more.sides[0].points == repaired.sides[0].points,
                      "behind its normal: the repaired arc given back needs no repair");
            }
            sampled = loops;
            check(simplifyDomain(sampled, repaired, options) && repaired.repairs.size() == 1 && repaired.repairs[0].behind_normal && !repaired.behindNormal(0),
                  "behind its normal: the fitted arc is repaired too");
        }
    }

    // A piece that an h-width cuts off a deep arc can pass behind its own normal although the
    // arc does not. The square whose side 0 is the arc with the control point (5, -30): for
    // side 1 its neighbour, side 0, is cut at 0.3, and the piece from there to its end starts
    // more than a quarter turn from its chord. Next to the arc the distance of the piece the
    // point is beside is the distance from the arc all the same.
    {
        const std::vector<Vec3> square{Vec3(0, 0, 0), Vec3(10, 0, 0), Vec3(10, 10, 0), Vec3(0, 10, 0)};
        const SimpleDomain shape = domainOf(square, Vec3(5, -30, 0));
        check(shape.sides[0].reversed(1.0) && !shape.behindNormal(0), "piece: the arc itself does not pass behind its normals");
        const SimpleDomain::Side& arc = shape.sides[0];
        const auto tangent = [&](double u) { return Vec3(2 * (1 - u) * (arc.points[1] - arc.points[0]) + 2 * u * (arc.points[2] - arc.points[1])); };
        check(tangent(0.3).dot(arc.eval(1.0) - arc.eval(0.3)) < 0, "piece: the piece from 0.3 to the end does");
        const std::vector<SimpleDomain::HWidth> widths(4, SimpleDomain::HWidth{0.7, 0.7});
        for (const Cap cap : {Cap::Blend, Cap::Sinus}) {
            SimpleDomain::ParameterOptions options = formerOptions();
            options.reversed_cap = cap;
            double worst = 0;
            bool found = true, finite = true;
            for (const double u : {0.4, 0.6, 0.8, 0.9, 0.97}) {
                const Vec3 v = tangent(u);
                const double eps = 1e-3;
                const Vec3 p = arc.eval(u) + eps * Vec3(-v[1], v[0], 0).normalized();
                Params s, h;
                SimpleDomain::ParameterDetails details;
                finite = finite && shape.computeParameters(p, widths, {}, options, s, h, nullptr, &details) && details.views.size() == 1 && details.views[0].size() == 4;
                if (!finite) { break; }
                bool here = false;
                for (const auto& entry : details.views[0][1]) {  // (the view of side 1)
                    if (entry.loop == 0 && entry.side == 0 && entry.from <= u && u <= entry.to) {
                        here = true;
                        worst = std::max(worst, std::abs(entry.distance / eps - 1));
                    }
                }
                found = found && here;
                for (std::size_t side = 0; side < 4; ++side) { finite = finite && h[0][side] >= 0 && h[0][side] <= 1 && s[0][side] >= 0 && s[0][side] <= 1; }
            }
            check(finite && found, "piece: parameters with the cut, and the piece in the view of the side");
            check(worst < 0.02, "piece: next to the arc its distance is the distance from the arc (off by " + std::to_string(worst) + ")");
        }
    }

    // Arcs at random, not behind their normals: every variant is finite and above 0 off the arc.
    {
        const std::vector<Vec3> square{Vec3(0, 0, 0), Vec3(10, 0, 0), Vec3(10, 10, 0), Vec3(0, 10, 0)};
        unsigned state = 12345u;
        const auto random = [&state] {
            state = state * 1664525u + 1013904223u;
            return double(state >> 8) / double(1u << 24);
        };
        std::size_t arcs = 0, bad = 0;
        double least = std::numeric_limits<double>::infinity();
        while (arcs < 40) {
            const SimpleDomain shape = domainOf(square, Vec3(-4 + 18 * random(), -0.3 - 25 * random(), 0));
            if (shape.behindNormal(0)) { continue; }
            ++arcs;
            for (const Cap cap : {Cap::Blend, Cap::Sinus}) {
                for (const Overlap overlap : {Overlap::Normals, Overlap::Quarters}) {
                    for (const int power : {0, 2, 4, 8}) {  // (0: the band)
                        SimpleDomain::ParameterOptions options = formerOptions();
                        options.reversed_cap = cap;
                        options.reversed_overlap = overlap;
                        options.reversed_seam = power > 0 ? SimpleDomain::ReversedSeam::Power : SimpleDomain::ReversedSeam::Band;
                        if (power > 0) { options.reversed_delta_power = power; }
                        for (int i = 0; i < 24; ++i) {
                            for (int j = 0; j < 24; ++j) {
                                const Vec3 p(-25 + 60 * (i + 0.37) / 24.0, -35 + 80 * (j + 0.61) / 24.0, 0);
                                // (The distance from the arc, as a polygon of 400 chords.)
                                double off = std::numeric_limits<double>::infinity();
                                for (int k = 0; k < 400; ++k) {
                                    const Vec3 from = shape.sides[0].eval(k / 400.0), along = shape.sides[0].eval((k + 1) / 400.0) - from;
                                    const double u = std::clamp((p - from).dot(along) / along.squaredNorm(), 0.0, 1.0);
                                    off = std::min(off, (p - (from + u * along)).norm());
                                }
                                const double value = distanceOf(shape, p, options);
                                if (!std::isfinite(value) || !(value > 0)) {
                                    ++bad;
                                } else {
                                    least = std::min(least, value / off);
                                }
                            }
                        }
                    }
                }
            }
        }
        check(bad == 0, "at random: finite and above 0 everywhere off the arc (" + std::to_string(bad) + " are not)");
        check(least > 0.05, "at random: and not small against the distance from the arc (at least " + std::to_string(least) + " of it)");
    }
}

// SimpleDomain::ReversedDistance::Straightened: the distance from a reversed parabola as that
// from a straight side in the picture in which the arc is straight.
void testStraightened() {
    using Zone = SimpleDomain::DistanceZone;
    using Separator = SimpleDomain::ZoneSeparator;
    using Picture = libcdgbs::StraightenedArc<double>;
    const std::vector<SimpleDomain::HWidth> none;
    check(SimpleDomain::ParameterOptions().reversed_distance == SimpleDomain::ReversedDistance::Capped &&
              SimpleDomain::ParameterOptions().reversed_reach == 0.75 &&
              SurfGBS::InputParams().implicit_reversed_distance == SimpleDomain::ReversedDistance::Capped &&
              SurfGBS::InputParams().implicit_reversed_reach == 0.75 &&
              SimpleDomain::ParameterOptions().reversed_continuation == SimpleDomain::ReversedContinuation::Tangent &&
              SurfGBS::InputParams().implicit_reversed_continuation == SimpleDomain::ReversedContinuation::Tangent,
          "straightened: not the default, a reach of 0.75, and the arc continued into its tangents");
    check(libcdgbs::smoothStepMaxSlope(1) == 1.5 && libcdgbs::smoothStepMaxSlope(2) == 1.875 && libcdgbs::smoothStepMaxSlope(3) == 2.1875,
          "straightened: the largest slopes of the steps");
    {
        double worst = 0;
        for (int order = 1; order <= libcdgbs::kMaxBlendOrder; ++order) {
            worst = std::max(worst, std::abs(libcdgbs::smoothStepDerivatives<double>(0.5, order)[1] - libcdgbs::smoothStepMaxSlope(order)));
        }
        check(worst < 1e-12, "straightened: ... are the slopes of the steps at 1/2");
    }
    check(libcdgbs::straightenedReach(0.0) == 0.05 && libcdgbs::straightenedReach(100.0) == 10.0 && libcdgbs::straightenedReach(std::nan("")) == 0.75 &&
              libcdgbs::straightenedReach(0.3) == 0.3,
          "straightened: the reach is taken within 0.05 and 10");
    const Vec3 a(0, 0, 0), b(10, 0, 0), c(12, 10, 0), d(-1, 9, 0);
    // The quadrilateral a b c d with side 0 the arc of that control point, or the chord
    // (`straight`); `clockwise`: the same curves run the other way, the arc being side 3.
    const auto domainOf = [&](const Vec3& control, bool straight, bool clockwise) {
        SimpleDomain shape;
        shape.perimeter_inward = 1.0;
        shape.sides.resize(4);
        const std::array<Vec3, 4> corners{a, b, c, d};
        for (std::size_t i = 0; i < 4; ++i) { shape.sides[i].points = {corners[i], (corners[i] + corners[(i + 1) % 4]) / 2, corners[(i + 1) % 4]}; }
        if (!straight) {
            shape.sides[0].parabola = true;
            shape.sides[0].points[1] = control;
        }
        if (clockwise) {
            SimpleDomain turned = shape;
            turned.perimeter_inward = -1.0;
            for (std::size_t k = 0; k < 4; ++k) {
                turned.sides[k] = shape.sides[3 - k];
                std::swap(turned.sides[k].points[0], turned.sides[k].points[2]);
            }
            return turned;
        }
        return shape;
    };
    const auto distanceOf = [&](const SimpleDomain& shape, std::size_t side, const Vec3& p, const SimpleDomain::ParameterOptions& options) {
        Params s, h;
        SimpleDomain::ParameterDetails details;
        return shape.computeParameters(p, none, {}, options, s, h, nullptr, &details) && details.distance.size() == 4
                   ? details.distance[side]
                   : std::numeric_limits<double>::quiet_NaN();
    };
    const auto straightened = [](int order, double reach, bool faded) {
        SimpleDomain::ParameterOptions options = formerOptions();
        options.reversed_distance = SimpleDomain::ReversedDistance::Straightened;
        options.reversed_continuation = faded ? SimpleDomain::ReversedContinuation::Faded : SimpleDomain::ReversedContinuation::Tangent;
        options.reversed_reach = reach;
        options.line_blend_order = order;
        return options;
    };
    // The distance from a curve, as a polygon of 400 chords.
    const auto polygonOf = [](const SimpleDomain::Side& curve) {
        std::vector<Vec3> polygon;
        for (int k = 0; k <= 400; ++k) { polygon.push_back(curve.eval(k / 400.0)); }
        return polygon;
    };
    const auto offPolygon = [](const std::vector<Vec3>& polygon, const Vec3& p) {
        double off = std::numeric_limits<double>::infinity();
        for (std::size_t k = 0; k + 1 < polygon.size(); ++k) {
            const Vec3 along = polygon[k + 1] - polygon[k];
            const double u = std::clamp((p - polygon[k]).dot(along) / along.squaredNorm(), 0.0, 1.0);
            off = std::min(off, (p - (polygon[k] + u * along)).norm());
        }
        return off;
    };
    struct Arc {
        std::string name;
        Vec3 control;
        bool even;       // whether the distance is to be a good one, not only a valid one
    };
    // (The angles: of the ends of the arc with its chord.)
    const std::vector<Arc> arcs{{"18 degrees", Vec3(5, -1.6, 0), true},
                                {"30 degrees", Vec3(5, -2.9, 0), true},
                                {"45 degrees", Vec3(5, -5, 0), true},
                                {"skew", Vec3(3.5, -2, 0), true},
                                {"skew the other way", Vec3(7, -2.5, 0), true},
                                {"nearly straight", Vec3(5, -0.06, 0), true},
                                {"nearly straight, skew", Vec3(2, -0.15, 0), true},
                                {"very skew", Vec3(1.2, -2.5, 0), false},
                                {"60 degrees", Vec3(5, -8.66, 0), false},
                                {"75 degrees", Vec3(5, -18.7, 0), false}};
    for (const bool faded : {false, true}) {
        const std::string kind = faded ? "straightened (faded)" : "straightened";
        for (const Arc& arc : arcs) {
            for (const bool clockwise : {false, true}) {
                const SimpleDomain shape = domainOf(arc.control, false, clockwise), chord = domainOf(arc.control, true, clockwise);
                const SimpleDomain other = domainOf(arc.control, false, !clockwise);
                const std::size_t side = clockwise ? 3 : 0;
                const std::string name = kind + ", " + arc.name + (clockwise ? ", clockwise" : "");
                check(shape.sides[side].reversed(shape.perimeter_inward), name + ": a reversed parabola");
                const SimpleDomain::Side& curve = shape.sides[side];
                const std::vector<Vec3> polygon = polygonOf(curve);
                for (const int order : {1, 2, 3, 6}) {
                    for (const double reach : {0.05, 0.3, 0.75, 2.0}) {
                        if (order != 2 && reach != 0.75 && reach != 0.05) { continue; }
                        SimpleDomain::ParameterOptions options = straightened(order, reach, faded);
                        // (Whichever of the two distances is chosen: the same.)
                        options.distance = order == 3 ? SimpleDomain::Distance::Algebraic : SimpleDomain::Distance::Radial;
                        const std::string what = name + ", order " + std::to_string(order) + ", reach " + std::to_string(reach);
                        const Picture picture(curve.points, libcdgbs::straightenedReach(reach), order, faded);
                        // On the arc: 0, with a gradient of length 1 (on both sides).
                        double on = 0, slope = 0;
                        for (int k = 0; k <= 40; ++k) {
                            const double u = k / 40.0;
                            const Vec3 q = curve.eval(u);
                            on = std::max(on, std::abs(distanceOf(shape, side, q, options)));
                            if (k == 0 || k == 40) { continue; }
                            const Vec3 t = (1 - u) * (curve.points[1] - curve.points[0]) + u * (curve.points[2] - curve.points[1]);
                            const Vec3 n = Vec3(-t[1], t[0], 0).normalized();
                            for (const double eps : {1e-5, -1e-5}) { slope = std::max(slope, std::abs(distanceOf(shape, side, Vec3(q + eps * n), options) / std::abs(eps) - 1)); }
                        }
                        check(on < 1e-12, what + ": 0 on the arc (" + std::to_string(on) + ")");
                        check(slope < 1e-4, what + ": a gradient of length 1 on the arc (off by " + std::to_string(slope) + ")");
                        // Off the arc: finite, above 0, and comparable with the distance from the
                        // arc; from the reach on, the distance from the chord as a straight side;
                        // and the same for the curve run the other way.
                        std::size_t bad = 0, far = 0;
                        double least = std::numeric_limits<double>::infinity(), most = 0, far_off = 0, turned = 0;
                        for (int i = 0; i < 60; ++i) {
                            for (int j = 0; j < 60; ++j) {
                                const Vec3 p(-30 + 70 * (i + 0.37) / 60.0, -40 + 80 * (j + 0.61) / 60.0, 0);
                                const double value = distanceOf(shape, side, p, options), off = offPolygon(polygon, p);
                                if (!std::isfinite(value) || !(value > 0)) {
                                    ++bad;
                                    continue;
                                }
                                least = std::min(least, value / off);
                                most = std::max(most, value / off);
                                turned = std::max(turned, std::abs(value - distanceOf(other, 3 - side, p, options)));
                                if (picture.value(p, 1.0) >= picture.reach()) {
                                    ++far;
                                    far_off = std::max(far_off, std::abs(value - distanceOf(chord, side, p, options)));
                                }
                            }
                        }
                        check(bad == 0, what + ": finite and above 0 off the arc (" + std::to_string(bad) + " are not)");
                        check(least > 0.25 && most < 2.5,
                              what + ": between 0.25 and 2.5 of the distance from the arc (" + std::to_string(least) + " to " + std::to_string(most) + ")");
                        if (arc.even && reach == 0.75) {
                            check(least > 0.7 && most < 1.35,
                                  what + ": between 0.7 and 1.35 of the distance from the arc (" + std::to_string(least) + " to " + std::to_string(most) + ")");
                        }
                        check((reach > 1 || far > 400) && far_off < 1e-12,
                              what + ": from the reach on, the distance from the chord (" + std::to_string(far) + " points, off by " + std::to_string(far_off) + ")");
                        check(turned < 1e-11, what + ": the same for the arc run the other way (" + std::to_string(turned) + ")");
                    }
                }
            }
        }
    }

    // The arc continued beyond its ends (where q is 0 with the arc as it is): into its tangent
    // there it bends both ways, by more than the arc itself is curved at that end; with its
    // curvature faded out it bends one way only, never more than the arc at the end, and ends
    // up straight, a few degrees off the tangent. The two are the same on the arc.
    for (const Arc& arc : arcs) {
        const SimpleDomain shape = domainOf(arc.control, false, false);
        const SimpleDomain::Side& curve = shape.sides[0];
        for (const bool faded : {false, true}) {
            const Picture picture(curve.points, 0.75, 2, faded);
            const std::string name = std::string("straightened, the arc continued ") + (faded ? "with its curvature faded" : "into its tangents") + ", " + arc.name;
            double on_arc = 0;
            for (int k = 0; k <= 50; ++k) {
                // (sigma of a point of the arc: by the picture itself, as the fibre it is on.)
                const Vec3 q = curve.eval(k / 50.0);
                on_arc = std::max(on_arc, std::abs(picture.value(q, 1.0)));
            }
            check(on_arc < 1e-12, name + ": the arc itself is where it was");
            for (const int end : {0, 1}) {
                // The turning of the line over equal steps of sigma, from the end outwards; and
                // of the arc next to the end, for the measure.
                const auto turning = [&](double sigma, double step) {
                    const Vec3 before = picture.onFibre(sigma - step, 1.0), here = picture.onFibre(sigma, 1.0), after = picture.onFibre(sigma + step, 1.0);
                    const Vec3 u = here - before, v = after - here;
                    return (u[0] * v[1] - u[1] * v[0]) / std::pow((after - before).norm() / 2, 3);   // the curvature, with its sign
                };
                const double way = end == 0 ? -1.0 : 1.0, start = double(end), step = 1e-3;
                const double of_arc = turning(start - way * 2 * step, step);
                double most = 0, other_way = 0;
                for (int k = 2; k <= 1500; ++k) {
                    const double here = turning(start + way * k * step, step) / of_arc;
                    most = std::max(most, here);
                    other_way = std::max(other_way, -here);
                }
                const Vec3 tangent = (end == 0 ? Vec3(curve.points[0] - curve.points[1]) : Vec3(curve.points[2] - curve.points[1])).normalized();
                const Vec3 last = (picture.onFibre(start + way * 1.6, 1.0) - picture.onFibre(start + way * 1.5, 1.0)).normalized();
                const double off = std::acos(std::clamp(tangent.dot(last), -1.0, 1.0)) * 180 / 3.14159265358979323846;
                const std::string at = name + (end == 0 ? ", start" : ", end");
                if (faded) {
                    check(other_way < 1e-3 && most < 1.1, at + ": bends one way only, and no more than the arc (" + std::to_string(most) + " of its curvature, " +
                                                              std::to_string(other_way) + " the other way)");
                    check(off > 1e-3 && off < 20, at + ": and goes on within 20 degrees of the tangent (" + std::to_string(off) + ")");
                } else {
                    check(other_way > 1.2 && most > 1.05, at + ": bends both ways, by more than the arc (" + std::to_string(most) + " of its curvature, " +
                                                             std::to_string(other_way) + " the other way)");
                    check(off < 1e-4, at + ": and goes on along the tangent (" + std::to_string(off) + " degrees off)");
                }
            }
        }
    }

    // Smoothness: along lines across the plane the second differences of the distance have
    // no jump -- the largest change from one to the next falls with the step, where a jump
    // of the second derivative would stay. With the step of order 1 the distance is only
    // once continuously differentiable: there the same measure does not fall.
    for (const bool faded : {false, true}) {
        const std::string kind = faded ? "straightened (faded)" : "straightened";
        {
            unsigned state = 2026u;
            const auto random = [&state] {
                state = state * 1664525u + 1013904223u;
                return double(state >> 8) / double(1u << 24);
            };
            for (const Arc& arc : {arcs[1], arcs[3], arcs[2]}) {
                const SimpleDomain shape = domainOf(arc.control, false, false);
                const std::vector<Vec3> polygon = polygonOf(shape.sides[0]);
                std::size_t staying_first = 0;
                for (const int order : {1, 2, 3}) {
                    const SimpleDomain::ParameterOptions options = straightened(order, 0.75, faded);
                    double worst = 0;
                    std::size_t lines = 0;
                    for (int line = 0; line < 40; ++line) {
                        const Vec3 from(-12 + 34 * random(), -16 + 32 * random(), 0), to(-12 + 34 * random(), -16 + 32 * random(), 0);
                        const auto change = [&](int count) {
                            std::vector<double> value(std::size_t(count) + 1);
                            std::vector<bool> off(std::size_t(count) + 1);
                            for (int i = 0; i <= count; ++i) {
                                const Vec3 p = from + (to - from) * (double(i) / count);
                                value[std::size_t(i)] = distanceOf(shape, 0, p, options);
                                off[std::size_t(i)] = offPolygon(polygon, p) > 0.5;   // (not across the arc, where the distance has its corner)
                            }
                            const double step = (to - from).norm() / count;
                            double largest = 0;
                            for (std::size_t i = 1; i + 2 <= std::size_t(count); ++i) {
                                if (!(off[i - 1] && off[i] && off[i + 1] && off[i + 2])) { continue; }
                                const double here = value[i - 1] - 2 * value[i] + value[i + 1], next = value[i] - 2 * value[i + 1] + value[i + 2];
                                largest = std::max(largest, std::abs(next - here) / (step * step));
                            }
                            return largest;
                        };
                        const double coarse = change(1500), fine = change(3000);
                        if (!(coarse > 1e-5)) { continue; }   // (a line that runs where the distance is that of a straight line)
                        ++lines;
                        if (order == 1) {
                            staying_first += fine > 0.8 * coarse ? 1 : 0;
                        } else {
                            worst = std::max(worst, fine / coarse);
                        }
                    }
                    if (order > 1) {
                        check(lines >= 30 && worst < 0.62, kind + ", " + arc.name + ", order " + std::to_string(order) +
                                                               ": the second derivative is continuous off the arc (" + std::to_string(lines) +
                                                               " lines; the changes of the second differences fall to " + std::to_string(worst) + " at half the step)");
                    }
                }
                check(staying_first >= 5, kind + ", " + arc.name + ": ... which this tells from order 1 (" + std::to_string(staying_first) + " lines with a jump)");
            }
        }
    }

    // The sectors: beside the arc and beyond either end; next to the ends the borders are the
    // normals of the arc; from the reach on, the sectors of the chord. And the separators.
    for (const bool faded : {false, true}) {
        const std::string kind = faded ? "straightened (faded)" : "straightened";
        for (const Arc& arc : {arcs[1], arcs[3]}) {
            for (const bool clockwise : {false, true}) {
                const SimpleDomain shape = domainOf(arc.control, false, clockwise), chord = domainOf(arc.control, true, clockwise);
                const std::size_t side = clockwise ? 3 : 0;
                const std::string name = kind + ", sectors, " + arc.name + (clockwise ? ", clockwise" : "");
                const SimpleDomain::ParameterOptions options = straightened(2, 0.75, faded);
                const SimpleDomain::Side& curve = shape.sides[side];
                const Picture picture(curve.points, 0.75, 2, faded);
                bool known = true, as_chord = true;
                std::map<Zone, std::size_t> seen;
                std::size_t far = 0;
                for (int i = 0; i < 70; ++i) {
                    for (int j = 0; j < 70; ++j) {
                        const Vec3 p(-18 + 48 * (i + 0.5) / 70.0, -20 + 48 * (j + 0.5) / 70.0, 0);
                        const Zone zone = shape.distanceZone(p, 0, side, options);
                        ++seen[zone];
                        known = known && (zone == Zone::Arc || zone == Zone::StartCap || zone == Zone::EndCap);
                        if (picture.value(p, 1.0) >= picture.reach()) {
                            ++far;
                            const Zone of_chord = chord.distanceZone(p, 0, side, options);
                            as_chord = as_chord && zone == (of_chord == Zone::Beside ? Zone::Arc : of_chord == Zone::BeyondStart ? Zone::StartCap : Zone::EndCap);
                        }
                    }
                }
                check(known && seen[Zone::Arc] > 100 && seen[Zone::StartCap] > 100 && seen[Zone::EndCap] > 100, name + ": beside the arc, beyond its start, beyond its end");
                check(far > 500 && as_chord, name + ": from the reach on, the sectors of the chord");
                const auto tangent = [&](double u) { return Vec3(((1 - u) * (curve.points[1] - curve.points[0]) + u * (curve.points[2] - curve.points[1])).normalized()); };
                bool beside = true, at_ends = true;
                for (const double height : {0.05, -0.05, 0.3, -0.3}) {
                    for (int k = 1; k < 20; ++k) {
                        const Vec3 t = tangent(k / 20.0);
                        beside = beside && shape.distanceZone(Vec3(curve.eval(k / 20.0) + height * Vec3(-t[1], t[0], 0)), 0, side, options) == Zone::Arc;
                    }
                    for (const int end : {0, 1}) {
                        const Vec3 t = tangent(double(end)), v = curve.points[std::size_t(2 * end)];
                        const Vec3 on_normal = v + height * Vec3(-t[1], t[0], 0);
                        const double aside = 0.1 * std::abs(height);
                        at_ends = at_ends && shape.distanceZone(Vec3(on_normal + (end == 0 ? aside : -aside) * t), 0, side, options) == Zone::Arc &&
                                  shape.distanceZone(Vec3(on_normal - (end == 0 ? aside : -aside) * t), 0, side, options) == (end == 0 ? Zone::StartCap : Zone::EndCap);
                    }
                }
                check(beside, name + ": next to the arc, beside it");
                check(at_ends, name + ": next to an end the border is the normal of the arc there");
                // The separators: four borders and the arc continued both ways, each a polygon that
                // goes on as a ray; and the closed line at the reach.
                std::array<std::size_t, 4> rays{0, 0, 0, 0};   // of the borders, within; segments the same
                std::size_t crossed = 0, borders = 0, placed = 0, inner = 0;
                for (const Separator& s : shape.zoneSeparators(0, side, options)) {
                    checkNear(s.direction.norm(), 1.0, 1e-12, name + ": a separator has a direction of unit length");
                    if (s.kind == Separator::Kind::Line) { known = false; }
                    ++rays[(s.kind == Separator::Kind::Ray ? 0 : 2) + (s.within ? 1 : 0)];
                    // (A point of the line itself: the segments are chords of a curve.)
                    const Vec3 at = s.kind == Separator::Kind::Ray ? Vec3(s.from + 3.0 * s.direction) : s.to;
                    const Vec3 across(-s.direction[1], s.direction[0], 0);
                    if (!s.within) {
                        ++borders;
                        crossed += shape.distanceZone(Vec3(at + 1e-3 * across), 0, side, options) != shape.distanceZone(Vec3(at - 1e-3 * across), 0, side, options) ? 1 : 0;
                    } else {
                        // On the line at the reach, or where the distance is that from the nearer end.
                        ++inner;
                        const double value = distanceOf(shape, side, s.from, options);
                        const double from_end = std::min((s.from - curve.points[0]).norm(), (s.from - curve.points[2]).norm());
                        placed += std::abs(picture.value(s.from, 1.0) - picture.reach()) < 1e-9 || std::abs(value - from_end) < 1e-9 ? 1 : 0;
                    }
                }
                check(known && rays[0] == 4 && rays[1] == 2 && rays[2] > 40 && rays[3] > 150, name + ": the separators (" + std::to_string(rays[0]) + " and " +
                                                                                          std::to_string(rays[1]) + " rays, " + std::to_string(rays[2]) + " and " +
                                                                                          std::to_string(rays[3]) + " segments)");
                check(crossed == borders, name + ": the sector changes across every border (" + std::to_string(crossed) + " of " + std::to_string(borders) + ")");
                check(placed == inner, name + ": the lines within the sectors are where they are said to be (" + std::to_string(placed) + " of " + std::to_string(inner) + ")");
                // With the Euclidean distance the option has no say.
                SimpleDomain::ParameterOptions euclidean = options;
                euclidean.distance = SimpleDomain::Distance::Euclidean;
                check(shape.zoneSeparators(0, side, euclidean).size() == 2, name + ": not with the Euclidean distance");
            }
        }
    }

    // What it is for. DoubleVB has two reversed parabolas, sides 4 and 6, with side 5 between
    // them. With the capped distance each of the two stalls in the hollow of the other, and the
    // blended s of side 5, d[4] / (d[4] + d[6]), has a highest and a lowest place inside the
    // domain: its iso-lines close on themselves there, and the patch has a crease. Straightened,
    // no s has such a place.
    {
        SurfGBS::InputParams params = formerParams();
        params.implicit_parameters = true;
        SurfGBS surf;
        const bool ok = read(surf, "DoubleVB.gbs", params) && surf.compute_domain_boundary() && surf.simplify_domain();
        check(ok && surf.simple_domain_shape.sides.size() == 8, "straightened, DoubleVB: the simplified domain");
        const SimpleDomain& shape = surf.simple_domain_shape;
        if (ok && shape.sides.size() == 8) {
            check(shape.sides[4].reversed(shape.perimeter_inward) && shape.sides[6].reversed(shape.perimeter_inward) &&
                      !shape.sides[5].reversed(shape.perimeter_inward),
                  "straightened, DoubleVB: sides 4 and 6 are reversed parabolas, side 5 is not");
            SimpleDomain::ParameterOptions capped = surf.implicit_parameter_options(), straight = capped;
            straight.reversed_distance = SimpleDomain::ReversedDistance::Straightened;
            Vec3 low = shape.sides[0].points[0], high = low;
            for (const SimpleDomain::Side& side : shape.sides) {
                for (int k = 0; k <= 20; ++k) {
                    low = low.cwiseMin(side.eval(k / 20.0));
                    high = high.cwiseMax(side.eval(k / 20.0));
                }
            }
            // Per side: the points of a grid over the domain at which its s is above, or below,
            // that at all eight points around (all nine in the domain).
            const auto extrema = [&](const SimpleDomain::ParameterOptions& options) {
                const int count = 90;
                std::vector<std::vector<double> > grid(std::size_t(count * count));
                for (int i = 0; i < count; ++i) {
                    for (int j = 0; j < count; ++j) {
                        const Vec3 p(low[0] + (high[0] - low[0]) * (i + 0.5) / count, low[1] + (high[1] - low[1]) * (j + 0.5) / count, 0);
                        if (!shape.contains(p)) { continue; }
                        Params s_at, h_at;
                        if (shape.computeParameters(p, {}, {}, options, s_at, h_at)) { grid[std::size_t(i * count + j)] = s_at[0]; }
                    }
                }
                std::vector<int> found(8, 0);
                for (int i = 1; i + 1 < count; ++i) {
                    for (int j = 1; j + 1 < count; ++j) {
                        const std::vector<double>& here = grid[std::size_t(i * count + j)];
                        if (here.empty()) { continue; }
                        for (std::size_t side = 0; side < 8; ++side) {
                            bool all = true, above = true, below = true;
                            for (int di = -1; di <= 1; ++di) {
                                for (int dj = -1; dj <= 1; ++dj) {
                                    if (di == 0 && dj == 0) { continue; }
                                    const std::vector<double>& other = grid[std::size_t((i + di) * count + j + dj)];
                                    if (other.empty()) {
                                        all = false;
                                        continue;
                                    }
                                    above = above && here[side] > other[side];
                                    below = below && here[side] < other[side];
                                }
                            }
                            found[side] += all && (above || below) ? 1 : 0;
                        }
                    }
                }
                return found;
            };
            SimpleDomain::ParameterOptions faded = straight;
            faded.reversed_continuation = SimpleDomain::ReversedContinuation::Faded;
            const std::vector<int> with_caps = extrema(capped), without = extrema(straight), without_faded = extrema(faded);
            int total = 0, total_faded = 0;
            for (const int n : without) { total += n; }
            for (const int n : without_faded) { total_faded += n; }
            check(with_caps[5] > 0, "straightened, DoubleVB: with the capped distance s of side 5 has extrema inside the domain");
            check(total == 0, "straightened, DoubleVB: straightened, no s has (" + std::to_string(total) + ")");
            check(total_faded == 0, "straightened (faded), DoubleVB: nor with the arcs continued the other way (" + std::to_string(total_faded) + ")");
        }
    }

    // The pieces that an h-width cuts off an arc are arcs of the same kind, skew ones: the
    // parameters are there, and next to the arc the distance of the piece the point is beside
    // is the distance from the arc. (Also of an arc far too deep for an even distance.)
    for (const bool faded : {false, true}) {
        const std::string kind = faded ? "straightened (faded)" : "straightened";
        for (const Vec3& control : {Vec3(5, -5, 0), Vec3(5, -30, 0)}) {
            const std::vector<Vec3> corners{Vec3(0, 0, 0), Vec3(10, 0, 0), Vec3(10, 10, 0), Vec3(0, 10, 0)};
            SimpleDomain shape;
            shape.perimeter_inward = 1.0;
            shape.sides.resize(4);
            for (std::size_t i = 0; i < 4; ++i) { shape.sides[i].points = {corners[i], (corners[i] + corners[(i + 1) % 4]) / 2, corners[(i + 1) % 4]}; }
            shape.sides[0].parabola = true;
            shape.sides[0].points[1] = control;
            const std::string name = kind + ", pieces of the arc to (5, " + std::to_string(int(control[1])) + ")";
            const SimpleDomain::Side& curve = shape.sides[0];
            const std::vector<SimpleDomain::HWidth> widths(4, SimpleDomain::HWidth{0.7, 0.7});
            const SimpleDomain::ParameterOptions options = straightened(2, 0.75, faded);
            double worst = 0;
            bool found = true, finite = true;
            for (const double u : {0.1, 0.4, 0.6, 0.8, 0.9, 0.97}) {
                const Vec3 v = (1 - u) * (curve.points[1] - curve.points[0]) + u * (curve.points[2] - curve.points[1]);
                const double eps = 1e-3;
                const Vec3 p = curve.eval(u) + eps * Vec3(-v[1], v[0], 0).normalized();
                Params s, h;
                SimpleDomain::ParameterDetails details;
                finite = finite && shape.computeParameters(p, widths, {}, options, s, h, nullptr, &details) && details.views.size() == 1 && details.views[0].size() == 4;
                if (!finite) { break; }
                for (const std::size_t view : {std::size_t(1), std::size_t(3)}) {
                    bool here = false;
                    for (const auto& entry : details.views[0][view]) {
                        if (entry.loop == 0 && entry.side == 0 && entry.from <= u && u <= entry.to) {
                            here = true;
                            worst = std::max(worst, std::abs(entry.distance / eps - 1));
                        }
                    }
                    found = found && here;
                }
                for (std::size_t side = 0; side < 4; ++side) { finite = finite && h[0][side] >= 0 && h[0][side] <= 1 && s[0][side] >= 0 && s[0][side] <= 1; }
            }
            check(finite && found, name + ": parameters with the cut, and the piece in the views of its neighbours");
            check(worst < 0.02, name + ": next to the arc their distance is the distance from the arc (off by " + std::to_string(worst) + ")");
            bool inside = true;
            std::size_t points = 0;
            for (int i = 1; i < 30; ++i) {
                for (int j = 1; j < 30; ++j) {
                    const Vec3 p(10.0 * i / 30, -8 + 18.0 * j / 30, 0);
                    if (!shape.contains(p)) { continue; }
                    ++points;
                    Params s, h;
                    inside = inside && shape.computeParameters(p, widths, {}, options, s, h);
                    for (std::size_t side = 0; inside && side < 4; ++side) { inside = h[0][side] >= 0 && h[0][side] <= 1 && s[0][side] >= 0 && s[0][side] <= 1; }
                }
            }
            check(points > 300 && inside, name + ": s and h in [0, 1] all over the domain");
        }
    }
}

// The sectors of the distances: SimpleDomain::distanceZone and zoneSeparators agree with how
// the distances are formed.
void testZones() {
    using Zone = SimpleDomain::DistanceZone;
    using Separator = SimpleDomain::ZoneSeparator;
    using Cap = SimpleDomain::ReversedCap;
    using Overlap = SimpleDomain::ReversedOverlap;
    const std::vector<SimpleDomain::HWidth> none;
    // A quadrilateral: side 0 a reversed parabola, side 1 straight, side 2 a parabola that
    // bulges in, side 3 straight; both ways around.
    for (const bool clockwise : {false, true}) {
        const std::string name = std::string("zones") + (clockwise ? ", clockwise" : "");
        const Vec3 a(0, 0, 0), b(10, 0, 0), c(12, 10, 0), d(-1, 9, 0);
        SimpleDomain shape;
        shape.perimeter_inward = clockwise ? -1.0 : 1.0;
        shape.sides.resize(4);
        shape.sides[0].parabola = true;
        shape.sides[0].points = {a, Vec3(4, -3, 0), b};
        shape.sides[1].points = {b, (b + c) / 2, c};
        shape.sides[2].parabola = true;
        shape.sides[2].points = {c, Vec3(6, 5.5, 0), d};
        shape.sides[3].points = {d, (d + a) / 2, a};
        std::size_t reversed_side = 0, line_side = 1, inward_side = 2;
        if (clockwise) {
            // The same curves run the other way: side k is the former side 3 - k, turned.
            SimpleDomain turned = shape;
            for (std::size_t k = 0; k < 4; ++k) {
                turned.sides[k] = shape.sides[3 - k];
                std::swap(turned.sides[k].points[0], turned.sides[k].points[2]);
            }
            shape = turned;
            reversed_side = 3;
            line_side = 2;
            inward_side = 1;
        }
        check(shape.sides[reversed_side].reversed(shape.perimeter_inward) && shape.sides[inward_side].parabola &&
                  !shape.sides[inward_side].reversed(shape.perimeter_inward) && !shape.behindNormal(reversed_side),
              name + ": a reversed parabola, a straight side and a parabola that bulges in");
        const auto distanceOf = [&](const Vec3& p, std::size_t side, const SimpleDomain::ParameterOptions& options) {
            Params s, h;
            SimpleDomain::ParameterDetails details;
            shape.computeParameters(p, none, {}, options, s, h, nullptr, &details);
            return details.distance.size() == 4 ? details.distance[side] : std::numeric_limits<double>::quiet_NaN();
        };
        SimpleDomain::ParameterOptions base, order1, order5, segment, algebraic, sinus, quarters;
        // (The algebraic distance: defined everywhere, unlike the radial one.)
        base.distance = order1.distance = order5.distance = segment.distance = sinus.distance = quarters.distance = SimpleDomain::Distance::Algebraic;
        algebraic.distance = SimpleDomain::Distance::Radial;
        order1.line_blend_order = order1.parabola_blend_order = 1;
        order5.line_blend_order = order5.parabola_blend_order = 5;
        segment.line_distance = SimpleDomain::LineDistance::Segment;
        sinus.reversed_cap = Cap::Sinus;
        quarters.reversed_overlap = Overlap::Quarters;
        std::map<Zone, std::size_t> seen;
        // What must be the same in a sector, and what differs somewhere in another.
        double beside = 0, beyond = 0, arc_in = 0, cap_in = 0, behind_order = 0, behind_kind = 0, arc_reversed = 0, quarter_reversed = 0,
               outside_overlap = 0, in_overlap = 0;
        bool known = true;
        for (int i = 0; i < 70; ++i) {
            for (int j = 0; j < 70; ++j) {
                const Vec3 p(-18 + 48 * (i + 0.5) / 70.0, -16 + 44 * (j + 0.5) / 70.0, 0);
                // The straight side.
                const Zone of_line = shape.distanceZone(p, 0, line_side, base);
                ++seen[of_line];
                const double by_order = std::abs(distanceOf(p, line_side, order1) - distanceOf(p, line_side, order5));
                const double by_kind = std::abs(distanceOf(p, line_side, base) - distanceOf(p, line_side, segment));
                if (of_line == Zone::Beside) {
                    beside = std::max({beside, by_order, by_kind});
                } else {
                    known = known && (of_line == Zone::BeyondStart || of_line == Zone::BeyondEnd);
                    beyond = std::max({beyond, by_order, by_kind});
                }
                // The parabola that bulges in.
                const Zone of_inward = shape.distanceZone(p, 0, inward_side, base);
                ++seen[of_inward];
                const double inward_by_order = std::abs(distanceOf(p, inward_side, order1) - distanceOf(p, inward_side, order5));
                const double inward_by_kind = std::abs(distanceOf(p, inward_side, base) - distanceOf(p, inward_side, algebraic));
                if (of_inward == Zone::Arc) {
                    arc_in = std::max(arc_in, inward_by_order);
                } else if (of_inward == Zone::Behind) {
                    behind_order = std::max(behind_order, inward_by_order);
                    if (std::isfinite(inward_by_kind)) { behind_kind = std::max(behind_kind, inward_by_kind); }
                } else {
                    known = known && (of_inward == Zone::StartCap || of_inward == Zone::EndCap);
                    cap_in = std::max(cap_in, inward_by_order);
                }
                // The reversed parabola.
                const Zone of_reversed = shape.distanceZone(p, 0, reversed_side, base);
                ++seen[of_reversed];
                const double by_cap = std::abs(distanceOf(p, reversed_side, base) - distanceOf(p, reversed_side, sinus));
                const double by_overlap = std::abs(distanceOf(p, reversed_side, base) - distanceOf(p, reversed_side, quarters));
                if (of_reversed == Zone::Arc) {
                    arc_reversed = std::max(arc_reversed, by_cap);
                } else {
                    known = known && (of_reversed == Zone::StartInner || of_reversed == Zone::StartOuter || of_reversed == Zone::EndInner ||
                                      of_reversed == Zone::EndOuter || of_reversed == Zone::Overlap);
                    if (of_reversed != Zone::Overlap) { quarter_reversed = std::max(quarter_reversed, by_cap); }
                }
                (of_reversed == Zone::Overlap ? in_overlap : outside_overlap) = std::max(of_reversed == Zone::Overlap ? in_overlap : outside_overlap, by_overlap);
            }
        }
        check(known, name + ": every point is in a sector of its kind of curve");
        check(seen[Zone::Beside] > 50 && seen[Zone::BeyondStart] > 50 && seen[Zone::BeyondEnd] > 50, name + ": the three sectors of a straight side are there");
        check(seen[Zone::Arc] > 100 && seen[Zone::StartCap] > 20 && seen[Zone::EndCap] > 20 && seen[Zone::Behind] > 20,
              name + ": the sectors of a parabola that bulges in are there");
        check(seen[Zone::StartInner] > 20 && seen[Zone::StartOuter] > 20 && seen[Zone::EndInner] > 20 && seen[Zone::EndOuter] > 20 && seen[Zone::Overlap] > 20,
              name + ": the sectors of a reversed parabola are there");
        // (To rounding: the smooth distance and the one from the segment are computed differently.)
        check(beside < 1e-12 && beyond > 1e-3, name + ": beside a straight side its distance is that from its line, beyond an end it is not (" +
                                                   std::to_string(beside) + ", " + std::to_string(beyond) + ")");
        check(arc_in == 0 && cap_in > 1e-3, name + ": the order of the parabola ends counts in the caps of a parabola only");
        check(behind_order == 0 && behind_kind == 0, name + ": behind the chord the distance is from the chord, whatever the kind and the order");
        check(arc_reversed == 0 && quarter_reversed > 1e-3, name + ": the cap of a reversed parabola counts beyond its ends only");
        check(outside_overlap == 0 && in_overlap > 1e-3, name + ": the kind of overlap counts where both ends are passed only");

        // The separators: their number and kind; and across each that is a border, three
        // units along it, the sector changes.
        const auto crossed = [&](std::size_t side, const SimpleDomain::ParameterOptions& options) {
            std::size_t borders = 0, changing = 0;
            for (const Separator& s : shape.zoneSeparators(0, side, options)) {
                if (s.within) { continue; }
                const Vec3 aside = 1e-6 * Vec3(-s.direction[1], s.direction[0], 0);
                std::vector<Vec3> places;
                if (s.kind == Separator::Kind::Segment) {
                    places.push_back(Vec3((s.from + s.to) / 2));
                } else {
                    places.push_back(Vec3(s.from + 3 * s.direction));
                    if (s.kind == Separator::Kind::Line) { places.push_back(Vec3(s.from - 3 * s.direction)); }
                }
                for (const Vec3& q : places) {
                    ++borders;
                    changing += shape.distanceZone(Vec3(q + aside), 0, side, options) != shape.distanceZone(Vec3(q - aside), 0, side, options) ? 1 : 0;
                }
            }
            return std::array<std::size_t, 2>{borders, changing};
        };
        const auto kinds = [&](std::size_t side, const SimpleDomain::ParameterOptions& options) {
            std::array<std::size_t, 4> count{0, 0, 0, 0};  // rays, lines, segments, of them within a sector
            for (const Separator& s : shape.zoneSeparators(0, side, options)) {
                ++count[s.kind == Separator::Kind::Ray ? 0 : s.kind == Separator::Kind::Line ? 1 : 2];
                count[3] += s.within ? 1 : 0;
                checkNear(s.direction.norm(), 1.0, 1e-12, name + ": a separator has a direction of unit length");
            }
            return count;
        };
        check(kinds(line_side, base) == std::array<std::size_t, 4>{2, 2, 0, 2} && kinds(line_side, segment) == std::array<std::size_t, 4>{0, 2, 0, 0},
              name + ": a straight side has the two perpendiculars, and with the smooth distance its line beyond the ends");
        check(kinds(inward_side, base) == std::array<std::size_t, 4>{4, 0, 1, 0},
              name + ": a parabola that bulges in has two normals, two tangents and its chord");
        check(kinds(reversed_side, base) == std::array<std::size_t, 4>{2, 4, 0, 2},
              name + ": a reversed parabola has two normals, two tangents and the two lines along its axis");
        for (const std::size_t side : {line_side, inward_side, reversed_side}) {
            const auto found = crossed(side, base);
            check(found[0] >= 4 && found[1] == found[0], name + ": the sector changes across every border of side " + std::to_string(side) + " (" +
                                                             std::to_string(found[1]) + " of " + std::to_string(found[0]) + ")");
        }
        // With the Euclidean distance a parabola has the normals at its ends only.
        SimpleDomain::ParameterOptions euclidean = formerOptions();
        euclidean.distance = SimpleDomain::Distance::Euclidean;
        check(kinds(inward_side, euclidean) == std::array<std::size_t, 4>{0, 2, 0, 0} && kinds(reversed_side, euclidean) == std::array<std::size_t, 4>{0, 2, 0, 0},
              name + ": with the Euclidean distance, the normals at the ends");
    }
    // A hole has one sector and no separator; a reversed parabola behind its own normal the one of its distance without caps.
    {
        std::vector<Loop> loops = square(3.0);
        loops.push_back(ellipse(5.0, 6.5, 1.2, 1.2, 4, 8, -1.0));
        SimpleDomain shape;
        check(simplifyDomain(loops, shape) && shape.holes.size() == 1, "zones: a square with a hole");
        const SimpleDomain::ParameterOptions options;
        check(shape.distanceZone(Vec3(2, 2, 0), 1, 0, options) == Zone::Circle && shape.zoneSeparators(1, 0, options).empty(), "zones: a hole has one sector and no separator");
        check(shape.distanceZone(Vec3(2, 2, 0), 0, 9, options) == Zone::Circle && shape.zoneSeparators(0, 9, options).empty(), "zones: nor has a side there is not");
        SimpleDomain behind;
        behind.perimeter_inward = 1.0;
        behind.sides.resize(4);
        const Vec3 a(0, 0, 0), b(10, 0, 0), c(10, 10, 0), d(0, 10, 0);
        behind.sides[0].parabola = true;
        behind.sides[0].points = {a, Vec3(-3, -6, 0), b};
        behind.sides[1].points = {b, (b + c) / 2, c};
        behind.sides[2].points = {c, (c + d) / 2, d};
        behind.sides[3].points = {d, (d + a) / 2, a};
        bool uncapped = behind.behindNormal(0);
        for (const Vec3& p : {Vec3(-5, -5, 0), Vec3(5, 5, 0), Vec3(20, -3, 0), Vec3(-9, 12, 0)}) { uncapped = uncapped && behind.distanceZone(p, 0, 0, options) == Zone::Uncapped; }
        std::size_t within = 0;
        for (const Separator& s : behind.zoneSeparators(0, 0, options)) { within += s.within ? 1 : 0; }
        check(uncapped && within == 2 && behind.zoneSeparators(0, 0, options).size() == 2, "zones: an arc behind its own normal has one sector, and the two lines along its axis");
    }
}

void testCutFade() {
    check(SimpleDomain::ParameterOptions().cut_fade == 0.0 && SurfGBS::InputParams().implicit_cut_fade == 0.0,
          "cut fade: off by default");
    // A quadrilateral with a parabolic side, and a triangle (where the
    // pieces cut off the two neighbours are next to each other).
    const Vec3 a(0, 0, 0), b(10, 0, 0), c(8, 6, 0), d(1, 6, 0);
    const std::vector<std::vector<Loop>> shapes = {
        {{line(a, b, 16), line(b, c, 16), bezier(c, Vec3(4.5, 3.5, 0), d, 16), line(d, a, 16)}},
        {{line(a, b, 16), line(b, Vec3(4, 7, 0), 16), line(Vec3(4, 7, 0), a, 16)}},
    };
    for (std::size_t which = 0; which < shapes.size(); ++which) {
        SimpleDomain shape;
        check(shape.fit(shapes[which]), "cut fade: fitted");
        const std::size_t n = shape.sides.size();
        const std::string name = std::string("cut fade, ") + (n == 3 ? "triangle" : "quadrilateral");
        std::vector<Vec3> points;
        for (int ix = 1; ix < 20; ++ix) {
            for (int iy = 1; iy < 12; ++iy) {
                const Vec3 p(0.5 * ix, 0.5 * iy, 0);
                if (n == 4 && (p[0] <= p[1] / 6 + 0.05 || p[0] >= 10 - p[1] / 3 - 0.05 || p[1] >= 3.3)) { continue; }
                if (n == 3 && (p[1] >= 1.75 * p[0] - 0.1 || p[1] >= (10 - p[0]) * 7.0 / 6.0 - 0.1)) { continue; }
                points.push_back(p);
            }
        }
        check(points.size() > 30, name + ": points inside");
        for (const Distance distance : {Distance::Euclidean, Distance::Algebraic, Distance::Radial}) {
            for (const double pullback : {0.0, 2.0}) {
                const std::string with = name + " (distance " + std::to_string(int(distance)) + ", pullback " + std::to_string(int(pullback)) + ")";
                SimpleDomain::ParameterOptions plain = formerOptions(), faded = formerOptions();
                plain.distance = faded.distance = distance;
                plain.pullback = faded.pullback = pullback;
                faded.cut_fade = 0.2;
                // h of every side at every point, for widths (towards the previous, the next side) of side 0.
                const auto all = [&](const SimpleDomain::ParameterOptions& options, double hl, double hr, bool* sound = nullptr) {
                    std::vector<SimpleDomain::HWidth> widths(n, SimpleDomain::HWidth{1.0, 1.0});
                    widths[0] = {hl, hr};
                    std::vector<double> values;
                    for (const Vec3& p : points) {
                        Params s, h;
                        SimpleDomain::ParameterDetails details;
                        const bool ok = shape.computeParameters(p, widths, {}, options, s, h, nullptr, &details);
                        check(ok, with + ": parameters");
                        if (!ok) { continue; }
                        values.insert(values.end(), h[0].begin(), h[0].end());
                        if (sound) {
                            for (std::size_t i = 0; i < n; ++i) {
                                double sum = 0;
                                for (const auto& entry : details.views[0][i]) {
                                    sum += entry.weight;
                                    *sound = *sound && entry.weight >= 0 && std::isfinite(entry.weight);
                                }
                                const auto& view = details.views[0][i];
                                *sound = *sound && std::abs(sum - 1) < 1e-12 && h[0][i] >= 0 && h[0][i] <= 1 &&
                                         std::abs(1 - (view[0].weight + view[1].weight) - h[0][i]) < 1e-12;
                            }
                        }
                    }
                    return values;
                };
                const auto apart = [](const std::vector<double>& x, const std::vector<double>& y) {
                    double worst = 0;
                    for (std::size_t k = 0; k < x.size() && k < y.size(); ++k) { worst = std::max(worst, std::abs(x[k] - y[k])); }
                    return x.size() == y.size() ? worst : 1e300;
                };
                const auto whole = all(plain, 1.0, 1.0);
                check(apart(all(faded, 1.0, 1.0), whole) == 0.0, with + ": nothing to fade at full widths");
                for (int cut = 0; cut < 3; ++cut) {
                    const auto widths = [&](double w) { return std::array<double, 2>{cut == 1 ? 1.0 : w, cut == 0 ? 1.0 : w}; };
                    const std::string what = with + (cut == 0 ? ", towards the previous side" : cut == 1 ? ", towards the next side" : ", both");
                    const double just = 1 - 1e-9;
                    // Without it h jumps as a width drops below 1; with it h is continuous there.
                    check(apart(all(plain, widths(just)[0], widths(just)[1]), whole) > 1e-3, what + ": without the fade h jumps");
                    checkNear(apart(all(faded, widths(just)[0], widths(just)[1]), whole), 0, 1e-6, what + ": with it h is continuous at width 1");
                    // The change is spread over the widths down to 1 - cut_fade ...
                    const double step = apart(all(faded, widths(0.99)[0], widths(0.99)[1]), whole);
                    check(step > 0 && step < 0.05, what + ": a small step for a small change of the width (" + std::to_string(step) + ")");
                    // ... from where on the parameters are as without it.
                    for (const double w : {0.8, 0.7, 0.3}) {
                        check(apart(all(faded, widths(w)[0], widths(w)[1]), all(plain, widths(w)[0], widths(w)[1])) == 0.0,
                              what + ": as without the fade from 1 - cut_fade on");
                    }
                    // In between: sound parameters, and between the two.
                    bool sound = true;
                    const auto between = all(faded, widths(0.9)[0], widths(0.9)[1], &sound);
                    check(sound, what + ": the weights of a view sum to 1, and h follows from them");
                    check(apart(between, whole) > 1e-4 && apart(between, all(plain, widths(0.9)[0], widths(0.9)[1])) > 1e-4,
                          what + ": half way, neither the whole neighbour nor the cut one");
                }
                // On the boundary: h of a side is 0 on it, whatever the fade.
                {
                    std::vector<SimpleDomain::HWidth> widths(n, SimpleDomain::HWidth{0.95, 0.95});
                    bool zero = true, ok = true;
                    for (std::size_t side = 0; side < n; ++side) {
                        for (int k = 0; k <= 16; ++k) {
                            const SimpleDomain::On on{0, side, k / 16.0};
                            Params s, h;
                            ok = ok && shape.computeParameters(shape.sides[side].eval(k / 16.0), widths, {}, faded, s, h, &on);
                            if (!ok) { break; }
                            zero = zero && h[0][side] == 0.0;
                            for (std::size_t i = 0; i < n; ++i) { zero = zero && h[0][i] >= 0 && h[0][i] <= 1; }
                        }
                    }
                    check(ok && zero, with + ": on the boundary h is 0 for the side, with the fade too");
                }
                // A fade that is none is refused.
                for (const double fade : {-0.1, 1.5, std::numeric_limits<double>::quiet_NaN()}) {
                    SimpleDomain::ParameterOptions bad = plain;
                    bad.cut_fade = fade;
                    Params s, h;
                    check(!shape.computeParameters(points.front(), {}, {}, bad, s, h), with + ": a cut fade outside [0, 1] is refused");
                }
            }
        }
    }
}

// ParameterOptions::angle_weighted_corners: the corners of the perimeter
// counted, in h, by the angle under which the point sees their two sides.
void testAngleWeightedCorners() {
    using Line = SimpleDomain::LineDistance;
    check(!SimpleDomain::ParameterOptions().angle_weighted_corners && !SurfGBS::InputParams().implicit_angle_weighted_corners,
          "angle-weighted corners: off by default");
    const std::vector<SimpleDomain::HWidth> none;
    const auto optionsOf = [](Distance distance, Line line, bool angles) {
        SimpleDomain::ParameterOptions options = formerOptions();
        options.distance = distance;
        options.line_distance = line;
        options.angle_weighted_corners = angles;
        return options;
    };

    // A rectangle: every corner is a right angle and every inner point is
    // beside all four sides, so the factors are 1 and nothing changes.
    {
        const Vec3 a(0, 0, 0), b(10, 0, 0), c(10, 6, 0), d(0, 6, 0);
        SimpleDomain shape;
        check(shape.fit({{line(a, b, 8), line(b, c, 8), line(c, d, 8), line(d, a, 8)}}), "angle-weighted corners, rectangle: fitted");
        double off = 0, factor_off = 0;
        for (const Line kind : {Line::Segment, Line::Smooth}) {
            for (int ix = 1; ix < 20; ++ix) {
                for (int iy = 1; iy < 12; ++iy) {
                    const Vec3 p(0.5 * ix, 0.5 * iy, 0);
                    Params s0, h0, s1, h1;
                    SimpleDomain::ParameterDetails details;
                    const bool ok = shape.computeParameters(p, none, {}, optionsOf(Distance::Radial, kind, false), s0, h0) &&
                                    shape.computeParameters(p, none, {}, optionsOf(Distance::Radial, kind, true), s1, h1, nullptr, &details);
                    check(ok, "angle-weighted corners, rectangle: parameters");
                    if (!ok) { continue; }
                    check(s0 == s1, "angle-weighted corners, rectangle: s is not affected");
                    for (std::size_t i = 0; i < 4; ++i) {
                        off = std::max(off, std::abs(h1[0][i] - h0[0][i]));
                        for (const auto& entry : details.views[0][i]) { factor_off = std::max(factor_off, std::abs(entry.corner - 1.0)); }
                    }
                }
            }
        }
        check(off < 1e-9 && factor_off < 1e-9, "angle-weighted corners, rectangle: the factors are 1 and h is as without (off by " +
                                                   std::to_string(off) + ", " + std::to_string(factor_off) + ")");
    }

    // A convex quadrilateral: for a point beside all four sides the gradients
    // are the normals of the sides, the angle between two of them is the turn
    // of the boundary at their corner, and h is the formula with these sines.
    {
        const std::vector<Vec3> q = {Vec3(0, 0, 0), Vec3(10, 0, 0), Vec3(8, 6, 0), Vec3(1, 6, 0)};
        SimpleDomain shape;
        check(shape.fit({{line(q[0], q[1], 8), line(q[1], q[2], 8), line(q[2], q[3], 8), line(q[3], q[0], 8)}}),
              "angle-weighted corners, quadrilateral: fitted");
        // sin^2 of the turn at the corner where side j begins.
        std::array<double, 4> sine2{};
        for (std::size_t j = 0; j < 4; ++j) {
            const Vec3 in = (q[j] - q[(j + 3) % 4]).normalized(), out = (q[(j + 1) % 4] - q[j]).normalized();
            const double cross = in[0] * out[1] - in[1] * out[0];
            sine2[j] = cross * cross;
        }
        check(std::abs(sine2[0] - 1.0) > 0.01 && std::abs(sine2[2] - 1.0) > 0.01, "angle-weighted corners, quadrilateral: corners that are not right angles");
        std::size_t tried = 0;
        double off = 0, changed = 0;
        for (int ix = 1; ix < 40; ++ix) {
            for (int iy = 1; iy < 24; ++iy) {
                const Vec3 p(0.25 * ix, 0.25 * iy, 0);
                bool beside = true, inside = true;
                std::array<double, 4> d{};
                for (std::size_t j = 0; j < 4; ++j) {
                    const Vec3 e = q[(j + 1) % 4] - q[j];
                    const double along = (p - q[j]).dot(e) / e.squaredNorm();
                    d[j] = (e[0] * (p[1] - q[j][1]) - e[1] * (p[0] - q[j][0])) / e.norm();
                    beside = beside && along > 0.02 && along < 0.98;
                    inside = inside && d[j] > 0.05;
                }
                if (!beside || !inside) { continue; }
                ++tried;
                // (Of four sides, the one that is not a side nor next to it is the opposite one.)
                std::array<double, 4> w{}, t{};
                for (std::size_t k = 0; k < 4; ++k) {
                    const double ratio = d[k] / d[(k + 2) % 4];
                    t[k] = ratio * ratio / (1 + ratio * ratio);
                }
                double sum = 0;
                for (std::size_t j = 0; j < 4; ++j) {
                    const std::size_t a = (j + 3) % 4;
                    const double rho = t[a] * t[j];
                    w[j] = (1 - rho * (1 - sine2[j])) / (d[a] * d[j]);
                    sum += w[j];
                }
                for (const Line kind : {Line::Segment, Line::Smooth}) {
                    Params s0, h0, s1, h1;
                    const bool ok = shape.computeParameters(p, none, {}, optionsOf(Distance::Radial, kind, false), s0, h0) &&
                                    shape.computeParameters(p, none, {}, optionsOf(Distance::Radial, kind, true), s1, h1);
                    check(ok, "angle-weighted corners, quadrilateral: parameters");
                    if (!ok) { continue; }
                    for (std::size_t i = 0; i < 4; ++i) {
                        off = std::max(off, std::abs(h1[0][i] - (1 - (w[i] + w[(i + 1) % 4]) / sum)));
                        changed = std::max(changed, std::abs(h1[0][i] - h0[0][i]));
                    }
                }
            }
        }
        check(tried > 100, "angle-weighted corners, quadrilateral: points beside all sides");
        check(off < 1e-8, "angle-weighted corners, quadrilateral: h is the formula with the sines of the corners (off by " + std::to_string(off) + ")");
        check(changed > 1e-3, "angle-weighted corners, quadrilateral: the option changes h");
    }

    // A triangle has no side that is not next to every other: nothing changes.
    {
        const Vec3 a(0, 0, 0), b(10, 0, 0), c(4, 7, 0);
        SimpleDomain shape;
        check(shape.fit({{line(a, b, 8), line(b, c, 8), line(c, a, 8)}}), "angle-weighted corners, triangle: fitted");
        bool same = true;
        for (const Vec3& p : {Vec3(4, 2, 0), Vec3(2, 1, 0), Vec3(7, 2.5, 0), Vec3(4.5, 5, 0)}) {
            Params s0, h0, s1, h1;
            same = same && shape.computeParameters(p, none, {}, optionsOf(Distance::Radial, Line::Smooth, false), s0, h0) &&
                   shape.computeParameters(p, none, {}, optionsOf(Distance::Radial, Line::Smooth, true), s1, h1) && h0 == h1 && s0 == s1;
        }
        check(same, "angle-weighted corners, triangle: nothing changes");
        // With an h-width below 1 the neighbours are cut, and the pieces are sides to count.
        const std::vector<SimpleDomain::HWidth> half(3, SimpleDomain::HWidth{0.5, 0.5});
        double moved = 0;
        bool computed = true;
        for (const Vec3& p : {Vec3(4, 2, 0), Vec3(2, 1, 0), Vec3(7, 2.5, 0), Vec3(4.5, 5, 0)}) {
            Params s0, h0, s1, h1;
            computed = computed && shape.computeParameters(p, half, {}, optionsOf(Distance::Radial, Line::Smooth, false), s0, h0) &&
                       shape.computeParameters(p, half, {}, optionsOf(Distance::Radial, Line::Smooth, true), s1, h1) && s0 == s1;
            for (std::size_t i = 0; computed && i < 3; ++i) { moved = std::max(moved, std::abs(h1[0][i] - h0[0][i])); }
        }
        check(computed && moved > 1e-3, "angle-weighted corners, triangle with h-widths: h changes (by " + std::to_string(moved) + ")");
    }

    // A square with a parabolic side and a hole, with and without h-widths,
    // the pullback and the gradual take-up, for every distance.
    {
        std::vector<Loop> loops = square(3.0);
        loops.push_back(ellipse(5.0, 6.5, 1.2, 1.2, 4, 8, -1.0));
        SimpleDomain shape;
        check(shape.fit(loops) && shape.sides.size() == 4 && shape.holes.size() == 1 && shape.sides[0].parabola,
              "angle-weighted corners, square with a hole: fitted");
        const std::size_t n = 4;
        const std::vector<std::size_t> hole_sides{4};
        const Vec3 centre = shape.holes[0].center;
        const double radius = shape.holes[0].radius;
        std::vector<Vec3> points;
        for (int ix = 1; ix < 20; ++ix) {
            for (int iy = 4; iy < 20; ++iy) {
                const Vec3 p(0.5 * ix, 0.5 * iy, 0);
                if ((p - centre).norm() > radius + 0.2) { points.push_back(p); }
            }
        }
        check(points.size() > 200, "angle-weighted corners, square with a hole: points inside");
        const std::vector<std::vector<SimpleDomain::HWidth>> width_sets = {
            {}, {{0.4, 0.6}, {1.0, 1.0}, {0.9, 0.95}, {1.0, 0.3}}};
        for (const Distance distance : {Distance::Euclidean, Distance::Algebraic, Distance::Radial}) {
            for (const Line kind : {Line::Segment, Line::Smooth}) {
                for (std::size_t set = 0; set < width_sets.size(); ++set) {
                    for (const double fade : {0.0, 0.2}) {
                        if (set == 0 && fade > 0) { continue; }
                        const std::vector<SimpleDomain::HWidth>& widths = width_sets[set];
                        const std::string with = "angle-weighted corners (distance " + std::to_string(int(distance)) + ", lines " +
                                                 std::to_string(int(kind)) + ", widths " + std::to_string(set) + ", fade " + std::to_string(fade) + ")";
                        SimpleDomain::ParameterOptions plain = optionsOf(distance, kind, false), angled = optionsOf(distance, kind, true);
                        plain.cut_fade = angled.cut_fade = fade;
                        bool fine = true, in_range = true, sound = true, same_s = true, cuts = true;
                        double changed = 0, least = 1, most = 0;
                        for (const Vec3& p : points) {
                            Params s0, h0, s1, h1;
                            SimpleDomain::ParameterDetails details;
                            const bool ok = shape.computeParameters(p, widths, hole_sides, plain, s0, h0) &&
                                            shape.computeParameters(p, widths, hole_sides, angled, s1, h1, nullptr, &details);
                            fine = fine && ok;
                            if (!ok) { continue; }
                            same_s = same_s && s0 == s1;
                            for (std::size_t loop = 0; loop < 2; ++loop) {
                                for (std::size_t i = 0; i < h1[loop].size(); ++i) {
                                    in_range = in_range && h1[loop][i] >= 0 && h1[loop][i] <= 1;
                                    changed = std::max(changed, std::abs(h1[loop][i] - h0[loop][i]));
                                }
                            }
                            for (std::size_t i = 0; i < n; ++i) {
                                const auto& view = details.views[0][i];
                                double sum = 0;
                                for (std::size_t k = 0; k < view.size(); ++k) {
                                    sum += view[k].weight;
                                    least = std::min(least, view[k].corner);
                                    most = std::max(most, view[k].corner);
                                    // (Between two pieces of one side there is no corner.)
                                    const auto& before = view[(k + view.size() - 1) % view.size()];
                                    if (view[k].loop == 0 && before.loop == 0 && before.side == view[k].side) { cuts = cuts && view[k].corner == 1.0; }
                                    if (view[k].loop > 0) { cuts = cuts && view[k].corner == 1.0; }
                                }
                                sound = sound && std::abs(sum - 1) < 1e-12 && std::abs(h1[0][i] - (1 - (view[0].weight + view[1].weight))) < 1e-12;
                            }
                            const auto& hole_view = details.views[1][0];
                            sound = sound && std::abs(h1[1][0] - std::sqrt(1 - hole_view[n].weight)) < 1e-12;
                        }
                        check(fine, with + ": parameters at every point");
                        check(same_s, with + ": s is not affected");
                        check(in_range, with + ": h is in [0, 1]");
                        check(sound, with + ": the weights of a view add up to 1 and give h");
                        check(cuts, with + ": the factor is 1 at a cut and for a hole");
                        check(least >= 0 && most <= 1 && least < 0.95, with + ": the factors are in [0, 1] and below 1 somewhere (" +
                                                                          std::to_string(least) + " to " + std::to_string(most) + ")");
                        check(changed > 1e-3, with + ": the option changes h");

                        // On the boundary h is what it is without the option, exactly; and h is continuous up to it.
                        bool boundary = true;
                        double jump = 0;
                        for (std::size_t side = 0; side < n; ++side) {
                            for (const double u : {0.0, 0.125, 0.5, 0.8, 1.0}) {
                                const SimpleDomain::On on{0, side, u};
                                const Vec3 p = shape.sides[side].eval(u);
                                Params s0, h0, s1, h1;
                                const bool ok = shape.computeParameters(p, widths, hole_sides, plain, s0, h0, &on) &&
                                                shape.computeParameters(p, widths, hole_sides, angled, s1, h1, &on);
                                boundary = boundary && ok && h0 == h1 && s0 == s1;
                                if (!ok || u == 0.0 || u == 1.0) { continue; }
                                const Vec3 inner = p + (Vec3(5, 4, 0) - p).normalized() * 1e-7;
                                Params s2, h2;
                                if (!shape.computeParameters(inner, widths, hole_sides, angled, s2, h2)) { boundary = false; continue; }
                                for (std::size_t loop = 0; loop < 2; ++loop) {
                                    for (std::size_t i = 0; i < h1[loop].size(); ++i) { jump = std::max(jump, std::abs(h2[loop][i] - h1[loop][i])); }
                                }
                            }
                        }
                        for (const double t : {0.0, 0.3, 0.77}) {
                            SimpleDomain::On on;
                            on.loop = 1;
                            const Vec3 p = shape.holes[0].eval(t);
                            Params s0, h0, s1, h1;
                            const bool ok = shape.computeParameters(p, widths, hole_sides, plain, s0, h0, &on) &&
                                            shape.computeParameters(p, widths, hole_sides, angled, s1, h1, &on);
                            boundary = boundary && ok && h0 == h1 && s0 == s1;
                        }
                        check(boundary, with + ": h on the boundary is what it is without the option");

                        // At the corners of the perimeter h keeps its gradient: towards a corner it
                        // differs from h without the option by the second order of the distance from
                        // the corner (the factors of the corner's sides are 1 there to the second
                        // order, and the weights of the other corners are of the second order).
                        // Rays into the domain, between the tangents of the two sides at the corner.
                        double near = 0, nearer = 0;
                        for (std::size_t side = 0; side < n; ++side) {
                            const Vec3 corner = shape.sides[side].eval(0.0);
                            const Vec3 along = (shape.sides[side].eval(1e-4) - corner).normalized();
                            const Vec3 back = (shape.sides[(side + n - 1) % n].eval(1 - 1e-4) - corner).normalized();
                            for (const double part : {0.2, 0.35, 0.5, 0.65, 0.8}) {
                                const Vec3 ray = (along * (1 - part) + back * part).normalized();
                                for (const double r : {1e-2, 1e-3}) {
                                    Params s0, h0, s1, h1;
                                    const Vec3 p = corner + ray * r;
                                    if (!shape.computeParameters(p, widths, hole_sides, plain, s0, h0) ||
                                        !shape.computeParameters(p, widths, hole_sides, angled, s1, h1)) {
                                        boundary = false;
                                        continue;
                                    }
                                    for (std::size_t loop = 0; loop < 2; ++loop) {
                                        for (std::size_t i = 0; i < h1[loop].size(); ++i) {
                                            double& worst = r > 5e-3 ? near : nearer;
                                            worst = std::max(worst, std::abs(h1[loop][i] - h0[loop][i]) / r);
                                        }
                                    }
                                }
                            }
                        }
                        check(boundary, with + ": parameters next to the corners");
                        check(near < 5e-3 && nearer < 0.2 * near + 1e-9, with + ": h has its gradient at the corners (off by " +
                                                                              std::to_string(near) + " and " + std::to_string(nearer) + " of the distance)");
                        check(jump < 1e-5, with + ": h is continuous up to the boundary (jump " + std::to_string(jump) + ")");

                        // No jump inside: along a line through the domain, in steps of a thousandth.
                        double step = 0;
                        std::vector<double> last;
                        for (int k = 0; k <= 9000; ++k) {
                            const Vec3 p(0.5 + 0.001 * k, 3.7, 0);
                            Params s1, h1;
                            if (!shape.computeParameters(p, widths, hole_sides, angled, s1, h1)) { fine = false; break; }
                            std::vector<double> now = h1[0];
                            now.push_back(h1[1][0]);
                            for (std::size_t i = 0; i < last.size(); ++i) { step = std::max(step, std::abs(now[i] - last[i])); }
                            last = now;
                        }
                        check(fine && step < 2e-3, with + ": h does not jump along a line (largest step " + std::to_string(step) + ")");
                    }
                }
            }
        }

        // The perimeter run the other way: the same h, side for side.
        std::vector<Loop> turned = {reversed(loops[0]), loops[1]};
        SimpleDomain mirror;
        check(mirror.fit(turned) && mirror.sides.size() == 4, "angle-weighted corners, perimeter reversed: fitted");
        double off = 0;
        for (const Vec3& p : points) {
            Params s0, h0, s1, h1;
            const SimpleDomain::ParameterOptions angled = optionsOf(Distance::Radial, Line::Smooth, true);
            if (!shape.computeParameters(p, none, hole_sides, angled, s0, h0) || !mirror.computeParameters(p, none, hole_sides, angled, s1, h1)) {
                check(false, "angle-weighted corners, perimeter reversed: parameters");
                continue;
            }
            for (std::size_t i = 0; i < n; ++i) { off = std::max(off, std::abs(h1[0][i] - h0[0][n - 1 - i])); }
            off = std::max(off, std::abs(h1[1][0] - h0[1][0]));
        }
        check(off < 1e-8, "angle-weighted corners, perimeter reversed: the same h (off by " + std::to_string(off) + ")");
    }

    // Through SurfGBS: the option reaches the parameters of the vertices, the patch still
    // interpolates its boundary, and the parameters of the boundary vertices are unchanged.
    for (const char* example : {"DoubleVB.gbs", "Pocket.cgb", "VShape_hole.mgbs", "threeloops.mlp"}) {
        const std::string name = std::string(example) + " (angle-weighted corners)";
        std::array<SurfGBS, 2> surf;
        bool ok = true;
        for (std::size_t k = 0; k < 2 && ok; ++k) {
            SurfGBS::InputParams params = formerParams();
            params.implicit_parameters = true;
            params.implicit_angle_weighted_corners = k == 1;
            ok = read(surf[k], example, params) && surf[k].compute_domain_boundary() && surf[k].compute_domain_mesh() &&
                 surf[k].compute_local_parameters() && surf[k].compute_blend_functions() &&
                 surf[k].evaluate_mesh(surf[k].meshSurface, true, SurfGBS::GBS) && surf[k].implicit_parameters_applied;
        }
        check(ok, name + ": the patch is evaluated");
        if (!ok) { continue; }
        check(!surf[0].implicit_parameter_options().angle_weighted_corners && surf[1].implicit_parameter_options().angle_weighted_corners,
              name + ": the options have it");
        check(surf[0].s_coords == surf[1].s_coords, name + ": s is not affected");
        std::vector<char> on_boundary(surf[1].meshDomain.n_vertices(), 0);
        for (const auto& loop : surf[1].domain_boundary_vertices) {
            for (const auto& side : loop) {
                for (const auto& vertex : side) { on_boundary[std::size_t(vertex.idx())] = 1; }
            }
        }
        bool same = true, in_range = true;
        double changed = 0;
        for (std::size_t v = 0; v < surf[1].h_coords.size(); ++v) {
            if (on_boundary[v]) { same = same && surf[0].h_coords[v] == surf[1].h_coords[v]; }
            for (std::size_t loop = 0; loop < surf[1].h_coords[v].size(); ++loop) {
                for (std::size_t i = 0; i < surf[1].h_coords[v][loop].size(); ++i) {
                    const double h = surf[1].h_coords[v][loop][i];
                    in_range = in_range && h >= 0 && h <= 1;
                    changed = std::max(changed, std::abs(h - surf[0].h_coords[v][loop][i]));
                }
            }
        }
        check(same, name + ": h of the boundary vertices is unchanged");
        check(in_range, name + ": h is in [0, 1]");
        // (threeloops: a rectangle with holes -- right angles, every point beside all four sides.)
        if (std::string(example) == "threeloops.mlp") {
            check(changed < 1e-9, name + ": nothing changes in a rectangle (" + std::to_string(changed) + ")");
        } else {
            check(changed > 1e-3, name + ": h of inner vertices changes (" + std::to_string(changed) + ")");
        }
        checkNear(boundaryError(surf[1]), boundaryError(surf[0]), 1e-9, name + ": the boundary is interpolated as without");
    }
}


double offPolyline(const Vec3& p, const std::vector<Vec3>& points) {
    double best = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i + 1 < points.size(); ++i) {
        const Vec3 ab = points[i + 1] - points[i];
        const double t = ab.squaredNorm() > 0 ? std::min(1.0, std::max(0.0, (p - points[i]).dot(ab) / ab.squaredNorm())) : 0.0;
        best = std::min(best, (p - (points[i] + t * ab)).norm());
    }
    return best;
}

void testImplicitExamples() {
    struct Example {
        const char* name;
        bool implicit;  // false: the harmonic parameters are used instead
    };
    // (The holes of threeloops are four ribbons each that join smoothly:
    // merged into one closed ribbon, they have no corners.)
    const Example examples[] = {
        {"DoubleVB.gbs", true}, {"H1_CBP_MLP71.mgbs", true}, {"Palack_V3.mgbs", true}, {"Pocket.cgb", true},
        {"Pocket6.gbp", true},  {"VShape.ngbs", true},       {"VShape_hole.mgbs", true}, {"patch-1.mgbs", true},
        {"pd-pocket.mgbs", true}, {"threeloops.mlp", true},
    };
    for (const Example& example : examples) {
        for (const Distance distance : {Distance::Euclidean, Distance::Algebraic, Distance::Radial}) {
            // Pullback 0 and 1 with the blended s; then, with pullback 1, the
            // foot parameter as s (pass 2), the confocal one (pass 3), and
            // (pass 4) the confocal one by arc length with a blend power of
            // 2, the parabolas fitted by distance and sampled by arc length.
            // Pass 5: pullback 1 and the blended s with the reversed parabolas straightened.
            for (int pass = 0; pass < 6; ++pass) {
                if (pass == 5 && distance == Distance::Euclidean) { continue; }   // (which has no such option)
                const double pullback = pass == 0 ? 0.0 : 1.0;
                const bool foot = pass >= 2 && pass <= 4;  // a parameter along the side is mixed into s
                const bool by_arc = pass == 4;
                const std::string name = std::string(example.name) + " (distance " + std::to_string(int(distance)) +
                                         ", pullback " + std::to_string(int(pullback)) +
                                         (pass == 2 ? ", foot s)" : pass == 3 ? ", confocal s)" : pass == 4 ? ", confocal s by arc length, fitted by distance)" : pass == 5 ? ", reversed parabolas straightened)" : ")");
                SurfGBS::InputParams params = formerParams();
                // (Half as fine as the default: a quarter of the vertices, with the same things to check.)
                params.target_length = 6.0;
                params.implicit_parameters = true;
                params.implicit_distance = distance;
                params.implicit_pullback = pullback;
                if (pass == 5) {
                    // (Continued either way: one with each of the two distances.)
                    params.implicit_reversed_distance = SimpleDomain::ReversedDistance::Straightened;
                    if (distance == Distance::Algebraic) { params.implicit_reversed_continuation = SimpleDomain::ReversedContinuation::Faded; }
                }
                if (foot) {
                    params.implicit_side_parameter = pass == 2 ? SimpleDomain::SideParameter::Foot : SimpleDomain::SideParameter::Confocal;
                }
                if (by_arc) {
                    params.implicit_arc_length = true;
                    params.implicit_blend_power = 2.0;
                    params.simple_domain_fit = SimpleDomain::Options::Fit::Distance;
                    params.simple_domain_arc_samples = true;
                }
                SurfGBS surf;
                check(read(surf, example.name, params), name + ": read");
                const bool ok = surf.compute_domain_boundary() && surf.compute_domain_mesh() &&
                                surf.compute_local_parameters() && surf.compute_blend_functions() &&
                                surf.evaluate_mesh(surf.meshSurface, true, SurfGBS::GBS);
                check(ok, name + ": the patch is evaluated");
                check(surf.implicit_parameters_applied == example.implicit,
                      name + ": implicit or not as expected (" + surf.implicit_parameters_problem + ")");
                check(surf.implicit_parameters_problem.empty() == example.implicit, name + ": a reason exactly when not");
                if (!ok || !example.implicit) { continue; }
                check(surf.simple_domain_applied, name + ": the domain is simplified without being asked");

                // Every parameter is finite and in [0, 1]; a boundary vertex has
                // h = 0 for its own side, exactly.
                const std::size_t vertices = surf.meshDomain.n_vertices();
                bool sound = surf.s_coords.size() == vertices && surf.h_coords.size() == vertices;
                for (std::size_t v = 0; sound && v < vertices; ++v) {
                    sound = surf.s_coords[v].size() == surf.num_loops && surf.h_coords[v].size() == surf.num_loops;
                    for (std::size_t loop = 0; sound && loop < surf.num_loops; ++loop) {
                        sound = surf.s_coords[v][loop].size() == surf.num_sides[loop] &&
                                surf.h_coords[v][loop].size() == surf.num_sides[loop];
                        for (std::size_t side = 0; sound && side < surf.num_sides[loop]; ++side) {
                            const double s = surf.s_coords[v][loop][side], h = surf.h_coords[v][loop][side];
                            sound = s >= 0 && s <= 1 && h >= 0 && h <= 1;
                        }
                    }
                }
                check(sound, name + ": all parameters are in [0, 1]");
                // What they are formed from: the parameters follow from the
                // distances and weights given for inspection.
                {
                    std::vector<SimpleDomain::ParameterDetails> details;
                    std::string why;
                    const bool given = surf.implicit_parameter_details(details, &why) && details.size() == vertices;
                    check(given, name + ": details of the parameters (" + why + ")");
                    // The same at points given, in the domain and out of it.
                    {
                        std::vector<Vec3> at;
                        Vec3 low(1e300, 1e300, 0), high(-1e300, -1e300, 0);
                        for (auto vh : surf.meshDomain.vertices()) {
                            const auto& q = surf.meshDomain.point(vh);
                            at.emplace_back(q[0], q[1], 0.0);
                            low = low.cwiseMin(at.back());
                            high = high.cwiseMax(at.back());
                        }
                        const std::size_t inside = at.size();
                        // (Around the bounding box, a third of its size away.)
                        const Vec3 size = high - low;
                        for (int k = 0; k < 12; ++k) {
                            const double angle = 2 * M_PI * (k + 0.5) / 12;
                            at.push_back(Vec3((low + high) / 2 + 1.2 * Vec3(size[0] * std::cos(angle), size[1] * std::sin(angle), 0)));
                        }
                        std::vector<SimpleDomain::ParameterDetails> there;
                        std::string why_not;
                        const bool got = surf.implicit_parameter_details_at(at, there, &why_not) && there.size() == at.size();
                        check(got, name + ": details at given points (" + why_not + ")");
                        bool same = got && given, beyond = got;
                        std::size_t compared = 0;
                        for (std::size_t v = 0; same && v < inside; ++v) {
                            // (A vertex of the boundary has its distance from its own curve set to zero.)
                            bool interior = true;
                            for (const double d : details[v].distance) { interior = interior && d > 0; }
                            if (!interior) { continue; }
                            ++compared;
                            same = there[v].distance == details[v].distance && there[v].views.size() == details[v].views.size();
                            for (std::size_t loop = 0; same && loop < details[v].views.size(); ++loop) {
                                same = there[v].views[loop].size() == details[v].views[loop].size();
                                for (std::size_t i = 0; same && i < details[v].views[loop].size(); ++i) {
                                    same = there[v].views[loop][i].size() == details[v].views[loop][i].size();
                                    for (std::size_t c = 0; same && c < details[v].views[loop][i].size(); ++c) {
                                        same = there[v].views[loop][i][c].distance == details[v].views[loop][i][c].distance &&
                                               there[v].views[loop][i][c].weight == details[v].views[loop][i][c].weight;
                                    }
                                }
                            }
                        }
                        check(same && compared > 0, name + ": at the interior vertices they are those of the vertices");
                        for (std::size_t v = inside; beyond && v < at.size(); ++v) {
                            beyond = there[v].distance.size() == surf.num_sides[0] + surf.num_loops - 1;
                            // (The Euclidean distance and that from a line or a circle are there everywhere.)
                            for (std::size_t j = 0; beyond && j < there[v].distance.size(); ++j) {
                                const bool always = j >= surf.num_sides[0] || !surf.simple_domain_shape.sides[j].parabola;
                                beyond = !always || (std::isfinite(there[v].distance[j]) && there[v].distance[j] > 0);
                            }
                        }
                        check(beyond, name + ": out of the domain the distances are given too");
                    }
                    const std::size_t n = surf.num_sides[0], holes = surf.num_loops - 1;
                    bool shaped = given, follows = given, finite = given, cut = false;
                    double worst = 0.0;
                    for (std::size_t v = 0; given && sound && shaped && v < vertices; ++v) {
                        const auto& detail = details[v];
                        shaped = detail.distance.size() == n + holes && detail.views.size() == holes + 1 &&
                                 detail.views[0].size() == n;
                        for (std::size_t i = 0; shaped && i < n; ++i) {
                            const auto& view = detail.views[0][i];
                            shaped = view.size() >= n + holes && view[0].loop == 0 && view[0].side == i &&
                                     view[0].distance == detail.distance[i];
                            if (!shaped) { break; }
                            cut = cut || view.size() > n + holes;
                            double sum = 0.0;
                            for (const auto& entry : view) {
                                sum += entry.weight;
                                finite = finite && std::isfinite(entry.distance) && std::isfinite(entry.weight) &&
                                         entry.distance >= 0 && entry.weight >= 0;
                            }
                            worst = std::max(worst, std::abs(sum - 1.0));
                            worst = std::max(worst, std::abs(1 - (view[0].weight + view[1].weight) - surf.h_coords[v][0][i]));
                            const double before = detail.distance[(i + n - 1) % n], after = detail.distance[(i + 1) % n];
                            shaped = shaped && detail.foot.size() == (foot ? n : 0) && detail.foot_weight.size() == detail.foot.size();
                            if (shaped && before + after > 0) {
                                double expected = before / (before + after);
                                if (foot) {
                                    const double weight = detail.foot_weight[i];
                                    finite = finite && weight >= 0 && weight <= 1 && detail.foot[i] >= 0 && detail.foot[i] <= 1;
                                    expected = (1 - weight) * expected + weight * detail.foot[i];
                                }
                                worst = std::max(worst, std::abs(expected - surf.s_coords[v][0][i]));
                            }
                        }
                        for (std::size_t k = 1; shaped && k <= holes; ++k) {
                            shaped = detail.views[k].size() == 1 && detail.views[k][0].size() == n + holes &&
                                     detail.views[k][0][n + k - 1].loop == k;
                            if (!shaped) { break; }
                            const auto& entry = detail.views[k][0][n + k - 1];
                            follows = follows && entry.distance == detail.distance[n + k - 1];
                            worst = std::max(worst, std::abs(std::sqrt(1 - entry.weight) - surf.h_coords[v][k][0]));
                        }
                    }
                    check(shaped, name + ": the details have the sides and holes of the domain");
                    check(finite, name + ": the distances and weights are finite and not negative");
                    check(follows && worst < 1e-9, name + ": s and h follow from the distances and weights (" +
                                                       std::to_string(worst) + ")");
                    bool narrowed = false;
                    for (const auto& width : surf.h_widths[0]) { narrowed = narrowed || width[0] < 1 || width[1] < 1; }
                    check(cut == (surf.use_h_widths && narrowed), name + ": neighbours are cut exactly where an h-width is below 1");
                }
                bool zero = true, at_samples = true, at_places = true;
                double off = 0.0, size = 0.0;
                // The boundary curves, finely sampled.
                std::vector<std::vector<std::vector<Vec3> > > curves(surf.num_loops);
                for (std::size_t loop = 0; loop < surf.num_loops; ++loop) {
                    for (std::size_t side = 0; side < surf.num_sides[loop]; ++side) {
                        curves[loop].emplace_back();
                        for (int k = 0; k <= 2000; ++k) {
                            const auto q = surf.ribbons[loop][side].eval(double(k) / 2000.0, 0.0);
                            curves[loop][side].push_back(Vec3(q[0], q[1], q[2]));
                        }
                    }
                }
                for (std::size_t loop = 0; sound && loop < surf.num_loops; ++loop) {
                    for (std::size_t side = 0; side < surf.num_sides[loop]; ++side) {
                        const auto& on_side = surf.domain_boundary_vertices[loop][side];
                        for (std::size_t i = 0; i < on_side.size(); ++i) {
                            const std::size_t v = on_side[i].idx();
                            zero = zero && surf.h_coords[v][loop][side] == 0.0;
                            const auto q = surf.meshSurface.point(on_side[i]);
                            const Vec3 p(q[0], q[1], q[2]);
                            // The surface is on the boundary curve there.
                            off = std::max(off, offPolyline(p, curves[loop][side]));
                            size = std::max(size, (surf.boundary_points[loop][side][i] - surf.boundary_points[0][0][0]).norm());
                            // With the foot parameter, a sample of the perimeter has
                            // the parameter of its place on the side.
                            // (By arc length: the fraction of the side's length up to
                            // it; the samples of a parabola are then at equal
                            // fractions, up to the rounding of the inversion.)
                            // (Not on a reversed parabola, which keeps the blended s.)
                            if (foot && loop == 0 && !surf.simple_domain_shape.sides[side].reversed(surf.simple_domain_shape.perimeter_inward)) {
                                const double u = double(i) / double(on_side.size() - 1);
                                if (!by_arc) {
                                    at_places = at_places && surf.s_coords[v][0][side] == u;
                                } else {
                                    const auto& shape = surf.simple_domain_shape;
                                    const double place = shape.sides[side].arcFraction(shape.sampleParameter(side, i, on_side.size() - 1));
                                    at_places = at_places && surf.s_coords[v][0][side] == place && std::abs(place - u) <= 1e-12;
                                }
                            }
                            // On a hole, at the very sample.
                            if (loop > 0 && i + 1 < on_side.size()) {
                                at_samples = at_samples && surf.s_coords[v][loop][side] ==
                                    (double(side) + surf.domain_boundary_params[loop][side][i]) / double(surf.num_sides[loop]);
                            }
                        }
                    }
                }
                check(zero, name + ": h is exactly 0 along the boundary");
                check(at_samples, name + ": s of a hole is the loop's parameter at its samples");
                check(at_places, name + ": with a parameter along the side, s of a side is that at its samples");
                if (by_arc) {
                    check(surf.simple_domain_shape.arc_length_samples, name + ": the samples are by arc length");
                }
                check(off <= 1e-4 * size, name + ": the patch is on the boundary curves (off by " + std::to_string(off) + ")");
                bool finite = true;
                for (auto v : surf.meshSurface.vertices()) {
                    const auto q = surf.meshSurface.point(v);
                    finite = finite && std::isfinite(q[0]) && std::isfinite(q[1]) && std::isfinite(q[2]);
                }
                check(finite, name + ": the patch is finite");
            }
        }
    }
    // Without the option nothing changes: the harmonic parameters.
    SurfGBS::InputParams params = formerParams();
    SurfGBS surf;
    check(read(surf, "DoubleVB.gbs", params), "DoubleVB.gbs: read");
    surf.compute_domain_boundary();
    surf.compute_domain_mesh();
    surf.compute_local_parameters();
    check(!surf.implicit_parameters_applied && !surf.simple_domain_applied, "harmonic parameters on the developed domain by default");
    std::string why;
    check(!surf.compute_implicit_parameters(&why) && !why.empty(), "no implicit parameters on a domain that is not simplified");
}

} // namespace

// ParameterOptions::line_distance: the distance from a straight side, from
// the segment or the smooth one (the distance from the line blended into
// the distance from the end beyond the end).
void testLineDistance() {
    using Line = SimpleDomain::LineDistance;
    const double pi = 3.14159265358979323846;
    check(SimpleDomain::ParameterOptions().line_distance == Line::Smooth &&
              SurfGBS::InputParams().implicit_line_distance == Line::Smooth,
          "line distance: the smooth one by default");
    // The quadrilateral of testFootParameter: obtuse corners at c and d.
    const Vec3 corners[4] = {Vec3(0, 0, 0), Vec3(10, 0, 0), Vec3(8, 6, 0), Vec3(1, 6, 0)};
    const std::vector<Loop> loops = {{line(corners[0], corners[1], 16), line(corners[1], corners[2], 16),
                                      line(corners[2], corners[3], 16), line(corners[3], corners[0], 16)}};
    SimpleDomain shape;
    check(shape.fit(loops), "line distance: fitted");
    if (shape.sides.size() != 4) { return; }
    const std::vector<SimpleDomain::HWidth> none;
    SimpleDomain::ParameterOptions smooth = formerOptions(), segment = formerOptions();
    segment.line_distance = Line::Segment;
    const auto distances = [&](const Vec3& p, const SimpleDomain::ParameterOptions& options) {
        Params s, h;
        SimpleDomain::ParameterDetails details;
        if (!shape.computeParameters(p, none, {}, options, s, h, nullptr, &details) || details.distance.size() != 4) {
            check(false, "line distance: parameters inside");
            return std::vector<double>(4, 0.0);
        }
        return details.distance;
    };
    // The two distances by their definitions.
    const auto expected = [&](const Vec3& p, std::size_t i, bool smooth_one) {
        const Vec3 a = corners[i], b = corners[(i + 1) % 4];
        const Vec3 t = (b - a).normalized();
        const double along = t.dot(p - a), length = (b - a).norm();
        const double across = ((p - a) - t * along).norm();
        if (along >= 0 && along <= length) { return across; }
        const double r = along < 0 ? (p - a).norm() : (p - b).norm();
        if (!smooth_one) { return r; }
        const double phi = std::acos(std::min(1.0, across / r)), u = phi / (pi / 2);
        const double w = ((6 * u - 15) * u + 10) * u * u * u;
        return r * (across / r * (1 - w) + w);
    };
    double worst_smooth = 0.0, worst_segment = 0.0, largest = 0.0;
    bool between = true, changes = false;
    std::size_t beyond = 0;
    for (int ix = 1; ix < 40; ++ix) {
        for (int iy = 1; iy < 24; ++iy) {
            const Vec3 p(0.25 * ix, 0.25 * iy, 0);
            if (p[0] <= p[1] / 6 + 0.02 || p[0] >= 10 - p[1] / 3 - 0.02) { continue; } // inside
            const std::vector<double> ds = distances(p, smooth), de = distances(p, segment);
            Params s1, h1, s2, h2;
            shape.computeParameters(p, none, {}, smooth, s1, h1);
            shape.computeParameters(p, none, {}, segment, s2, h2);
            bool differs = false, same = true;
            for (std::size_t i = 0; i < 4; ++i) {
                worst_smooth = std::max(worst_smooth, std::abs(ds[i] - expected(p, i, true)));
                worst_segment = std::max(worst_segment, std::abs(de[i] - expected(p, i, false)));
                between = between && ds[i] <= de[i] + 1e-14 && ds[i] > 0;
                largest = std::max(largest, de[i] - ds[i]);
                differs = differs || de[i] - ds[i] > 1e-9;
                same = same && de[i] == ds[i];
            }
            beyond += differs ? 1 : 0;
            // The parameters are others where a distance is, and only there.
            const bool others = s1 != s2 || h1 != h2;
            changes = changes || (differs && !others) || (same && others);
        }
    }
    check(worst_segment <= 1e-13, "line distance: Segment is the Euclidean distance from the segment");
    check(worst_smooth <= 1e-12, "line distance: Smooth is the distance from the line blended into that from the end (off by " +
                                     std::to_string(worst_smooth) + ")");
    check(between, "line distance: the smooth one is positive and no larger than that from the segment");
    check(beyond > 20 && largest > 0.1, "line distance: (the case) points beyond an end of a side, where the two differ");
    check(!changes, "line distance: s and h differ where a distance does, and only there");

    // Across the perpendicular through the end c of side 2 (the line x = 8),
    // at 3 from the end: the second derivative of the distance from side 2
    // along x, by one-sided differences. Beside the side it is 0; beyond it
    // 1 / 3 for the distance from the segment, and still 0 for the smooth one.
    const double step = 1e-3;
    const auto second = [&](const SimpleDomain::ParameterOptions& options, double direction) {
        const double f0 = distances(Vec3(8 + direction * step, 3, 0), options)[2];
        const double f1 = distances(Vec3(8 + direction * 2 * step, 3, 0), options)[2];
        const double f2 = distances(Vec3(8 + direction * 3 * step, 3, 0), options)[2];
        return (f0 - 2 * f1 + f2) / (step * step);
    };
    const double smooth_jump = std::abs(second(smooth, 1.0) - second(smooth, -1.0));
    const double segment_jump = std::abs(second(segment, 1.0) - second(segment, -1.0));
    check(std::abs(segment_jump - 1.0 / 3.0) < 1e-3,
          "line distance: the second derivative of the distance from the segment jumps by 1 / r across the perpendicular (" +
              std::to_string(segment_jump) + ")");
    check(smooth_jump < 1e-5, "line distance: that of the smooth one does not (" + std::to_string(smooth_jump) + ")");
    // The first derivative, of both: continuous.
    const auto first = [&](const SimpleDomain::ParameterOptions& options, double direction) {
        return (distances(Vec3(8 + direction * 2 * step, 3, 0), options)[2] - distances(Vec3(8 + direction * step, 3, 0), options)[2]) /
               (direction * step);
    };
    check(std::abs(first(smooth, 1.0) - first(smooth, -1.0)) < 1e-6 && std::abs(first(segment, 1.0) - first(segment, -1.0)) < 2e-3,
          "line distance: the first derivative of both is continuous there");
}

// The smoothness orders of the blends: ParameterOptions::line_blend_order,
// parabola_blend_order, cut_fade_order, and the step they choose.
void testBlendOrders() {
    using libcdgbs::smoothStep;
    const double pi = 3.14159265358979323846;
    // The defaults: the steps that were fixed before.
    {
        const SimpleDomain::ParameterOptions o;
        const SurfGBS::InputParams p;
        check(o.line_blend_order == 2 && o.parabola_blend_order == 2 && o.cut_fade_order == 1 && p.implicit_line_blend_order == 2 &&
                  p.implicit_parabola_blend_order == 2 && p.implicit_cut_fade_order == 1,
              "blend orders: 2 for the ends of lines and parabolas, 1 for the cut fade, by default");
    }
    // The step: 0 and 1 at the ends, symmetric, increasing; of the order asked for.
    const double leading[] = {3, 10, 35, 126, 462, 1716}; // C(2k + 1, k): S_k(t) = this * t^(k+1) + ...
    for (int k = 1; k <= 6; ++k) {
        const std::string name = "step of order " + std::to_string(k);
        check(smoothStep<double>(0.0, k) == 0.0 && std::abs(smoothStep<double>(1.0, k) - 1.0) <= 1e-12 &&
                  std::abs(smoothStep<double>(0.5, k) - 0.5) <= 1e-13,
              name + ": 0, 1/2 and 1 at 0, 1/2 and 1");
        bool symmetric = true, increasing = true;
        double slope = 0.0;
        for (int i = 0; i < 1000; ++i) {
            const double t = i / 1000.0, next = (i + 1) / 1000.0;
            symmetric = symmetric && std::abs(smoothStep<double>(t, k) + smoothStep<double>(1 - t, k) - 1.0) <= 1e-12;
            // (Strictly, but for the ends, where a high order is flat to the last digit.)
            increasing = increasing && smoothStep<double>(next, k) >= smoothStep<double>(t, k) &&
                         (t < 0.1 || t > 0.9 || smoothStep<double>(next, k) > smoothStep<double>(t, k));
            slope = std::max(slope, (smoothStep<double>(next, k) - smoothStep<double>(t, k)) * 1000.0);
        }
        check(symmetric && increasing, name + ": S(t) + S(1 - t) = 1, increasing");
        // k vanishing derivatives at 0 (and by the symmetry at 1): S(t) / t^(k+1) -> C(2k + 1, k).
        const double e = 1e-3;
        check(std::abs(smoothStep<double>(e, k) / std::pow(e, k + 1) - leading[k - 1]) <= 0.02 * leading[k - 1],
              name + ": begins with t^(k+1)");
        const double slopes[] = {1.5, 1.875, 2.1875, 2.4609375, 2.70703125, 2.9326171875};
        check(std::abs(slope - slopes[k - 1]) <= 1e-3, name + ": its largest slope (" + std::to_string(slope) + ")");
    }
    {
        bool as_written = true;
        for (int i = 0; i <= 100; ++i) {
            const double t = i / 100.0;
            as_written = as_written && smoothStep<double>(t, 1) == t * t * (3 - 2 * t) &&
                         smoothStep<double>(t, 2) == 6 * std::pow(t, 5) - 15 * std::pow(t, 4) + 10 * std::pow(t, 3);
        }
        check(as_written, "steps of order 1 and 2: the cubic and the quintic as they were written");
        check(smoothStep<double>(0.3, 0) == smoothStep<double>(0.3, 1) && smoothStep<double>(0.3, -5) == smoothStep<double>(0.3, 1) &&
                  smoothStep<double>(0.3, 7) == smoothStep<double>(0.3, 6) && smoothStep<double>(0.3, 100) == smoothStep<double>(0.3, 6),
              "an order outside 1 ... 6 counts as the nearer of the two");
    }

    // The quadrilateral of testFootParameter, and the same with side 2 a parabola.
    const Vec3 corners[4] = {Vec3(0, 0, 0), Vec3(10, 0, 0), Vec3(8, 6, 0), Vec3(1, 6, 0)};
    const std::vector<SimpleDomain::HWidth> none;
    std::vector<Vec3> points;
    for (int ix = 1; ix < 40; ++ix) {
        for (int iy = 1; iy < 13; ++iy) {
            const Vec3 p(0.25 * ix, 0.25 * iy, 0);
            if (p[0] <= p[1] / 6 + 0.02 || p[0] >= 10 - p[1] / 3 - 0.02) { continue; }
            points.push_back(p);
        }
    }
    for (const bool curved : {false, true}) {
        const std::string name = curved ? "blend orders, parabola" : "blend orders, lines";
        const std::vector<Loop> loops = {{line(corners[0], corners[1], 16), line(corners[1], corners[2], 16),
                                          curved ? bezier(corners[2], Vec3(4.5, 3.5, 0), corners[3], 16)
                                                 : line(corners[2], corners[3], 16),
                                          line(corners[3], corners[0], 16)}};
        SimpleDomain shape;
        check(shape.fit(loops), name + ": fitted");
        if (shape.sides.size() != 4 || shape.sides[2].parabola != curved) {
            check(false, name + ": the sides");
            continue;
        }
        const auto distances = [&](const Vec3& p, const SimpleDomain::ParameterOptions& options) {
            Params s, h;
            SimpleDomain::ParameterDetails details;
            if (!shape.computeParameters(p, none, {}, options, s, h, nullptr, &details) || details.distance.size() != 4) {
                check(false, name + ": parameters inside");
                return std::vector<double>(4, 0.0);
            }
            return details.distance;
        };
        for (const Distance distance : {Distance::Algebraic, Distance::Radial}) {
            const std::string with = name + " (distance " + std::to_string(int(distance)) + ")";
            SimpleDomain::ParameterOptions base = formerOptions();
            base.distance = distance;
            // The line order: the distance from a straight side is the formula with that step, and
            // nothing else changes; the parabola order: only the distance from the parabola changes.
            double worst = 0.0;
            bool lines_only = true, parabola_only = true, line_differs = false, parabola_differs = false, finite = true;
            for (int k = 1; k <= 6; ++k) {
                SimpleDomain::ParameterOptions lines = base, parabolas = base;
                lines.line_blend_order = k;
                parabolas.parabola_blend_order = k;
                for (const Vec3& p : points) {
                    if (curved && p[1] >= 3.3) { continue; } // below the parabola
                    const std::vector<double> d0 = distances(p, base), dl = distances(p, lines), dp = distances(p, parabolas);
                    for (std::size_t i = 0; i < 4; ++i) {
                        finite = finite && std::isfinite(dl[i]) && std::isfinite(dp[i]) && dl[i] > 0 && dp[i] > 0;
                        const bool parabola = curved && i == 2;
                        if (parabola) {
                            lines_only = lines_only && dl[i] == d0[i];
                            parabola_differs = parabola_differs || (k != 2 && std::abs(dp[i] - d0[i]) > 1e-6);
                            if (k == 2) { parabola_only = parabola_only && dp[i] == d0[i]; }
                            continue;
                        }
                        parabola_only = parabola_only && dp[i] == d0[i];
                        line_differs = line_differs || (k != 2 && std::abs(dl[i] - d0[i]) > 1e-6);
                        // The formula, by its definition.
                        const Vec3 a = corners[i], b = corners[(i + 1) % 4];
                        const Vec3 t = (b - a).normalized();
                        const double along = t.dot(p - a), length = (b - a).norm();
                        const double across = ((p - a) - t * along).norm();
                        double expected = across;
                        if (along < 0 || along > length) {
                            const double r = along < 0 ? (p - a).norm() : (p - b).norm();
                            const double w = smoothStep<double>(std::acos(std::min(1.0, across / r)) / (pi / 2), k);
                            expected = across * (1 - w) + r * w;
                        }
                        worst = std::max(worst, std::abs(dl[i] - expected));
                    }
                }
            }
            check(finite, with + ": finite, positive distances with every order");
            check(worst <= 1e-12, with + ": the distance from a straight side is the blend with the step of the line order (off by " +
                                      std::to_string(worst) + ")");
            check(lines_only && parabola_only, with + ": each order changes the distances of its own kind of side only");
            // (Below the parabola no point is beyond an end of a straight side.)
            check(line_differs || curved, with + ": (the case) the line order changes a distance");
            // (This domain has no point beyond an end of its parabola; the next test has.)
            check(!parabola_differs || curved, with + ": no parabola, no effect of the parabola order");
        }
    }

    // The end of a parabola: a domain that reaches beyond the ends of the arc.
    // The parabola, side 3, dips into the domain from c to d, and the sides
    // next to it rise from its ends, so that the domain has two flanks beyond them.
    {
        const std::string name = "blend orders, the end of a parabola";
        const Vec3 c(8, 4, 0), d(2, 4, 0);
        const std::vector<Loop> loops = {{line(Vec3(-2, -2, 0), Vec3(12, -2, 0), 16), line(Vec3(12, -2, 0), Vec3(11, 8, 0), 16),
                                          line(Vec3(11, 8, 0), c, 16), bezier(c, Vec3(5, 0, 0), d, 24), line(d, Vec3(-1, 8, 0), 16),
                                          line(Vec3(-1, 8, 0), Vec3(-2, -2, 0), 16)}};
        SimpleDomain shape;
        const bool fitted = shape.fit(loops) && shape.sides.size() == 6 && shape.sides[3].parabola;
        check(fitted, name + ": fitted, side 3 a parabola");
        // Beside the arc, under it; and on the two flanks, beyond its ends.
        std::vector<Vec3> beside, beyond;
        for (int ix = 0; ix <= 10; ++ix) {
            for (int iy = 0; iy <= 6; ++iy) { beside.push_back(Vec3(2.5 + 0.5 * ix, -1.5 + 0.5 * iy, 0)); }
        }
        for (const auto& q : {Vec3(9.5, 5, 0), Vec3(10, 6, 0), Vec3(10.5, 6.5, 0), Vec3(9.8, 5.5, 0), Vec3(10.2, 5, 0)}) {
            beyond.push_back(q);
            beyond.push_back(Vec3(10 - q[0], q[1], 0)); // the other flank
        }
        for (const Distance distance : {Distance::Algebraic, Distance::Radial}) {
            if (!fitted) { break; }
            const std::string with = name + " (distance " + std::to_string(int(distance)) + ")";
            // The largest change of the distance from the parabola among the orders 1 and 4 against 2; -1: no parameters there.
            bool lines_same = true, positive = true;
            const auto change = [&](const Vec3& p) {
                std::vector<std::vector<double> > ds;
                for (const int k : {2, 1, 4}) {
                    SimpleDomain::ParameterOptions options = formerOptions();
                    options.distance = distance;
                    options.parabola_blend_order = k;
                    Params s, h;
                    SimpleDomain::ParameterDetails details;
                    if (!shape.computeParameters(p, none, {}, options, s, h, nullptr, &details) || details.distance.size() != 6) {
                        return -1.0;
                    }
                    ds.push_back(details.distance);
                }
                for (std::size_t i = 0; i < 6; ++i) {
                    if (i != 3) { lines_same = lines_same && ds[1][i] == ds[0][i] && ds[2][i] == ds[0][i]; }
                }
                positive = positive && ds[0][3] > 0 && ds[1][3] > 0 && ds[2][3] > 0;
                return std::max(std::abs(ds[1][3] - ds[0][3]), std::abs(ds[2][3] - ds[0][3]));
            };
            std::size_t same = 0, moved = 0, differ = 0;
            double largest = 0.0;
            for (const Vec3& p : beside) {
                const double x = change(p);
                same += x == 0.0 ? 1 : 0;
                moved += x > 0.0 ? 1 : 0;
            }
            for (const Vec3& p : beyond) {
                const double x = change(p);
                differ += x > 1e-6 ? 1 : 0;
                largest = std::max(largest, x);
            }
            check(positive && lines_same, with + ": positive distances; those from the straight sides do not depend on the parabola order");
            check(same > 60 && moved == 0, with + ": beside the arc the order does not matter (" + std::to_string(same) + " points)");
            check(differ >= 8, with + ": beyond the ends of the arc it does (" + std::to_string(differ) + " of 10 points, by up to " +
                                   std::to_string(largest) + ")");
        }
    }

    // The cut fade: mu is the step of its order.
    {
        const std::string name = "blend orders, cut fade";
        const std::vector<Loop> loops = {{line(corners[0], corners[1], 16), line(corners[1], corners[2], 16),
                                          line(corners[2], corners[3], 16), line(corners[3], corners[0], 16)}};
        SimpleDomain shape;
        check(shape.fit(loops), name + ": fitted");
        if (shape.sides.size() != 4) { return; }
        const auto all = [&](int order, double fade, double width) {
            SimpleDomain::ParameterOptions options = formerOptions();
            options.cut_fade = fade;
            options.cut_fade_order = order;
            std::vector<SimpleDomain::HWidth> widths(4, SimpleDomain::HWidth{1.0, 1.0});
            widths[0] = {width, width};
            std::vector<double> values;
            for (const Vec3& p : points) {
                Params s, h;
                if (!shape.computeParameters(p, widths, {}, options, s, h)) {
                    check(false, name + ": parameters");
                    return values;
                }
                values.insert(values.end(), h[0].begin(), h[0].end());
                values.insert(values.end(), s[0].begin(), s[0].end());
            }
            return values;
        };
        const auto apart = [](const std::vector<double>& x, const std::vector<double>& y) {
            double d = x.size() == y.size() && !x.empty() ? 0.0 : 1e300;
            for (std::size_t i = 0; i < x.size() && i < y.size(); ++i) { d = std::max(d, std::abs(x[i] - y[i])); }
            return d;
        };
        const double fade = 0.4;
        bool ends = true, middle = true, between = true, off = true;
        for (int k = 2; k <= 6; ++k) {
            // No fade: no order. A width of 1, and of 1 - fade or below: every order the same.
            off = off && apart(all(k, 0.0, 0.8), all(1, 0.0, 0.8)) == 0.0;
            ends = ends && apart(all(k, fade, 1.0), all(1, fade, 1.0)) == 0.0 && apart(all(k, fade, 0.6), all(1, fade, 0.6)) == 0.0 &&
                   apart(all(k, fade, 0.3), all(1, fade, 0.3)) == 0.0;
            // Half way every step is 1/2 ...
            middle = middle && apart(all(k, fade, 0.8), all(1, fade, 0.8)) <= 1e-12;
            // ... and elsewhere in between they differ.
            between = between && apart(all(k, fade, 0.9), all(1, fade, 0.9)) > 1e-4 && apart(all(k, fade, 0.7), all(1, fade, 0.7)) > 1e-4;
        }
        check(off, name + ": without a fade the order has no effect");
        check(ends, name + ": at a width of 1 and from 1 - fade down every order gives the same");
        check(middle, name + ": half way through the fade too (every step is 1/2 there)");
        check(between, name + ": elsewhere in the fade the orders differ");
        // Order k: the parameters leave their values at width 1 like (1 - width)^(k+1).
        bool rate = true;
        for (int k = 1; k <= 4; ++k) {
            const std::vector<double> at = all(k, fade, 1.0);
            const double near = apart(all(k, fade, 1.0 - 0.02), at), nearer = apart(all(k, fade, 1.0 - 0.01), at);
            const double exponent = std::log(near / nearer) / std::log(2.0);
            rate = rate && near > 0 && std::abs(exponent - (k + 1)) < 0.25;
        }
        check(rate, name + ": the parameters leave their values at a width of 1 with the power order + 1 of the change");
    }
}

int main() {
    testSides();
    testHoles();
    testRefused();
    testGiven();
    testWriteDomain();
    testReversed();
    testReversedVariants();
    testStraightened();
    testZones();
    testExamples();
    testParameters();
    testFootParameter();
    testFitAndArcLength();
    testConfocalParameter();
    testConfocalBezier();
    testConfocalShepard();
    testReparameterization();
    testCutFade();
    testAngleWeightedCorners();
    testLineDistance();
    testBlendOrders();
    testImplicitExamples();
    if (failures > 0) {
        std::cerr << failures << " check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "simple domain: all checks passed" << std::endl;
    return 0;
}
