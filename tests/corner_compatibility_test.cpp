// Test of CornerCompatibility.hpp and of InputParams::compatible_corner_twists
// and compatible_corner_directions.
//
//  - The ribbons of a bicubic Bezier patch (its two outer rows of control
//    points, side by side) satisfy the conditions: nothing is found and
//    nothing changed -- which also fixes the signs and factors. So do the
//    same ribbons scaled, each by a number of its own: the length of a
//    cross derivative is a rate, not a condition.
//  - Twist points moved: the twists are made the same vector, the mean of
//    the two, each ribbon giving way by half; boundary curves and the cross
//    derivatives at the corners stay; doing it again changes nothing.
//  - End points of the second rows moved as well: the cross derivatives are
//    turned onto the other curves, at the lengths they have, and then the
//    twists agree at the rates of the ribbons.
//  - Joints that are smooth, ribbons with too few columns, other
//    cross-degrees, sides of several spans.
//  - The examples: off by default, the gaps reported; with the options the
//    conditions hold on what SurfGBS has loaded, and the patch is evaluated.
//
// Run from the tests directory (the examples are read as ../examples/...).

#include "libcdgbs/CornerCompatibility.hpp"
#include "libcdgbs/SurfGBS.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

using libcdgbs::CornerCompatibilityOptions;
using libcdgbs::CornerCompatibilityReport;
using libcdgbs::makeCornersCompatible;
using libcdgbs::Mesh;
using libcdgbs::SurfGBS;
using Geometry::Point3D;
using Ribbon = Geometry::BSSurface;

int failures = 0;

void check(bool ok, const std::string& what) {
    if (!ok) {
        ++failures;
        std::cout << "FAILED: " << what << std::endl;
    }
}

struct Random {
    unsigned long long state = 2463534242ULL;
    double operator()() {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        return double(state % 1000003ULL) / 1000003.0 - 0.5;
    }
};

// A cubic Bezier ribbon of two rows.
Ribbon ribbonOf(const std::vector<Point3D>& row0, const std::vector<Point3D>& row1) {
    const std::size_t p = row0.size() - 1;
    Geometry::DoubleVector ku, kv{0.0, 0.0, 1.0, 1.0};
    ku.insert(ku.end(), p + 1, 0.0);
    ku.insert(ku.end(), p + 1, 1.0);
    Geometry::PointVector cpts;
    for (std::size_t i = 0; i <= p; ++i) {
        cpts.push_back(row0[i]);
        cpts.push_back(row1[i]);
    }
    return Ribbon(p, 1, ku, kv, cpts);
}

// The four ribbons of the Bezier patch of degree 3 x 3 with the control points P[i][j], in
// the order bottom (v = 0), right (u = 1), top (v = 1, backwards), left (u = 0, backwards),
// for the cross-degree d: the second row at 3 / d of the way to the second row of the net.
std::vector<Ribbon> ribbonsOfPatch(const Point3D P[4][4], double d = 3.0) {
    const auto inner = [d](const Point3D& edge, const Point3D& next) { return edge + (next - edge) * (3.0 / d); };
    std::vector<Point3D> r0, r1;
    std::vector<Ribbon> ribbons;
    for (int i = 0; i < 4; ++i) { r0.push_back(P[i][0]); r1.push_back(inner(P[i][0], P[i][1])); }
    ribbons.push_back(ribbonOf(r0, r1));
    r0.clear(); r1.clear();
    for (int j = 0; j < 4; ++j) { r0.push_back(P[3][j]); r1.push_back(inner(P[3][j], P[2][j])); }
    ribbons.push_back(ribbonOf(r0, r1));
    r0.clear(); r1.clear();
    for (int i = 0; i < 4; ++i) { r0.push_back(P[3 - i][3]); r1.push_back(inner(P[3 - i][3], P[3 - i][2])); }
    ribbons.push_back(ribbonOf(r0, r1));
    r0.clear(); r1.clear();
    for (int j = 0; j < 4; ++j) { r0.push_back(P[0][3 - j]); r1.push_back(inner(P[0][3 - j], P[1][3 - j])); }
    ribbons.push_back(ribbonOf(r0, r1));
    return ribbons;
}

void patchNet(Point3D P[4][4], Random& random) {
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) { P[i][j] = Point3D(3.0 * i + 0.8 * random(), 3.0 * j + 0.8 * random(), 2.0 * random()); }
    }
}

// The gaps of a loop as they are (nothing changed).
CornerCompatibilityReport measure(const std::vector<Ribbon>& ribbons, const std::vector<std::size_t>& degrees) {
    std::vector<Ribbon> copy = ribbons;
    CornerCompatibilityOptions none;
    none.twists = false;
    return makeCornersCompatible(copy, degrees, none);
}

double largest(const CornerCompatibilityReport& report, bool twist) {
    double worst = 0.0;
    for (const auto& c : report.corners) {
        if (!c.skipped) { worst = std::max(worst, twist ? c.twist_gap : c.direction_gap); }
    }
    return worst;
}

// The largest distance between the control points of row `row` of two loops.
double rowApart(const std::vector<Ribbon>& x, const std::vector<Ribbon>& y, std::size_t row) {
    double worst = 0.0;
    for (std::size_t s = 0; s < x.size(); ++s) {
        for (std::size_t c = 0; c < x[s].numControlPoints()[0]; ++c) {
            worst = std::max(worst, (x[s].controlPoint(c, row) - y[s].controlPoint(c, row)).norm());
        }
    }
    return worst;
}

void testFunction() {
    Random random;
    {
        const CornerCompatibilityOptions defaults;
        check(defaults.twists && !defaults.directions && defaults.smooth_angle == 5.0, "the options: twists by default");
        check(!SurfGBS::InputParams().compatible_corner_twists && !SurfGBS::InputParams().compatible_corner_directions,
              "InputParams: both off by default");
    }
    for (const double d : {3.0, 5.0}) {
        const std::string name = "Bezier patch, cross-degree " + std::to_string(int(d));
        const std::vector<std::size_t> degrees(4, std::size_t(d));
        Point3D P[4][4];
        patchNet(P, random);
        const std::vector<Ribbon> exact = ribbonsOfPatch(P, d);
        // The ribbons of a patch agree at its corners.
        {
            const CornerCompatibilityReport found = measure(exact, degrees);
            check(found.corners.size() == 4, name + ": four corners");
            check(largest(found, false) <= 1e-6 && largest(found, true) <= 1e-13,
                  name + ": the ribbons of a patch agree at its corners (directions " + std::to_string(largest(found, false)) +
                      " degrees, twists " + std::to_string(largest(found, true)) + ")");
            bool unit = true;
            for (const auto& c : found.corners) { unit = unit && std::abs(c.rate_a - 1.0) <= 1e-12 && std::abs(c.rate_b - 1.0) <= 1e-12; }
            check(unit, name + ": at the rate 1");
            // Each ribbon scaled by a number of its own (its second row nearer to or farther from
            // its first): other rates, the same agreement, and nothing to change.
            std::vector<Ribbon> scaled = exact;
            const double factors[4] = {0.4, 1.7, 0.6, 2.2};
            for (std::size_t side = 0; side < 4; ++side) {
                for (std::size_t c = 0; c < 4; ++c) {
                    scaled[side].controlPoint(c, 1) =
                        scaled[side].controlPoint(c, 0) + (scaled[side].controlPoint(c, 1) - scaled[side].controlPoint(c, 0)) * factors[side];
                }
            }
            const CornerCompatibilityReport of_scaled = measure(scaled, degrees);
            bool rates = true;
            for (const auto& c : of_scaled.corners) {
                rates = rates && std::abs(c.rate_b - factors[c.side]) <= 1e-12 && std::abs(c.rate_a - factors[(c.side + 3) % 4]) <= 1e-12;
            }
            check(largest(of_scaled, false) <= 1e-6 && largest(of_scaled, true) <= 1e-12 && rates,
                  name + ": scaled ribbons agree as well, at their rates (twists " + std::to_string(largest(of_scaled, true)) + ")");
            std::vector<Ribbon> untouched = scaled;
            CornerCompatibilityOptions all;
            all.directions = true;
            const CornerCompatibilityReport none = makeCornersCompatible(untouched, degrees, all);
            check(none.changed() == 0 && rowApart(untouched, scaled, 1) == 0.0, name + ": and are left as they are");
            std::vector<Ribbon> same = exact;
            CornerCompatibilityOptions both;
            both.directions = true;
            const CornerCompatibilityReport done = makeCornersCompatible(same, degrees, both);
            double moved = 0.0;
            for (const auto& c : done.corners) { moved = std::max({moved, c.direction_move, c.twist_move}); }
            check(moved == 0.0 && rowApart(same, exact, 1) == 0.0, name + ": and are left as they are");
        }
        // The twist points moved: the twists no longer agree; made to, each ribbon gives way by half.
        {
            std::vector<Ribbon> rough = exact;
            for (Ribbon& r : rough) {
                r.controlPoint(1, 1) = r.controlPoint(1, 1) + Point3D(random(), random(), random());
                r.controlPoint(2, 1) = r.controlPoint(2, 1) + Point3D(random(), random(), random());
            }
            const CornerCompatibilityReport before = measure(rough, degrees);
            check(largest(before, true) > 0.05 && largest(before, false) <= 1e-6, name + ": (the case) twists that differ, directions that agree");
            std::vector<Ribbon> fixed = rough;
            const CornerCompatibilityReport done = makeCornersCompatible(fixed, degrees);
            const CornerCompatibilityReport after = measure(fixed, degrees);
            check(done.changed() == 4, name + ": four corners changed");
            check(largest(after, true) <= 1e-13 && largest(after, false) <= 1e-6, name + ": the twists agree afterwards (" +
                                                                                    std::to_string(largest(after, true)) + ")");
            check(rowApart(fixed, rough, 0) == 0.0, name + ": the boundary curves are untouched");
            bool ends = true, halves = true, means = true;
            for (std::size_t b = 0; b < 4; ++b) {
                const std::size_t a = (b + 3) % 4;
                ends = ends && (fixed[b].controlPoint(0, 1) - rough[b].controlPoint(0, 1)).norm() == 0.0 &&
                       (fixed[b].controlPoint(3, 1) - rough[b].controlPoint(3, 1)).norm() == 0.0;
                // Equal cross-degrees and spans: the two twist points move by opposite... by the
                // same amount, towards each other's twist.
                const double moveB = (fixed[b].controlPoint(1, 1) - rough[b].controlPoint(1, 1)).norm();
                const double moveA = (fixed[a].controlPoint(2, 1) - rough[a].controlPoint(2, 1)).norm();
                halves = halves && std::abs(moveA - moveB) <= 1e-12 && moveA > 1e-3;
                // The new twist is the mean of the two old ones: T_B'(0) = d 3 ((Q1[1] - Q0[1]) - (Q1[0] - Q0[0])).
                const auto twistB = [&](const std::vector<Ribbon>& r) {
                    return ((r[b].controlPoint(1, 1) - r[b].controlPoint(1, 0)) - (r[b].controlPoint(0, 1) - r[b].controlPoint(0, 0))) * (3 * d);
                };
                const auto twistA = [&](const std::vector<Ribbon>& r) {
                    return ((r[a].controlPoint(3, 1) - r[a].controlPoint(3, 0)) - (r[a].controlPoint(2, 1) - r[a].controlPoint(2, 0))) * (-3 * d);
                };
                means = means && (twistB(fixed) - (twistB(rough) + twistA(rough)) / 2).norm() <= 1e-11 &&
                        (twistA(fixed) - twistB(fixed)).norm() <= 1e-11;
            }
            check(ends, name + ": the cross derivatives at the corners are untouched");
            check(halves, name + ": the two ribbons of a corner give way by the same amount");
            check(means, name + ": the common twist is the mean of the two");
            // Again: nothing left to do.
            std::vector<Ribbon> again = fixed;
            const CornerCompatibilityReport second = makeCornersCompatible(again, degrees);
            double moved = 0.0;
            for (const auto& c : second.corners) { moved = std::max(moved, c.twist_move); }
            check(moved <= 1e-12 && rowApart(again, fixed, 1) <= 1e-12, name + ": doing it again changes nothing");
        }
        // The second rows moved all along: derivatives and twists differ; with both options both pairs hold.
        {
            std::vector<Ribbon> rough = exact;
            for (Ribbon& r : rough) {
                for (std::size_t c = 0; c < 4; ++c) { r.controlPoint(c, 1) = r.controlPoint(c, 1) + Point3D(random(), random(), random()) * 0.6; }
            }
            const CornerCompatibilityReport before = measure(rough, degrees);
            check(largest(before, false) > 1.0 && largest(before, true) > 0.02, name + ": (the case) directions and twists that differ");
            // The twists alone: they agree, the derivatives are as they were.
            std::vector<Ribbon> twisted = rough;
            makeCornersCompatible(twisted, degrees);
            const CornerCompatibilityReport half = measure(twisted, degrees);
            check(largest(half, true) <= 1e-12 && std::abs(largest(half, false) - largest(before, false)) <= 1e-9,
                  name + ": the twists alone: they agree, the directions are left");
            std::vector<Ribbon> fixed = rough;
            CornerCompatibilityOptions both;
            both.directions = true;
            const CornerCompatibilityReport done = makeCornersCompatible(fixed, degrees, both);
            const CornerCompatibilityReport after = measure(fixed, degrees);
            check(largest(after, false) <= 1e-6 && largest(after, true) <= 1e-12, name + ": with both, directions and twists agree");
            check(rowApart(fixed, rough, 0) == 0.0, name + ": the boundary curves are untouched");
            // The cross derivative of each side now points along the other's curve, as long as it was.
            bool directions = true, lengths = true;
            for (std::size_t b = 0; b < 4; ++b) {
                const std::size_t a = (b + 3) % 4;
                const Point3D crossB = (fixed[b].controlPoint(0, 1) - fixed[b].controlPoint(0, 0)) * d;
                const Point3D arriving = (fixed[a].controlPoint(3, 0) - fixed[a].controlPoint(2, 0)) * 3.0;
                const Point3D crossA = (fixed[a].controlPoint(3, 1) - fixed[a].controlPoint(3, 0)) * d;
                const Point3D leaving = (fixed[b].controlPoint(1, 0) - fixed[b].controlPoint(0, 0)) * 3.0;
                directions = directions && (crossB / crossB.norm() + arriving / arriving.norm()).norm() <= 1e-12 &&
                             (crossA / crossA.norm() - leaving / leaving.norm()).norm() <= 1e-12;
                const double wasB = ((rough[b].controlPoint(0, 1) - rough[b].controlPoint(0, 0)) * d).norm();
                const double wasA = ((rough[a].controlPoint(3, 1) - rough[a].controlPoint(3, 0)) * d).norm();
                lengths = lengths && std::abs(crossB.norm() - wasB) <= 1e-12 && std::abs(crossA.norm() - wasA) <= 1e-12;
            }
            check(directions, name + ": the cross derivative of a side points along the other's curve");
            check(lengths, name + ": and is as long as it was");
            // Directions alone: they agree; the twists are measured, not made to agree.
            std::vector<Ribbon> first = rough;
            CornerCompatibilityOptions only;
            only.directions = true;
            only.twists = false;
            makeCornersCompatible(first, degrees, only);
            const CornerCompatibilityReport measured = measure(first, degrees);
            check(largest(measured, false) <= 1e-6 && largest(measured, true) > 1e-3, name + ": the directions alone: they agree, the twists are left");
            (void)done;
        }
    }

    // What is not treated.
    {
        Point3D P[4][4];
        patchNet(P, random);
        std::vector<Ribbon> ribbons = ribbonsOfPatch(P);
        const std::vector<std::size_t> degrees(4, 3);
        // A loop of one side; cross-degrees that do not belong.
        std::vector<Ribbon> one(1, ribbons[0]);
        check(makeCornersCompatible(one, {3}).corners.empty(), "one side: no corners");
        std::vector<Ribbon> copy = ribbons;
        check(makeCornersCompatible(copy, {3, 3}).corners.empty() && rowApart(copy, ribbons, 1) == 0.0, "cross-degrees that do not match the sides: nothing");
        // A joint that is smooth: the bottom side cut in two straight pieces... a square with five
        // sides, two of them in line.
        const Point3D a(0, 0, 0), m(5, 0, 0), b(10, 0, 0), c(10, 10, 0), e(0, 10, 0);
        const auto straight = [](const Point3D& from, const Point3D& to, const Point3D& inward) {
            std::vector<Point3D> r0, r1;
            for (int i = 0; i < 4; ++i) {
                r0.push_back(from + (to - from) * (i / 3.0));
                r1.push_back(r0.back() + inward);
            }
            return ribbonOf(r0, r1);
        };
        std::vector<Ribbon> five{straight(a, m, Point3D(0, 1, 0.3)), straight(m, b, Point3D(0, 1, -0.2)), straight(b, c, Point3D(-1, 0, 0.1)),
                                 straight(c, e, Point3D(0, -1, 0.2)), straight(e, a, Point3D(1, 0, -0.1))};
        const std::vector<Ribbon> given = five;
        CornerCompatibilityOptions both;
        both.directions = true;
        const CornerCompatibilityReport report = makeCornersCompatible(five, std::vector<std::size_t>(5, 3), both);
        check(report.corners.size() == 5, "five sides: five joints looked at");
        std::size_t skipped = 0;
        for (const auto& corner : report.corners) {
            if (corner.skipped) {
                ++skipped;
                check(corner.side == 1 && corner.angle < 1e-6 && !corner.why.empty(), "the joint in line is the one left (" + corner.why + ")");
            } else {
                check(std::abs(corner.angle - 90.0) <= 1e-9, "the corners of the square turn by a quarter");
            }
        }
        check(skipped == 1, "a joint where the sides are in line is not a corner");
        // (Its two ribbons keep their ends there.)
        check((five[0].controlPoint(3, 1) - given[0].controlPoint(3, 1)).norm() == 0.0 &&
                  (five[1].controlPoint(0, 1) - given[1].controlPoint(0, 1)).norm() == 0.0,
              "and its ribbons are left alone there");
        check(largest(measure(five, std::vector<std::size_t>(5, 3)), false) <= 1e-6 &&
                  largest(measure(five, std::vector<std::size_t>(5, 3)), true) <= 1e-12,
              "the other four corners are made compatible");
        // Quadratic ribbons: three columns, no twist point of their own. Derivatives are set, twists reported.
        const auto quadratic = [](const Point3D& from, const Point3D& to, const Point3D& inward) {
            std::vector<Point3D> r0, r1;
            for (int i = 0; i < 3; ++i) {
                r0.push_back(from + (to - from) * (i / 2.0));
                r1.push_back(r0.back() + inward);
            }
            return ribbonOf(r0, r1);
        };
        std::vector<Ribbon> few{quadratic(a, b, Point3D(0.2, 1, 0.3)), quadratic(b, c, Point3D(-1, 0.1, 0.1)),
                                quadratic(c, e, Point3D(0.1, -1, 0.2)), quadratic(e, a, Point3D(1, -0.2, -0.1))};
        const std::vector<Ribbon> fewGiven = few;
        const CornerCompatibilityReport quad = makeCornersCompatible(few, std::vector<std::size_t>(4, 3), both);
        bool left = true;
        for (const auto& corner : quad.corners) { left = left && !corner.skipped && corner.twist_move == 0.0 && !corner.why.empty(); }
        check(quad.corners.size() == 4 && left, "ribbons of three columns: the twists are left, with the reason");
        check(largest(measure(few, std::vector<std::size_t>(4, 3)), false) <= 1e-6, "their directions are made compatible");
        bool middle = true;
        for (std::size_t s = 0; s < 4; ++s) { middle = middle && (few[s].controlPoint(1, 1) - fewGiven[s].controlPoint(1, 1)).norm() == 0.0; }
        check(middle, "and their middle control points stay");
    }
}

bool evaluate(SurfGBS& surf, Mesh& mesh, const std::string& file, const SurfGBS::InputParams& params) {
    std::ostringstream quiet;
    std::streambuf* const err = std::cerr.rdbuf(quiet.rdbuf());
    std::streambuf* const out = std::cout.rdbuf(quiet.rdbuf());
    const std::string path = "../examples/" + file;
    const auto ends = [&](const char* e) {
        const std::string x = e;
        return file.size() > x.size() && file.compare(file.size() - x.size(), x.size(), x) == 0;
    };
    const bool read = ends(".mlp") ? surf.readMLP(path, params) : ends(".gbs") ? surf.readGBS(path, params)
                    : ends(".cgb") ? surf.readCGB(path, params) : ends(".gbp") ? surf.readGBP(path, params)
                    : ends(".ngbs") ? surf.readNGBS(path, params) : surf.readMGBS(path, params);
    const bool ok = read && surf.compute_domain_boundary() && surf.compute_domain_mesh() && surf.compute_local_parameters() &&
                    surf.compute_blend_functions() && surf.evaluate_mesh(mesh, true);
    std::cerr.rdbuf(err);
    std::cout.rdbuf(out);
    return ok;
}

void testExamples() {
    for (const char* file : {"patch-1.mgbs", "DoubleVB.gbs", "pd-pocket.mgbs", "Pocket.cgb", "Pocket6.gbp", "VShape.ngbs", "threeloops.mlp",
                             "VShape_hole.mgbs"}) {
        const std::string name = file;
        SurfGBS::InputParams params;
        params.target_length = 0.0;
        SurfGBS plain, twists, both;
        Mesh m0, m1, m2;
        // (The target length: a fifteenth of the extent of the boundary control points.)
        {
            SurfGBS probe;
            std::ostringstream quiet;
            std::streambuf* const err = std::cerr.rdbuf(quiet.rdbuf());
            std::streambuf* const out = std::cout.rdbuf(quiet.rdbuf());
            SurfGBS::InputParams p;
            const std::string path = "../examples/" + name;
            const auto ends = [&](const char* e) {
                const std::string x = e;
                return name.size() > x.size() && name.compare(name.size() - x.size(), x.size(), x) == 0;
            };
            (ends(".mlp") ? probe.readMLP(path, p) : ends(".gbs") ? probe.readGBS(path, p) : ends(".cgb") ? probe.readCGB(path, p)
             : ends(".gbp") ? probe.readGBP(path, p) : ends(".ngbs") ? probe.readNGBS(path, p) : probe.readMGBS(path, p));
            std::cerr.rdbuf(err);
            std::cout.rdbuf(out);
            double lo = 1e300, hi = -1e300;
            for (const auto& loop : probe.ribbons) {
                for (const auto& r : loop) {
                    for (std::size_t c = 0; c < r.numControlPoints()[0]; ++c) {
                        lo = std::min(lo, r.controlPoint(c, 0)[0]);
                        hi = std::max(hi, r.controlPoint(c, 0)[0]);
                    }
                }
            }
            params.target_length = (hi - lo) / 15.0;
        }
        check(params.target_length > 0 && evaluate(plain, m0, name, params), name + ": evaluated");
        if (plain.ribbons.empty()) { continue; }
        // Off: the gaps are reported and nothing is changed.
        check(plain.corner_compatibility.size() == plain.ribbons.size(), name + ": a report per loop");
        double direction_gap = 0.0, twist_gap = 0.0, least_rate = 1e300, largest_rate = 0.0;
        std::size_t corners = 0;
        bool untouched = true;
        for (const auto& report : plain.corner_compatibility) {
            for (const auto& c : report.corners) {
                untouched = untouched && !c.changed && c.direction_move == 0.0 && c.twist_move == 0.0;
                if (c.skipped) { continue; }
                ++corners;
                direction_gap = std::max(direction_gap, c.direction_gap);
                twist_gap = std::max(twist_gap, c.twist_gap);
                least_rate = std::min({least_rate, c.rate_a, c.rate_b});
                largest_rate = std::max({largest_rate, c.rate_a, c.rate_b});
            }
        }
        check(untouched, name + ": off, nothing is changed");
        params.compatible_corner_twists = true;
        check(evaluate(twists, m1, name, params), name + ": evaluated with compatible twists");
        params.compatible_corner_directions = true;
        check(evaluate(both, m2, name, params), name + ": evaluated with compatible directions and twists");
        if (twists.ribbons.size() != plain.ribbons.size() || both.ribbons.size() != plain.ribbons.size()) {
            check(false, name + ": the same loops");
            continue;
        }
        double after_twist = 0.0, after_both_derivative = 0.0, after_both_twist = 0.0, boundary = 0.0, moved = 0.0;
        std::size_t treated = 0;
        for (std::size_t loop = 0; loop < plain.ribbons.size(); ++loop) {
            boundary = std::max({boundary, rowApart(twists.ribbons[loop], plain.ribbons[loop], 0), rowApart(both.ribbons[loop], plain.ribbons[loop], 0)});
            moved = std::max(moved, rowApart(twists.ribbons[loop], plain.ribbons[loop], 1));
            if (plain.corner_compatibility[loop].corners.empty()) {
                // A loop without corners is left as it is.
                check(rowApart(both.ribbons[loop], plain.ribbons[loop], 1) == 0.0, name + ": a loop without corners is untouched");
                continue;
            }
            const CornerCompatibilityReport t = measure(twists.ribbons[loop], twists.deg_h[loop]);
            const CornerCompatibilityReport b = measure(both.ribbons[loop], both.deg_h[loop]);
            for (std::size_t i = 0; i < t.corners.size(); ++i) {
                if (t.corners[i].skipped) { continue; }
                // (Ribbons with fewer than four columns keep their twists.)
                const bool four = twists.ribbons[loop][t.corners[i].side].numControlPoints()[0] >= 4 &&
                                  twists.ribbons[loop][(t.corners[i].side + t.corners.size() - 1) % t.corners.size()].numControlPoints()[0] >= 4;
                if (!four) { continue; }
                ++treated;
                after_twist = std::max(after_twist, t.corners[i].twist_gap);
                after_both_twist = std::max(after_both_twist, b.corners[i].twist_gap);
                after_both_derivative = std::max(after_both_derivative, b.corners[i].direction_gap);
            }
        }
        std::cout << name << ": " << corners << " corners; as given: directions off by " << direction_gap << " degrees, twists by " << twist_gap
                  << " (relative); twist points moved by up to " << moved << "; rates " << least_rate << " to " << largest_rate << std::endl;
        check(boundary == 0.0, name + ": the boundary curves are untouched");
        check(corners == 0 || treated > 0, name + ": corners to treat");
        check(after_twist <= 1e-11, name + ": with the option the twists agree (" + std::to_string(after_twist) + ")");
        check(after_both_derivative <= 1e-6 && after_both_twist <= 1e-11, name + ": with both options directions and twists agree");
        bool finite = true;
        for (const Mesh* mesh : {&m1, &m2}) {
            for (const auto v : mesh->vertices()) {
                const auto q = mesh->point(v);
                finite = finite && std::isfinite(q[0]) && std::isfinite(q[1]) && std::isfinite(q[2]);
            }
        }
        check(finite && m1.n_vertices() > 30, name + ": finite patches");
    }
}

} // namespace

int main() {
    testFunction();
    testExamples();
    if (failures == 0) {
        std::cout << "corner_compatibility_test: all checks passed" << std::endl;
        return 0;
    }
    std::cout << "corner_compatibility_test: " << failures << " check(s) failed" << std::endl;
    return 1;
}
