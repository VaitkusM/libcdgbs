// Regression test: automatic h-widths next to merged (multi-segment) sides.
//
// The domain is a planar 9 x 1 rectangle whose bottom side is given as
// three straight ribbons that join smoothly and are therefore merged:
//
//   side 0  left,   length 1                 (0,1) -> (0,0)
//   side 1  bottom, three merged segments    (0,0) -> (9,0)
//   side 2  right,  length 1                 (9,0) -> (9,1)
//   side 3  top,    length 9                 (9,1) -> (0,1)
//
// The automatic rule ends a neighbour's window where its arc length from
// the shared corner reaches twice the side's own length (here 2), at the
// first boundary sample past that point, and stores the window as a
// fraction of the neighbour's curve parameter.
//
// restrict_params replaces these widths by the knot spans of the
// neighbours: towards a neighbour, its first span of non-zero length from
// the shared corner -- the adjacent ribbon of a merged side, the first or
// last span of any other B-spline side, the whole of a Bezier side.

#include "libcdgbs/SurfGBS.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <string>
#include <vector>

namespace {

using libcdgbs::SurfGBS;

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
        std::cerr << "FAILED: " << what << ": " << value << ", expected " << expected
                  << std::endl;
    }
}

// A straight cubic ribbon from (x0, y0) to (x1, y1) in the plane z = 0,
// uniformly parameterized, with the cross derivative pointing to the
// left of the direction of travel (into a counterclockwise loop).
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

// The straight ribbon from (0, 0) to (9, 0) as ONE cubic B-spline with the
// given knots (clamped, over [0, 1]), uniformly parameterized: its control
// points are at the Greville abscissae.
SurfGBS::Ribbon bottomSpline(const Geometry::DoubleVector& knots_u) {
    const size_t count = knots_u.size() - 4;
    Geometry::PointVector cpts;
    for (size_t c = 0; c < count; ++c) {
        const double u = (knots_u[c + 1] + knots_u[c + 2] + knots_u[c + 3]) / 3.0;
        cpts.push_back({9.0 * u, 0.0, 0.0});
        cpts.push_back({9.0 * u, 0.3, 0.0});
    }
    return SurfGBS::Ribbon(3, 1, knots_u, Geometry::DoubleVector{0.0, 0.0, 1.0, 1.0}, cpts);
}

bool g_implicit = false; // InputParams::implicit_parameters used by build()

// The rectangle with bottom segments of lengths a, b and c (a + b + c = 9)
// -- or, with `spline`, with that one ribbon as its bottom side.
bool build(SurfGBS& g, double a, double b, bool restrict, bool use_h_widths,
           const SurfGBS::Ribbon* spline = nullptr) {
    std::vector<std::vector<SurfGBS::Ribbon>> ribbons(1);
    ribbons[0].push_back(straightRibbon(0.0, 1.0, 0.0, 0.0));
    if (spline) {
        ribbons[0].push_back(*spline);
    }
    else {
    ribbons[0].push_back(straightRibbon(0.0, 0.0, a, 0.0));
    ribbons[0].push_back(straightRibbon(a, 0.0, a + b, 0.0));
    ribbons[0].push_back(straightRibbon(a + b, 0.0, 9.0, 0.0));
    }
    ribbons[0].push_back(straightRibbon(9.0, 0.0, 9.0, 1.0));
    ribbons[0].push_back(straightRibbon(9.0, 1.0, 0.0, 1.0));
    SurfGBS::InputParams params;
    // Chosen so that no side length is a multiple of it: the sample
    // counts then do not depend on rounding in the measured lengths.
    params.target_length = 0.26;
    params.restrict_params = restrict;
    params.use_h_widths = use_h_widths;
    params.implicit_parameters = g_implicit;
    // The widths expected below are those of the ribbons as given: merged
    // with their joints kept (the C1 merge moves a joint of unequal sides).
    params.merge_continuity = 0;
    g.load_ribbons(ribbons, params);
    return g.compute_domain_boundary() && g.compute_domain_mesh() &&
           g.compute_local_parameters();
}

// Checks h of `side` along the merged side 1 against a linear ramp of
// width w from the shared corner (t = 0 for side 0, t = 1 for side 2),
// and that s of `side` is pinned at its end value inside the window. The
// sample at the edge of a window belongs to it (windows end at samples:
// the automatic ones by construction, those of restrict_params at the
// joints of the merged ribbons), so a width of 1 is the whole neighbour.
void checkRamps(const SurfGBS& g, size_t side, double w, const std::string& label) {
    const auto& vertices = g.domain_boundary_vertices[0][1];
    const auto& params = g.domain_boundary_params[0][1];
    check(vertices.size() == params.size(), label + ": sample counts");
    double worst_h = 0.0, worst_s = 0.0;
    for (size_t i = 0; i < vertices.size() && i < params.size(); ++i) {
        const double t = params[i];
        const double d = (side == 0) ? t : 1.0 - t; // distance from the corner
        const size_t v = size_t(vertices[i].idx());
        const double expected_h = std::min(1.0, d / w);
        worst_h = std::max(worst_h, std::abs(g.h_coords[v][0][side] - expected_h));
        // In the window, its edge included, and away from the shared
        // corner, which belongs to the side itself.
        if (d > 1e-9 && d <= w + 1e-9) {
            const double expected_s = (side == 0) ? 1.0 : 0.0;
            worst_s = std::max(worst_s, std::abs(g.s_coords[v][0][side] - expected_s));
        }
    }
    checkNear(worst_h, 0.0, 1e-8, label + ": h ramp of side " + std::to_string(side));
    checkNear(worst_s, 0.0, 1e-8, label + ": s window of side " + std::to_string(side));
}

} // namespace

int main() {
    // With the target length 0.26 the bottom segments of lengths 1, 7, 1
    // get 5, 26 and 5 samples. From either corner, arc length 2 is first
    // reached at the fourth interval of the middle segment (1 + 4 * 7/25),
    // which is the curve parameter 1/3 + (4/25)/3 of the merged side.
    const double w_long = 1.0 / 3.0 + (4.0 / 25.0) / 3.0;
    // The top side (length 9) gets 34 samples; arc length 2 is first
    // reached at the eighth interval (8 * 9/33).
    const double w_top = 8.0 / 33.0;
    const double tol_w = 1e-5; // arc-length sampling bisects to about 1e-6

    check(!SurfGBS::InputParams().restrict_params, "restrict_params is off by default");

    { // The automatic widths.
        SurfGBS g;
        check(build(g, 1.0, 7.0, false, true), "build (1, 7, 1)");
        check(g.num_sides[0] == 4, "four sides after merging");
        check(g.num_segments[0][1] == 3, "side 1 has three segments");
        checkNear(g.h_widths[0][0][1], w_long, tol_w, "side 0, next (merged)");
        checkNear(g.h_widths[0][2][0], w_long, tol_w, "side 2, prev (merged)");
        checkNear(g.h_widths[0][0][0], w_top, tol_w, "side 0, prev");
        checkNear(g.h_widths[0][2][1], w_top, tol_w, "side 2, next");
        for (size_t side : {size_t(1), size_t(3)}) {
            checkNear(g.h_widths[0][side][0], 1.0, 0.0, "long side, prev");
            checkNear(g.h_widths[0][side][1], 1.0, 0.0, "long side, next");
        }
        checkRamps(g, 0, g.h_widths[0][0][1], "(1, 7, 1)");
        checkRamps(g, 2, g.h_widths[0][2][0], "(1, 7, 1)");
    }
    { // Without h-widths and without restrict_params: the whole side.
        SurfGBS g;
        check(build(g, 1.0, 7.0, false, false), "build (1, 7, 1), no widths");
        checkRamps(g, 0, 1.0, "(1, 7, 1) no widths");
        checkRamps(g, 2, 1.0, "(1, 7, 1) no widths");
    }
    // restrict_params: the widths are the knot spans of the neighbours,
    // whatever the automatic ones are and whether h-widths are on or not.
    for (const bool use_h_widths : {true, false}) {
        const std::string label = std::string("(1, 7, 1) restrict, h-widths ") + (use_h_widths ? "on" : "off");
        SurfGBS g;
        check(build(g, 1.0, 7.0, true, use_h_widths), "build " + label);
        check(g.h_widths_in_effect(), label + ": the widths are in effect");
        // Towards the merged side: its ribbon at the corner, a third of it
        // (narrower than the automatic width here).
        checkNear(g.h_widths[0][0][1], 1.0 / 3.0, 1e-12, label + ": side 0, next (merged)");
        checkNear(g.h_widths[0][2][0], 1.0 / 3.0, 1e-12, label + ": side 2, prev (merged)");
        // Towards a Bezier side: all of it (the automatic width is 8/33).
        checkNear(g.h_widths[0][0][0], 1.0, 0.0, label + ": side 0, prev (Bezier)");
        checkNear(g.h_widths[0][2][1], 1.0, 0.0, label + ": side 2, next (Bezier)");
        for (size_t side : {size_t(1), size_t(3)}) {
            checkNear(g.h_widths[0][side][0], 1.0, 0.0, label + ": long side, prev");
            checkNear(g.h_widths[0][side][1], 1.0, 0.0, label + ": long side, next");
        }
        checkRamps(g, 0, 1.0 / 3.0, label);
        checkRamps(g, 2, 1.0 / 3.0, label);
    }
    { // Segments of length 3 (11 samples each): arc length 2 is reached
      // inside the adjacent segment, at its seventh interval, so the
      // automatic width is narrower than the knot span -- which
      // restrict_params uses all the same.
        const double w_short = (7.0 / 10.0) / 3.0;
        SurfGBS automatic, restricted;
        check(build(automatic, 3.0, 3.0, false, true), "build (3, 3, 3)");
        check(automatic.num_segments[0][1] == 3, "(3, 3, 3): three segments");
        checkNear(automatic.h_widths[0][0][1], w_short, tol_w, "(3, 3, 3): side 0, next");
        checkNear(automatic.h_widths[0][2][0], w_short, tol_w, "(3, 3, 3): side 2, prev");
        checkRamps(automatic, 0, automatic.h_widths[0][0][1], "(3, 3, 3)");
        checkRamps(automatic, 2, automatic.h_widths[0][2][0], "(3, 3, 3)");
        check(build(restricted, 3.0, 3.0, true, true), "build (3, 3, 3), restrict");
        checkNear(restricted.h_widths[0][0][1], 1.0 / 3.0, 1e-12, "(3, 3, 3) restrict: side 0, next");
        checkNear(restricted.h_widths[0][2][0], 1.0 / 3.0, 1e-12, "(3, 3, 3) restrict: side 2, prev");
        checkRamps(restricted, 0, 1.0 / 3.0, "(3, 3, 3) restrict");
        checkRamps(restricted, 2, 1.0 / 3.0, "(3, 3, 3) restrict");
    }
    // The same for a side that was not merged: one B-spline ribbon, with
    // knots that are not uniform. The spans at its ends are 0.2 and 0.3.
    {
        const SurfGBS::Ribbon spline = bottomSpline({0, 0, 0, 0, 0.2, 0.45, 0.7, 1, 1, 1, 1});
        const auto spans = SurfGBS::end_knot_spans(spline);
        checkNear(spans[0], 0.2, 1e-12, "spline: first span");
        checkNear(spans[1], 0.3, 1e-12, "spline: last span");
        SurfGBS g;
        check(build(g, 0.0, 0.0, true, true, &spline), "build spline, restrict");
        check(g.num_sides[0] == 4 && g.num_segments[0][1] == 1, "spline: four sides, the bottom one ribbon");
        checkNear(g.h_widths[0][0][1], 0.2, 1e-12, "spline: side 0, next");
        checkNear(g.h_widths[0][2][0], 0.3, 1e-12, "spline: side 2, prev");
        checkRamps(g, 0, 0.2, "spline restrict");
        checkRamps(g, 2, 0.3, "spline restrict");
        // Without it: the automatic widths, as for any side.
        SurfGBS plain;
        check(build(plain, 0.0, 0.0, false, true, &spline), "build spline");
        check(std::abs(plain.h_widths[0][0][1] - 0.2) > 1e-3, "spline: the automatic width is another");
        checkRamps(plain, 0, plain.h_widths[0][0][1], "spline");
    }
    // Knots repeated at an end or inside make no span: the first span of
    // non-zero length counts. (Degree 3: a knot of multiplicity 3 inside.)
    {
        const SurfGBS::Ribbon spline = bottomSpline({0, 0, 0, 0, 0.25, 0.25, 0.25, 0.6, 1, 1, 1, 1});
        const auto spans = SurfGBS::end_knot_spans(spline);
        checkNear(spans[0], 0.25, 1e-12, "repeated knots: first span");
        checkNear(spans[1], 0.4, 1e-12, "repeated knots: last span");
        SurfGBS g;
        check(build(g, 0.0, 0.0, true, false, &spline), "build repeated knots, restrict");
        checkRamps(g, 0, 0.25, "repeated knots restrict");
        checkRamps(g, 2, 0.4, "repeated knots restrict");
        const auto bezier = SurfGBS::end_knot_spans(straightRibbon(0.0, 0.0, 1.0, 0.0));
        check(bezier[0] == 1.0 && bezier[1] == 1.0, "a Bezier ribbon: one span, the whole side");
    }
    // The implicit parameters read the same widths: restricted, they do
    // not depend on the h-widths being on, and differ from the automatic.
    {
        g_implicit = true;
        SurfGBS on, off, automatic;
        check(build(on, 1.0, 7.0, true, true) && build(off, 1.0, 7.0, true, false) && build(automatic, 1.0, 7.0, false, true),
              "build implicit");
        check(on.implicit_parameters_applied && off.implicit_parameters_applied && automatic.implicit_parameters_applied,
              "implicit parameters: applied");
        checkNear(on.h_widths[0][0][1], 1.0 / 3.0, 1e-12, "implicit, restrict: side 0, next");
        double same = 0.0, other = 0.0;
        const size_t n = std::min({on.h_coords.size(), off.h_coords.size(), automatic.h_coords.size()});
        check(n > 0 && on.h_coords.size() == off.h_coords.size(), "implicit: meshes");
        for (size_t v = 0; v < n; ++v) {
            for (size_t side = 0; side < 4; ++side) {
                same = std::max(same, std::abs(on.h_coords[v][0][side] - off.h_coords[v][0][side]));
                if (on.h_coords.size() == automatic.h_coords.size()) {
                    other = std::max(other, std::abs(on.h_coords[v][0][side] - automatic.h_coords[v][0][side]));
                }
            }
        }
        checkNear(same, 0.0, 0.0, "implicit, restrict: the same with h-widths on or off");
        check(other > 1e-3, "implicit: restricted is not automatic");
        g_implicit = false;
    }

    // A width of 1 is the whole neighbour: the parameters are those without
    // h-widths, bit for bit -- with restrict_params on Bezier sides (their
    // knot span is the whole side), and with widths of 1 set by hand.
    {
        const SurfGBS::Ribbon bezier = bottomSpline({0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0});
        SurfGBS none, restricted, manual;
        check(build(none, 0.0, 0.0, false, false, &bezier), "build Bezier, no widths");
        check(build(restricted, 0.0, 0.0, true, false, &bezier), "build Bezier, restrict");
        check(build(manual, 0.0, 0.0, false, true, &bezier), "build Bezier, h-widths");
        for (auto& widths : manual.h_widths[0]) { widths = {1.0, 1.0}; }
        check(manual.compute_local_parameters(), "Bezier, widths of 1: computed");
        for (const auto& widths : restricted.h_widths[0]) {
            check(widths[0] == 1.0 && widths[1] == 1.0, "Bezier, restrict: every width is 1");
        }
        const auto difference = [&](const SurfGBS& g) {
            double worst = 0.0;
            if (g.h_coords.size() != none.h_coords.size()) { return 1.0; }
            for (size_t v = 0; v < none.h_coords.size(); ++v) {
                for (size_t side = 0; side < 4; ++side) {
                    worst = std::max(worst, std::abs(g.h_coords[v][0][side] - none.h_coords[v][0][side]));
                    worst = std::max(worst, std::abs(g.s_coords[v][0][side] - none.s_coords[v][0][side]));
                }
            }
            return worst;
        };
        checkNear(difference(restricted), 0.0, 0.0, "Bezier, restrict: the parameters without widths");
        checkNear(difference(manual), 0.0, 0.0, "Bezier, widths of 1: the parameters without widths");
    }

    if (failures == 0) {
        std::cout << "h_widths_test: all checks passed" << std::endl;
        return 0;
    }
    std::cerr << "h_widths_test: " << failures << " check(s) failed" << std::endl;
    return 1;
}
