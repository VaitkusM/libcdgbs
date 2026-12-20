// Regression test: the cross_degree and drawback parameters.
//
// cross_degree sets the Bezier degree of the blend functions in the cross
// (h) direction; 0 takes the cross-degree of the input (the h-degree given
// for the side, else 2 * layers - 1). drawback is given per side (after
// merging) and makes the blends of a side reach zero at h = drawback by
// evaluating them at h / drawback. The surface is always the
// blend-normalized sum; where every blend is zero it is undefined, and
// the evaluation fails, leaving those vertices unevaluated.
//
// A cross-degree other than that of the input rescales the ribbons, so
// that the cross derivatives their layers define stay the same; this is
// checked against plain Bezier degree elevation.
//
// The blend functions are checked against an independent evaluation of
//   mu * N_col(s) * B_row^d(h / drawback of the side)
// on a 4 x 3 rectangle with two-layer cubic ribbons.

#include "libcdgbs/SurfGBS.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <iostream>
#include <limits>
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

// A straight cubic ribbon from (x0, y0) to (x1, y1) with `layers` rows;
// row k is offset by k * 0.3 to the left of the direction of travel (into
// a counterclockwise loop) and lifted to z = k * 0.5.
SurfGBS::Ribbon straightRibbon(double x0, double y0, double x1, double y1,
                               size_t layers = 2) {
    const double dx = x1 - x0, dy = y1 - y0;
    const double len = std::sqrt(dx * dx + dy * dy);
    const double nx = -dy / len, ny = dx / len;
    Geometry::PointVector cpts;
    for (size_t c = 0; c < 4; ++c) {
        const double u = double(c) / 3.0;
        const double x = x0 + u * dx, y = y0 + u * dy;
        for (size_t k = 0; k < layers; ++k) {
            cpts.push_back({x + 0.3 * k * nx, y + 0.3 * k * ny, 0.5 * k});
        }
    }
    const Geometry::DoubleVector knots_u{0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0};
    Geometry::DoubleVector knots_v(layers, 0.0);
    knots_v.insert(knots_v.end(), layers, 1.0);
    return SurfGBS::Ribbon(3, layers - 1, knots_u, knots_v, cpts);
}

std::vector<std::vector<SurfGBS::Ribbon>> rectangle(size_t layers = 2) {
    std::vector<std::vector<SurfGBS::Ribbon>> ribbons(1);
    ribbons[0].push_back(straightRibbon(0.0, 0.0, 4.0, 0.0, layers));
    ribbons[0].push_back(straightRibbon(4.0, 0.0, 4.0, 3.0, layers));
    ribbons[0].push_back(straightRibbon(4.0, 3.0, 0.0, 3.0, layers));
    ribbons[0].push_back(straightRibbon(0.0, 3.0, 0.0, 0.0, layers));
    return ribbons;
}

using Drawbacks = std::vector<std::vector<double>>; // [loop][side]

SurfGBS::InputParams params(size_t cross_degree, const Drawbacks& drawback = {}) {
    SurfGBS::InputParams p;
    // The blends are checked against the corner weights (get_mu).
    p.base_refined_mu = false;
    // Merged sides are compared with the ribbons they were made of, piece
    // by piece: the merge that keeps every column.
    p.merge_continuity = 0;
    p.target_length = 0.26;
    p.cross_degree = cross_degree;
    p.drawback = drawback;
    return p;
}

void checkDrawbacks(const SurfGBS& g, const Drawbacks& expected, const std::string& label) {
    check(g.drawback == expected, label + ": stored drawbacks");
}

bool evaluate(SurfGBS& g) {
    return g.compute_domain_boundary() && g.compute_domain_mesh() &&
           g.compute_local_parameters() && g.compute_blend_functions() &&
           g.evaluate_mesh(g.meshSurface, true, SurfGBS::GBS);
}

double bernstein(size_t d, size_t k, double t) {
    if (k > d) { return 0.0; }
    double binom = 1.0;
    for (size_t i = 0; i < k; ++i) { binom = binom * double(d - i) / double(i + 1); }
    return binom * std::pow(t, double(k)) * std::pow(1.0 - t, double(d - k));
}

// Checks every blend function and surface point of an evaluated patch
// against the definition, for the expected cross-degree d and the expected
// drawback of each side of loop 0 (0: none; empty: none anywhere).
// Returns the number of vertices where all blends vanish; these must have
// been left at their domain position.
size_t checkPatch(const SurfGBS& g, size_t d, std::vector<double> drawbacks, const std::string& label) {
    drawbacks.resize(g.num_sides[0], 0.0);
    double worst_blend = 0.0, worst_point = 0.0, worst_beyond = 0.0;
    bool finite = true;
    size_t uncovered = 0;
    for (const auto v : g.meshDomain.vertices()) {
        Eigen::Vector3d pt = Eigen::Vector3d::Zero();
        double sum = 0.0;
        for (size_t side = 0; side < g.num_sides[0]; ++side) {
            const auto& rib = g.ribbons[0][side];
            const double s = std::min(std::max(g.s_coords[v.idx()][0][side], 0.0), 1.0);
            // As in the library: a deformed side has its own h values.
            const auto& hs = g.side_deformed[0][side] ? g.h_coords_deformed : g.h_coords;
            const double h = std::min(std::max(hs[v.idx()][0][side], 0.0), 1.0);
            const double drawback = drawbacks[side];
            const double t = drawback > 0.0 ? std::min(h / drawback, 1.0) : h;
            const auto& Bu = rib.basisU();
            const size_t span = Bu.findSpan(s);
            Geometry::DoubleVector Bs;
            Bu.basisFunctions(span, s, Bs);
            for (size_t row = 0; row < g.num_rows[0][side]; ++row) {
                for (size_t col = 0; col < g.num_cols[0][side]; ++col) {
                    double expected = 0.0;
                    if (col + Bu.degree() >= span && col <= span) {
                        expected = g.get_mu(v, 0, side, row, col) *
                                   Bs[col + Bu.degree() - span] * bernstein(d, row, t);
                    }
                    const double actual = g.blend_functions[v.idx()][0][side][row][col];
                    worst_blend = std::max(worst_blend, std::abs(actual - expected));
                    if (drawback > 0.0 && h >= drawback) {
                        worst_beyond = std::max(worst_beyond, std::abs(actual));
                    }
                    const auto cp = rib.controlPoint(col, row);
                    pt += expected * Eigen::Vector3d(cp[0], cp[1], cp[2]);
                    sum += expected;
                }
            }
        }
        if (sum == 0.0) {
            ++uncovered;
            const auto q = g.meshDomain.point(g.meshDomain.vertex_handle(v.idx()));
            pt = Eigen::Vector3d(q[0], q[1], q[2]);
        }
        else {
            pt /= sum;
        }
        const auto p = g.meshSurface.point(g.meshSurface.vertex_handle(v.idx()));
        for (int c = 0; c < 3; ++c) {
            finite = finite && std::isfinite(p[c]);
            worst_point = std::max(worst_point, std::abs(p[c] - pt[c]));
        }
    }
    checkNear(worst_blend, 0.0, 1e-12, label + ": blend functions");
    checkNear(worst_point, 0.0, 1e-10, label + ": surface points");
    checkNear(worst_beyond, 0.0, 0.0, label + ": blends beyond the drawback");
    check(finite, label + ": finite surface");

    // The ribbon boundaries are interpolated whatever the parameters.
    double worst_boundary = 0.0;
    for (size_t side = 0; side < g.num_sides[0]; ++side) {
        const auto& vertices = g.domain_boundary_vertices[0][side];
        const auto& points = g.boundary_points[0][side];
        check(vertices.size() == points.size(), label + ": boundary sample counts");
        for (size_t i = 0; i < vertices.size() && i < points.size(); ++i) {
            const auto p = g.meshSurface.point(g.meshSurface.vertex_handle(vertices[i].idx()));
            for (int c = 0; c < 3; ++c) {
                worst_boundary = std::max(worst_boundary, std::abs(p[c] - points[i][c]));
            }
        }
    }
    checkNear(worst_boundary, 0.0, 1e-9, label + ": boundary interpolation");
    return uncovered;
}

Eigen::Vector3d cp(const SurfGBS::Ribbon& rib, size_t col, size_t row) {
    const auto p = rib.controlPoint(col, row);
    return Eigen::Vector3d(p[0], p[1], p[2]);
}

// A ribbon with distinct, non-degenerate layers (no pattern for the
// rescaling to hide behind).
SurfGBS::Ribbon wavyRibbon(size_t layers) {
    SurfGBS::Ribbon rib = straightRibbon(0.0, 0.0, 4.0, 1.0, layers);
    for (size_t col = 0; col < 4; ++col) {
        for (size_t row = 0; row < layers; ++row) {
            const double c = double(col), r = double(row);
            rib.controlPoint(col, row) = rib.controlPoint(col, row) +
                Geometry::Vector3D(0.11 * r * r * (c + 1.0), 0.07 * r * c - 0.2 * r * r * r, 0.3 * std::sin(1.7 * r + c));
        }
    }
    return rib;
}

// The first rows of the control points of a Bezier curve after raising
// its degree from n to m, one degree at a time (the first rows of the
// result depend only on the first rows of the curve).
std::vector<Eigen::Vector3d> elevatedRows(std::vector<Eigen::Vector3d> rows, size_t n, size_t m) {
    const size_t kept = rows.size();
    for (size_t degree = n; degree < m; ++degree) {
        std::vector<Eigen::Vector3d> raised(kept);
        raised[0] = rows[0];
        for (size_t i = 1; i < kept; ++i) {
            const double a = double(i) / double(degree + 1);
            raised[i] = a * rows[i - 1] + (1.0 - a) * rows[i];
        }
        rows = raised;
    }
    return rows;
}

// Largest deviation of the rows of `actual` from those of `original`
// raised from the degree n to m >= n.
double elevationError(const SurfGBS::Ribbon& original, const SurfGBS::Ribbon& actual, size_t n, size_t m) {
    double worst = 0.0;
    const auto ncp = original.numControlPoints();
    for (size_t col = 0; col < ncp[0]; ++col) {
        std::vector<Eigen::Vector3d> rows;
        for (size_t row = 0; row < ncp[1]; ++row) { rows.push_back(cp(original, col, row)); }
        const auto expected = elevatedRows(rows, n, m);
        for (size_t row = 0; row < ncp[1]; ++row) {
            worst = std::max(worst, (cp(actual, col, row) - expected[row]).norm());
        }
    }
    return worst;
}

double ribbonDifference(const SurfGBS::Ribbon& a, const SurfGBS::Ribbon& b) {
    double worst = 0.0;
    const auto ncp = a.numControlPoints();
    if (ncp != b.numControlPoints()) { return std::numeric_limits<double>::infinity(); }
    for (size_t col = 0; col < ncp[0]; ++col) {
        for (size_t row = 0; row < ncp[1]; ++row) {
            worst = std::max(worst, (cp(a, col, row) - cp(b, col, row)).norm());
        }
    }
    return worst;
}

// Largest deviation of row 1 from row 0 + factor * (row 1 - row 0 of
// `original`), over the columns [col0, col1) of `actual`, which
// correspond to the columns from `original_col0` on of `original`; row 0
// must be unchanged.
double twoLayerError(const SurfGBS::Ribbon& original, const SurfGBS::Ribbon& actual, double factor,
                     size_t col0 = 0, size_t col1 = 4, size_t original_col0 = 0) {
    double worst = 0.0;
    for (size_t col = col0; col < col1; ++col) {
        const size_t oc = original_col0 + (col - col0);
        const Eigen::Vector3d p0 = cp(original, oc, 0), p1 = cp(original, oc, 1);
        worst = std::max(worst, (cp(actual, col, 0) - p0).norm());
        worst = std::max(worst, (cp(actual, col, 1) - (p0 + factor * (p1 - p0))).norm());
    }
    return worst;
}

void checkDegrees(const SurfGBS& g, const std::vector<size_t>& expected, const std::string& label) {
    check(g.deg_h.size() == 1 && g.deg_h[0] == expected, label + ": cross-degrees");
}

} // namespace

int main() {
    { // Defaults: the cross-degree of the input (2 * layers - 1), no drawback.
        SurfGBS g;
        g.load_ribbons(rectangle(), params(0));
        checkDegrees(g, {3, 3, 3, 3}, "defaults");
        checkDrawbacks(g, {{0.0, 0.0, 0.0, 0.0}}, "defaults");
        check(!g.has_drawback(), "defaults: has_drawback");
        check(evaluate(g), "defaults: evaluation");
        const size_t uncovered = checkPatch(g, 3, {}, "defaults");
        check(uncovered == 0, "defaults: blends cover the domain");
    }

    { // An explicit cross-degree.
        SurfGBS g;
        g.load_ribbons(rectangle(), params(5));
        checkDegrees(g, {5, 5, 5, 5}, "cross-degree 5");
        check(evaluate(g), "cross-degree 5: evaluation");
        checkPatch(g, 5, {}, "cross-degree 5");
    }

    { // Cross-degrees given with the input, and their override.
        const std::vector<std::vector<size_t>> given{{4, 4, 4, 4}};
        SurfGBS g;
        g.load_ribbons(rectangle(), params(0), given);
        checkDegrees(g, {4, 4, 4, 4}, "input cross-degree 4");
        check(evaluate(g), "input cross-degree 4: evaluation");
        checkPatch(g, 4, {}, "input cross-degree 4");

        SurfGBS overridden;
        overridden.load_ribbons(rectangle(), params(5), given);
        checkDegrees(overridden, {5, 5, 5, 5}, "input cross-degree overridden");

        // 0 marks a side without a given degree; mismatched shapes are ignored.
        SurfGBS partial;
        partial.load_ribbons(rectangle(), params(0), {{4, 0, 6, 0}});
        checkDegrees(partial, {4, 3, 6, 3}, "partially given cross-degrees");
        SurfGBS mismatched;
        mismatched.load_ribbons(rectangle(), params(0), {{4, 4}});
        checkDegrees(mismatched, {3, 3, 3, 3}, "mismatched cross-degrees");
    }

    { // Three layers: 2 * layers - 1 = 5 by default.
        SurfGBS g;
        g.load_ribbons(rectangle(3), params(0));
        checkDegrees(g, {5, 5, 5, 5}, "three layers");
        // The stored cross derivatives are 2 * (layer 1 - layer 0).
        checkNear(g.cross_derivative_scale(0, 0), 5.0 / 2.0, 1e-15, "three layers: derivative scale");
        SurfGBS h;
        h.load_ribbons(rectangle(3), params(6, {{0.25, 0.0, 0.5, 1.0}}));
        checkNear(h.cross_derivative_scale(0, 0), 6.0 / 2.0 / 0.25, 1e-15,
                  "three layers, drawback 0.25: derivative scale");
        checkNear(h.cross_derivative_scale(0, 1), 6.0 / 2.0, 1e-15,
                  "three layers, no drawback: derivative scale");
        checkNear(h.cross_derivative_scale(0, 2), 6.0 / 2.0 / 0.5, 1e-15,
                  "three layers, drawback 0.5: derivative scale");
        checkNear(h.cross_derivative_scale(0, 3), 6.0 / 2.0, 1e-15,
                  "three layers, drawback 1: derivative scale");
    }

    { // Smooth corners are merged: input cross-degrees follow the merging,
      // and the drawbacks refer to the sides after it.
        std::vector<std::vector<SurfGBS::Ribbon>> ribbons(1);
        ribbons[0].push_back(straightRibbon(0.0, 1.0, 0.0, 0.0));
        ribbons[0].push_back(straightRibbon(0.0, 0.0, 3.0, 0.0));
        ribbons[0].push_back(straightRibbon(3.0, 0.0, 6.0, 0.0));
        ribbons[0].push_back(straightRibbon(6.0, 0.0, 9.0, 0.0));
        ribbons[0].push_back(straightRibbon(9.0, 0.0, 9.0, 1.0));
        ribbons[0].push_back(straightRibbon(9.0, 1.0, 0.0, 1.0));
        SurfGBS g;
        g.load_ribbons(ribbons, params(0, {{0.2, 0.4, 0.6, 0.8}}), {{3, 4, 4, 4, 6, 5}});
        check(g.num_sides[0] == 4, "merged: side count");
        checkDegrees(g, {3, 4, 6, 5}, "merged");
        checkDrawbacks(g, {{0.2, 0.4, 0.6, 0.8}}, "merged");

        // One value per input ribbon does not match the merged sides.
        SurfGBS per_ribbon;
        per_ribbon.load_ribbons(ribbons, params(0, {{0.2, 0.4, 0.4, 0.4, 0.6, 0.8}}));
        checkDrawbacks(per_ribbon, {{0.0, 0.0, 0.0, 0.0}}, "merged, one drawback per ribbon");
        check(!per_ribbon.has_drawback(), "merged, one drawback per ribbon: has_drawback");

        // Without merging the same list is one value per side.
        SurfGBS::InputParams unmerged = params(0, {{0.2, 0.4, 0.4, 0.4, 0.6, 0.8}});
        unmerged.merge_smooth_corners = false;
        SurfGBS separate;
        separate.load_ribbons(ribbons, unmerged);
        checkDrawbacks(separate, {{0.2, 0.4, 0.4, 0.4, 0.6, 0.8}}, "unmerged");
    }

    { // The same drawback on every side: the blends reach zero at h = drawback.
        // By symmetry h is about 0.5 for every side in the middle of the
        // rectangle, so a drawback of 0.3 leaves a region without blends.
        const double drawback = 0.3;
        SurfGBS g;
        g.load_ribbons(rectangle(), params(0, {{drawback, drawback, drawback, drawback}}));
        checkDrawbacks(g, {{drawback, drawback, drawback, drawback}}, "drawback 0.3");
        check(g.has_drawback(), "drawback 0.3: has_drawback");
        checkNear(g.blend_h(0, 0, 0.15), 0.5, 1e-15, "drawback: blend_h inside");
        checkNear(g.blend_h(0, 0, 0.3), 1.0, 0.0, "drawback: blend_h at the drawback");
        checkNear(g.blend_h(0, 0, 0.8), 1.0, 0.0, "drawback: blend_h beyond");
        checkNear(g.cross_derivative_scale(0, 0), 3.0 / drawback, 1e-15, "drawback: derivative scale");

        // The default central control point: the mean of the innermost layer.
        Eigen::Vector3d mean = Eigen::Vector3d::Zero();
        size_t count = 0;
        const auto input_ribbons = rectangle();
        for (const auto& rib : input_ribbons[0]) {
            for (size_t col = 0; col < 4; ++col) {
                const auto cp = rib.controlPoint(col, 1);
                mean += Eigen::Vector3d(cp[0], cp[1], cp[2]);
                ++count;
            }
        }
        mean /= double(count);
        checkNear((g.central_control_point - mean).norm(), 0.0, 1e-12, "drawback: default central point");

        // The middle of the 4 x 3 rectangle is beyond every side's
        // drawback: the surface is undefined there, the evaluation fails
        // and leaves those vertices where they were.
        check(!evaluate(g), "drawback 0.3: evaluation fails without coverage");
        const size_t uncovered =
            checkPatch(g, 3, {drawback, drawback, drawback, drawback}, "drawback 0.3");
        check(uncovered > 0, "drawback: region beyond all blends");

        // With one side freed the blends cover the domain again.
        check(g.set_drawback({{drawback, drawback, drawback, 0.0}}), "drawback: one side freed");
        check(g.compute_blend_functions() && g.evaluate_mesh(g.meshSurface, true, SurfGBS::GBS),
              "drawback: evaluation with one side freed");
        check(checkPatch(g, 3, {drawback, drawback, drawback, 0.0}, "drawback 0.3, one side freed") == 0,
              "drawback: one side without drawback covers the domain");
    }

    { // A different drawback on every side, one of them none (0) and one
      // the full extent (1); with an explicit cross-degree and a given
      // central point.
        const std::vector<double> drawbacks{0.3, 0.0, 0.6, 1.0};
        const Eigen::Vector3d central(2.0, 1.5, 0.75);
        SurfGBS g;
        g.load_ribbons(rectangle(), params(4, {drawbacks}), {}, &central);
        checkDegrees(g, {4, 4, 4, 4}, "per-side drawbacks, degree 4");
        checkDrawbacks(g, {drawbacks}, "per-side drawbacks");
        check(g.has_drawback(), "per-side drawbacks: has_drawback");
        checkNear((g.central_control_point - central).norm(), 0.0, 0.0, "given central point");
        checkNear(g.blend_h(0, 0, 0.15), 0.5, 1e-15, "per-side: blend_h, drawback 0.3");
        checkNear(g.blend_h(0, 1, 0.15), 0.15, 0.0, "per-side: blend_h, no drawback");
        checkNear(g.blend_h(0, 2, 0.15), 0.25, 1e-15, "per-side: blend_h, drawback 0.6");
        checkNear(g.blend_h(0, 3, 0.15), 0.15, 0.0, "per-side: blend_h, drawback 1");
        checkNear(g.blend_h(0, 2, 0.7), 1.0, 0.0, "per-side: blend_h beyond 0.6");
        checkNear(g.blend_h(0, 1, 0.7), 0.7, 0.0, "per-side: blend_h, no drawback, 0.7");
        check(evaluate(g), "per-side drawbacks: evaluation");
        checkPatch(g, 4, drawbacks, "per-side drawbacks");

        // Changed after loading: takes effect from compute_blend_functions on.
        const std::vector<double> changed{0.0, 0.5, 0.0, 0.0};
        check(g.set_drawback({changed}), "set_drawback");
        checkDrawbacks(g, {changed}, "set_drawback");
        check(g.compute_blend_functions() && g.evaluate_mesh(g.meshSurface, true, SurfGBS::GBS),
              "set_drawback: evaluation");
        checkPatch(g, 4, changed, "set_drawback");

        check(g.set_uniform_drawback(0.7), "set_uniform_drawback");
        checkDrawbacks(g, {{0.7, 0.7, 0.7, 0.7}}, "set_uniform_drawback");
        check(g.compute_blend_functions() && g.evaluate_mesh(g.meshSurface, true, SurfGBS::GBS),
              "set_uniform_drawback: evaluation");
        checkPatch(g, 4, {0.7, 0.7, 0.7, 0.7}, "set_uniform_drawback");

        // A list of the wrong shape changes nothing.
        check(!g.set_drawback({{0.1, 0.1}}), "set_drawback: too few sides");
        check(!g.set_drawback({{0.1, 0.1, 0.1, 0.1}, {0.1}}), "set_drawback: too many loops");
        check(!g.set_drawback({}), "set_drawback: empty");
        checkDrawbacks(g, {{0.7, 0.7, 0.7, 0.7}}, "set_drawback: wrong shape");

        // Back to none: the blend-normalized surface again.
        check(g.set_uniform_drawback(0.0), "set_uniform_drawback(0)");
        check(!g.has_drawback(), "set_uniform_drawback(0): has_drawback");
        check(g.compute_blend_functions() && g.evaluate_mesh(g.meshSurface, true, SurfGBS::GBS),
              "no drawback again: evaluation");
        checkPatch(g, 4, {}, "no drawback again");
    }

    { // Invalid drawbacks mean none for their side (a warning is printed).
        const double nan = std::numeric_limits<double>::quiet_NaN();
        SurfGBS g;
        g.load_ribbons(rectangle(), params(0, {{-0.2, 1.5, nan, 0.4}}));
        checkDrawbacks(g, {{0.0, 0.0, 0.0, 0.4}}, "invalid drawbacks");
        checkNear(g.blend_h(0, 0, 0.3), 0.3, 0.0, "invalid drawback: blend_h");
        checkNear(g.blend_h(0, 3, 0.3), 0.75, 1e-15, "valid drawback next to invalid ones: blend_h");
        check(!g.set_drawback({{0.1, 0.2, 2.0, 0.4}}), "set_drawback: invalid value");
        checkDrawbacks(g, {{0.1, 0.2, 0.0, 0.4}}, "set_drawback: invalid value");
        check(!g.set_uniform_drawback(-1.0), "set_uniform_drawback: invalid value");
        checkDrawbacks(g, {{0.0, 0.0, 0.0, 0.0}}, "set_uniform_drawback: invalid value");

        // The member is public: values written into it directly are
        // treated the same way, and sides beyond it have no drawback.
        g.drawback = {{nan, 7.0}};
        checkNear(g.side_drawback(0, 0), 0.0, 0.0, "direct NaN");
        checkNear(g.side_drawback(0, 1), 0.0, 0.0, "direct out of range");
        checkNear(g.side_drawback(0, 3), 0.0, 0.0, "direct, missing side");
        checkNear(g.side_drawback(2, 0), 0.0, 0.0, "direct, missing loop");
        check(!g.has_drawback(), "direct invalid values: has_drawback");
    }

    { // A list of the wrong shape given to load_ribbons is ignored.
        SurfGBS g;
        g.load_ribbons(rectangle(), params(0, {{0.3, 0.3}}));
        checkDrawbacks(g, {{0.0, 0.0, 0.0, 0.0}}, "wrong shape");
        // Loading again resets earlier drawbacks.
        g.load_ribbons(rectangle(), params(0, {{0.3, 0.3, 0.3, 0.3}}));
        checkDrawbacks(g, {{0.3, 0.3, 0.3, 0.3}}, "reload with drawbacks");
        g.load_ribbons(rectangle(), params(0));
        checkDrawbacks(g, {{0.0, 0.0, 0.0, 0.0}}, "reload without drawbacks");
    }

    { // rescale_ribbon against Bezier degree elevation.
        for (size_t layers = 2; layers <= 4; ++layers) {
            const std::string label = "rescale, " + std::to_string(layers) + " layers";
            const auto rib = wavyRibbon(layers);
            const size_t n = 2 * layers - 1;
            for (size_t m = n; m <= n + 4; ++m) {
                const auto raised = SurfGBS::rescale_ribbon(rib, n, m);
                checkNear(elevationError(rib, raised, n, m), 0.0, 1e-12,
                          label + ": " + std::to_string(n) + " to " + std::to_string(m));
                // Lowering the degree again is the inverse.
                checkNear(ribbonDifference(SurfGBS::rescale_ribbon(raised, m, n), rib), 0.0, 1e-12,
                          label + ": " + std::to_string(m) + " back to " + std::to_string(n));
            }
            // Lowering first: the original is the elevation of the result.
            const auto lowered = SurfGBS::rescale_ribbon(rib, n, layers);
            checkNear(elevationError(lowered, rib, layers, n), 0.0, 1e-11, label + ": lowered");
            // The same degree, or an unknown one, changes nothing at all.
            checkNear(ribbonDifference(SurfGBS::rescale_ribbon(rib, n, n), rib), 0.0, 0.0, label + ": same degree");
            checkNear(ribbonDifference(SurfGBS::rescale_ribbon(rib, 0, n), rib), 0.0, 0.0, label + ": from 0");
            checkNear(ribbonDifference(SurfGBS::rescale_ribbon(rib, n, 0), rib), 0.0, 0.0, label + ": to 0");
        }
        const auto rib = wavyRibbon(2);
        checkNear(twoLayerError(rib, SurfGBS::rescale_ribbon(rib, 3, 5), 3.0 / 5.0), 0.0, 1e-14, "rescale: 3 to 5");
        checkNear(twoLayerError(rib, SurfGBS::rescale_ribbon(rib, 5, 3), 5.0 / 3.0), 0.0, 1e-14, "rescale: 5 to 3");
    }

    { // A requested cross-degree rescales the loaded ribbons from the
      // cross-degree of the input: 2 * layers - 1, or as given.
        const auto input = rectangle();
        SurfGBS plain;
        plain.load_ribbons(input, params(0));
        SurfGBS same;
        same.load_ribbons(input, params(3));
        SurfGBS g;
        g.load_ribbons(input, params(5));
        for (size_t side = 0; side < 4; ++side) {
            const std::string label = "side " + std::to_string(side);
            checkNear(ribbonDifference(plain.ribbons[0][side], input[0][side]), 0.0, 0.0,
                      "no request: ribbons as given, " + label);
            checkNear(ribbonDifference(same.ribbons[0][side], input[0][side]), 0.0, 0.0,
                      "the degree of the input requested: ribbons as given, " + label);
            checkNear(twoLayerError(input[0][side], g.ribbons[0][side], 3.0 / 5.0), 0.0, 1e-14,
                      "cross-degree 5 from 3: ribbons, " + label);
            checkNear(g.input_ribbon_scale(0, side), 5.0 / 3.0, 1e-15, "cross-degree 5 from 3: input scale, " + label);
            checkNear(plain.input_ribbon_scale(0, side), 1.0, 0.0, "no request: input scale, " + label);
        }
        check(g.input_cross_degree(0, 0) == 3, "cross-degree 5: input cross-degree");

        // The cross derivative on the boundary (the stored one times
        // cross_derivative_scale) does not depend on the cross-degree.
        check(plain.compute_domain_boundary() && g.compute_domain_boundary(), "rescaled: boundary");
        double worst = 0.0, largest = 0.0;
        for (size_t side = 0; side < 4; ++side) {
            const auto& a = plain.boundary_crossderivatives[0][side];
            const auto& b = g.boundary_crossderivatives[0][side];
            check(a.size() == b.size() && !a.empty(), "rescaled: boundary sample counts");
            for (size_t i = 0; i < a.size() && i < b.size(); ++i) {
                const Eigen::Vector3d da = plain.cross_derivative_scale(0, side) * a[i];
                const Eigen::Vector3d db = g.cross_derivative_scale(0, side) * b[i];
                worst = std::max(worst, (da - db).norm());
                largest = std::max(largest, da.norm());
            }
        }
        check(largest > 1.0, "rescaled: non-trivial cross derivatives");
        checkNear(worst, 0.0, 1e-12, "rescaled: boundary cross derivatives unchanged");

        // The evaluated patch is that of the rescaled ribbons.
        check(evaluate(g), "rescaled: evaluation");
        checkPatch(g, 5, {}, "rescaled, cross-degree 5");

        // Given degrees, some of them not (0: 2 * layers - 1 = 3).
        SurfGBS partial;
        partial.load_ribbons(input, params(5), {{4, 0, 6, 5}});
        checkDegrees(partial, {5, 5, 5, 5}, "partially given, cross-degree 5");
        const double factors[4] = {4.0 / 5.0, 3.0 / 5.0, 6.0 / 5.0, 1.0};
        for (size_t side = 0; side < 4; ++side) {
            checkNear(twoLayerError(input[0][side], partial.ribbons[0][side], factors[side]), 0.0, 1e-14,
                      "partially given, cross-degree 5: ribbons, side " + std::to_string(side));
        }
        checkNear(ribbonDifference(partial.ribbons[0][3], input[0][3]), 0.0, 0.0,
                  "given degree equal to the request: ribbon as given");

        // Loading again starts from the given ribbons.
        g.load_ribbons(input, params(0));
        checkNear(ribbonDifference(g.ribbons[0][0], input[0][0]), 0.0, 0.0, "reload without a request");

        // Three layers, from 2 * layers - 1 = 5.
        const auto input3 = rectangle(3);
        SurfGBS three;
        three.load_ribbons(input3, params(7));
        for (size_t side = 0; side < 4; ++side) {
            checkNear(elevationError(input3[0][side], three.ribbons[0][side], 5, 7), 0.0, 1e-12,
                      "three layers, cross-degree 7: ribbons, side " + std::to_string(side));
        }
        check(evaluate(three), "three layers, cross-degree 7: evaluation");
        checkPatch(three, 7, {}, "three layers, cross-degree 7");
    }

    { // Merged ribbons of different cross-degrees: the side takes that of
      // its first ribbon, the others are rescaled to it.
        std::vector<std::vector<SurfGBS::Ribbon>> ribbons(1);
        ribbons[0].push_back(straightRibbon(0.0, 1.0, 0.0, 0.0));
        ribbons[0].push_back(straightRibbon(0.0, 0.0, 3.0, 0.0));
        ribbons[0].push_back(straightRibbon(3.0, 0.0, 6.0, 0.0));
        ribbons[0].push_back(straightRibbon(6.0, 0.0, 9.0, 0.0));
        ribbons[0].push_back(straightRibbon(9.0, 0.0, 9.0, 1.0));
        ribbons[0].push_back(straightRibbon(9.0, 1.0, 0.0, 1.0));
        const std::vector<std::vector<size_t>> given{{3, 4, 6, 0, 6, 5}};
        SurfGBS g;
        g.load_ribbons(ribbons, params(0), given);
        check(g.num_sides[0] == 4, "mixed merge: side count");
        checkDegrees(g, {3, 4, 6, 5}, "mixed merge");
        // The merged side: ribbon 1 in the columns 0-3, then the columns
        // 1-3 of the ribbons 2 (degree 6) and 3 (not given: 3).
        check(g.ribbons[0][1].numControlPoints()[0] == 10, "mixed merge: columns");
        checkNear(twoLayerError(ribbons[0][1], g.ribbons[0][1], 1.0, 0, 4, 0), 0.0, 0.0, "mixed merge: first ribbon");
        checkNear(twoLayerError(ribbons[0][2], g.ribbons[0][1], 6.0 / 4.0, 4, 7, 1), 0.0, 1e-14, "mixed merge: second ribbon");
        checkNear(twoLayerError(ribbons[0][3], g.ribbons[0][1], 3.0 / 4.0, 7, 10, 1), 0.0, 1e-14, "mixed merge: third ribbon");
        checkNear(ribbonDifference(g.ribbons[0][0], ribbons[0][0]), 0.0, 0.0, "mixed merge: unmerged side 0");
        checkNear(ribbonDifference(g.ribbons[0][2], ribbons[0][4]), 0.0, 0.0, "mixed merge: unmerged side 2");

        // With a requested cross-degree every ribbon is rescaled to it.
        SurfGBS requested;
        requested.load_ribbons(ribbons, params(5), given);
        checkDegrees(requested, {5, 5, 5, 5}, "mixed merge, cross-degree 5");
        checkNear(twoLayerError(ribbons[0][1], requested.ribbons[0][1], 4.0 / 5.0, 0, 4, 0), 0.0, 1e-14,
                  "mixed merge, cross-degree 5: first ribbon");
        checkNear(twoLayerError(ribbons[0][2], requested.ribbons[0][1], 6.0 / 5.0, 4, 7, 1), 0.0, 1e-14,
                  "mixed merge, cross-degree 5: second ribbon");
        checkNear(twoLayerError(ribbons[0][3], requested.ribbons[0][1], 3.0 / 5.0, 7, 10, 1), 0.0, 1e-14,
                  "mixed merge, cross-degree 5: third ribbon");
        checkNear(twoLayerError(ribbons[0][0], requested.ribbons[0][0], 3.0 / 5.0), 0.0, 1e-14,
                  "mixed merge, cross-degree 5: side 0");
        checkNear(twoLayerError(ribbons[0][5], requested.ribbons[0][3], 1.0), 0.0, 0.0,
                  "mixed merge, cross-degree 5: side 3");
        // Scaled back to the input, the merged side is that of the
        // merge without a request.
        check(requested.input_cross_degree(0, 1) == 4, "mixed merge, cross-degree 5: input cross-degree");
        checkNear(ribbonDifference(SurfGBS::rescale_ribbon(requested.ribbons[0][1], 5, 4), g.ribbons[0][1]), 0.0, 1e-14,
                  "mixed merge, cross-degree 5: scaled back");

        // Without merging nothing is rescaled.
        SurfGBS::InputParams unmerged = params(0);
        unmerged.merge_smooth_corners = false;
        SurfGBS separate;
        separate.load_ribbons(ribbons, unmerged, given);
        checkDegrees(separate, {3, 4, 6, 3, 6, 5}, "mixed, unmerged");
        for (size_t side = 0; side < 6; ++side) {
            checkNear(ribbonDifference(separate.ribbons[0][side], ribbons[0][side]), 0.0, 0.0,
                      "mixed, unmerged: ribbon " + std::to_string(side));
        }
    }

    { // The same when the last ribbon merges with the first: the side
      // takes the cross-degree of the last one, which comes first in it.
        std::vector<std::vector<SurfGBS::Ribbon>> ribbons(1);
        ribbons[0].push_back(straightRibbon(4.5, 0.0, 9.0, 0.0));
        ribbons[0].push_back(straightRibbon(9.0, 0.0, 9.0, 3.0));
        ribbons[0].push_back(straightRibbon(9.0, 3.0, 0.0, 3.0));
        ribbons[0].push_back(straightRibbon(0.0, 3.0, 0.0, 0.0));
        ribbons[0].push_back(straightRibbon(0.0, 0.0, 4.5, 0.0));
        SurfGBS g;
        g.load_ribbons(ribbons, params(0), {{6, 4, 4, 4, 4}});
        check(g.num_sides[0] == 4, "wrap-around merge: side count");
        checkDegrees(g, {4, 4, 4, 4}, "wrap-around merge");
        check(g.ribbons[0][0].numControlPoints()[0] == 7, "wrap-around merge: columns");
        checkNear(twoLayerError(ribbons[0][4], g.ribbons[0][0], 1.0, 0, 4, 0), 0.0, 0.0, "wrap-around merge: last ribbon");
        checkNear(twoLayerError(ribbons[0][0], g.ribbons[0][0], 6.0 / 4.0, 4, 7, 1), 0.0, 1e-14, "wrap-around merge: first ribbon");
        check(evaluate(g), "wrap-around merge: evaluation");
        checkPatch(g, 4, {}, "wrap-around merge");
    }

    { // The .mgbs h-degree is written and read back as the input cross-degree.
        const std::string path = "blend_params_test_tmp.mgbs";
        SurfGBS g;
        g.load_ribbons(rectangle(), params(5));
        check(g.writeMGBS(path), "mgbs: write");
        SurfGBS as_stored;
        check(as_stored.readMGBS(path, params(0)), "mgbs: read");
        checkDegrees(as_stored, {5, 5, 5, 5}, "mgbs: stored h-degree");
        SurfGBS overridden;
        check(overridden.readMGBS(path, params(4)), "mgbs: read with override");
        checkDegrees(overridden, {4, 4, 4, 4}, "mgbs: overridden h-degree");
        // The file holds the ribbons rescaled to its h-degree (3 to 5);
        // the override rescales those (5 to 4).
        const auto input = rectangle();
        for (size_t side = 0; side < 4; ++side) {
            const std::string label = "side " + std::to_string(side);
            checkNear(twoLayerError(input[0][side], g.ribbons[0][side], 3.0 / 5.0), 0.0, 1e-14, "mgbs: written ribbons, " + label);
            checkNear(ribbonDifference(as_stored.ribbons[0][side], g.ribbons[0][side]), 0.0, 1e-9, "mgbs: stored ribbons, " + label);
            checkNear(twoLayerError(input[0][side], overridden.ribbons[0][side], 3.0 / 4.0), 0.0, 1e-9,
                      "mgbs: overridden ribbons, " + label);
        }
        std::remove(path.c_str());
    }

    if (failures == 0) {
        std::cout << "blend_params_test: all checks passed" << std::endl;
        return 0;
    }
    std::cerr << "blend_params_test: " << failures << " check(s) failed" << std::endl;
    return 1;
}
