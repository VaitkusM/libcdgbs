// Regression test: the base patch, the base-refined weights and the
// Displacement GBS patch (src/BaseRefinement.cpp).
//
// The test patches are squares [0, 10]^2 of four ribbons with two layers;
// side 0 (y = 0) varies: a cubic Bezier ribbon, the same with knots
// inserted, a cubic B-spline that is not one polynomial, a quadratic
// B-spline, a quadratic Bezier.
//
// Checked: that the options change nothing for Bezier ribbons; the base and
// the refinement matrix; that the weights of a layer add up to those of the
// base, sum_j (R mu)_j N_j = sum_b mu_b B_b; the Displacement patch against
// its definition, term by term; that both options interpolate the ribbons;
// the two kinds of base; the base by knot removal for a low degree; the
// degree elevation of ribbons with too few columns; and that with the
// base-refined weights the blend sum is that of the template's exterior
// functions (the premise of the Hybrid GBS patch).

#include "libcdgbs/MedialTemplate.hpp"
#include "libcdgbs/SurfGBS.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <string>
#include <vector>

namespace {

using libcdgbs::Mesh;
using libcdgbs::SurfGBS;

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

double bernstein(size_t n, size_t k, double t) {
    double c = 1.0;
    for (size_t i = 0; i < k; ++i) {
        c *= double(n - i) / double(i + 1);
    }
    return c * std::pow(t, double(k)) * std::pow(1.0 - t, double(n - k));
}

// A straight cubic ribbon from (x0, y0) to (x1, y1), the second layer 0.3
// to the left of the direction of travel.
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
    return SurfGBS::Ribbon(3, 1, Geometry::DoubleVector{0, 0, 0, 0, 1, 1, 1, 1},
                           Geometry::DoubleVector{0, 0, 1, 1}, cpts);
}

// Side 0 as a cubic Bezier ribbon with a wavy second layer.
SurfGBS::Ribbon bezierSide() {
    Geometry::PointVector cpts;
    const double lift[4] = {0.0, 0.5, -0.3, 0.2};
    for (size_t c = 0; c < 4; ++c) {
        const double x = 10.0 * double(c) / 3.0;
        cpts.push_back({x, 0.0, 0.0});
        cpts.push_back({x, 0.3, lift[c]});
    }
    return SurfGBS::Ribbon(3, 1, Geometry::DoubleVector{0, 0, 0, 0, 1, 1, 1, 1},
                           Geometry::DoubleVector{0, 0, 1, 1}, cpts);
}

// Side 0 as a clamped B-spline of the given degree and interior knots,
// straight along y = 0, with the given lifts of the second layer.
SurfGBS::Ribbon splineSide(size_t degree, const std::vector<double>& interior,
                           const std::vector<double>& lift) {
    Geometry::DoubleVector knots(degree + 1, 0.0);
    knots.insert(knots.end(), interior.begin(), interior.end());
    knots.insert(knots.end(), degree + 1, 1.0);
    const size_t cols = knots.size() - degree - 1;
    Geometry::PointVector cpts;
    for (size_t c = 0; c < cols; ++c) {
        double g = 0.0; // Greville abscissa: the line is reproduced
        for (size_t k = 1; k <= degree; ++k) {
            g += knots[c + k];
        }
        g /= double(degree);
        cpts.push_back({10.0 * g, 0.0, 0.0});
        cpts.push_back({10.0 * g, 0.3, lift[c % lift.size()]});
    }
    return SurfGBS::Ribbon(degree, 1, knots, Geometry::DoubleVector{0, 0, 1, 1}, cpts);
}

struct Built {
    SurfGBS surf;
    Mesh mesh;
    libcdgbs::TemplateExteriorPart exterior; // the patch before normalization
    bool ok = false;
};

void build(Built& b, const SurfGBS::Ribbon& side0, bool base_mu, bool displacement,
           bool least_squares = false, size_t cross_degree = 0) {
    SurfGBS::InputParams params;
    params.target_length = 0.5;
    params.base_refined_mu = base_mu;
    params.displacement = displacement;
    params.base_least_squares = least_squares;
    params.cross_degree = cross_degree;
    const std::vector<std::vector<SurfGBS::Ribbon>> loops{
        {side0, straightRibbon(10, 0, 10, 10), straightRibbon(10, 10, 0, 10),
         straightRibbon(0, 10, 0, 0)}};
    b.ok = b.surf.load_ribbons(loops, params) && b.surf.compute_domain_boundary() &&
           b.surf.compute_domain_mesh() && b.surf.compute_local_parameters() &&
           b.surf.compute_blend_functions() && b.surf.evaluate_mesh(b.mesh) &&
           b.surf.gbs_exterior_part(b.exterior);
}

// The h of side 0 that its blends are evaluated at.
double sideH(const SurfGBS& surf, size_t v) {
    const auto& hs = surf.side_deformed[0][0] ? surf.h_coords_deformed : surf.h_coords;
    return std::min(1.0, std::max(0.0, hs[v][0][0]));
}

// All basis functions of a clamped basis at u.
std::vector<double> basisValues(size_t degree, const Geometry::DoubleVector& knots, double u) {
    const Geometry::BSBasis basis(degree, knots);
    std::vector<double> values(knots.size() - degree - 1, 0.0);
    const size_t span = basis.findSpan(u);
    Geometry::DoubleVector nonzero;
    basis.basisFunctions(span, u, nonzero);
    for (size_t k = 0; k <= degree; ++k) {
        values[span - degree + k] = nonzero[k];
    }
    return values;
}

// Largest difference between the blend functions of two patches of the same
// ribbons.
double blendDifference(const SurfGBS& a, const SurfGBS& b) {
    double worst = 0.0;
    for (size_t v = 0; v < a.blend_functions.size(); ++v) {
        for (size_t side = 0; side < a.num_sides[0]; ++side) {
            for (size_t row = 0; row < a.num_rows[0][side]; ++row) {
                for (size_t col = 0; col < a.num_cols[0][side]; ++col) {
                    worst = std::max(worst, std::abs(a.blend_functions[v][0][side][row][col] -
                                                     b.blend_functions[v][0][side][row][col]));
                }
            }
        }
    }
    return worst;
}

double meshDifference(const Mesh& a, const Mesh& b) {
    double worst = 0.0;
    for (const auto v : a.vertices()) {
        worst = std::max(worst, (a.point(v) - b.point(b.vertex_handle(v.idx()))).norm());
    }
    return worst;
}

// The weights of every layer of side 0 add up to those of its base:
//   sum_j Bf[row][j] = B_row(h) * sum_b mu_b N^base_b(s).
double baseSumError(const SurfGBS& surf, const SurfGBS::SideBase& base) {
    const size_t base_cols = size_t(base.refine.cols());
    const size_t deg_h = surf.deg_h[0][0];
    double worst = 0.0;
    for (const auto v : surf.meshDomain.vertices()) {
        const double s = std::min(1.0, std::max(0.0, surf.s_coords[v.idx()][0][0]));
        const double h = sideH(surf, size_t(v.idx()));
        const std::vector<double> coarse = basisValues(base.degree, base.knots, s);
        double base_sum = 0.0;
        for (size_t b = 0; b < base_cols; ++b) {
            base_sum += surf.base_mu(v, 0, 0, b, base_cols) * coarse[b];
        }
        for (size_t row = 0; row < surf.num_rows[0][0]; ++row) {
            double sum = 0.0;
            for (double f : surf.blend_functions[v.idx()][0][0][row]) {
                sum += f;
            }
            worst = std::max(worst, std::abs(sum - base_sum * bernstein(deg_h, row, h)));
        }
    }
    return worst;
}

// The contribution of side 0 to the Displacement patch against its
// definition,
//   sum_jk N_j B_k [ (R (mu C^base))_jk + (R mu)_j D_jk ],   D = C - R C^base,
// computed here from the base alone.
double displacementError(const Built& b, double* displacement_size = nullptr) {
    const SurfGBS& surf = b.surf;
    const auto& base = surf.side_base[0][0];
    const auto& ribbon = surf.ribbons[0][0];
    const size_t cols = surf.num_cols[0][0], rows = surf.num_rows[0][0];
    const size_t base_cols = size_t(base.refine.cols());
    const size_t deg_h = surf.deg_h[0][0];
    double worst = 0.0, largest = 0.0;
    for (const auto v : surf.meshDomain.vertices()) {
        const double s = std::min(1.0, std::max(0.0, surf.s_coords[v.idx()][0][0]));
        const double h = sideH(surf, size_t(v.idx()));
        const std::vector<double> own = basisValues(ribbon.basisU().degree(), ribbon.basisU().knots(), s);
        std::vector<double> mu(base_cols);
        for (size_t c = 0; c < base_cols; ++c) {
            mu[c] = surf.base_mu(v, 0, 0, c, base_cols);
        }
        Geometry::Point3D expected(0, 0, 0);
        for (size_t row = 0; row < rows; ++row) {
            for (size_t j = 0; j < cols; ++j) {
                Geometry::Point3D blended(0, 0, 0), refined(0, 0, 0);
                double weight = 0.0;
                for (size_t c = 0; c < base_cols; ++c) {
                    const double r = base.refine(Eigen::Index(j), Eigen::Index(c));
                    blended += base.points[row][c] * (r * mu[c]);
                    refined += base.points[row][c] * r;
                    weight += r * mu[c];
                }
                const Geometry::Point3D d = ribbon.controlPoint(j, row) - refined;
                largest = std::max(largest, d.norm());
                expected += (blended + d * weight) * (own[j] * bernstein(deg_h, row, h));
            }
        }
        // What the patch has for side 0: everything but the other sides.
        Geometry::Point3D others(0, 0, 0);
        for (size_t side = 1; side < 4; ++side) {
            for (size_t row = 0; row < surf.num_rows[0][side]; ++row) {
                for (size_t col = 0; col < surf.num_cols[0][side]; ++col) {
                    others += surf.ribbons[0][side].controlPoint(col, row) *
                              surf.blend_functions[v.idx()][0][side][row][col];
                }
            }
        }
        worst = std::max(worst, (b.exterior.points[size_t(v.idx())] - others - expected).norm());
    }
    if (displacement_size) {
        *displacement_size = largest;
    }
    return worst;
}

// The patch on the boundary of side 0 against the ribbon's curve.
double boundaryError(const Built& b) {
    double worst = 0.0;
    for (const auto v : b.surf.meshDomain.vertices()) {
        if (b.surf.h_coords[v.idx()][0][0] > 1e-9) {
            continue;
        }
        const auto curve = b.surf.ribbons[0][0].eval(b.surf.s_coords[v.idx()][0][0], 0.0);
        const auto& p = b.mesh.point(b.mesh.vertex_handle(v.idx()));
        worst = std::max(worst, (Geometry::Point3D(p[0], p[1], p[2]) - curve).norm());
    }
    return worst;
}

// A Bezier side is its own base: the options change nothing.
void testBezier() {
    Built plain, refined, displaced;
    build(plain, bezierSide(), false, false);
    build(refined, bezierSide(), true, false);
    build(displaced, bezierSide(), false, true);
    check(plain.ok && refined.ok && displaced.ok, "Bezier: build");
    if (!(plain.ok && refined.ok && displaced.ok)) {
        return;
    }
    check(plain.surf.side_base.empty(), "Bezier: no bases without the options");
    const auto& base = refined.surf.side_base[0][0];
    check(base.valid && base.degree == 3 && base.refine.rows() == 4 && base.refine.cols() == 4,
          "Bezier: cubic base");
    double identity = 0.0, points = 0.0;
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            identity = std::max(identity, std::abs(base.refine(i, j) - (i == j ? 1.0 : 0.0)));
        }
        for (size_t row = 0; row < 2; ++row) {
            points = std::max(points, (base.points[row][size_t(i)] -
                                       refined.surf.ribbons[0][0].controlPoint(size_t(i), row)).norm());
        }
    }
    checkBelow(identity, 1e-12, "Bezier: the refinement is the identity");
    checkBelow(points, 1e-10, "Bezier: the base is the ribbon");
    checkBelow(blendDifference(plain.surf, refined.surf), 1e-12, "Bezier: same blend functions");
    checkBelow(meshDifference(plain.mesh, refined.mesh), 1e-10, "Bezier: same patch (weights)");
    checkBelow(meshDifference(plain.mesh, displaced.mesh), 1e-10, "Bezier: same patch (displacement)");
}

// A Bezier ribbon with knots inserted: the base is the Bezier ribbon again,
// there are no displacements, and the weights no longer depend on the
// knots.
void testInsertedKnots() {
    const SurfGBS::Ribbon bezier = bezierSide();
    const SurfGBS::Ribbon inserted = bezier.insertKnotU(0.3, 1).insertKnotU(0.6, 1);
    check(inserted.numControlPoints()[0] == 6, "inserted knots: six columns");
    Built corner, refined, displaced;
    build(corner, inserted, false, false);
    build(refined, inserted, true, false);
    build(displaced, inserted, false, true);
    check(corner.ok && refined.ok && displaced.ok, "inserted knots: build");
    if (!(corner.ok && refined.ok && displaced.ok)) {
        return;
    }
    const auto& base = refined.surf.side_base[0][0];
    check(base.valid && base.degree == 3 && base.refine.rows() == 6 && base.refine.cols() == 4,
          "inserted knots: cubic base");
    double points = 0.0, restored = 0.0;
    for (size_t row = 0; row < 2; ++row) {
        for (size_t c = 0; c < 4; ++c) {
            points = std::max(points, (base.points[row][c] - bezier.controlPoint(c, row)).norm());
        }
        for (size_t j = 0; j < 6; ++j) {
            restored = std::max(restored,
                                (base.refined[row][j] - inserted.controlPoint(j, row)).norm());
        }
    }
    checkBelow(points, 1e-9, "inserted knots: the base is the original Bezier ribbon");
    checkBelow(restored, 1e-9, "inserted knots: refining the base restores the ribbon");
    checkBelow(baseSumError(refined.surf, base), 1e-12,
               "inserted knots: weights add up to the base's");
    // With the corner weights on the ribbon's own six columns they do not.
    check(baseSumError(corner.surf, base) > 0.05,
          "inserted knots: not so with the corner weights");
    checkBelow(blendDifference(refined.surf, displaced.surf), 1e-12,
               "inserted knots: displacement uses the refined weights");
    double size = 0.0;
    checkBelow(displacementError(displaced, &size), 1e-10, "inserted knots: displacement patch");
    checkBelow(size, 1e-9, "inserted knots: no displacements");
    checkBelow(boundaryError(refined), 1e-9, "inserted knots: interpolation (weights)");
    checkBelow(boundaryError(displaced), 1e-9, "inserted knots: interpolation (displacement)");

    // With no displacements the Displacement patch is the base patch: side
    // 0 contributes what the Bezier ribbon itself would with the corner
    // weights, sum_bk mu_b B^3_b(s) B_k(h) C^Bezier_bk, at the same (s, h).
    {
        const SurfGBS& surf = displaced.surf;
        const size_t deg_h = surf.deg_h[0][0];
        double worst = 0.0;
        for (const auto v : surf.meshDomain.vertices()) {
            const double sv = std::min(1.0, std::max(0.0, surf.s_coords[v.idx()][0][0]));
            const double hv = sideH(surf, size_t(v.idx()));
            Geometry::Point3D expected(0, 0, 0);
            for (size_t row = 0; row < 2; ++row) {
                for (size_t c = 0; c < 4; ++c) {
                    expected += bezier.controlPoint(c, row) *
                                (surf.base_mu(v, 0, 0, c, 4) * bernstein(3, c, sv) *
                                 bernstein(deg_h, row, hv));
                }
            }
            Geometry::Point3D others(0, 0, 0);
            for (size_t side = 1; side < 4; ++side) {
                for (size_t row = 0; row < surf.num_rows[0][side]; ++row) {
                    for (size_t col = 0; col < surf.num_cols[0][side]; ++col) {
                        others += surf.ribbons[0][side].controlPoint(col, row) *
                                  surf.blend_functions[v.idx()][0][side][row][col];
                    }
                }
            }
            worst = std::max(worst,
                             (displaced.exterior.points[size_t(v.idx())] - others - expected).norm());
        }
        checkBelow(worst, 1e-9, "inserted knots: the Displacement patch is the base patch");
    }
}

// A cubic B-spline that is not one polynomial: displacements, both kinds
// of base.
void testSpline() {
    const SurfGBS::Ribbon spline =
        splineSide(3, {0.25, 0.5, 0.8}, {0.0, 0.6, -0.4, 0.5, -0.2, 0.3, 0.1});
    for (bool least_squares : {false, true}) {
        const std::string label = least_squares ? "spline, least-squares base" : "spline, end-jet base";
        Built refined, displaced;
        build(refined, spline, true, false, least_squares);
        build(displaced, spline, false, true, least_squares);
        check(refined.ok && displaced.ok, label + ": build");
        if (!(refined.ok && displaced.ok)) {
            continue;
        }
        const auto& base = displaced.surf.side_base[0][0];
        check(base.valid && base.degree == 3 && base.refine.cols() == 4, label + ": cubic base");
        checkBelow(baseSumError(refined.surf, refined.surf.side_base[0][0]), 1e-12,
                   label + ": weights add up to the base's");
        checkBelow(baseSumError(displaced.surf, base), 1e-12,
                   label + ": so do those of the displacement patch");
        double size = 0.0;
        checkBelow(displacementError(displaced, &size), 1e-10, label + ": displacement patch");
        check(size > 0.05, label + ": the ribbon is displaced from its base");
        checkBelow(boundaryError(refined), 1e-9, label + ": interpolation (weights)");
        checkBelow(boundaryError(displaced), 1e-9, label + ": interpolation (displacement)");
        check(meshDifference(refined.mesh, displaced.mesh) > 1e-4,
              label + ": the two options differ");
        // The base's ends are the ribbon's; the end-jet base also has its
        // end derivatives.
        const auto& ribbon = displaced.surf.ribbons[0][0];
        double ends = 0.0, slopes = 0.0;
        for (size_t row = 0; row < 2; ++row) {
            ends = std::max(ends, (base.points[row][0] - ribbon.controlPoint(0, row)).norm() +
                                      (base.points[row][3] - ribbon.controlPoint(6, row)).norm());
            Geometry::PointVector layer;
            for (size_t c = 0; c < 7; ++c) {
                layer.push_back(ribbon.controlPoint(c, row));
            }
            const Geometry::BSCurve curve(3, ribbon.basisU().knots(), layer);
            Geometry::VectorVector d0, d1;
            curve.eval(0.0, 1, d0);
            curve.eval(1.0, 1, d1);
            slopes = std::max(slopes,
                              ((base.points[row][1] - base.points[row][0]) * 3.0 - d0[1]).norm() +
                                  ((base.points[row][3] - base.points[row][2]) * 3.0 - d1[1]).norm());
        }
        checkBelow(ends, 1e-9, label + ": the base has the ribbon's end points");
        if (least_squares) {
            check(slopes > 1e-3, label + ": not its end derivatives");
        }
        else {
            checkBelow(slopes, 1e-8, label + ": and its end derivatives");
        }
    }
}

// A quadratic B-spline with two layers: the degree is below 3, so the base
// keeps it and has four columns, by knot removal.
void testLowDegree() {
    const SurfGBS::Ribbon quadratic =
        splineSide(2, {0.2, 0.5, 0.7}, {0.0, 0.5, -0.3, 0.4, -0.1, 0.2});
    Built refined, displaced;
    build(refined, quadratic, true, false);
    build(displaced, quadratic, false, true);
    check(refined.ok && displaced.ok, "low degree: build");
    if (!(refined.ok && displaced.ok)) {
        return;
    }
    const auto& base = refined.surf.side_base[0][0];
    check(base.valid && base.degree == 2 && base.refine.rows() == 6 && base.refine.cols() == 4 &&
              base.knots.size() == 7,
          "low degree: quadratic base with four columns");
    // The knot that is left is one of the ribbon's.
    const double kept = base.knots.size() == 7 ? base.knots[3] : -1.0;
    check(kept == 0.2 || kept == 0.5 || kept == 0.7, "low degree: one of the ribbon's knots is kept");
    checkBelow(baseSumError(refined.surf, base), 1e-12,
               "low degree: weights add up to the base's");
    double size = 0.0;
    checkBelow(displacementError(displaced, &size), 1e-10, "low degree: displacement patch");
    check(size > 0.01, "low degree: displacements");
    checkBelow(boundaryError(refined), 1e-9, "low degree: interpolation (weights)");
    checkBelow(boundaryError(displaced), 1e-9, "low degree: interpolation (displacement)");
}

// A quadratic Bezier ribbon has three columns, fewer than twice its layers:
// it keeps the corner weights, and the displacement option elevates it.
void testFewColumns() {
    Geometry::PointVector cpts;
    const double lift[3] = {0.0, 0.5, -0.2};
    for (size_t c = 0; c < 3; ++c) {
        cpts.push_back({5.0 * double(c), 0.0, 0.0});
        cpts.push_back({5.0 * double(c), 0.3, lift[c]});
    }
    const SurfGBS::Ribbon quadratic(2, 1, Geometry::DoubleVector{0, 0, 0, 1, 1, 1},
                                    Geometry::DoubleVector{0, 0, 1, 1}, cpts);
    Built plain, refined, displaced;
    build(plain, quadratic, false, false);
    build(refined, quadratic, true, false);
    build(displaced, quadratic, false, true);
    check(plain.ok && refined.ok && displaced.ok, "few columns: build");
    if (!(plain.ok && refined.ok && displaced.ok)) {
        return;
    }
    check(!refined.surf.side_base[0][0].valid && refined.surf.side_base[0][1].valid,
          "few columns: no base for the quadratic Bezier side");
    checkBelow(blendDifference(plain.surf, refined.surf), 1e-12, "few columns: corner weights kept");
    const auto& elevated = displaced.surf.ribbons[0][0];
    check(elevated.basisU().degree() == 3 && elevated.numControlPoints()[0] == 4 &&
              displaced.surf.side_base[0][0].valid,
          "few columns: elevated to a cubic for the displacement patch");
    double same = 0.0;
    for (int q = 0; q <= 20; ++q) {
        for (double v : {0.0, 0.5, 1.0}) {
            same = std::max(same, (elevated.eval(q / 20.0, v) - quadratic.eval(q / 20.0, v)).norm());
        }
    }
    checkBelow(same, 1e-10, "few columns: the elevated ribbon is the same surface");
    checkBelow(boundaryError(displaced), 1e-9, "few columns: interpolation (displacement)");
}

// With the base-refined weights the blend sum of the GBS exterior is that of
// the exterior functions of a B-spline template of the same domain and
// depth, as the Hybrid GBS patch presupposes; with the corner weights on a
// side with several spans it is not.
void testTemplateSum() {
    const SurfGBS::Ribbon spline =
        splineSide(3, {0.25, 0.5, 0.8}, {0.0, 0.6, -0.4, 0.5, -0.2, 0.3, 0.1});
    for (bool base_mu : {true, false}) {
        Built b;
        build(b, spline, base_mu, false, false, 4);
        check(b.ok, "template sum: build");
        libcdgbs::TemplateDomain domain;
        std::string error;
        if (!b.ok || !b.surf.template_domain(domain)) {
            check(false, "template sum: domain");
            continue;
        }
        libcdgbs::MedialTemplateOptions options;
        options.depth = 4;
        options.refinement = libcdgbs::MedialTemplateOptions::Refinement::Lattice;
        options.type = libcdgbs::MedialTemplateOptions::Type::BSpline;
        const auto tpl = libcdgbs::buildMedialTemplate(domain, options, &error);
        const auto layers = tpl ? libcdgbs::templateLayers(*tpl, domain, &error) : std::nullopt;
        libcdgbs::TemplateBlendOptions blend_options;
        blend_options.type = options.type;
        const auto blends =
            layers ? libcdgbs::templateBlendFunctions(*tpl, *layers, domain, blend_options, &error)
                   : std::nullopt;
        if (!blends) {
            check(false, "template sum: template: " + error);
            continue;
        }
        double gap = 0.0;
        for (size_t p = 0; p < b.exterior.sum.size(); ++p) {
            gap = std::max(gap, std::abs(b.exterior.sum[p] - blends->exterior_sum[p]));
        }
        if (base_mu) {
            checkBelow(gap, 1e-9, "template sum: equal with the base-refined weights");
        }
        else {
            check(gap > 0.05, "template sum: different with the corner weights");
        }
    }
}

} // namespace

int main() {
    testBezier();
    testInsertedKnots();
    testSpline();
    testLowDegree();
    testFewColumns();
    testTemplateSum();

    if (failures == 0) {
        std::cout << "base_refinement_test: all checks passed" << std::endl;
        return 0;
    }
    std::cerr << "base_refinement_test: " << failures << " check(s) failed" << std::endl;
    return 1;
}
