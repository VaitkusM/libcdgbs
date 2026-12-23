// Regression test: closed (periodic) ribbons and the periodic s-coordinate.
//
// The test domain is the planar square [0, 10]^2 with four straight cubic
// Bezier sides and one or two round holes. A hole is either ONE closed
// ribbon (SurfGBS::makePeriodicRibbon) or, for the merge_inner_c1 mode,
// four cubic Bezier arcs.
//
// Checked: the periodic basis and its wrapped B-spline form; that s is
// harmonic mod 1, takes the ribbon parameter on its loop, gains 1 around
// its own hole and 0 around another; that the solve does not depend on
// where the loop's parameter starts; that the GBS surface interpolates the
// hole curve; the .mgbs round trip; and the rejected configurations.

#include "libcdgbs/MatrixUtil.hpp"
#include "libcdgbs/SurfGBS.hpp"
#include "libcdgbs/TriangleWrapper.hpp"
#include "libcdgbs/GeomUtil.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

namespace {

using libcdgbs::Mesh;
using libcdgbs::SurfGBS;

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

double wrapHalf(double x) { return x - std::round(x); } // to [-1/2, 1/2]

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

std::vector<SurfGBS::Ribbon> squareLoop() {
    return {straightRibbon(0, 0, 10, 0), straightRibbon(10, 0, 10, 10),
            straightRibbon(10, 10, 0, 10), straightRibbon(0, 10, 0, 0)};
}

// Non-uniform knots of a period with m spans (any offset and scale).
Geometry::DoubleVector testKnots(size_t m) {
    Geometry::DoubleVector knots{3.0};
    for (size_t j = 0; j < m; ++j) {
        knots.push_back(knots.back() + 1.0 + 0.6 * std::sin(1.7 * double(j) + 0.4));
    }
    return knots;
}

// Control columns (two rows) of a closed ribbon around (cx, cy): m points
// on a circle of the given radius, the second row further out (into the
// domain) and raised by `lift`. `clockwise` reverses the direction of travel.
Geometry::PointVector circleColumns(size_t m, double cx, double cy, double radius,
                                    bool clockwise, double lift = 0.0) {
    Geometry::PointVector cpts;
    for (size_t j = 0; j < m; ++j) {
        const double a = (clockwise ? -1.0 : 1.0) * 2.0 * kPi * double(j) / double(m);
        const double c = std::cos(a), s = std::sin(a);
        cpts.push_back({cx + radius * c, cy + radius * s, 0.0});
        cpts.push_back({cx + (radius + 0.3) * c, cy + (radius + 0.3) * s, lift});
    }
    return cpts;
}

SurfGBS::Ribbon circleRibbon(size_t m, double cx, double cy, double radius, bool clockwise) {
    return SurfGBS::makePeriodicRibbon(3, testKnots(m),
                                       circleColumns(m, cx, cy, radius, clockwise), 2);
}

// The basis, the wrapped form and the index convention.
void testBasis() {
    for (size_t degree : {size_t(2), size_t(3)}) {
        for (size_t m : {size_t(3), size_t(4), size_t(5), size_t(9)}) {
            const std::string label = "basis (degree " + std::to_string(degree) + ", m " +
                                      std::to_string(m) + ")";
            const auto knots = testKnots(m);
            const auto cpts = circleColumns(m, 1.0, -2.0, 3.0, false);
            const auto ribbon = SurfGBS::makePeriodicRibbon(degree, knots, cpts, 2);
            check(SurfGBS::periodicRibbonColumns(ribbon) == m, label + ": column count");

            // The wrapped B-spline equals the direct periodic combination,
            // and the basis is a partition of unity.
            double worst = 0.0, worst_sum = 0.0;
            for (size_t k = 0; k < 200; ++k) {
                const double u = double(k) / 200.0;
                const auto basis = SurfGBS::periodicBSplineBasis(degree, knots, u);
                Geometry::Point3D direct(0.0, 0.0, 0.0);
                double sum = 0.0;
                for (size_t j = 0; j < m; ++j) {
                    direct += cpts[2 * j] * basis[j];
                    sum += basis[j];
                }
                worst = std::max(worst, (ribbon.eval(u, 0.0) - direct).norm());
                worst_sum = std::max(worst_sum, std::abs(sum - 1.0));
            }
            checkBelow(worst, 1e-12, label + ": wrapped form against the periodic basis");
            checkBelow(worst_sum, 1e-13, label + ": partition of unity");

            // Closed, with a continuous first derivative across the seam.
            Geometry::VectorMatrix d0, d1;
            const auto p0 = ribbon.eval(0.0, 0.0, 1, d0);
            const auto p1 = ribbon.eval(1.0, 0.0, 1, d1);
            checkBelow((p0 - p1).norm(), 1e-12, label + ": closed");
            checkBelow((d0[1][0] - d1[1][0]).norm(), 1e-10, label + ": C1 across the seam");

            // Convention: column j is centred on knot j. For cubics its
            // basis function is symmetric-supported on knots j-2 .. j+2, so
            // it vanishes at the knot two spans away and not one span away.
            if (degree == 3 && m >= 5) {
                const double span = knots[m] - knots[0];
                const auto at = [&](size_t j) { return (knots[j] - knots[0]) / span; };
                checkBelow(std::abs(SurfGBS::periodicBSplineBasis(3, knots, at(2))[0]), 1e-14,
                           label + ": column 0 vanishes at knot 2");
                check(SurfGBS::periodicBSplineBasis(3, knots, at(1))[0] > 1e-3,
                      label + ": column 0 is active at knot 1");
                check(SurfGBS::periodicBSplineBasis(3, knots, at(m - 1))[0] > 1e-3,
                      label + ": column 0 is active at knot m - 1");
            }

            // The inverse recovers the columns and the normalized knots.
            Geometry::DoubleVector knots_back;
            Geometry::PointVector cpts_back;
            SurfGBS::periodicRibbonData(ribbon, knots_back, cpts_back);
            check(knots_back.size() == m + 1 && cpts_back.size() == cpts.size(),
                  label + ": inverse sizes");
            double worst_back = 0.0;
            for (size_t j = 0; j <= m && j < knots_back.size(); ++j) {
                worst_back = std::max(worst_back,
                    std::abs(knots_back[j] - (knots[j] - knots[0]) / (knots[m] - knots[0])));
            }
            for (size_t i = 0; i < cpts.size() && i < cpts_back.size(); ++i) {
                worst_back = std::max(worst_back, (cpts[i] - cpts_back[i]).norm());
            }
            checkBelow(worst_back, 1e-14, label + ": inverse values");

            // Starting the period one knot later describes the same curve
            // with the parameter shifted by that knot.
            Geometry::DoubleVector knots_rot;
            Geometry::PointVector cpts_rot;
            for (size_t j = 0; j <= m; ++j) {
                const size_t src = (j + 1) % m;
                knots_rot.push_back(knots[src] + (j + 1 >= m ? knots[m] - knots[0] : 0.0));
            }
            for (size_t j = 0; j < m; ++j) {
                const size_t src = (j + 1) % m;
                cpts_rot.push_back(cpts[2 * src]);
                cpts_rot.push_back(cpts[2 * src + 1]);
            }
            const auto rotated = SurfGBS::makePeriodicRibbon(degree, knots_rot, cpts_rot, 2);
            const double shift = (knots[1] - knots[0]) / (knots[m] - knots[0]);
            double worst_rot = 0.0;
            for (size_t k = 0; k < 50; ++k) {
                const double u = double(k) / 50.0;
                const double v = u + shift - std::floor(u + shift);
                worst_rot = std::max(worst_rot,
                                     (rotated.eval(u, 0.0) - ribbon.eval(v, 0.0)).norm());
            }
            checkBelow(worst_rot, 1e-12, label + ": shifted start of the period");
        }
    }
}

double g_target_length = 0.4; // domain mesh edge length used by build()
double g_deform_value = 0.0;  // InputParams::deform_value used by build() (0: the library's default)
bool g_merge_smooth_corners = true; // InputParams::merge_smooth_corners used by build() (the default)
double g_merge_angle = 5.0;   // InputParams::merge_angle_tolerance used by build() (the default)
bool g_c1_merge = false;      // InputParams::merge_continuity (1 or 0) used by build(): the merged ribbons are compared with
                              // the given ones piece by piece, so NOT the default; see testC1Merge()
double g_kink_degrees = 40.0; // the turn at the kinks of arcLoop()

struct Built {
    SurfGBS gbs;
    Mesh surface;
    bool ok = false;
};

// Loads the square with the given hole loops and runs the GBS pipeline.
void build(Built& b, const std::vector<std::vector<SurfGBS::Ribbon>>& holes,
           const std::vector<bool>& closed, bool merge_inner_c1) {
    std::vector<std::vector<SurfGBS::Ribbon>> ribbons{squareLoop()};
    std::vector<bool> periodic_loops{false};
    for (size_t k = 0; k < holes.size(); ++k) {
        ribbons.push_back(holes[k]);
        periodic_loops.push_back(closed[k]);
    }
    SurfGBS::InputParams params;
    params.target_length = g_target_length;
    params.deform_value = g_deform_value;
    params.merge_smooth_corners = g_merge_smooth_corners;
    params.merge_angle_tolerance = g_merge_angle;
    params.merge_continuity = g_c1_merge ? 1 : 0;
    params.merge_inner_c1 = merge_inner_c1;
    b.ok = b.gbs.load_ribbons(ribbons, params, {}, nullptr, periodic_loops) &&
           b.gbs.compute_domain_boundary() && b.gbs.compute_domain_mesh() &&
           b.gbs.compute_local_parameters() && b.gbs.compute_blend_functions() &&
           b.gbs.evaluate_mesh(b.surface, true, SurfGBS::GBS);
}

// The boundary vertices of a loop in order, each once.
std::vector<Mesh::VertexHandle> loopVertices(const SurfGBS& g, size_t loop) {
    std::vector<Mesh::VertexHandle> out;
    for (const auto& side : g.domain_boundary_vertices[loop]) {
        out.insert(out.end(), side.begin(), side.end() - 1);
    }
    return out;
}

// Sum of the wrapped differences of s around a closed vertex cycle.
double period(const std::vector<double>& s, const std::vector<Mesh::VertexHandle>& cycle) {
    double sum = 0.0;
    for (size_t k = 0; k < cycle.size(); ++k) {
        const size_t i = size_t(cycle[k].idx()), j = size_t(cycle[(k + 1) % cycle.size()].idx());
        sum += wrapHalf(s[j] - s[i]);
    }
    return sum;
}

// Largest discrete-harmonicity defect of s (mod 1) over the vertices NOT on
// `fixed`: sum_j w_ij * wrap(s_j - s_i), with the solver's cotangent
// weights. Natural boundary conditions are part of this statement.
double harmonicDefect(const SurfGBS& g, const std::vector<double>& s,
                      const std::vector<Mesh::VertexHandle>& fixed) {
    const size_t n = g.meshDomain.n_vertices();
    MatrixUtil::SparseMatrix lap(n, n);
    MatrixUtil::buildMatrixVertexLaplace(g.meshDomain, lap);
    std::vector<double> residual(n, 0.0);
    for (int col = 0; col < lap.outerSize(); ++col) {
        for (MatrixUtil::SparseMatrix::InnerIterator it(lap, col); it; ++it) {
            if (it.row() != it.col()) {
                residual[size_t(it.row())] +=
                    -it.value() * wrapHalf(s[size_t(it.col())] - s[size_t(it.row())]);
            }
        }
    }
    for (const auto& v : fixed) { residual[size_t(v.idx())] = 0.0; }
    double worst = 0.0;
    for (double r : residual) { worst = std::max(worst, std::abs(r)); }
    return worst;
}

std::vector<double> sOfLoop(const SurfGBS& g, size_t loop) {
    std::vector<double> s(g.meshDomain.n_vertices());
    for (size_t i = 0; i < s.size(); ++i) { s[i] = g.s_coords[i][loop][0]; }
    return s;
}

// Everything that must hold for the periodic s of `loop`.
void checkPeriodicS(const SurfGBS& g, size_t loop, const std::string& label) {
    const auto s = sOfLoop(g, loop);
    const auto own = loopVertices(g, loop);
    bool in_range = true;
    for (double value : s) { in_range = in_range && value >= 0.0 && value < 1.0; }
    check(in_range, label + ": s lies in [0, 1)");
    checkBelow(harmonicDefect(g, s, own), 1e-9, label + ": s is harmonic mod 1");
    for (size_t other = 0; other < g.num_loops; ++other) {
        const double p = std::abs(period(s, loopVertices(g, other)));
        // 1 around the own hole and, the form being closed, around the
        // perimeter; 0 around every other hole.
        const double expected = (other == loop || other == 0) ? 1.0 : 0.0;
        checkBelow(std::abs(p - expected), 1e-9,
                   label + ": period around loop " + std::to_string(other));
    }
    // The same s for every side of the loop.
    double worst = 0.0;
    for (size_t i = 0; i < s.size(); ++i) {
        for (size_t side = 0; side < g.num_sides[loop]; ++side) {
            worst = std::max(worst, std::abs(g.s_coords[i][loop][side] - s[i]));
        }
    }
    checkBelow(worst, 0.0, label + ": one s per loop");
}

void testClosedRibbon(bool clockwise) {
    const std::string label = std::string("closed ribbon (") +
                              (clockwise ? "clockwise" : "counterclockwise") + ")";
    Built b;
    build(b, {{circleRibbon(7, 5.0, 5.2, 1.6, clockwise)}}, {true}, false);
    check(b.ok, label + ": build");
    if (!b.ok) { return; }
    const SurfGBS& g = b.gbs;
    check(g.periodic[1] && g.periodic_ribbon[1] && !g.periodic[0], label + ": flags");
    check(g.num_sides[1] == 1, label + ": one side");
    // By default (deform_value 0) a closed ribbon with more columns than its
    // degree plus one is deformed like any such side -- in h alone.
    check(g.side_deformed[1][0] && !g.side_s_deformed[1][0], label + ": a periodic loop is deformed in h alone");
    {
        double worst = 0.0;
        for (size_t v = 0; v < g.meshDomain.n_vertices(); ++v) {
            const double h = g.h_coords[v][1][0];
            worst = std::max(worst, std::abs(g.h_coords_deformed[v][1][0] - (h - 0.5 * h * (1 - h))));
        }
        checkBelow(worst, 1e-15, label + ": its deformed h is h - h (1 - h) / 2, whatever s is");
    }

    checkPeriodicS(g, 1, label);

    // On the loop: s is the ribbon parameter, h vanishes; h is 1 on the
    // perimeter; the surface interpolates the hole curve.
    const auto& hole = g.domain_boundary_vertices[1][0];
    double worst_s = 0.0, worst_h = 0.0, worst_pos = 0.0;
    for (size_t i = 0; i + 1 < hole.size(); ++i) {
        const size_t v = size_t(hole[i].idx());
        worst_s = std::max(worst_s,
                           std::abs(g.s_coords[v][1][0] - g.domain_boundary_params[1][0][i]));
        worst_h = std::max(worst_h, std::abs(g.h_coords[v][1][0]));
        const auto p = b.surface.point(hole[i]);
        const auto& q = g.boundary_points[1][0][i];
        worst_pos = std::max(worst_pos,
                             (Eigen::Vector3d(p[0], p[1], p[2]) - q).norm());
    }
    checkBelow(worst_s, 0.0, label + ": s on the loop is the ribbon parameter");
    checkBelow(worst_h, 1e-10, label + ": h vanishes on the loop");
    checkBelow(worst_pos, 1e-9, label + ": the surface interpolates the hole curve");
    double worst_far = 0.0, worst_outer = 0.0;
    for (size_t side = 0; side < g.num_sides[0]; ++side) {
        const auto& verts = g.domain_boundary_vertices[0][side];
        for (size_t i = 0; i < verts.size(); ++i) {
            const size_t v = size_t(verts[i].idx());
            worst_far = std::max(worst_far, std::abs(g.h_coords[v][1][0] - 1.0));
            const auto p = b.surface.point(verts[i]);
            worst_outer = std::max(worst_outer, (Eigen::Vector3d(p[0], p[1], p[2]) -
                                                 g.boundary_points[0][side][i]).norm());
        }
    }
    checkBelow(worst_far, 1e-10, label + ": the hole's h is 1 on the perimeter");
    checkBelow(worst_outer, 1e-9, label + ": the surface interpolates the perimeter");

    // The hole's blend functions are the periodic basis times the Bernstein
    // row: the wrapped copies of a column add up to its periodic function.
    Geometry::DoubleVector knots;
    Geometry::PointVector cpts;
    SurfGBS::periodicRibbonData(g.ribbons[1][0], knots, cpts);
    const size_t m = knots.size() - 1;
    double worst_blend = 0.0;
    for (size_t v = 0; v < g.meshDomain.n_vertices(); v += 7) {
        const double s = g.s_coords[v][1][0];
        // (The blends are evaluated at the deformed h.)
        const double h = std::min(std::max(g.h_coords_deformed[v][1][0], 0.0), 1.0);
        const auto basis = SurfGBS::periodicBSplineBasis(3, knots, s);
        const double bernstein[2] = {std::pow(1.0 - h, 3), 3.0 * h * std::pow(1.0 - h, 2)};
        for (size_t row = 0; row < 2; ++row) {
            std::vector<double> folded(m, 0.0);
            for (size_t col = 0; col < g.num_cols[1][0]; ++col) {
                // Wrapped column `col` is a copy of column (col - 1) mod m.
                folded[(col + m - 1) % m] += g.blend_functions[v][1][0][row][col];
            }
            for (size_t j = 0; j < m; ++j) {
                worst_blend = std::max(worst_blend,
                                       std::abs(folded[j] - basis[j] * bernstein[row]));
            }
        }
    }
    checkBelow(worst_blend, 1e-12, label + ": blend = periodic basis x Bernstein");

    // The solve does not depend on where the loop's data starts: rotating
    // the vertex order leaves s unchanged, and shifting the parameters by a
    // constant shifts s by that constant (mod 1).
    const auto reference = sOfLoop(g, 1);
    auto verts = loopVertices(g, 1);
    std::vector<double> pars(g.domain_boundary_params[1][0].begin(),
                             g.domain_boundary_params[1][0].end() - 1);
    const size_t rot = verts.size() / 3;
    std::rotate(verts.begin(), verts.begin() + rot, verts.end());
    std::rotate(pars.begin(), pars.begin() + rot, pars.end());
    std::vector<double> rotated;
    check(g.solve_periodic_s(verts, pars, rotated), label + ": rotated solve");
    const double shift = 0.37;
    for (double& value : pars) { value += shift; }
    std::vector<double> shifted;
    check(g.solve_periodic_s(verts, pars, shifted), label + ": shifted solve");
    double worst_rot = 0.0, worst_shift = 0.0;
    for (size_t i = 0; i < reference.size() && i < rotated.size() && i < shifted.size(); ++i) {
        worst_rot = std::max(worst_rot, std::abs(wrapHalf(rotated[i] - reference[i])));
        worst_shift = std::max(worst_shift,
                               std::abs(wrapHalf(shifted[i] - reference[i] - shift)));
    }
    checkBelow(worst_rot, 1e-10, label + ": independent of the starting vertex");
    checkBelow(worst_shift, 1e-10, label + ": a parameter shift only shifts s");
}

// The biharmonic surface with a closed ribbon whose cross derivative rises
// out of the plane. The surface must leave the hole curve along the ribbon's
// tangent plane, on the ribbon's side of the curve -- whichever way round the
// loop runs: the evaluator takes its derivative condition along the normal
// that points into the domain, which is to the left of a clockwise hole and
// to the right of a counter-clockwise one. (With the left normal for both, a
// counter-clockwise hole gets the condition with the wrong sign: the surface
// starts on the far side of the curve and folds back, which the angle below,
// taken without orientation, does not see. The side is therefore checked
// against the GBS surface over the same mesh, whose normals are those of the
// ribbon with the orientation of the patch.)
// The mesh normal at a boundary vertex is one-sided and only first-order
// accurate, so the deviation is bounded loosely and required to shrink under
// refinement (measured: up to 26 degrees at edge length 0.4, 9 degrees at
// 0.1). Differentiating the periodic s without unwrapping it breaks these
// bounds (57 and 80 degrees).
// NOT pinned here: that the loop's first sample gets the full derivative
// condition instead of a corner's; its effect (2 to 5 degrees at that
// sample) is within the mesh-dependent scatter of this measure.
void testBiharmonic() {
    const double lengths[2] = {0.4, 0.1};
    const double bounds[2] = {30.0, 12.0};
    for (bool clockwise : {true, false}) {
        for (size_t k = 0; k < 2; ++k) {
            const std::string label = std::string("biharmonic, ") +
                                      (clockwise ? "clockwise" : "counter-clockwise") +
                                      " hole (edge length " + std::to_string(lengths[k]) + ")";
            g_target_length = lengths[k];
            // (Without the deformation of the parameters, which the bounds
            // below were measured without: it halves the speed of h at the
            // hole and with it the accuracy of the one-sided normal.)
            g_deform_value = 0.5;
            Built b;
            build(b, {{SurfGBS::makePeriodicRibbon(3, testKnots(8),
                                                   circleColumns(8, 5.0, 5.0, 1.8, clockwise, 0.3), 2)}},
                  {true}, false);
            g_target_length = 0.4;
            g_deform_value = 0.0;
            check(b.ok, label + ": build");
            if (!b.ok) { continue; }
            Mesh surface;
            check(b.gbs.evaluate_mesh(surface, true, SurfGBS::BIHARMONIC), label + ": evaluate");
            b.surface.request_face_normals();
            b.surface.request_vertex_normals();
            b.surface.update_normals();
            const auto& hole = b.gbs.domain_boundary_vertices[1][0];
            double worst_pos = 0.0, worst_angle = 0.0, worst_side = 1.0;
            for (size_t i = 0; i + 1 < hole.size(); ++i) {
                const auto p = surface.point(hole[i]);
                worst_pos = std::max(worst_pos, (Eigen::Vector3d(p[0], p[1], p[2]) -
                                                 b.gbs.boundary_points[1][0][i]).norm());
                // Angle between the mesh normal at the boundary vertex and the
                // ribbon's normal there (orientation ignored).
                const auto n = surface.normal(hole[i]);
                const Eigen::Vector3d normal = Eigen::Vector3d(n[0], n[1], n[2]).normalized();
                const double c = std::abs(normal.dot(b.gbs.boundary_normals[1][0][i].normalized()));
                worst_angle = std::max(worst_angle, std::acos(std::min(1.0, c)) * 180.0 / kPi);
                // The same normal against that of the GBS surface, with orientation.
                const auto g = b.surface.normal(hole[i]);
                worst_side = std::min(worst_side, normal.dot(Eigen::Vector3d(g[0], g[1], g[2]).normalized()));
            }
            // The side of each loop the domain is on, as the library records it:
            // left of the perimeter (counter-clockwise) and of a clockwise hole.
            check(b.gbs.loop_inward.size() == 2 && b.gbs.loop_inward[0] == 1.0 &&
                      b.gbs.loop_inward[1] == (clockwise ? 1.0 : -1.0),
                  label + ": loop_inward");
            check(b.gbs.inward_sign(0) == 1.0 && b.gbs.inward_sign(1) == (clockwise ? 1.0 : -1.0) &&
                      b.gbs.inward_sign(7) == 1.0,
                  label + ": inward_sign");
            {
                // Without the record the sign is taken from the curves; and the
                // record follows the curves that are there when it is made.
                SurfGBS copy = b.gbs;
                copy.loop_inward.clear();
                check(copy.inward_sign(1) == (clockwise ? 1.0 : -1.0), label + ": inward_sign without the record");
                for (auto& side : copy.domain_boundary_curves[1]) {
                    std::reverse(side.begin(), side.end());
                }
                check(copy.inward_sign(1) == (clockwise ? -1.0 : 1.0),
                      label + ": inward_sign of the reversed hole, without the record");
                copy.update_loop_inward();
                check(copy.loop_inward.size() == 2 && copy.loop_inward[1] == (clockwise ? -1.0 : 1.0) &&
                          copy.loop_inward[0] == 1.0,
                      label + ": update_loop_inward");
            }
            checkBelow(worst_pos, 1e-9, label + ": the surface interpolates the hole curve");
            checkBelow(worst_angle, bounds[k], label + ": tangent plane along the hole (degrees)");
            check(worst_side > 0.8, label + ": the surface leaves the hole on the ribbon's side (cosine " +
                                        std::to_string(worst_side) + ")");
        }
    }
}

void testTwoHoles() {
    Built b;
    build(b, {{circleRibbon(6, 3.0, 3.2, 1.1, false)}, {circleRibbon(8, 7.0, 6.6, 1.2, true)}},
          {true, true}, false);
    check(b.ok, "two holes: build");
    if (!b.ok) { return; }
    checkPeriodicS(b.gbs, 1, "two holes, loop 1");
    checkPeriodicS(b.gbs, 2, "two holes, loop 2");
}

// A hole of four cubic Bezier arcs under merge_inner_c1 uses the same
// periodic s solve (side si covering [si / 4, (si + 1) / 4)).
void testBezierLoop() {
    std::vector<SurfGBS::Ribbon> arcs;
    const double k = 0.5522847498; // cubic circle-arc handle length
    const double cx = 5.0, cy = 4.8, r = 1.5;
    for (size_t q = 0; q < 4; ++q) {
        const double a0 = 0.5 * kPi * double(q), a1 = a0 + 0.5 * kPi;
        const Eigen::Vector2d p0(std::cos(a0), std::sin(a0)), p3(std::cos(a1), std::sin(a1));
        const Eigen::Vector2d t0(-p0.y(), p0.x()), t3(-p3.y(), p3.x());
        const Eigen::Vector2d unit[4] = {p0, p0 + k * t0, p3 - k * t3, p3};
        Geometry::PointVector cpts;
        for (const auto& u : unit) {
            cpts.push_back({cx + r * u.x(), cy + r * u.y(), 0.0});
            cpts.push_back({cx + (r + 0.3) * u.x(), cy + (r + 0.3) * u.y(), 0.0});
        }
        arcs.emplace_back(3, 1, Geometry::DoubleVector{0, 0, 0, 0, 1, 1, 1, 1},
                          Geometry::DoubleVector{0, 0, 1, 1}, cpts);
    }
    Built b;
    build(b, {arcs}, {false}, true);
    check(b.ok, "Bezier loop: build");
    if (!b.ok) { return; }
    check(b.gbs.periodic[1] && !b.gbs.periodic_ribbon[1], "Bezier loop: flags");
    check(b.gbs.num_sides[1] == 4, "Bezier loop: four sides");
    checkPeriodicS(b.gbs, 1, "Bezier loop");
}

// A hole of four cubic Bezier arcs of a circle, counter-clockwise or
// clockwise; `kinks`: the joints (0: where arc 0 begins, ...) at which the
// arc that begins there leaves in another direction, a corner.
std::vector<SurfGBS::Ribbon> arcLoop(bool clockwise, const std::vector<size_t>& kinks) {
    std::vector<SurfGBS::Ribbon> arcs;
    const double k = 0.5522847498; // cubic circle-arc handle length
    const double cx = 5.0, cy = 4.8, r = 1.5, turn = clockwise ? -1.0 : 1.0;
    for (size_t q = 0; q < 4; ++q) {
        const double a0 = turn * 0.5 * kPi * double(q), a1 = a0 + turn * 0.5 * kPi;
        const Eigen::Vector2d p0(std::cos(a0), std::sin(a0)), p3(std::cos(a1), std::sin(a1));
        Eigen::Vector2d t0(-turn * p0.y(), turn * p0.x());
        const Eigen::Vector2d t3(-turn * p3.y(), turn * p3.x());
        if (std::find(kinks.begin(), kinks.end(), q) != kinks.end()) {
            // 40 degrees (g_kink_degrees) towards the inside of the circle.
            const double c = std::cos(turn * g_kink_degrees * kPi / 180.0), s = std::sin(turn * g_kink_degrees * kPi / 180.0);
            t0 = Eigen::Vector2d(c * t0.x() - s * t0.y(), s * t0.x() + c * t0.y());
        }
        const Eigen::Vector2d unit[4] = {p0, p0 + k * t0, p3 - k * t3, p3};
        Geometry::PointVector cpts;
        for (size_t i = 0; i < 4; ++i) {
            // (The second row: the first one moved away from the centre, so
            // that the two rows of neighbouring arcs meet in one column.)
            const Eigen::Vector2d out = (i < 2 ? p0 : p3);
            cpts.push_back({cx + r * unit[i].x(), cy + r * unit[i].y(), 0.0});
            cpts.push_back({cx + r * unit[i].x() + 0.3 * out.x(), cy + r * unit[i].y() + 0.3 * out.y(), i == 1 || i == 2 ? 0.1 : 0.0});
        }
        arcs.emplace_back(3, 1, Geometry::DoubleVector{0, 0, 0, 0, 1, 1, 1, 1},
                          Geometry::DoubleVector{0, 0, 1, 1}, cpts);
    }
    return arcs;
}

// Largest distance of the surface from the boundary samples of a loop.
double loopError(const Built& b, size_t loop) {
    double worst = 0.0;
    for (size_t side = 0; side < b.gbs.num_sides[loop]; ++side) {
        const auto& verts = b.gbs.domain_boundary_vertices[loop][side];
        for (size_t i = 0; i < verts.size(); ++i) {
            const auto p = b.surface.point(verts[i]);
            worst = std::max(worst, (Eigen::Vector3d(p[0], p[1], p[2]) - b.gbs.boundary_points[loop][side][i]).norm());
        }
    }
    return worst;
}

// merge_smooth_corners on a hole: ribbons that join smoothly become one
// side, and a hole without a corner left ONE closed ribbon.
void testMergedHole() {
    for (const bool clockwise : {false, true}) {
        const std::string way = clockwise ? "clockwise" : "counter-clockwise";
        const auto arcs = arcLoop(clockwise, {});
        // All four joints smooth: one closed ribbon.
        {
            const std::string label = "merged hole, " + way;
            Built b;
            build(b, {arcs}, {false}, false);
            check(b.ok, label + ": build");
            if (!b.ok) { continue; }
            const SurfGBS& g = b.gbs;
            check(g.num_sides[1] == 1 && g.periodic[1] && g.periodic_ribbon[1], label + ": one closed side");
            check(g.num_sides[0] == 4 && !g.periodic[0], label + ": the perimeter as it was");
            check(g.side_inputs[1] == std::vector<std::vector<size_t>>{{0, 1, 2, 3}}, label + ": made of the four ribbons, in order");
            check(g.num_segments[1] == std::vector<size_t>{4}, label + ": four segments");
            check(SurfGBS::periodicRibbonColumns(g.ribbons[1][0]) == 12, label + ": twelve distinct columns");
            // The closed ribbon is the four arcs, a quarter of the parameter each.
            double worst = 0.0;
            for (size_t q = 0; q < 4; ++q) {
                for (int i = 0; i <= 20; ++i) {
                    const double u = i / 20.0;
                    for (const double v : {0.0, 0.5, 1.0}) {
                        // (Just inside the period at its end.)
                        const double at = std::min((double(q) + u) / 4.0, 1.0 - 1e-12);
                        worst = std::max(worst, (g.ribbons[1][0].eval(at, v) - arcs[q].eval(u, v)).norm());
                    }
                }
            }
            checkBelow(worst, 1e-9, label + ": the closed ribbon is the four arcs");
            checkPeriodicS(g, 1, label);
            checkBelow(loopError(b, 1), 1e-9, label + ": the surface interpolates the hole");
            checkBelow(loopError(b, 0), 1e-9, label + ": the surface interpolates the perimeter");
            // The closed ribbon is a valid one: given as such, it loads and
            // is interpolated likewise. (The mesh differs: the merged loop
            // is sampled segment by segment.)
            Built direct;
            build(direct, {{g.ribbons[1][0]}}, {true}, false);
            check(direct.ok, label + ": the closed ribbon loads as one");
            if (direct.ok) {
                check(direct.gbs.periodic_ribbon[1] && direct.gbs.num_sides[1] == 1, label + ": and is one closed side");
                checkBelow(loopError(direct, 1), 1e-9, label + ": and is interpolated");
            }
        }
        // Without merging: four sides with corners, as before.
        {
            const std::string label = "hole not merged, " + way;
            g_merge_smooth_corners = false;
            Built b;
            build(b, {arcs}, {false}, false);
            g_merge_smooth_corners = true;
            check(b.ok, label + ": build");
            if (b.ok) {
                check(b.gbs.num_sides[1] == 4 && !b.gbs.periodic[1] && !b.gbs.periodic_ribbon[1], label + ": four sides, not periodic");
                checkBelow(loopError(b, 1), 1e-9, label + ": the surface interpolates the hole");
            }
        }
        // Corners at three joints: three sides, one of two arcs.
        {
            const std::string label = "hole with three corners, " + way;
            Built b;
            build(b, {arcLoop(clockwise, {0, 2, 3})}, {false}, false);
            check(b.ok, label + ": build");
            if (b.ok) {
                const SurfGBS& g = b.gbs;
                check(g.num_sides[1] == 3 && !g.periodic[1] && !g.periodic_ribbon[1], label + ": three sides with corners");
                check(g.side_inputs[1] == std::vector<std::vector<size_t>>{{0, 1}, {2}, {3}}, label + ": the two arcs that join smoothly are one side");
                check(g.ribbons[1][0].numControlPoints()[0] == 7 && g.ribbons[1][1].numControlPoints()[0] == 4, label + ": seven columns and four");
                check(g.num_segments[1] == std::vector<size_t>{2, 1, 1}, label + ": segments");
                checkBelow(loopError(b, 1), 1e-9, label + ": the surface interpolates the hole");
            }
        }
        // The same with the smooth joint where the loop's order begins: the last ribbon joins the first.
        {
            const std::string label = "hole with corners at joints 1, 2 and 3, " + way;
            Built b;
            build(b, {arcLoop(clockwise, {1, 2, 3})}, {false}, false);
            check(b.ok, label + ": build");
            if (b.ok) {
                const SurfGBS& g = b.gbs;
                check(g.num_sides[1] == 3 && !g.periodic[1], label + ": three sides with corners");
                check(g.side_inputs[1] == std::vector<std::vector<size_t>>{{3, 0}, {1}, {2}}, label + ": the last ribbon joins the first");
                checkBelow(loopError(b, 1), 1e-9, label + ": the surface interpolates the hole");
            }
        }
        // Corners at two joints only: two sides would be left, which the
        // local parameters of a hole cannot have; three are kept.
        {
            const std::string label = "hole with two corners, " + way;
            Built b;
            build(b, {arcLoop(clockwise, {0, 2})}, {false}, false);
            check(b.ok, label + ": build");
            if (b.ok) {
                const SurfGBS& g = b.gbs;
                check(g.num_sides[1] == 3 && !g.periodic[1] && !g.periodic_ribbon[1], label + ": three sides, not two");
                check(g.side_inputs[1] == std::vector<std::vector<size_t>>{{0, 1}, {2}, {3}}, label + ": the last two ribbons stay apart");
                checkBelow(loopError(b, 1), 1e-9, label + ": the surface interpolates the hole");
            }
        }
    }
}

// A hole whose ribbons all merge but for one corner keeps three sides.
// merge_angle_tolerance: a joint that turns by less counts as smooth, and
// the merged side keeps the kink.
void testMergeTolerance() {
    check(SurfGBS::InputParams().merge_angle_tolerance == 5.0, "merge tolerance: 5 degrees by default");
    for (const bool clockwise : {false, true}) {
        const std::string way = clockwise ? "clockwise" : "counter-clockwise";
        g_kink_degrees = 2.0;
        const auto arcs = arcLoop(clockwise, {1, 3});
        g_kink_degrees = 40.0;
        // Kinks of two degrees are within the default: one closed ribbon,
        // which is the four arcs as they are.
        {
            const std::string label = "hole with 2-degree kinks, " + way;
            Built b;
            build(b, {arcs}, {false}, false);
            check(b.ok, label + ": build");
            if (b.ok) {
                const SurfGBS& g = b.gbs;
                check(g.num_sides[1] == 1 && g.periodic_ribbon[1], label + ": one closed side");
                double worst = 0.0;
                for (size_t q = 0; q < 4; ++q) {
                    for (int i = 0; i <= 20; ++i) {
                        const double u = i / 20.0;
                        for (const double v : {0.0, 0.5, 1.0}) {
                            const double at = std::min((double(q) + u) / 4.0, 1.0 - 1e-12);
                            worst = std::max(worst, (g.ribbons[1][0].eval(at, v) - arcs[q].eval(u, v)).norm());
                        }
                    }
                }
                checkBelow(worst, 1e-9, label + ": the closed ribbon is the four arcs");
                checkBelow(loopError(b, 1), 1e-9, label + ": the surface interpolates the hole");
            }
        }
        // With a tolerance below them they are corners: the two sides left
        // are too few for a hole, and it keeps three.
        {
            const std::string label = "hole with 2-degree kinks, tolerance 1 degree, " + way;
            g_merge_angle = 1.0;
            Built b;
            build(b, {arcs}, {false}, false);
            g_merge_angle = 5.0;
            check(b.ok, label + ": build");
            if (b.ok) {
                check(b.gbs.num_sides[1] == 3 && !b.gbs.periodic_ribbon[1], label + ": three sides with corners");
                checkBelow(loopError(b, 1), 1e-9, label + ": the surface interpolates the hole");
            }
        }
        // And just above them they are smooth again.
        {
            const std::string label = "hole with 2-degree kinks, tolerance 2.5 degrees, " + way;
            g_merge_angle = 2.5;
            Built b;
            build(b, {arcs}, {false}, false);
            g_merge_angle = 5.0;
            check(b.ok && b.gbs.num_sides[1] == 1 && b.gbs.periodic_ribbon[1], label + ": one closed side");
        }
        // Tolerance 0: nothing is merged, smooth or not.
        {
            const std::string label = "smooth hole, tolerance 0, " + way;
            g_merge_angle = 0.0;
            Built b;
            build(b, {arcLoop(clockwise, {})}, {false}, false);
            g_merge_angle = 5.0;
            check(b.ok && b.gbs.num_sides[1] == 4 && !b.gbs.periodic_ribbon[1], label + ": four sides");
        }
    }
}

// The jump of the first derivative in u of a ribbon across u (the seam of a
// closed ribbon at u = 0), relative to the derivative, on both rows.
double tangentJump(const SurfGBS::Ribbon& rib, double u) {
    const double eps = 1e-9;
    double worst = 0.0;
    for (const double v : {0.0, 1.0}) {
        Geometry::VectorMatrix before, after;
        rib.eval(u < eps ? 1.0 - eps : u - eps, v, 1, before);
        rib.eval(u + eps, v, 1, after);
        worst = std::max(worst, (before[1][0] - after[1][0]).norm() / std::max(before[1][0].norm(), 1e-300));
    }
    return worst;
}

// Two cubic Bezier ribbons that close on each other smoothly (an oval),
// both rows with equal handles at the joints: C1 as they are.
// (`lower`: the handles of the second ribbon, if not those of the first --
// the two then join G1 only, and are not alike.)
std::vector<SurfGBS::Ribbon> ovalLoop(bool swapped, size_t degree = 3, double lower = 1.2) {
    const double cx = 5.0, cy = 4.8, r = 1.5, k = 1.2;
    const double unit[2][4][2] = {{{-1, 0}, {-1, k}, {1, k}, {1, 0}}, {{1, 0}, {1, -lower}, {-1, -lower}, {-1, 0}}};
    std::vector<SurfGBS::Ribbon> arcs;
    for (size_t q = 0; q < 2; ++q) {
        const size_t which = swapped ? 1 - q : q;
        Geometry::PointVector cpts;
        for (size_t i = 0; i < 4; ++i) {
            const double x = unit[which][i][0], y = unit[which][i][1];
            cpts.push_back({cx + r * x, cy + r * y, 0.0});
            cpts.push_back({cx + 1.25 * r * x, cy + 1.25 * r * y, 0.1});
        }
        arcs.emplace_back(3, 1, Geometry::DoubleVector{0, 0, 0, 0, 1, 1, 1, 1},
                          Geometry::DoubleVector{0, 0, 1, 1}, cpts);
        // (The same ribbon with a higher degree is C1 at its ends as well.)
        for (size_t d = 3; d < degree; ++d) { arcs.back() = SurfGBS::elevate_ribbon_degree(arcs.back()); }
    }
    return arcs;
}

// merge_continuity = 1 (the default): the joint column is dropped and the joint is a
// knot of multiplicity degree - 1, so that the merged ribbon is C1 in u --
// also at the seam of a hole that becomes one closed ribbon.
void testC1Merge() {
    check(SurfGBS::InputParams().merge_continuity == 1, "C1 merge: the default");
    g_c1_merge = true;
    for (const bool clockwise : {false, true}) {
        const std::string way = clockwise ? "clockwise" : "counter-clockwise";
        // Four arcs of a circle: the boundary row is C1 as given, the
        // second row is not (its inner columns are raised).
        {
            const std::string label = "C1-merged hole, " + way;
            const auto arcs = arcLoop(clockwise, {});
            Built b;
            build(b, {arcs}, {false}, false);
            check(b.ok, label + ": build");
            if (b.ok) {
                const SurfGBS& g = b.gbs;
                check(g.num_sides[1] == 1 && g.periodic[1] && g.periodic_ribbon[1], label + ": one closed side");
                check(g.num_segments[1] == std::vector<size_t>{4}, label + ": four segments");
                check(SurfGBS::periodicRibbonColumns(g.ribbons[1][0]) == 8, label + ": eight distinct columns");
                double boundary = 0.0, jump = 0.0;
                for (size_t q = 0; q < 4; ++q) {
                    jump = std::max(jump, tangentJump(g.ribbons[1][0], double(q) / 4.0));
                    for (int i = 0; i <= 20; ++i) {
                        const double at = std::min((double(q) + i / 20.0) / 4.0, 1.0 - 1e-12);
                        boundary = std::max(boundary, (g.ribbons[1][0].eval(at, 0.0) - arcs[q].eval(i / 20.0, 0.0)).norm());
                    }
                }
                checkBelow(boundary, 1e-9, label + ": the boundary is the four arcs");
                // The samples of the loop go once around it, evenly by arc
                // length within every arc (the knots of this closed ribbon
                // are not symmetric: its reversed copy is another curve).
                const auto& samples = g.boundary_points[1][0];
                double length = 0.0, shortest = 1e300, longest = 0.0;
                for (size_t i = 0; i + 1 < samples.size(); ++i) {
                    const double step = (samples[i + 1] - samples[i]).norm();
                    length += step;
                    shortest = std::min(shortest, step);
                    longest = std::max(longest, step);
                }
                checkBelow(std::abs(length - 2.0 * kPi * 1.5), 0.01 * 2.0 * kPi * 1.5, label + ": the samples go once around the circle");
                checkBelow(longest, 1.05 * shortest, label + ": evenly");
                checkBelow(jump, 1e-6, label + ": C1 at the joints and the seam, both rows");
                checkPeriodicS(g, 1, label);
                checkBelow(loopError(b, 1), 1e-9, label + ": the surface interpolates the hole");
            }
        }
        // Corners at three joints: the two arcs that join smoothly are one
        // side of six columns, C1 at the joint.
        {
            const std::string label = "C1 merge, hole with three corners, " + way;
            Built b;
            build(b, {arcLoop(clockwise, {0, 2, 3})}, {false}, false);
            check(b.ok, label + ": build");
            if (b.ok) {
                const SurfGBS& g = b.gbs;
                check(g.num_sides[1] == 3 && !g.periodic_ribbon[1], label + ": three sides");
                check(g.ribbons[1][0].numControlPoints()[0] == 6 && g.ribbons[1][1].numControlPoints()[0] == 4, label + ": six columns and four");
                check(g.ribbons[1][0].basisU().knots() == Geometry::DoubleVector{0, 0, 0, 0, 0.5, 0.5, 1, 1, 1, 1}, label + ": a double knot at the joint");
                checkBelow(tangentJump(g.ribbons[1][0], 0.5), 1e-6, label + ": C1 at the joint");
                checkBelow(loopError(b, 1), 1e-9, label + ": the surface interpolates the hole");
            }
        }
        // Kinks of two degrees are smoothed away.
        {
            const std::string label = "C1 merge, hole with 2-degree kinks, " + way;
            g_kink_degrees = 2.0;
            const auto arcs = arcLoop(clockwise, {1, 3});
            g_kink_degrees = 40.0;
            Built b;
            build(b, {arcs}, {false}, false);
            check(b.ok && b.gbs.num_sides[1] == 1 && b.gbs.periodic_ribbon[1], label + ": one closed side");
            if (b.ok && b.gbs.num_sides[1] == 1) {
                double jump = 0.0, off = 0.0;
                for (size_t q = 0; q < 4; ++q) {
                    jump = std::max(jump, tangentJump(b.gbs.ribbons[1][0], double(q) / 4.0));
                    for (int i = 0; i <= 20; ++i) {
                        const double at = std::min((double(q) + i / 20.0) / 4.0, 1.0 - 1e-12);
                        off = std::max(off, (b.gbs.ribbons[1][0].eval(at, 0.0) - arcs[q].eval(i / 20.0, 0.0)).norm());
                    }
                }
                checkBelow(jump, 1e-6, label + ": C1 at the joints and the seam");
                // (The joint moves by half the difference of the two handles: 1.5 * 0.55 * 2 sin(1 degree) / 2.)
                checkBelow(off, 0.02, label + ": the boundary stays near the arcs");
                check(off > 1e-4, label + ": but is not the arcs");
            }
        }
    }
    // Two ribbons that close on each other: every span is next to the seam,
    // and the closed ribbon is the two as given (they are C1), whichever
    // of them is first.
    for (const size_t degree : {3, 4, 5, 6}) {
    const std::string oval = "C1-merged oval of degree " + std::to_string(degree);
    Built first, second;
    build(first, {ovalLoop(false, degree)}, {false}, false);
    build(second, {ovalLoop(true, degree)}, {false}, false);
    check(first.ok && second.ok, oval + ": build");
    if (first.ok && second.ok) {
        const auto& a = first.gbs.ribbons[1][0];
        const auto& c = second.gbs.ribbons[1][0];
        check(first.gbs.periodic_ribbon[1] && second.gbs.periodic_ribbon[1] && SurfGBS::periodicRibbonColumns(a) == 2 * (degree - 1), oval + ": one closed side of 2 (degree - 1) columns");
        const auto given = ovalLoop(false, degree);
        double off = 0.0, turned = 0.0, jump = 0.0;
        for (size_t q = 0; q < 2; ++q) {
            jump = std::max(jump, tangentJump(a, double(q) / 2.0));
            for (int i = 0; i <= 20; ++i) {
                const double at = std::min((double(q) + i / 20.0) / 2.0, 1.0 - 1e-12);
                const double other = std::min((double(1 - q) + i / 20.0) / 2.0, 1.0 - 1e-12);
                for (const double v : {0.0, 0.5, 1.0}) {
                    off = std::max(off, (a.eval(at, v) - given[q].eval(i / 20.0, v)).norm());
                    turned = std::max(turned, (a.eval(at, v) - c.eval(other, v)).norm());
                }
            }
        }
        checkBelow(off, 1e-9, oval + ": the closed ribbon is the two ribbons");
        checkBelow(turned, 1e-9, oval + ": the same from the other ribbon on");
        checkBelow(jump, 1e-6, oval + ": C1 at the joint and the seam");
        checkBelow(loopError(first, 1), 1e-9, oval + ": the surface interpolates the hole");
    }
    }
    // The samples of a closed side go once around it, in order and evenly
    // by arc length within every segment -- also when the loop is not
    // symmetric (the knots of a C1-merged loop are not: its reversed copy
    // is not the same curve).
    for (const size_t degree : {3, 4}) {
        const std::string label = "C1-merged lopsided oval of degree " + std::to_string(degree);
        Built b;
        build(b, {ovalLoop(false, degree, 0.5)}, {false}, false);
        check(b.ok && b.gbs.periodic_ribbon[1], label + ": one closed side");
        if (!b.ok || !b.gbs.periodic_ribbon[1]) { continue; }
        const auto& rib = b.gbs.ribbons[1][0];
        const auto& samples = b.gbs.boundary_points[1][0];
        const auto& params = b.gbs.domain_boundary_params[1][0];
        bool ordered = samples.size() == params.size() && samples.size() > 8;
        double uneven = 0.0, off = 0.0;
        for (size_t segment = 0; ordered && segment < 2; ++segment) {
            double shortest = 1e300, longest = 0.0;
            for (size_t i = 0; i + 1 < samples.size(); ++i) {
                ordered = ordered && params[i + 1] > params[i];
                const double mid = 0.5 * (params[i] + params[i + 1]);
                if ((mid < 0.5) != (segment == 0)) { continue; }
                const double step = (samples[i + 1] - samples[i]).norm();
                shortest = std::min(shortest, step);
                longest = std::max(longest, step);
            }
            uneven = std::max(uneven, longest / shortest);
        }
        for (size_t i = 0; ordered && i < samples.size(); ++i) {
            const auto p = rib.eval(std::min(params[i], 1.0 - 1e-12), 0.0);
            off = std::max(off, (Eigen::Vector3d(p[0], p[1], p[2]) - samples[i]).norm());
        }
        check(ordered, label + ": the samples are in order");
        checkBelow(off, 1e-9, label + ": and on the ribbon");
        checkBelow(uneven, 1.1, label + ": evenly spaced within a segment");
    }
    g_c1_merge = false;
}

using libcdgbs::LoopFlattener;
using libcdgbs::TriangleWrapper;

// The pipeline of build() with the parameters changed by `change`.
template <class Change>
void buildWith(Built& b, const std::vector<std::vector<SurfGBS::Ribbon>>& holes, const std::vector<bool>& closed,
               Change change) {
    std::vector<std::vector<SurfGBS::Ribbon>> ribbons{squareLoop()};
    std::vector<bool> periodic_loops{false};
    for (size_t k = 0; k < holes.size(); ++k) {
        ribbons.push_back(holes[k]);
        periodic_loops.push_back(closed[k]);
    }
    SurfGBS::InputParams params;
    params.target_length = g_target_length;
    params.deform_value = g_deform_value;
    change(params);
    b.ok = b.gbs.load_ribbons(ribbons, params, {}, nullptr, periodic_loops) &&
           b.gbs.compute_domain_boundary() && b.gbs.compute_domain_mesh() &&
           b.gbs.compute_local_parameters() && b.gbs.compute_blend_functions() &&
           b.gbs.evaluate_mesh(b.surface, true, SurfGBS::GBS);
}

// Of the mesh of the domain: its smallest angle (degrees) and largest area.
struct MeshMeasure {
    double min_angle = 180.0, max_area = 0.0, mean_area = 0.0;
    size_t vertices = 0, boundary = 0, faces = 0;
    size_t below30 = 0;  // triangles with an angle below 30 degrees
};
MeshMeasure measure(const SurfGBS& g) {
    MeshMeasure m;
    const Mesh& mesh = g.meshDomain;
    m.vertices = mesh.n_vertices();
    for (const auto& loop : g.domain_boundary_vertices) {
        for (const auto& side : loop) { m.boundary += side.size() - 1; }
    }
    for (const auto f : mesh.faces()) {
        Eigen::Vector2d p[3];
        size_t k = 0;
        for (const auto v : mesh.fv_range(f)) {
            const auto q = mesh.point(v);
            p[k++] = Eigen::Vector2d(q[0], q[1]);
        }
        const double area = 0.5 * std::abs((p[1] - p[0]).x() * (p[2] - p[0]).y() - (p[1] - p[0]).y() * (p[2] - p[0]).x());
        m.max_area = std::max(m.max_area, area);
        m.mean_area += area;
        ++m.faces;
        double smallest = 180.0;
        for (size_t i = 0; i < 3; ++i) {
            const Eigen::Vector2d a = p[(i + 1) % 3] - p[i], c = p[(i + 2) % 3] - p[i];
            const double angle = std::atan2(std::abs(a.x() * c.y() - a.y() * c.x()), a.dot(c)) * 180.0 / kPi;
            smallest = std::min(smallest, angle);
        }
        m.min_angle = std::min(m.min_angle, smallest);
        m.below30 += smallest < 30.0 ? 1 : 0;
    }
    if (m.faces > 0) { m.mean_area /= double(m.faces); }
    return m;
}

// The bounding box of a loop of the domain: its centre and its diagonal.
std::pair<Eigen::Vector3d, double> loopBox(const SurfGBS& g, size_t loop) {
    Eigen::Vector3d lo = Eigen::Vector3d::Constant(1e300), hi = Eigen::Vector3d::Constant(-1e300);
    for (const auto& side : g.domain_boundary_curves[loop]) {
        for (const auto& p : side) {
            lo = lo.cwiseMin(p);
            hi = hi.cwiseMax(p);
        }
    }
    return {0.5 * (lo + hi), (hi - lo).norm()};
}

// The parameters of the domain: the mesh, and how the holes are placed.
void testDomainOptions() {
    {
        const SurfGBS::InputParams p;
        check(p.mesh_min_angle == 25.0 && p.mesh_area_factor == 1.0, "domain options: the defaults of the mesh");
        check(p.hole_fit.max_iterations == 100 && p.hole_fit.damping == 1e-3 && p.hole_fit.step_tolerance == 1e-9 &&
                  p.hole_fit.cost_tolerance == 1e-13 && p.hole_fit.relative && !p.hole_fit.rotate &&
                  p.hole_fit.diameter_stride == 5,
              "domain options: the defaults of the fit");
        check(p.arclength_sampling && p.global_inner_loop_scale == 1.0 && p.simple_domain_min_bulge == 0.1 && p.simple_domain_min_reverse_bulge == 0.01,
              "domain options: the defaults of the rest");
    }
    const auto arcs = arcLoop(false, {});
    const double unit_area = std::sqrt(3.0) / 4.0 * g_target_length * g_target_length;

    // ---- The mesh ----
    Built plain;
    buildWith(plain, {arcs}, {false}, [](SurfGBS::InputParams&) {});
    check(plain.ok, "mesh options: build");
    if (!plain.ok) { return; }
    const MeshMeasure base = measure(plain.gbs);
    // (The bounds hold where Triangle may add points: not on the loops,
    // whose samples stay as they are, so not for every triangle at them.)
    checkBelow(base.mean_area, unit_area, "mesh options: the area bound by default, in the mean");
    for (const double factor : {0.25, 4.0}) {
        const std::string label = "mesh area factor " + std::to_string(factor);
        Built b;
        buildWith(b, {arcs}, {false}, [&](SurfGBS::InputParams& p) { p.mesh_area_factor = factor; });
        check(b.ok, label + ": build");
        if (!b.ok) { continue; }
        const MeshMeasure m = measure(b.gbs);
        check(m.boundary == base.boundary, label + ": the samples of the boundary are the same");
        checkBelow(m.mean_area, factor * unit_area, label + ": the area bound, in the mean");
        check(factor < 1.0 ? m.max_area < base.max_area : m.max_area > base.max_area, label + ": smaller or larger triangles");
        check(factor < 1.0 ? m.vertices > base.vertices : m.vertices < base.vertices, label + ": a finer or coarser interior");
        checkBelow(loopError(b, 1), 1e-9, label + ": the surface interpolates the hole");
        checkBelow(loopError(b, 0), 1e-9, label + ": and the perimeter");
    }
    for (const double factor : {0.0, -2.0, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}) {
        Built b;
        buildWith(b, {arcs}, {false}, [&](SurfGBS::InputParams& p) { p.mesh_area_factor = factor; });
        check(b.ok && b.gbs.meshDomain.n_vertices() == base.vertices, "mesh area factor that is none: as 1");
    }
    {
        // The angle: without a bound the mesh has worse triangles and no
        // more vertices; beyond 33 degrees it is as at 33.
        Built none, more, capped, beyond;
        buildWith(none, {arcs}, {false}, [](SurfGBS::InputParams& p) { p.mesh_min_angle = 0.0; });
        buildWith(more, {arcs}, {false}, [](SurfGBS::InputParams& p) { p.mesh_min_angle = 30.0; });
        buildWith(capped, {arcs}, {false}, [](SurfGBS::InputParams& p) { p.mesh_min_angle = 33.0; });
        buildWith(beyond, {arcs}, {false}, [](SurfGBS::InputParams& p) { p.mesh_min_angle = 80.0; });
        check(none.ok && more.ok && capped.ok && beyond.ok, "mesh angle: builds");
        if (none.ok && more.ok && capped.ok && beyond.ok) {
            const MeshMeasure m0 = measure(none.gbs), m30 = measure(more.gbs);
            std::cout << "mesh angle: triangles with an angle below 30 degrees: " << m0.below30 << " of " << m0.faces
                      << " (no bound), " << base.below30 << " of " << base.faces << " (25), " << m30.below30 << " of "
                      << m30.faces << " (30); vertices " << m0.vertices << ", " << base.vertices << ", " << m30.vertices
                      << std::endl;
            check(m0.boundary == base.boundary && m30.boundary == base.boundary, "mesh angle: the samples of the boundary are the same");
            check(m30.below30 < m0.below30, "mesh angle: a bound of 30 degrees leaves fewer triangles below it");
            check(m0.vertices <= base.vertices && base.vertices <= m30.vertices, "mesh angle: and no fewer vertices");
            check(capped.gbs.meshDomain.n_vertices() == beyond.gbs.meshDomain.n_vertices(), "mesh angle: beyond 33 degrees as at 33");
            checkBelow(loopError(none, 1), 1e-9, "mesh angle 0: the surface interpolates the hole");
            checkBelow(loopError(more, 1), 1e-9, "mesh angle 30: the surface interpolates the hole");
        }
        Built negative;
        buildWith(negative, {arcs}, {false}, [](SurfGBS::InputParams& p) { p.mesh_min_angle = -5.0; });
        check(negative.ok && none.ok && negative.gbs.meshDomain.n_vertices() == none.gbs.meshDomain.n_vertices(), "mesh angle below 0: as 0");
    }
    {
        // A domain so small that six decimals would write the area as zero.
        TriangleWrapper triangle;
        const double e = 1e-4;
        std::vector<std::vector<std::vector<Eigen::Vector3d>>> square(1);
        const Eigen::Vector3d corners[4] = {{0, 0, 0}, {e, 0, 0}, {e, e, 0}, {0, e, 0}};
        for (size_t side = 0; side < 4; ++side) {
            std::vector<Eigen::Vector3d> points;
            for (int i = 0; i <= 8; ++i) {
                points.push_back(corners[side] + (corners[(side + 1) % 4] - corners[side]) * (i / 8.0));
            }
            square[0].push_back(points);
        }
        const Mesh small = triangle.triangulate_loop(square, e / 8.0);
        check(small.n_vertices() > 32 && small.n_vertices() < 200, "a tiny domain is meshed (" + std::to_string(small.n_vertices()) + " vertices)");
    }

    // restrict_params on a hole with corners: the widths of its sides are
    // the knot spans of their neighbours too. (C0 merge: side 0 is two
    // arcs with a knot in the middle, the other two are Bezier.)
    {
        Built b;
        buildWith(b, {arcLoop(false, {0, 2, 3})}, {false}, [](SurfGBS::InputParams& p) {
            p.restrict_params = true;
            p.merge_continuity = 0;
        });
        check(b.ok && b.gbs.num_sides[1] == 3, "restrict on a hole: build");
        if (b.ok && b.gbs.num_sides[1] == 3) {
            const auto& w = b.gbs.h_widths[1];
            check(w[1][0] == 0.5 && w[2][1] == 0.5, "restrict on a hole: half of the merged side");
            check(w[0][0] == 1.0 && w[0][1] == 1.0 && w[1][1] == 1.0 && w[2][0] == 1.0, "restrict on a hole: all of a Bezier side");
            check(b.gbs.h_widths[0] == std::vector<std::array<double, 2>>(4, std::array<double, 2>{1.0, 1.0}),
                  "restrict: the Bezier sides of the perimeter in full");
            checkBelow(loopError(b, 1), 1e-9, "restrict on a hole: the surface interpolates the hole");
        }
        // A closed side has no neighbours: nothing to restrict.
        Built closed;
        buildWith(closed, {arcs}, {false}, [](SurfGBS::InputParams& p) { p.restrict_params = true; });
        check(closed.ok && closed.gbs.periodic_ribbon[1] && closed.gbs.h_widths[1].size() == 1 &&
                  closed.gbs.h_widths[1][0][0] == 1.0 && closed.gbs.h_widths[1][0][1] == 1.0,
              "restrict: a closed side keeps the full width");
        if (closed.ok) { checkBelow(loopError(closed, 1), 1e-9, "restrict with a closed side: the surface interpolates the hole"); }
    }

    // ---- The holes ----
    const auto box = loopBox(plain.gbs, 1);
    {
        Built scaled;
        buildWith(scaled, {arcs}, {false}, [](SurfGBS::InputParams& p) { p.global_inner_loop_scale = 0.5; });
        check(scaled.ok, "holes scaled: build");
        if (scaled.ok) {
            const auto b = loopBox(scaled.gbs, 1);
            checkBelow(std::abs(b.second - 0.5 * box.second), 1e-9, "holes scaled: half the size");
            // Every sample half way to the centroid of the hole.
            const Eigen::Vector3d centre = GeomUtil::centroid(plain.gbs.domain_boundary_curves[1]);
            double off = 0.0;
            for (size_t side = 0; side < plain.gbs.domain_boundary_curves[1].size(); ++side) {
                for (size_t i = 0; i < plain.gbs.domain_boundary_curves[1][side].size(); ++i) {
                    const Eigen::Vector3d expected = centre + 0.5 * (plain.gbs.domain_boundary_curves[1][side][i] - centre);
                    off = std::max(off, (scaled.gbs.domain_boundary_curves[1][side][i] - expected).norm());
                }
            }
            checkBelow(off, 1e-9, "holes scaled: about their centroid");
            checkBelow(loopError(scaled, 1), 1e-9, "holes scaled: the surface interpolates the hole");
        }
    }
    Built fitted;
    buildWith(fitted, {arcs}, {false}, [](SurfGBS::InputParams& p) { p.global_inner_loop_scale = 0.0; });
    check(fitted.ok, "holes fitted: build");
    if (!fitted.ok) { return; }
    const auto fit = loopBox(fitted.gbs, 1);
    std::cout << "holes fitted: size " << fit.second / box.second << " of the projected one, moved by "
              << (fit.first - box.first).norm() << std::endl;
    check(fit.second > 0.05 * box.second && fit.second < box.second, "holes fitted: smaller than projected, not gone");
    checkBelow(loopError(fitted, 1), 1e-9, "holes fitted: the surface interpolates the hole");
    {
        // The values that were fixed, given as options: the same domain.
        Built same;
        buildWith(same, {arcs}, {false}, [](SurfGBS::InputParams& p) {
            p.global_inner_loop_scale = 0.0;
            p.hole_fit.max_iterations = 100;
            p.hole_fit.damping = 1e-3;
            p.hole_fit.step_tolerance = 1e-9;
            p.hole_fit.cost_tolerance = 1e-13;
            p.hole_fit.relative = true;
            p.hole_fit.rotate = false;
            p.hole_fit.diameter_stride = 5;
        });
        check(same.ok && same.gbs.domain_boundary_curves == fitted.gbs.domain_boundary_curves, "hole fit: the defaults are the former values");
    }
    {
        // No steps: the hole as the fit starts from it -- half its size,
        // scaled about the origin of the domain.
        Built start;
        buildWith(start, {arcs}, {false}, [](SurfGBS::InputParams& p) {
            p.global_inner_loop_scale = 0.0;
            p.hole_fit.max_iterations = 0;
        });
        check(start.ok, "hole fit, no steps: build");
        if (start.ok) {
            const auto b = loopBox(start.gbs, 1);
            checkBelow(std::abs(b.second - 0.5 * box.second), 1e-9, "hole fit, no steps: half the size");
            checkBelow((b.first - 0.5 * box.first).norm(), 1e-9, "hole fit, no steps: about the origin");
        }
    }
    {
        // One step is not the whole fit; a loose tolerance ends it early.
        Built one, loose;
        buildWith(one, {arcs}, {false}, [](SurfGBS::InputParams& p) {
            p.global_inner_loop_scale = 0.0;
            p.hole_fit.max_iterations = 1;
        });
        buildWith(loose, {arcs}, {false}, [](SurfGBS::InputParams& p) {
            p.global_inner_loop_scale = 0.0;
            p.hole_fit.step_tolerance = 1e3;
        });
        check(one.ok && loose.ok, "hole fit, one step / loose tolerance: build");
        if (one.ok && loose.ok) {
            check(one.gbs.domain_boundary_curves != fitted.gbs.domain_boundary_curves, "hole fit, one step: not the whole fit");
            const auto b = loopBox(loose.gbs, 1);
            checkBelow(std::abs(b.second - 0.5 * box.second), 1e-9, "hole fit, loose step tolerance: ends before the first step");
        }
    }
    // The other choices: each gives a valid domain and patch.
    struct Variant {
        const char* name;
        void (*set)(LoopFlattener::PlacementOptions&);
    };
    const Variant variants[] = {
        {"absolute residuals", [](LoopFlattener::PlacementOptions& o) { o.relative = false; }},
        {"rotation", [](LoopFlattener::PlacementOptions& o) { o.rotate = true; }},
        {"no diameters", [](LoopFlattener::PlacementOptions& o) { o.diameter_stride = 0; }},
        {"every diameter", [](LoopFlattener::PlacementOptions& o) { o.diameter_stride = 1; }},
        {"strong damping", [](LoopFlattener::PlacementOptions& o) { o.damping = 10.0; }},
        {"damping that is none", [](LoopFlattener::PlacementOptions& o) { o.damping = 0.0; }},
        {"loose cost tolerance", [](LoopFlattener::PlacementOptions& o) { o.cost_tolerance = 0.5; }},
    };
    for (const Variant& variant : variants) {
        const std::string label = std::string("hole fit, ") + variant.name;
        Built b;
        buildWith(b, {arcs}, {false}, [&](SurfGBS::InputParams& p) {
            p.global_inner_loop_scale = 0.0;
            variant.set(p.hole_fit);
        });
        check(b.ok, label + ": build");
        if (!b.ok) { continue; }
        const auto v = loopBox(b.gbs, 1);
        std::cout << label << ": size " << v.second / box.second << ", moved by " << (v.first - box.first).norm() << std::endl;
        check(std::isfinite(v.second) && v.second > 0.02 * box.second && v.second <= box.second * (1.0 + 1e-9), label + ": a hole of a sensible size");
        checkBelow(loopError(b, 1), 1e-9, label + ": the surface interpolates the hole");
    }
    {
        Built none;
        buildWith(none, {arcs}, {false}, [](SurfGBS::InputParams& p) {
            p.global_inner_loop_scale = 0.0;
            p.hole_fit.damping = 0.0;
        });
        check(none.ok && none.gbs.domain_boundary_curves == fitted.gbs.domain_boundary_curves, "hole fit: a damping of 0 is the default one");
    }
    {
        // The overload with the values one by one is the same solve.
        std::vector<LoopFlattener::Loop2D> a(2), b;
        a[0].fixed = true;
        for (int i = 0; i < 12; ++i) {
            const double t = 2.0 * kPi * i / 12.0;
            a[0].ref.push_back({10.0 * std::cos(t), 8.0 * std::sin(t)});
            a[1].ref.push_back({2.0 + 2.0 * std::cos(t), 1.0 + 1.5 * std::sin(t)});
        }
        std::vector<LoopFlattener::DistConstraint> constraints;
        for (int i = 0; i < 12; ++i) {
            constraints.push_back({1, i, 0, i, 5.0 + 0.1 * i});
            if (i < 6) { constraints.push_back({1, i, 1, i + 6, 2.5}); }
        }
        b = a;
        LoopFlattener::solveHolePlacements(a, constraints, 100, 1e-3, 1e-9, 1e-13, true);
        LoopFlattener::solveHolePlacements(b, constraints, LoopFlattener::PlacementOptions());
        check(a[1].tx == b[1].tx && a[1].ty == b[1].ty && a[1].u == b[1].u && a[1].theta == 0.0 && b[1].theta == 0.0 &&
                  (a[1].tx != 0.0 || a[1].u != 0.0),
              "hole fit: the two forms of the solve agree");
        LoopFlattener::PlacementOptions turning;
        turning.rotate = true;
        std::vector<LoopFlattener::Loop2D> c = b;
        c[1] = LoopFlattener::Loop2D();
        c[1].ref = a[1].ref;
        LoopFlattener::solveHolePlacements(c, constraints, turning);
        check(c[1].theta != 0.0 && std::isfinite(c[1].theta) && std::isfinite(c[1].tx), "hole fit: with rotation the hole turns");
    }
}

void testOneCorner() {
    for (const bool clockwise : {false, true}) {
        for (const size_t kink : {size_t(0), size_t(2)}) {
            const std::string label = std::string("hole with one corner, at joint ") + std::to_string(kink) + (clockwise ? ", clockwise" : ", counter-clockwise");
            Built b;
            build(b, {arcLoop(clockwise, {kink})}, {false}, false);
            check(b.ok, label + ": build");
            if (!b.ok) { continue; }
            const SurfGBS& g = b.gbs;
            check(g.num_sides[1] == 3 && !g.periodic[1] && !g.periodic_ribbon[1], label + ": three sides, not one");
            size_t inputs = 0;
            for (const auto& group : g.side_inputs[1]) { inputs += group.size(); }
            check(inputs == 4, label + ": every ribbon is in a side");
            checkBelow(loopError(b, 1), 1e-9, label + ": the surface interpolates the hole");
        }
    }
}

void testRejections() {
    SurfGBS::InputParams params;
    // The perimeter cannot be a closed ribbon.
    SurfGBS a;
    check(!a.load_ribbons({{circleRibbon(6, 0.0, 0.0, 5.0, false)}}, params, {}, nullptr, {true}),
          "a closed-ribbon perimeter is rejected");
    // A closed-ribbon loop must have a single side.
    SurfGBS b;
    check(!b.load_ribbons({squareLoop(), squareLoop()}, params, {}, nullptr, {false, true}),
          "a multi-sided closed-ribbon loop is rejected");
    // An ordinary (clamped) ribbon is not in the wrapped form.
    SurfGBS c;
    check(!c.load_ribbons({squareLoop(), {straightRibbon(4, 4, 6, 6)}}, params, {},
                          nullptr, {false, true}),
          "a clamped ribbon marked as closed is rejected");
}

// writeMGBS and readMGBS agree on the closed-ribbon format.
void testFileRoundTrip() {
    Built b;
    build(b, {{circleRibbon(7, 5.0, 5.2, 1.6, false)}}, {true}, false);
    check(b.ok, "round trip: build");
    if (!b.ok) { return; }
    const std::string path = "periodic_test_roundtrip.mgbs";
    check(b.gbs.writeMGBS(path), "round trip: write");
    SurfGBS back;
    SurfGBS::InputParams params;
    params.target_length = 0.4;
    check(back.readMGBS(path, params), "round trip: read");
    check(back.num_loops == 2 && back.periodic_ribbon.size() == 2 && back.periodic_ribbon[1],
          "round trip: the hole is read as a closed ribbon");
    if (back.num_loops == 2 && back.ribbons[1].size() == 1) {
        const auto& r0 = b.gbs.ribbons[1][0];
        const auto& r1 = back.ribbons[1][0];
        check(r0.numControlPoints() == r1.numControlPoints(), "round trip: column count");
        double worst = 0.0;
        for (size_t k = 0; k < 40; ++k) {
            const double u = double(k) / 40.0;
            worst = std::max(worst, (r0.eval(u, 0.0) - r1.eval(u, 0.0)).norm());
            worst = std::max(worst, (r0.eval(u, 1.0) - r1.eval(u, 1.0)).norm());
        }
        checkBelow(worst, 1e-12, "round trip: the same ribbon");
    }
    std::remove(path.c_str());
}

} // namespace

int main() {
    testBasis();
    testClosedRibbon(false);
    testClosedRibbon(true);
    testTwoHoles();
    testBiharmonic();
    testBezierLoop();
    testRejections();
    testFileRoundTrip();
    testMergedHole();
    testOneCorner();
    testMergeTolerance();
    testC1Merge();
    testDomainOptions();

    if (failures == 0) {
        std::cout << "periodic_test: all checks passed" << std::endl;
        return 0;
    }
    std::cerr << "periodic_test: " << failures << " check(s) failed" << std::endl;
    return 1;
}
