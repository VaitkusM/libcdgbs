// Test of InputParams::merge_continuity = 2: merged ribbons joined C2, by
// one more knot removal at every joint.
//
//  - Ribbons cut out of a C2 spline side come back as that spline, exactly:
//    clamped sides of degree 3, 4 and 5 with 2 to 4 pieces, and holes that
//    become one closed ribbon (degree 3 and 4), seam included.
//  - Ribbons that are not C2 at their joints give a side that is, in every
//    layer, near the given ones; for cubics the new column is the mean of
//    2 a2 - a1 and 2 b1 - b2.
//  - Degree 2: the C1 form.
//  - 0 and 1 are the C0 and C1 forms; other values count as the nearer.
//  - The examples are evaluated with it, with harmonic and implicit parameters.
//
// Run from the tests directory (the examples are read as ../examples/...).

#include "libcdgbs/SurfGBS.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

using libcdgbs::Mesh;
using libcdgbs::SurfGBS;
using Ribbon = Geometry::BSSurface;
using Point = Geometry::Point3D;

int failures = 0;

void check(bool ok, const std::string& what) {
    if (!ok) {
        ++failures;
        std::cout << "FAILED: " << what << std::endl;
    }
}

// Numbers in [0, 1), the same on every machine.
struct Random {
    unsigned long long state = 88172645463325252ULL;
    double operator()() {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        return double(state % 1000003ULL) / 1000003.0;
    }
};

double binomial(std::size_t n, std::size_t k) {
    double c = 1.0;
    for (std::size_t i = 1; i <= k; ++i) { c = c * double(n - k + i) / double(i); }
    return c;
}

// The part of a ribbon between u0 and u1 as a Bezier ribbon of its degrees
// (the ribbon must be one polynomial piece in u there, and Bezier in v).
Ribbon piece(const Ribbon& rib, double u0, double u1) {
    const std::size_t p = rib.basisU().degree(), rows = rib.numControlPoints()[1], q = rib.basisV().degree();
    const std::size_t columns = rib.numControlPoints()[0];
    // Bernstein matrix at p + 1 parameters.
    Eigen::MatrixXd B(p + 1, p + 1);
    std::vector<double> ts;
    for (std::size_t k = 0; k <= p; ++k) { ts.push_back(double(k) / double(p)); }
    for (std::size_t k = 0; k <= p; ++k) {
        for (std::size_t i = 0; i <= p; ++i) {
            B(k, i) = binomial(p, i) * std::pow(ts[k], double(i)) * std::pow(1 - ts[k], double(p - i));
        }
    }
    const Eigen::FullPivLU<Eigen::MatrixXd> lu(B);
    std::vector<std::vector<Point> > cols(p + 1, std::vector<Point>(rows));
    for (std::size_t r = 0; r < rows; ++r) {
        // Row r of the control net as a curve in u.
        Geometry::PointVector row;
        for (std::size_t c = 0; c < columns; ++c) { row.push_back(rib.controlPoint(c, r)); }
        const Geometry::BSCurve curve(p, rib.basisU().knots(), row);
        Eigen::MatrixXd values(p + 1, 3);
        for (std::size_t k = 0; k <= p; ++k) {
            const Point at = curve.eval(u0 + ts[k] * (u1 - u0));
            values.row(k) << at[0], at[1], at[2];
        }
        const Eigen::MatrixXd solved = lu.solve(values);
        for (std::size_t i = 0; i <= p; ++i) { cols[i][r] = Point(solved(i, 0), solved(i, 1), solved(i, 2)); }
    }
    Geometry::DoubleVector ku, kv;
    ku.insert(ku.end(), p + 1, 0.0);
    ku.insert(ku.end(), p + 1, 1.0);
    kv.insert(kv.end(), q + 1, 0.0);
    kv.insert(kv.end(), q + 1, 1.0);
    Geometry::PointVector cpts;
    for (std::size_t i = 0; i <= p; ++i) {
        for (std::size_t r = 0; r < rows; ++r) { cpts.push_back(cols[i][r]); }
    }
    return Ribbon(p, q, ku, kv, cpts);
}

// A straight Bezier ribbon of degree p from a to b, its second row `inward` off the first.
Ribbon straight(std::size_t p, const Point& a, const Point& b, const Point& inward) {
    Geometry::DoubleVector ku, kv{0.0, 0.0, 1.0, 1.0};
    ku.insert(ku.end(), p + 1, 0.0);
    ku.insert(ku.end(), p + 1, 1.0);
    Geometry::PointVector cpts;
    for (std::size_t i = 0; i <= p; ++i) {
        const double t = double(i) / double(p);
        const Point at = a * (1 - t) + b * t;
        cpts.push_back(at);
        cpts.push_back(at + inward);
    }
    return Ribbon(p, 1, ku, kv, cpts);
}

// A clamped spline side of degree p with n pieces, C2 at the joints (knots of
// multiplicity p - 2), from (0, 0, .) to about (10, 0, .), two rows.
Ribbon splineSide(std::size_t p, std::size_t n, Random& random) {
    Geometry::DoubleVector ku, kv{0.0, 0.0, 1.0, 1.0};
    ku.insert(ku.end(), p + 1, 0.0);
    for (std::size_t k = 1; k < n; ++k) { ku.insert(ku.end(), p - 2, double(k) / double(n)); }
    ku.insert(ku.end(), p + 1, 1.0);
    const std::size_t columns = ku.size() - p - 1;
    Geometry::PointVector cpts;
    for (std::size_t c = 0; c < columns; ++c) {
        // (Greville abscissae: the side runs at an even speed, and its joints are smooth.)
        double g = 0.0;
        for (std::size_t i = 1; i <= p; ++i) { g += ku[c + i]; }
        g /= double(p);
        const Point at(10.0 * g, 0.6 * random() - 0.3, 0.5 * random());
        cpts.push_back(at);
        cpts.push_back(at + Point(0.2 * random() - 0.1, 1.0 + 0.2 * random(), 0.3 * random()));
    }
    return Ribbon(p, 1, ku, kv, cpts);
}

// The largest distance between two ribbons at a grid of parameters.
double apart(const Ribbon& a, const Ribbon& b) {
    double worst = 0.0;
    for (int i = 0; i <= 60; ++i) {
        for (const double v : {0.0, 0.4, 1.0}) { worst = std::max(worst, (a.eval(double(i) / 60.0, v) - b.eval(double(i) / 60.0, v)).norm()); }
    }
    return worst;
}

// The largest jump of the derivative of order `order` in u at u, over the layers.
double jump(const Ribbon& rib, double u, std::size_t order) {
    const double e = 1e-9;
    double worst = 0.0;
    for (const double v : {0.0, 0.5, 1.0}) {
        Geometry::VectorMatrix left, right;
        double ul = u - e, ur = u + e;
        if (ul < 0) { ul += 1.0; }  // (a closed ribbon: across the seam)
        if (ur > 1) { ur -= 1.0; }
        rib.eval(ul, v, order, left);
        rib.eval(ur, v, order, right);
        worst = std::max(worst, (left[order][0] - right[order][0]).norm());
    }
    return worst;
}

// The largest multiplicity of a knot strictly inside the domain of a ribbon.
std::size_t interiorMultiplicity(const Ribbon& rib) {
    const auto& knots = rib.basisU().knots();
    const std::size_t p = rib.basisU().degree();
    const double low = knots[p], high = knots[knots.size() - p - 1];
    std::size_t most = 0, run = 0;
    for (std::size_t i = 0; i < knots.size(); ++i) {
        run = i > 0 && knots[i] == knots[i - 1] ? run + 1 : 1;
        if (knots[i] > low && knots[i] < high) { most = std::max(most, run); }
    }
    return most;
}

bool load(SurfGBS& surf, const std::vector<std::vector<Ribbon> >& loops, int continuity) {
    std::ostringstream quiet;
    std::streambuf* const err = std::cerr.rdbuf(quiet.rdbuf());
    std::streambuf* const out = std::cout.rdbuf(quiet.rdbuf());
    SurfGBS::InputParams params;
    params.merge_continuity = continuity;
    const bool ok = surf.load_ribbons(loops, params);
    std::cerr.rdbuf(err);
    std::cout.rdbuf(out);
    return ok;
}

void testSides() {
    Random random;
    for (const std::size_t p : {3, 4, 5}) {
        for (const std::size_t n : {2, 3, 4}) {
            const std::string name = "side of degree " + std::to_string(p) + ", " + std::to_string(n) + " pieces";
            const Ribbon side = splineSide(p, n, random);
            std::vector<Ribbon> loop;
            for (std::size_t k = 0; k < n; ++k) { loop.push_back(piece(side, double(k) / double(n), double(k + 1) / double(n))); }
            // (The pieces are the side.)
            double cut = 0.0;
            for (std::size_t k = 0; k < n; ++k) {
                for (int i = 0; i <= 10; ++i) {
                    for (const double v : {0.0, 1.0}) {
                        cut = std::max(cut, (loop[k].eval(i / 10.0, v) - side.eval((double(k) + i / 10.0) / double(n), v)).norm());
                    }
                }
            }
            check(cut <= 1e-10, name + ": (the case) the pieces are the side (" + std::to_string(cut) + ")");
            // Two straight sides close the loop, with corners.
            const Point start = side.eval(0.0, 0.0), end = side.eval(1.0, 0.0), apex(5.0, 8.0, 0.0);
            loop.push_back(straight(p, end, apex, Point(-0.8, -0.5, 0.0)));
            loop.push_back(straight(p, apex, start, Point(0.8, -0.5, 0.0)));

            for (const int continuity : {0, 1, 2}) {
                const std::string with = name + ", C" + std::to_string(continuity);
                SurfGBS surf;
                check(load(surf, {loop}, continuity), with + ": loaded");
                if (surf.ribbons.size() != 1 || surf.ribbons[0].size() != 3) {
                    check(false, with + ": three sides");
                    continue;
                }
                const Ribbon& merged = surf.ribbons[0][0];
                check(surf.num_segments[0][0] == n && surf.num_segments[0][1] == 1, with + ": the first side is merged of the pieces");
                // The side is C2: every form gives it back.
                const double off = apart(merged, side);
                check(off <= 1e-9, with + ": the merged side is the spline the pieces were cut from (off by " + std::to_string(off) + ")");
                check(interiorMultiplicity(merged) == p - std::size_t(continuity), with + ": joints of multiplicity degree - " +
                                                                                       std::to_string(continuity));
                if (continuity == 2) {
                    // The very control net.
                    bool same = merged.numControlPoints()[0] == side.numControlPoints()[0] &&
                                merged.basisU().knots().size() == side.basisU().knots().size();
                    double net = 0.0;
                    for (std::size_t c = 0; same && c < side.numControlPoints()[0]; ++c) {
                        for (std::size_t r = 0; r < 2; ++r) {
                            net = std::max(net, (merged.controlPoint(c, r) - side.controlPoint(c, r)).norm());
                        }
                    }
                    for (std::size_t i = 0; same && i < side.basisU().knots().size(); ++i) {
                        same = std::abs(merged.basisU().knots()[i] - side.basisU().knots()[i]) <= 1e-15;
                    }
                    check(same && net <= 1e-9, with + ": its knots and control points are the spline's (off by " + std::to_string(net) + ")");
                    check(merged.numControlPoints()[0] == p + 1 + (n - 1) * (p - 2), with + ": the number of control columns");
                }
            }

            // Pieces that are not C2 at the joints: the inner columns moved a little.
            std::vector<Ribbon> rough = loop;
            for (std::size_t k = 0; k < n; ++k) {
                for (std::size_t c = 1; c < p; ++c) {
                    for (std::size_t r = 0; r < 2; ++r) {
                        rough[k].controlPoint(c, r) =
                            rough[k].controlPoint(c, r) + Point(0.0, 0.04 * random() - 0.02, 0.04 * random() - 0.02);
                    }
                }
            }
            SurfGBS c1, c2;
            check(load(c1, {rough}, 1) && load(c2, {rough}, 2), name + ", not C2: loaded");
            if (c1.ribbons[0].size() != 3 || c2.ribbons[0].size() != 3) {
                check(false, name + ", not C2: three sides");
                continue;
            }
            const Ribbon &m1 = c1.ribbons[0][0], &m2 = c2.ribbons[0][0];
            double second1 = 0.0, second2 = 0.0, first2 = 0.0, value2 = 0.0;
            for (std::size_t k = 1; k < n; ++k) {
                const double u = double(k) / double(n);
                second1 = std::max(second1, jump(m1, u, 2));
                second2 = std::max(second2, jump(m2, u, 2));
                first2 = std::max(first2, jump(m2, u, 1));
                value2 = std::max(value2, jump(m2, u, 0));
            }
            check(second1 > 0.05, name + ", not C2: (the case) the C1 form has a jump of the second derivative (" +
                                      std::to_string(second1) + ")");
            // (One-sided values 1e-9 off the joint: a continuous derivative differs by its own derivative times that.)
            check(value2 <= 1e-6 && first2 <= 1e-5 && second2 <= 1e-3,
                  name + ", not C2: the C2 form has none, in any layer (" + std::to_string(second2) + ")");
            check(interiorMultiplicity(m2) == p - 2 && m2.numControlPoints()[0] == p + 1 + (n - 1) * (p - 2),
                  name + ", not C2: joints of multiplicity degree - 2");
            // Near the given pieces, and the ends as they were.
            double away = 0.0;
            for (std::size_t k = 0; k < n; ++k) {
                for (int i = 0; i <= 20; ++i) {
                    for (const double v : {0.0, 1.0}) {
                        away = std::max(away, (rough[k].eval(i / 20.0, v) - m2.eval((double(k) + i / 20.0) / double(n), v)).norm());
                    }
                }
            }
            check(away < 0.25, name + ", not C2: near the given ribbons (" + std::to_string(away) + ")");
            check((m2.eval(0.0, 0.0) - rough[0].eval(0.0, 0.0)).norm() <= 1e-12 &&
                      (m2.eval(1.0, 0.0) - rough[n - 1].eval(1.0, 0.0)).norm() <= 1e-12 &&
                      (m2.controlPoint(1, 0) - rough[0].controlPoint(1, 0)).norm() <= 1e-12,
                  name + ", not C2: the ends of the side, and the tangent at its start, are the given ones");
            // Two cubics: the one new column is the mean of 2 a2 - a1 and 2 b1 - b2, in both layers.
            if (p == 3 && n == 2) {
                double formula = 0.0;
                for (std::size_t r = 0; r < 2; ++r) {
                    const Point expected = ((rough[0].controlPoint(2, r) * 2 - rough[0].controlPoint(1, r)) +
                                            (rough[1].controlPoint(1, r) * 2 - rough[1].controlPoint(2, r))) / 2;
                    formula = std::max(formula, (m2.controlPoint(2, r) - expected).norm());
                }
                check(m2.numControlPoints()[0] == 5 && formula <= 1e-12,
                      "two cubics: the new column is the mean of 2 a2 - a1 and 2 b1 - b2 (off by " + std::to_string(formula) + ")");
            }
        }
    }

    // Degree 2: the C1 form. And values beyond 0 ... 2 count as the nearer end.
    {
        // Three quadratic pieces of a C1 quadratic spline (simple knots).
        Geometry::DoubleVector ku{0, 0, 0, 1.0 / 3, 2.0 / 3, 1, 1, 1}, kv{0, 0, 1, 1};
        Geometry::PointVector cpts;
        for (std::size_t c = 0; c < 5; ++c) {
            const Point at(2.5 * double(c), c % 2 ? 0.3 : -0.2, 0.1 * double(c));
            cpts.push_back(at);
            cpts.push_back(at + Point(0, 1, 0));
        }
        const Ribbon side(2, 1, ku, kv, cpts);
        std::vector<Ribbon> loop;
        for (std::size_t k = 0; k < 3; ++k) { loop.push_back(piece(side, k / 3.0, (k + 1) / 3.0)); }
        const Point start = side.eval(0.0, 0.0), end = side.eval(1.0, 0.0), apex(5.0, 8.0, 0.0);
        loop.push_back(straight(2, end, apex, Point(-0.8, -0.5, 0.0)));
        loop.push_back(straight(2, apex, start, Point(0.8, -0.5, 0.0)));
        SurfGBS c1, c2, beyond, below;
        check(load(c1, {loop}, 1) && load(c2, {loop}, 2) && load(beyond, {loop}, 7) && load(below, {loop}, -3), "degree 2: loaded");
        if (c1.ribbons[0].size() == 3 && c2.ribbons[0].size() == 3 && beyond.ribbons[0].size() == 3 && below.ribbons[0].size() == 3) {
            const Ribbon &m1 = c1.ribbons[0][0], &m2 = c2.ribbons[0][0];
            bool same = m1.basisU().knots() == m2.basisU().knots() && m1.numControlPoints()[0] == m2.numControlPoints()[0];
            for (std::size_t c = 0; same && c < m1.numControlPoints()[0]; ++c) {
                same = (m1.controlPoint(c, 0) - m2.controlPoint(c, 0)).norm() == 0.0 &&
                       (m1.controlPoint(c, 1) - m2.controlPoint(c, 1)).norm() == 0.0;
            }
            check(same && interiorMultiplicity(m2) == 1, "degree 2: the C2 form is the C1 form");
            check(beyond.ribbons[0][0].basisU().knots() == m2.basisU().knots() && interiorMultiplicity(below.ribbons[0][0]) == 2,
                  "a continuity above 2 counts as 2, one below 0 as 0");
        } else {
            check(false, "degree 2: three sides");
        }
        check(SurfGBS::InputParams().merge_continuity == 1, "C1 is the default");
    }
}

void testHoles() {
    Random random;
    for (const std::size_t p : {3, 4}) {
        const std::size_t n = 4;
        const std::string name = "hole of degree " + std::to_string(p);
        // A closed spline with C2 joints at k / 4 (knots of multiplicity p - 2): around a circle, a little uneven.
        Geometry::DoubleVector knots;
        for (std::size_t k = 0; k < n; ++k) { knots.insert(knots.end(), p - 2, double(k) / double(n)); }
        knots.push_back(1.0);
        const std::size_t m = knots.size() - 1;
        Geometry::PointVector cpts;
        for (std::size_t j = 0; j < m; ++j) {
            const double angle = 2 * 3.14159265358979323846 * double(j) / double(m), radius = 2.0 + 0.2 * random();
            const Point at(5.0 + radius * std::cos(angle), 5.0 + radius * std::sin(angle), 0.3 * random());
            cpts.push_back(at);
            cpts.push_back(Point(5.0 + 1.3 * (at[0] - 5.0), 5.0 + 1.3 * (at[1] - 5.0), at[2] + 0.1 * random()));
        }
        const Ribbon closed = SurfGBS::makePeriodicRibbon(p, knots, cpts, 2);
        std::vector<Ribbon> hole;
        for (std::size_t k = 0; k < n; ++k) { hole.push_back(piece(closed, double(k) / double(n), double(k + 1) / double(n))); }
        check((hole[0].eval(0.0, 0.0) - hole[n - 1].eval(1.0, 0.0)).norm() <= 1e-10, name + ": (the case) the pieces close");
        // A square around it.
        const Point corners[4] = {Point(0, 0, 0), Point(10, 0, 0), Point(10, 10, 0), Point(0, 10, 0)};
        const Point inward[4] = {Point(0, 1, 0), Point(-1, 0, 0), Point(0, -1, 0), Point(1, 0, 0)};
        std::vector<Ribbon> square;
        for (std::size_t i = 0; i < 4; ++i) { square.push_back(straight(3, corners[i], corners[(i + 1) % 4], inward[i])); }

        for (const int continuity : {1, 2}) {
            const std::string with = name + ", C" + std::to_string(continuity);
            SurfGBS surf;
            check(load(surf, {square, hole}, continuity), with + ": loaded");
            if (surf.ribbons.size() != 2 || surf.ribbons[1].size() != 1 || surf.periodic_ribbon.size() < 2 || !surf.periodic_ribbon[1]) {
                check(false, with + ": the hole is one closed ribbon");
                continue;
            }
            const Ribbon& merged = surf.ribbons[1][0];
            const double off = apart(merged, closed);
            check(off <= 1e-9, with + ": the closed ribbon is the spline the pieces were cut from (off by " + std::to_string(off) + ")");
            const std::size_t columns = SurfGBS::periodicRibbonColumns(merged);
            check(columns == n * (p - std::size_t(continuity)), with + ": " + std::to_string(columns) + " columns in the period");
        }

        // Pieces that are not C2 at their joints.
        std::vector<Ribbon> rough = hole;
        for (std::size_t k = 0; k < n; ++k) {
            for (std::size_t c = 1; c < p; ++c) {
                for (std::size_t r = 0; r < 2; ++r) {
                    rough[k].controlPoint(c, r) = rough[k].controlPoint(c, r) + Point(0.03 * random() - 0.015, 0.03 * random() - 0.015, 0.0);
                }
            }
        }
        SurfGBS c1, c2;
        check(load(c1, {square, rough}, 1) && load(c2, {square, rough}, 2), name + ", not C2: loaded");
        if (c1.ribbons.size() != 2 || c2.ribbons.size() != 2 || c1.ribbons[1].size() != 1 || c2.ribbons[1].size() != 1) {
            check(false, name + ", not C2: one closed ribbon");
            continue;
        }
        const Ribbon &m1 = c1.ribbons[1][0], &m2 = c2.ribbons[1][0];
        double second1 = 0.0, second2 = 0.0, first2 = 0.0, value2 = 0.0, seam2 = 0.0;
        for (std::size_t k = 0; k < n; ++k) {
            const double u = double(k) / double(n);
            second1 = std::max(second1, jump(m1, u, 2));
            second2 = std::max(second2, jump(m2, u, 2));
            first2 = std::max(first2, jump(m2, u, 1));
            value2 = std::max(value2, jump(m2, u, 0));
            if (k == 0) { seam2 = jump(m2, u, 2); }
        }
        check(second1 > 0.05, name + ", not C2: (the case) the C1 form has a jump of the second derivative (" + std::to_string(second1) + ")");
        check(value2 <= 1e-6 && first2 <= 1e-5 && second2 <= 1e-3,
              name + ", not C2: the C2 form has none, the seam included (" + std::to_string(second2) + ", seam " + std::to_string(seam2) + ")");
        check(SurfGBS::periodicRibbonColumns(m2) == n * (p - 2), name + ", not C2: the columns of the period");
        double away = 0.0;
        for (std::size_t k = 0; k < n; ++k) {
            for (int i = 0; i <= 20; ++i) {
                for (const double v : {0.0, 1.0}) {
                    double u = (double(k) + i / 20.0) / double(n);
                    if (u >= 1.0) { u = 0.0; }
                    away = std::max(away, (rough[k].eval(i / 20.0, v) - m2.eval(u, v)).norm());
                }
            }
        }
        check(away < 0.25, name + ", not C2: near the given ribbons (" + std::to_string(away) + ")");
    }
}

// The examples with merged sides, evaluated with the C2 form.
void testExamples() {
    struct Case {
        const char* file;
        bool implicit;
    };
    for (const Case& c : {Case{"threeloops.mlp", false}, Case{"threeloops.mlp", true}, Case{"pd-pocket.mgbs", false},
                          Case{"pd-pocket.mgbs", true}, Case{"H1_CBP_MLP71.mgbs", false},
                          Case{"VShape_hole.mgbs", true}}) {
        const std::string name = std::string(c.file) + (c.implicit ? ", implicit" : ", harmonic");
        std::vector<Mesh> meshes(3);
        std::vector<SurfGBS> surfs(3);
        bool ok = true;
        std::ostringstream quiet;
        std::streambuf* const err = std::cerr.rdbuf(quiet.rdbuf());
        std::streambuf* const out = std::cout.rdbuf(quiet.rdbuf());
        for (int continuity = 0; continuity <= 2; ++continuity) {
            SurfGBS::InputParams params;
            params.target_length = 6.0;
            params.merge_continuity = continuity;
            params.implicit_parameters = c.implicit;
            SurfGBS& surf = surfs[continuity];
            const std::string file = c.file, path = "../examples/" + file;
            const auto ends = [&](const char* e) {
                const std::string x = e;
                return file.size() > x.size() && file.compare(file.size() - x.size(), x.size(), x) == 0;
            };
            const bool read = ends(".mlp") ? surf.readMLP(path, params) : ends(".cgb") ? surf.readCGB(path, params)
                                                                                      : surf.readMGBS(path, params);
            ok = ok && read && surf.compute_domain_boundary() && surf.compute_domain_mesh() && surf.compute_local_parameters() &&
                 surf.compute_blend_functions() && surf.evaluate_mesh(meshes[continuity], true);
        }
        std::cerr.rdbuf(err);
        std::cout.rdbuf(out);
        check(ok, name + ": evaluated with C0, C1 and C2 joints");
        if (!ok) { continue; }
        // The same sides; the merged ones of degree 3 or more have joints of multiplicity degree - 2 at most.
        bool same_sides = surfs[2].num_sides == surfs[1].num_sides && surfs[2].num_segments == surfs[1].num_segments;
        bool raised = true, finite = true;
        std::size_t merged = 0;
        for (std::size_t loop = 0; same_sides && loop < surfs[2].ribbons.size(); ++loop) {
            for (std::size_t side = 0; side < surfs[2].ribbons[loop].size(); ++side) {
                const Ribbon& rib = surfs[2].ribbons[loop][side];
                const std::size_t p = rib.basisU().degree();
                const bool closed = loop < surfs[2].periodic_ribbon.size() && surfs[2].periodic_ribbon[loop];
                if (surfs[2].num_segments[loop][side] < 2 && !closed) { continue; }
                ++merged;
                if (p >= 3) { raised = raised && interiorMultiplicity(rib) <= p - 2; }
                for (std::size_t k = 1; k < surfs[2].num_segments[loop][side]; ++k) {
                    if (p >= 3) { raised = raised && jump(rib, double(k) / double(surfs[2].num_segments[loop][side]), 2) <= 1e-3 * 100; }
                }
            }
        }
        for (const auto v : meshes[2].vertices()) {
            const auto q = meshes[2].point(v);
            finite = finite && std::isfinite(q[0]) && std::isfinite(q[1]) && std::isfinite(q[2]);
        }
        check(same_sides, name + ": the sides of the C1 form");
        check(merged > 0 && raised, name + ": the merged sides are C2 at their joints (" + std::to_string(merged) + " merged sides)");
        check(finite && meshes[2].n_vertices() > 30, name + ": a finite surface");
    }
}

} // namespace

int main() {
    testSides();
    testHoles();
    testExamples();
    if (failures == 0) {
        std::cout << "c2_merge_test: all checks passed" << std::endl;
        return 0;
    }
    std::cout << "c2_merge_test: " << failures << " check(s) failed" << std::endl;
    return 1;
}
