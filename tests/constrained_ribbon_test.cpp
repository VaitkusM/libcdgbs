// Regression test: constrained ribbons (libcdgbs/ConstrainedRibbon.hpp and
// the SurfGBS functions of src/RibbonConstraints.cpp), after Salvi, Vaitkus
// and Varady, "Constrained modeling of multi-sided patches" (2023).
//
// Part 1, single ribbons: the exact (G1) form represents
// C + alpha (Q1 - Q0) + (beta / d) C' exactly, with the expected degree and
// knots, and keeps the boundary curve; the approximate (NG1) form keeps
// degree, knots and boundary of the input, reports the deviation of the
// tangent plane it really has, and refines the knots to meet a tolerance;
// control vectors are met, locally and without leaving the tangent plane;
// the scalars keep their functions when given more freedom; closed
// (periodic) ribbons work in wrapped form.
//
// Part 2, in SurfGBS: nothing changes without constraints or with the
// identity; constrained ribbons keep the boundary of the evaluated patch;
// the initial placement on a rectangle, whose parameterization is known in
// closed form, puts the second control row on the h = 1 / d isoline, with
// and without shearing; a closed hole is placed; .ngbs files apply their
// alpha/beta splines.

#include "libcdgbs/ConstrainedRibbon.hpp"
#include "libcdgbs/SurfGBS.hpp"

#include <sstream>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

namespace {

using namespace libcdgbs;
using Geometry::DoubleVector;
using Geometry::Point3D;
using Geometry::PointVector;
using Geometry::Vector3D;
using Ribbon = SurfGBS::Ribbon;
using Form = ConstrainedRibbonOptions::Form;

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

void checkNear(double value, double expected, double tolerance, const std::string& what) {
    if (!(std::abs(value - expected) <= tolerance)) {
        ++failures;
        std::cerr << "FAILED: " << what << ": " << value << " instead of " << expected << std::endl;
    }
}

// A scratch file of this run in the system's temporary directory.
std::string scratchPath(const std::string& name) {
    static const std::string tag =
        std::to_string(std::chrono::steady_clock::now().time_since_epoch().count());
    return (std::filesystem::temp_directory_path() / ("libcdgbs_" + tag + "_" + name)).string();
}

// ---- Test ribbons ----------------------------------------------------------

// A curved ribbon of degree `degree` over `knots` (clamped, [0, 1]): the
// boundary winds in space, the second row leans away from it unevenly.
Ribbon wavyRibbon(size_t degree, const DoubleVector& knots) {
    const size_t cols = knots.size() - degree - 1;
    PointVector cpts;
    for (size_t c = 0; c < cols; ++c) {
        double g = 0.0;
        for (size_t k = 1; k <= degree; ++k) { g += knots[c + k]; }
        g /= double(degree);
        const Point3D p(10.0 * g, 2.0 * std::sin(3.0 * g), 1.5 * std::cos(2.0 * g) + 0.3 * g * g);
        const Vector3D offset(0.4 * std::sin(5.0 * g), 2.0 + 0.8 * g, 0.9 * std::cos(4.0 * g));
        cpts.push_back(p);
        cpts.push_back(p + offset);
    }
    return Ribbon(degree, 1, knots, DoubleVector{0, 0, 1, 1}, cpts);
}

DoubleVector bezierKnots(size_t degree) {
    DoubleVector knots(degree + 1, 0.0);
    knots.insert(knots.end(), degree + 1, 1.0);
    return knots;
}

// A closed ribbon around the z axis: m columns, periodic cubic.
Ribbon closedRibbon(size_t m, bool uneven) {
    DoubleVector knots;
    PointVector cpts;
    for (size_t j = 0; j <= m; ++j) {
        double t = double(j) / double(m);
        if (uneven && j > 0 && j < m) { t += 0.3 / double(m) * std::sin(7.0 * double(j)); }
        knots.push_back(t);
    }
    for (size_t j = 0; j < m; ++j) {
        const double a = 2.0 * kPi * knots[j];
        const Point3D p(3.0 * std::cos(a), 2.0 * std::sin(a), 0.4 * std::sin(2.0 * a));
        const Vector3D out(1.2 * std::cos(a), 1.1 * std::sin(a), 0.5 + 0.2 * std::cos(3.0 * a));
        cpts.push_back(p);
        cpts.push_back(p + out);
    }
    return SurfGBS::makePeriodicRibbon(3, knots, cpts, 2);
}

// Scalars that are far from the identity, in the default basis.
RibbonScalars wavyScalars(const Ribbon& ribbon, size_t degree, bool periodic) {
    RibbonScalars scalars = RibbonScalars::identity(ribbon, degree, periodic);
    const std::vector<double> g = scalars.greville();
    const size_t m = scalars.freedom();
    for (size_t i = 0; i < scalars.size(); ++i) {
        const size_t j = periodic ? i % m : i;
        const double t = periodic ? double(j) / double(m) : g[i];
        scalars.alpha[i] = 1.1 + 0.5 * std::sin(2.0 * kPi * t + 0.4);
        scalars.beta[i] = 0.3 * std::cos(2.0 * kPi * t) - 0.1;
    }
    return scalars;
}

struct Frame {
    Point3D c;
    Vector3D dv, rs;
};

Frame frameAt(const Ribbon& ribbon, double s) {
    Geometry::VectorMatrix der;
    const Point3D c = ribbon.eval(s, 0.0, 1, der);
    return {c, der[0][1], der[1][0]};
}

double angleDeg(const Vector3D& a, const Vector3D& b) {
    const double s = (a ^ b).norm(), c = a * b;
    return std::atan2(s, c) * 180.0 / kPi;
}

// Largest deviations of `built` from the exact constrained ribbon of
// `direction`: boundary curve, second row, and tangent plane (degrees).
struct Deviation {
    double boundary = 0.0, row = 0.0, angle = 0.0;
};

Deviation deviation(const Ribbon& direction, const RibbonScalars& scalars, size_t d, const Ribbon& built,
                    size_t probes = 400) {
    Deviation out;
    for (size_t i = 0; i <= probes; ++i) {
        // Off the knots (irrational step), plus both ends.
        double s = i == 0 ? 0.0 : (i == probes ? 1.0 : std::fmod(double(i) * 0.6180339887498949, 1.0));
        const Frame f = frameAt(direction, s), g = frameAt(built, s);
        const double alpha = scalars.alphaAt(s), beta = scalars.betaAt(s);
        const Vector3D exact = f.dv * alpha + f.rs * (beta / double(d));
        out.boundary = std::max(out.boundary, (g.c - f.c).norm());
        out.row = std::max(out.row, (g.dv - exact).norm());
        if (exact.norm() > 1e-9 && g.dv.norm() > 1e-9) {
            out.angle = std::max(out.angle, angleDeg(f.rs ^ exact, g.rs ^ g.dv));
        }
    }
    return out;
}

size_t multiplicity(const DoubleVector& knots, double t) {
    size_t count = 0;
    for (double k : knots) { count += std::abs(k - t) < 1e-12 ? 1 : 0; }
    return count;
}

bool sameRibbon(const Ribbon& a, const Ribbon& b) {
    if (a.basisU().degree() != b.basisU().degree() || a.basisU().knots() != b.basisU().knots() ||
        a.numControlPoints() != b.numControlPoints()) {
        return false;
    }
    for (size_t i = 0; i < a.controlPoints().size(); ++i) {
        for (size_t k = 0; k < 3; ++k) {
            if (a.controlPoints()[i][k] != b.controlPoints()[i][k]) { return false; }
        }
    }
    return true;
}

// ---- Part 1: single ribbons ------------------------------------------------

void testIdentity() {
    const Ribbon ribbon = wavyRibbon(3, {0, 0, 0, 0, 0.3, 0.55, 0.8, 1, 1, 1, 1});
    for (Form form : {Form::ExactG1, Form::ApproxNG1}) {
        ConstrainedRibbonOptions options;
        options.form = form;
        Ribbon built;
        ConstrainedRibbonReport report;
        check(buildConstrainedRibbon(ribbon, RibbonScalars(), options, built, &report), "identity: empty scalars");
        check(sameRibbon(built, ribbon) && report.exact, "identity: empty scalars give the input ribbon");
        check(buildConstrainedRibbon(ribbon, RibbonScalars::identity(ribbon), options, built, &report),
              "identity: unit scalars");
        check(sameRibbon(built, ribbon), "identity: unit scalars give the input ribbon");
    }
    const RibbonScalars identity = RibbonScalars::identity(ribbon);
    check(identity.check().empty() && identity.isIdentity() && identity.degree == 3 && identity.size() == 7,
          "identity: cubic scalars over the breakpoints of the ribbon");
    checkNear(identity.alphaAt(0.37), 1.0, 1e-14, "identity: alpha = 1");
    check(RibbonScalars::identity(wavyRibbon(3, bezierKnots(3)), 2).size() == 3,
          "identity: Bezier scalars for a Bezier ribbon");
}

void testExact() {
    struct Case {
        const char* name;
        size_t p, a;
        DoubleVector knots;
    };
    const std::vector<Case> cases = {
        {"cubic Bezier, cubic scalars", 3, 3, bezierKnots(3)},
        {"cubic Bezier, linear scalars", 3, 1, bezierKnots(3)},
        {"quintic Bezier, quadratic scalars", 5, 2, bezierKnots(5)},
        {"cubic B-spline, cubic scalars", 3, 3, {0, 0, 0, 0, 0.2, 0.45, 0.7, 1, 1, 1, 1}},
        {"cubic B-spline with a double knot", 3, 3, {0, 0, 0, 0, 0.3, 0.6, 0.6, 1, 1, 1, 1}},
        {"quadratic B-spline, cubic scalars", 2, 3, {0, 0, 0, 0.25, 0.5, 0.75, 1, 1, 1}},
    };
    for (const Case& c : cases) {
        const std::string name = std::string("exact, ") + c.name;
        const Ribbon ribbon = wavyRibbon(c.p, c.knots);
        const RibbonScalars scalars = wavyScalars(ribbon, c.a, false);
        for (size_t d : {3, 5}) {
            ConstrainedRibbonOptions options;
            options.cross_degree = d;
            Ribbon built;
            ConstrainedRibbonReport report;
            std::string error;
            if (!buildConstrainedRibbon(ribbon, scalars, options, built, &report, &error)) {
                check(false, name + ": " + error);
                continue;
            }
            check(report.exact && report.max_angle == 0.0, name + ": reported exact");
            check(built.basisU().degree() == c.p + c.a, name + ": degree p + a");
            check(built.numControlPoints()[1] == 2, name + ": two rows");
            const Deviation dev = deviation(ribbon, scalars, d, built);
            checkBelow(dev.boundary, 1e-11, name + ": boundary curve kept");
            checkBelow(dev.row, 1e-10, name + ": second row exact");
            checkBelow(dev.angle, 1e-7, name + ": tangent plane kept");
            // The corners are kept to the last bit.
            const size_t last = ribbon.numControlPoints()[0] - 1, last_built = built.numControlPoints()[0] - 1;
            check((built.controlPoint(0, 0) - ribbon.controlPoint(0, 0)).norm() == 0.0 &&
                      (built.controlPoint(last_built, 0) - ribbon.controlPoint(last, 0)).norm() == 0.0,
                  name + ": end points bitwise");
            // Knots: m_r + a + 1 at the ribbon's knots (the scalars have
            // simple knots there, needing 1 + p <= that), at most p + a.
            for (size_t i = c.p + 1; i + c.p + 1 < c.knots.size(); ++i) {
                const size_t m_r = multiplicity(c.knots, c.knots[i]);
                const size_t expected = std::min(std::max(m_r + c.a + 1, 1 + c.p), c.p + c.a);
                check(multiplicity(built.basisU().knots(), c.knots[i]) == expected,
                      name + ": knot multiplicity at " + std::to_string(c.knots[i]));
            }
        }
    }

    // Scalars with a knot of their own: multiplicity m_a + p there.
    {
        const Ribbon ribbon = wavyRibbon(3, {0, 0, 0, 0, 0.5, 1, 1, 1, 1});
        RibbonScalars scalars = wavyScalars(ribbon, 3, false);
        check(insertScalarKnot(scalars, 0.25), "exact: knot inserted into the scalars");
        scalars.alpha[2] += 0.4;
        ConstrainedRibbonOptions options;
        Ribbon built;
        check(buildConstrainedRibbon(ribbon, scalars, options, built), "exact: scalars with their own knot");
        check(multiplicity(built.basisU().knots(), 0.25) == 4 && multiplicity(built.basisU().knots(), 0.5) == 5,
              "exact: multiplicities 1 + p and 1 + a + 1");
        const Deviation dev = deviation(ribbon, scalars, 3, built);
        checkBelow(std::max(dev.boundary, dev.row), 1e-10, "exact: scalars with their own knot, values");
    }

    // A boundary that is only C0 at a knot (a merged side): beta must
    // vanish there, otherwise the cross derivative is discontinuous.
    {
        const Ribbon ribbon = wavyRibbon(3, {0, 0, 0, 0, 0.5, 0.5, 0.5, 1, 1, 1, 1});
        RibbonScalars scalars = RibbonScalars::constant(ribbon, 0.7, 0.0);
        ConstrainedRibbonOptions options;
        Ribbon built;
        check(buildConstrainedRibbon(ribbon, scalars, options, built), "exact: C0 boundary, beta = 0");
        checkBelow(deviation(ribbon, scalars, 3, built).row, 1e-10, "exact: C0 boundary, values");
        scalars = RibbonScalars::constant(ribbon, 0.7, 0.2);
        std::string error;
        check(!buildConstrainedRibbon(ribbon, scalars, options, built, nullptr, &error) && !error.empty(),
              "exact: a discontinuous cross derivative is refused");
    }

    // Invalid input.
    {
        const Ribbon ribbon = wavyRibbon(3, bezierKnots(3));
        RibbonScalars scalars = wavyScalars(ribbon, 3, false);
        Ribbon built = ribbon;
        std::string error;
        RibbonScalars broken = scalars;
        broken.beta.pop_back();
        check(!buildConstrainedRibbon(ribbon, broken, {}, built, nullptr, &error), "invalid: sizes");
        broken = scalars;
        broken.periodic = true;
        check(!buildConstrainedRibbon(ribbon, broken, {}, built, nullptr, &error), "invalid: periodic scalars");
        PointVector three;
        for (size_t c = 0; c < 4; ++c) {
            for (size_t r = 0; r < 3; ++r) { three.push_back({double(c), double(r), 0.0}); }
        }
        const Ribbon three_rows(3, 2, bezierKnots(3), bezierKnots(2), three);
        check(!buildConstrainedRibbon(three_rows, scalars, {}, built, nullptr, &error), "invalid: three rows");
        check(sameRibbon(built, ribbon), "invalid: the result is left untouched");
    }
}

void testApproximate() {
    const DoubleVector knots = {0, 0, 0, 0, 0.2, 0.45, 0.7, 1, 1, 1, 1};
    const Ribbon ribbon = wavyRibbon(3, knots);
    const RibbonScalars scalars = wavyScalars(ribbon, 3, false);

    // No refinement: degree, knots and the boundary row of the input.
    ConstrainedRibbonOptions options;
    options.form = Form::ApproxNG1;
    options.ng1_max_refinements = 0;
    Ribbon coarse;
    ConstrainedRibbonReport report;
    check(buildConstrainedRibbon(ribbon, scalars, options, coarse, &report), "NG1: built");
    check(coarse.basisU().degree() == 3 && coarse.basisU().knots() == knots, "NG1: degree and knots kept");
    bool same_row = true;
    for (size_t c = 0; c < ribbon.numControlPoints()[0]; ++c) {
        same_row = same_row && (coarse.controlPoint(c, 0) - ribbon.controlPoint(c, 0)).norm() == 0.0;
    }
    check(same_row, "NG1: boundary row bitwise");
    check(!report.exact && report.refinements == 0, "NG1: reported approximate");
    const Deviation dev = deviation(ribbon, scalars, 3, coarse, 4000);
    check(report.max_angle > 0.0 && report.mean_angle > 0.0 && report.mean_angle <= report.max_angle,
          "NG1: a deviation is reported");
    // The report and an independent measurement see the same deviation.
    checkBelow(dev.angle, report.max_angle * 1.02 + 1e-9, "NG1: the deviation is not under-reported");
    checkBelow(report.max_angle, dev.angle * 1.5 + 1e-9, "NG1: the deviation is not over-reported");
    check(report.within_tolerance == (report.max_angle <= options.ng1_tolerance), "NG1: tolerance flag");
    // The ends are exact: the corners of the patch do not move.
    for (double s : {0.0, 1.0}) {
        const Frame f = frameAt(ribbon, s), g = frameAt(coarse, s);
        const Vector3D exact = f.dv * scalars.alphaAt(s) + f.rs * (scalars.betaAt(s) / 3.0);
        checkBelow((g.dv - exact).norm(), 1e-12, "NG1: end cross derivative exact");
    }

    // Refinement: the tolerance is met with more knots, the boundary curve
    // is the same curve, and the deviation falls with every refinement.
    double previous = report.max_angle;
    check(previous > 1e-3, "NG1: the test ribbon needs refinement for 0.001 degrees");
    for (size_t rounds = 1; rounds <= 3; ++rounds) {
        options.ng1_tolerance = 0.0; // never met: exactly `rounds` refinements
        options.ng1_max_refinements = rounds;
        Ribbon fine;
        ConstrainedRibbonReport fine_report;
        check(buildConstrainedRibbon(ribbon, scalars, options, fine, &fine_report), "NG1: refined");
        check(fine_report.refinements == rounds && !fine_report.within_tolerance, "NG1: number of refinements");
        check(fine.basisU().degree() == 3 &&
                  fine.numControlPoints()[0] == ribbon.numControlPoints()[0] + 4 * ((size_t(1) << rounds) - 1),
              "NG1: every span halved");
        const Deviation fine_dev = deviation(ribbon, scalars, 3, fine, 2000);
        checkBelow(fine_dev.boundary, 1e-11, "NG1: boundary curve kept by the refinement");
        checkBelow(fine_report.max_angle, 0.35 * previous, "NG1: the deviation falls with refinement");
        checkBelow(fine_dev.angle, fine_report.max_angle * 1.05 + 1e-9, "NG1: refined deviation reported");
        previous = fine_report.max_angle;
    }
    options.ng1_tolerance = 0.5 * report.max_angle;
    options.ng1_max_refinements = 5;
    Ribbon met;
    ConstrainedRibbonReport met_report;
    check(buildConstrainedRibbon(ribbon, scalars, options, met, &met_report) && met_report.within_tolerance &&
              met_report.refinements >= 1 && met_report.max_angle <= options.ng1_tolerance,
          "NG1: refined until the tolerance is met");

    // Hermite ends on request: the second row keeps the end derivatives of
    // the exact one (the twists at the corners), before and after
    // refinement; the boundary row stays the input's.
    const auto sameRibbons = [](const Ribbon& x, const Ribbon& y) {
        bool same = x.basisU().knots() == y.basisU().knots() && x.numControlPoints() == y.numControlPoints();
        for (size_t c = 0; same && c < x.numControlPoints()[0]; ++c) {
            for (size_t r = 0; same && r < 2; ++r) {
                same = (x.controlPoint(c, r) - y.controlPoint(c, r)).norm() == 0.0;
            }
        }
        return same;
    };
    // Largest relative error of the end derivatives of the second row of
    // `built` against the exact row of (base, functions), by difference
    // quotients.
    const auto endDerivativeError = [](const Ribbon& base, const RibbonScalars& functions, const Ribbon& built) {
        const double h = 1e-6;
        double worst = 0.0;
        for (double s : {0.0, 1.0}) {
            const double inside = s == 0.0 ? h : 1.0 - h;
            const auto exact = [&](double t) {
                const Frame f = frameAt(base, t);
                return f.c + f.dv * functions.alphaAt(t) + f.rs * (functions.betaAt(t) / 3.0);
            };
            const auto row1 = [&](double t) {
                const Frame f = frameAt(built, t);
                return f.c + f.dv;
            };
            const Vector3D wanted = (exact(inside) - exact(s)) / (inside - s);
            const Vector3D got = (row1(inside) - row1(s)) / (inside - s);
            worst = std::max(worst, (got - wanted).norm() / wanted.norm());
            worst = std::max(worst, (row1(s) - exact(s)).norm()); // and the end point
        }
        return worst;
    };
    for (const bool refine : {false, true}) {
        const std::string name = std::string("NG1 Hermite, ") + (refine ? "refined: " : "unrefined: ");
        ConstrainedRibbonOptions hermite;
        hermite.form = Form::ApproxNG1;
        hermite.ng1_keep_end_derivatives = true;
        hermite.ng1_max_refinements = refine ? 6 : 0;
        Ribbon kept;
        ConstrainedRibbonReport kept_report;
        // A tolerance the Hermite fit meets: any, without refinement; with
        // it, the largest of a decreasing sequence that takes refining.
        bool found = false;
        for (double tolerance = refine ? 1.0 : 180.0; !found && tolerance > 1e-4; tolerance *= 0.7) {
            hermite.ng1_tolerance = tolerance;
            check(buildConstrainedRibbon(ribbon, scalars, hermite, kept, &kept_report), name + "built");
            found = !refine || kept_report.refinements >= 1;
        }
        check(found && kept_report.within_tolerance && kept_report.end_derivatives_kept &&
                  (refine ? kept_report.refinements >= 1 : kept_report.refinements == 0),
              name + "the end derivatives are kept where the tolerance is met");
        ConstrainedRibbonOptions without = hermite;
        without.ng1_keep_end_derivatives = false;
        without.ng1_tolerance = 0.0;
        without.ng1_max_refinements = kept_report.refinements; // the same basis
        Ribbon plain;
        ConstrainedRibbonReport plain_report;
        check(buildConstrainedRibbon(ribbon, scalars, without, plain, &plain_report) &&
                  plain.basisU().knots() == kept.basisU().knots() && !plain_report.end_derivatives_kept,
              name + "built without");
        const double with_error = endDerivativeError(ribbon, scalars, kept);
        const double plain_error = endDerivativeError(ribbon, scalars, plain);
        checkBelow(with_error, 2e-4, name + "end derivative of the second row kept");
        check(plain_error > 20.0 * with_error, name + "which the plain fit does not");
        checkBelow(deviation(ribbon, scalars, 3, kept, 2000).boundary, 1e-11, name + "boundary curve kept");
        if (!refine) {
            bool same = kept.basisU().knots() == knots;
            for (size_t c = 0; same && c < ribbon.numControlPoints()[0]; ++c) {
                same = (kept.controlPoint(c, 0) - ribbon.controlPoint(c, 0)).norm() == 0.0;
            }
            check(same, name + "knots and boundary row of the input");
        }
    }
    // The tangent plane comes first: where the knots may not be refined
    // (any more) and the tolerance is missed, the fit without the end
    // derivatives is the result if it deviates less.
    {
        ConstrainedRibbonOptions hermite;
        hermite.form = Form::ApproxNG1;
        hermite.ng1_keep_end_derivatives = true;
        hermite.ng1_tolerance = 0.0;
        ConstrainedRibbonOptions without = hermite;
        without.ng1_keep_end_derivatives = false;
        for (size_t rounds : {size_t(0), size_t(2)}) {
            hermite.ng1_max_refinements = without.ng1_max_refinements = rounds;
            Ribbon guarded, plain;
            ConstrainedRibbonReport guarded_report, plain_report;
            check(buildConstrainedRibbon(ribbon, scalars, hermite, guarded, &guarded_report) &&
                      buildConstrainedRibbon(ribbon, scalars, without, plain, &plain_report),
                  "NG1 Hermite, tolerance missed: built");
            check(guarded_report.refinements == rounds && !guarded_report.within_tolerance,
                  "NG1 Hermite, tolerance missed: every round used");
            checkBelow(guarded_report.max_angle, plain_report.max_angle, "NG1 Hermite: never worse than the plain fit");
            check(guarded_report.end_derivatives_kept || sameRibbons(guarded, plain),
                  "NG1 Hermite, tolerance missed: the plain fit itself");
        }
        // (Here the plain fit is the better one without refinement.)
        hermite.ng1_max_refinements = without.ng1_max_refinements = 0;
        Ribbon guarded, plain;
        ConstrainedRibbonReport guarded_report;
        check(buildConstrainedRibbon(ribbon, scalars, hermite, guarded, &guarded_report) &&
                  buildConstrainedRibbon(ribbon, scalars, without, plain) && !guarded_report.end_derivatives_kept &&
                  sameRibbons(guarded, plain),
              "NG1 Hermite, tolerance missed: the fit without the end derivatives is taken");
    }
    // A Bezier cubic has four columns: both rows are then set by the ends.
    // Three columns leave no room for the derivatives: the plain fit.
    {
        ConstrainedRibbonOptions hermite;
        hermite.form = Form::ApproxNG1;
        hermite.ng1_keep_end_derivatives = true;
        hermite.ng1_tolerance = 180.0;
        ConstrainedRibbonOptions without = hermite;
        without.ng1_keep_end_derivatives = false;
        const Ribbon bezier = wavyRibbon(3, bezierKnots(3));
        const RibbonScalars wavy = wavyScalars(bezier, 3, false);
        Ribbon kept, plain;
        ConstrainedRibbonReport kept_report;
        check(buildConstrainedRibbon(bezier, wavy, hermite, kept, &kept_report) &&
                  kept.numControlPoints()[0] == 4 && kept_report.end_derivatives_kept,
              "NG1 Hermite: a Bezier cubic");
        checkBelow(endDerivativeError(bezier, wavy, kept), 2e-4, "NG1 Hermite: a Bezier cubic has the end derivatives");
        const Ribbon quadratic = wavyRibbon(2, bezierKnots(2));
        const RibbonScalars wavy2 = wavyScalars(quadratic, 3, false);
        check(buildConstrainedRibbon(quadratic, wavy2, hermite, kept, &kept_report) &&
                  buildConstrainedRibbon(quadratic, wavy2, without, plain) && kept.numControlPoints()[0] == 3 &&
                  !kept_report.end_derivatives_kept && sameRibbons(kept, plain),
              "NG1 Hermite: too few columns for the derivatives");
    }

    // A product that the input's space contains is reproduced: constant
    // alpha, no shear.
    {
        const RibbonScalars constant = RibbonScalars::constant(ribbon, 0.6, 0.0);
        options.ng1_tolerance = 0.1;
        Ribbon built;
        check(buildConstrainedRibbon(ribbon, constant, options, built, &report), "NG1: constant alpha");
        check(report.refinements == 0 && report.within_tolerance, "NG1: constant alpha needs no refinement");
        checkBelow(deviation(ribbon, constant, 3, built).row, 1e-11, "NG1: constant alpha reproduced");
    }
}

void testScalars() {
    const Ribbon ribbon = wavyRibbon(3, {0, 0, 0, 0, 0.3, 0.6, 1, 1, 1, 1});
    for (bool periodic : {false, true}) {
        const Ribbon base = periodic ? closedRibbon(7, true) : ribbon;
        const RibbonScalars original = wavyScalars(base, 3, periodic);
        const std::string name = periodic ? "periodic scalars: " : "scalars: ";
        check(original.check().empty(), name + "valid");
        const auto same = [&](const RibbonScalars& other) {
            double gap = 0.0;
            for (size_t i = 0; i <= 500; ++i) {
                const double s = double(i) / 500.0;
                gap = std::max(gap, std::abs(other.alphaAt(s) - original.alphaAt(s)));
                gap = std::max(gap, std::abs(other.betaAt(s) - original.betaAt(s)));
            }
            return gap;
        };
        RibbonScalars elevated = original;
        check(elevateScalarDegree(elevated, 2) && elevated.degree == 5 && elevated.check().empty(),
              name + "degree elevated");
        checkBelow(same(elevated), 1e-12, name + "degree elevation keeps the functions");
        check(elevated.freedom() > original.freedom(), name + "degree elevation adds freedom");
        RibbonScalars inserted = original;
        check(insertScalarKnot(inserted, 0.41) && inserted.freedom() == original.freedom() + 1 &&
                  inserted.check().empty(),
              name + "knot inserted");
        checkBelow(same(inserted), 1e-12, name + "knot insertion keeps the functions");
        check(!insertScalarKnot(inserted, 0.0) && !insertScalarKnot(inserted, 1.5), name + "knots outside refused");
        RibbonScalars refined = original;
        check(refineScalars(refined) && refined.check().empty() && refined.freedom() > original.freedom(),
              name + "refined");
        checkBelow(same(refined), 1e-12, name + "refinement keeps the functions");
        if (periodic) {
            checkNear(original.alphaAt(0.0), original.alphaAt(1.0), 1e-13, name + "closed");
            checkNear(original.alphaAt(0.2), original.alphaAt(1.2), 1e-13, name + "period 1");
            check(original.freedom() == 7 && original.size() == 10, name + "wrapped form");
        }

        // A fit reproduces functions of the space; with missing data the
        // smoothing settles the rest.
        std::vector<ScalarValue> samples;
        for (size_t i = 0; i < 60; ++i) {
            const double s = (double(i) + 0.5) / 60.0;
            samples.push_back({s, original.alphaAt(s), original.betaAt(s)});
        }
        RibbonScalars fitted = RibbonScalars::identity(base, 3, periodic);
        double fit_error = 1.0;
        check(fitScalars(fitted, samples, true, true, 0.0, &fit_error), name + "fitted");
        checkBelow(std::max(fit_error, same(fitted)), 1e-10, name + "the fit reproduces the functions");
        fitted = RibbonScalars::identity(base, 3, periodic);
        check(fitScalars(fitted, samples, true, false), name + "alpha fitted alone");
        check(fitted.beta == RibbonScalars::identity(base, 3, periodic).beta, name + "beta untouched");
        samples.resize(20); // only the first third of the side
        fitted = RibbonScalars::identity(base, 3, periodic);
        check(fitScalars(fitted, samples) && fitted.check().empty(), name + "fit with a gap in the data");
        // Pinned ends: those coefficients keep the values they have.
        if (!periodic) {
            for (size_t pins : {size_t(1), size_t(2)}) {
                RibbonScalars basis = RibbonScalars::identity(base, 3, false);
                refineScalars(basis); // room between the pinned ends
                const RibbonScalars before = basis;
                double error = 0.0;
                check(fitScalars(basis, samples, true, true, 1e-8, &error, {}, pins),
                      name + "fit with " + std::to_string(pins) + " pinned coefficient(s) per end");
                bool kept = true, changed = false;
                for (size_t i = 0; i < basis.size(); ++i) {
                    const bool pinned = i < pins || i + pins >= basis.size();
                    if (pinned) { kept = kept && basis.alpha[i] == before.alpha[i] && basis.beta[i] == before.beta[i]; }
                    else { changed = changed || basis.alpha[i] != before.alpha[i]; }
                }
                check(kept && changed, name + "pinned coefficients kept, the others fitted");
            }
            RibbonScalars all = RibbonScalars::identity(wavyRibbon(3, bezierKnots(3)), 3, false);
            const RibbonScalars before = all;
            check(fitScalars(all, samples, true, true, 1e-8, nullptr, {}, 2) && all.alpha == before.alpha &&
                      all.beta == before.beta,
                  name + "every coefficient pinned: nothing changes");
        }
    }

    // Merged sides: two Bezier pieces become one C0 spline over halves.
    {
        const Ribbon bezier = wavyRibbon(3, bezierKnots(3));
        RibbonScalars first = wavyScalars(bezier, 3, false), second = wavyScalars(bezier, 3, false);
        second.alpha.front() = first.alpha.back();
        second.beta.front() = first.beta.back();
        second.alpha[2] = 0.3;
        RibbonScalars merged;
        check(joinScalars({first, second}, merged) && merged.check().empty() && merged.size() == 7,
              "joined scalars: one C0 spline");
        double gap = 0.0;
        for (size_t i = 0; i <= 100; ++i) {
            const double t = double(i) / 100.0;
            gap = std::max(gap, std::abs(merged.alphaAt(0.5 * t) - first.alphaAt(t)));
            gap = std::max(gap, std::abs(merged.alphaAt(0.5 + 0.5 * t) - second.alphaAt(t)));
            gap = std::max(gap, std::abs(2.0 * merged.betaAt(0.5 * t) - first.betaAt(t)));
            gap = std::max(gap, std::abs(2.0 * merged.betaAt(0.5 + 0.5 * t) - second.betaAt(t)));
        }
        checkBelow(gap, 1e-13, "joined scalars: the pieces, with beta halved");
        // Pieces may have knots of their own; splitting gives them back.
        RibbonScalars with_knot = second;
        insertScalarKnot(with_knot, 0.3);
        insertScalarKnot(with_knot, 0.3);
        insertScalarKnot(with_knot, 0.8);
        RibbonScalars third = wavyScalars(bezier, 3, false);
        third.alpha.front() = with_knot.alpha.back();
        third.beta.front() = with_knot.beta.back();
        check(joinScalars({first, with_knot, third}, merged) && merged.check().empty() &&
                  merged.size() == 4 + 6 + 3,
              "joined scalars: pieces with knots");
        gap = 0.0;
        const RibbonScalars* parts[3] = {&first, &with_knot, &third};
        for (size_t k = 0; k < 3; ++k) {
            for (size_t i = 0; i <= 100; ++i) {
                const double t = double(i) / 100.0, u = (double(k) + t) / 3.0;
                gap = std::max(gap, std::abs(merged.alphaAt(u) - parts[k]->alphaAt(t)));
                gap = std::max(gap, std::abs(3.0 * merged.betaAt(u) - parts[k]->betaAt(t)));
            }
        }
        checkBelow(gap, 1e-12, "joined scalars: three pieces, with beta divided by three");
        std::vector<RibbonScalars> split;
        check(splitScalars(merged, 3, split) && split.size() == 3, "split scalars: three pieces");
        gap = 0.0;
        for (size_t k = 0; k < split.size() && k < 3; ++k) {
            check(split[k].check().empty() && split[k].size() == parts[k]->size(),
                  "split scalars: the basis of piece " + std::to_string(k));
            for (size_t i = 0; i < split[k].size() && i < parts[k]->size(); ++i) {
                gap = std::max(gap, std::abs(split[k].alpha[i] - parts[k]->alpha[i]));
                gap = std::max(gap, std::abs(split[k].beta[i] - parts[k]->beta[i]));
                gap = std::max(gap, std::abs(split[k].knots[i + 4] - parts[k]->knots[i + 4]));
            }
        }
        checkBelow(gap, 1e-12, "split scalars: the pieces that were joined");
        // A smooth function over the whole side: the joints are not knots.
        const Ribbon wide = wavyRibbon(3, {0, 0, 0, 0, 0.4, 1, 1, 1, 1});
        const RibbonScalars smooth = wavyScalars(wide, 3, false);
        check(splitScalars(smooth, 2, split) && split.size() == 2, "split scalars: without knots at the joint");
        gap = 0.0;
        for (size_t k = 0; k < split.size(); ++k) {
            for (size_t i = 0; i <= 100; ++i) {
                const double t = double(i) / 100.0, u = (double(k) + t) / 2.0;
                gap = std::max(gap, std::abs(split[k].alphaAt(t) - smooth.alphaAt(u)));
                gap = std::max(gap, std::abs(split[k].betaAt(t) - 2.0 * smooth.betaAt(u)));
            }
        }
        checkBelow(gap, 1e-12, "split scalars: the parts of a smooth function");
        // Joints that are knots already, of partial multiplicity, exactly
        // or within the knot tolerance on either side.
        for (const double offset : {0.0, 1e-11, -1e-11, 3e-13, -3e-13}) {
            const Ribbon carrier = wavyRibbon(3, {0, 0, 0, 0, 0.2, 0.5 + offset, 0.5 + offset, 0.8, 1, 1, 1, 1});
            RibbonScalars knotted = wavyScalars(carrier, 3, false); // simple knots
            check(insertScalarKnot(knotted, 0.5 + offset) && knotted.size() == 8, "split scalars: a double knot made");
            const std::string at = "split scalars: a double knot at the joint" +
                                   (offset == 0.0 ? std::string() : " (off by " + std::to_string(offset * 1e12) + "e-12)");
            check(splitScalars(knotted, 2, split) && split.size() == 2 && split[0].size() == 5 &&
                      split[1].size() == 5 && split[0].check().empty() && split[1].check().empty(),
                  at);
            gap = 0.0;
            for (size_t k = 0; k < split.size(); ++k) {
                for (size_t i = 1; i < 100; ++i) {
                    const double t = double(i) / 100.0, u = (double(k) + t) / 2.0;
                    gap = std::max(gap, std::abs(split[k].alphaAt(t) - knotted.alphaAt(u)));
                    gap = std::max(gap, std::abs(split[k].betaAt(t) - 2.0 * knotted.betaAt(u)));
                }
            }
            checkBelow(gap, 1e-9, at + ": the parts");
            RibbonScalars rejoined;
            check(joinScalars(split, rejoined) && rejoined.size() == knotted.size() + 1, at + ": joined again");
        }
        check(splitScalars(smooth, 1, split) && split.size() == 1 && split[0].alpha == smooth.alpha &&
                  split[0].knots == smooth.knots,
              "split scalars: one piece is the whole");
        check(!splitScalars(smooth, 0, split) && !splitScalars(RibbonScalars(), 2, split),
              "split scalars: invalid input refused");
        RibbonScalars other_degree = first;
        elevateScalarDegree(other_degree);
        check(!joinScalars({first, other_degree}, merged), "joined scalars: pieces of different degrees are refused");
    }
}

void testControlVectors() {
    const Ribbon ribbon = wavyRibbon(3, {0, 0, 0, 0, 0.25, 0.5, 0.75, 1, 1, 1, 1});
    const size_t d = 3;
    const RibbonScalars start = wavyScalars(ribbon, 3, false);

    // The control vector is alpha D + beta R_s, and decomposes back.
    {
        Vector3D D, rs;
        Point3D base;
        check(directionFrame(ribbon, d, 0.37, D, rs, &base), "control vector: frame");
        const Frame f = frameAt(ribbon, 0.37);
        checkBelow((D - f.dv * 3.0).norm() + (rs - f.rs).norm() + (base - f.c).norm(), 1e-13,
                   "control vector: D = d (Q1 - Q0), R_s = C'");
        const Vector3D cv = controlVector(ribbon, start, d, 0.37);
        checkBelow((cv - (D * start.alphaAt(0.37) + rs * start.betaAt(0.37))).norm(), 1e-13,
                   "control vector: alpha D + beta R_s");
        double alpha = 0.0, beta = 0.0, off = 1.0;
        check(decomposeControlVector(ribbon, d, 0.37, cv, alpha, beta, &off), "control vector: decomposed");
        checkNear(alpha, start.alphaAt(0.37), 1e-12, "control vector: alpha recovered");
        checkNear(beta, start.betaAt(0.37), 1e-12, "control vector: beta recovered");
        checkBelow(off, 1e-12, "control vector: in the tangent plane");
        checkBelow((controlVector(ribbon, RibbonScalars(), d, 0.37) - D).norm(), 1e-13,
                   "control vector: D without scalars");
    }

    const std::vector<double> greville = start.greville();
    for (bool at_greville : {true, false}) {
        const double s = at_greville ? greville[3] : 0.5 * (greville[3] + greville[4]) + 0.01;
        const std::string name = at_greville ? "control vector at a Greville abscissa: " : "control vector: ";
        RibbonScalars edited = start;
        // A target with a component out of the tangent plane.
        Vector3D D, rs;
        directionFrame(ribbon, d, s, D, rs);
        const Vector3D normal = (rs ^ D).normalized();
        const Vector3D in_plane = D * 1.7 + rs * (-0.4);
        ControlVector cv;
        cv.s = s;
        cv.vector = in_plane + normal * 2.5;
        std::string error;
        check(setControlVector(ribbon, edited, d, cv, true, &error), name + "set (" + error + ")");
        checkBelow((controlVector(ribbon, edited, d, s) - in_plane).norm(), 1e-11,
                   name + "met, the normal component dropped");
        size_t moved = 0;
        for (size_t i = 0; i < edited.size(); ++i) {
            moved += edited.alpha[i] != start.alpha[i] ? 1 : 0;
        }
        check(moved == (at_greville ? 1u : 2u), name + "one coefficient at a Greville abscissa, else two");
        check(edited.alpha.front() == start.alpha.front() && edited.alpha.back() == start.alpha.back() &&
                  edited.beta.front() == start.beta.front() && edited.beta.back() == start.beta.back(),
              name + "ends pinned");
        // Whatever the edit: the exact ribbon keeps the tangent plane.
        Ribbon built;
        check(buildConstrainedRibbon(ribbon, edited, {}, built), name + "ribbon built");
        checkBelow(deviation(ribbon, edited, d, built).angle, 1e-7, name + "G1 kept");
        Deviation against_input;
        for (size_t i = 0; i <= 200; ++i) {
            const double t = double(i) / 200.0;
            const Frame f = frameAt(ribbon, t), g = frameAt(built, t);
            against_input.angle = std::max(against_input.angle, angleDeg(f.rs ^ f.dv, g.rs ^ g.dv));
        }
        checkBelow(against_input.angle, 1e-7, name + "tangent plane of the direction blend");
    }

    // Near a pinned end only the second coefficient moves; at the end
    // itself nothing can.
    {
        RibbonScalars edited = start;
        ScalarValue value;
        value.s = 0.03;
        value.alpha = 2.0;
        value.beta = 0.5;
        check(setScalarValues(edited, value), "scalar edit near an end");
        checkNear(edited.alphaAt(0.03), 2.0, 1e-12, "scalar edit near an end: alpha");
        checkNear(edited.betaAt(0.03), 0.5, 1e-12, "scalar edit near an end: beta");
        check(edited.alpha[0] == start.alpha[0] && edited.alpha[1] != start.alpha[1] &&
                  edited.alpha[2] == start.alpha[2],
              "scalar edit near an end: the second coefficient alone");
        value.s = 0.0;
        std::string error;
        const RibbonScalars before = edited;
        check(!setScalarValues(edited, value, 1, &error) && !error.empty() && edited.alpha == before.alpha,
              "scalar edit at a pinned end is refused");
        check(setScalarValues(edited, value, 0), "scalar edit at a free end");
        checkNear(edited.alphaAt(0.0), 2.0, 1e-12, "scalar edit at a free end: alpha");
        value.s = 1.5;
        check(!setScalarValues(edited, value, 0), "scalar edit outside [0, 1] is refused");
    }

    // Two coefficients pinned at each end: the end values and the end
    // derivatives of the scalars stay, and with them the 2 x 2 corner
    // control points of the ribbon -- the cross derivatives and the twists
    // at the corners of the patch.
    {
        const auto endJet = [](const RibbonScalars& f, double s, double out[4]) {
            const double h = 1e-7, t = s == 0.0 ? h : 1.0 - h;
            out[0] = f.alphaAt(s);
            out[1] = f.betaAt(s);
            out[2] = (f.alphaAt(t) - f.alphaAt(s)) / (t - s);
            out[3] = (f.betaAt(t) - f.betaAt(s)) / (t - s);
        };
        RibbonScalars edited = start; // knots at 0.2, 0.45, 0.7: seven coefficients
        const std::vector<double> g = edited.greville();
        ScalarValue value;
        value.s = g[3];
        value.alpha = 2.2;
        value.beta = -0.4;
        check(setScalarValues(edited, value, 2), "pinned twists: an interior coefficient is edited");
        checkNear(edited.alphaAt(g[3]), 2.2, 1e-12, "pinned twists: its value");
        bool ends = true;
        for (size_t i : {size_t(0), size_t(1), edited.size() - 2, edited.size() - 1}) {
            ends = ends && edited.alpha[i] == start.alpha[i] && edited.beta[i] == start.beta[i];
        }
        check(ends, "pinned twists: two coefficients at each end untouched");
        for (double s : {0.0, 1.0}) {
            double a[4], b[4];
            endJet(start, s, a);
            endJet(edited, s, b);
            for (int k = 0; k < 4; ++k) { checkNear(b[k], a[k], 1e-9, "pinned twists: end value and derivative stay"); }
        }
        // The coefficient next to an end is not available ...
        RibbonScalars refused = start;
        value.s = g[1];
        std::string error;
        check(!setScalarValues(refused, value, 2, &error) && !error.empty() && refused.alpha == start.alpha,
              "pinned twists: the second coefficient cannot be edited");
        check(setScalarValues(refused, value, 1), "pinned twists: it can with the end values alone pinned");
        // ... nor is anything of a cubic without interior knots.
        RibbonScalars bezier = wavyScalars(wavyRibbon(3, bezierKnots(3)), 3, false);
        const RibbonScalars bezier_start = bezier;
        value.s = 0.5;
        check(!setScalarValues(bezier, value, 2) && !interpolateScalarValues(bezier, {value}, 2) &&
                  bezier.alpha == bezier_start.alpha,
              "pinned twists: a cubic without knots has no freedom left");
        check(insertScalarKnot(bezier, 0.5) && setScalarValues(bezier, value, 2), "pinned twists: a knot gives it");
        checkNear(bezier.alphaAt(0.5), value.alpha, 1e-12, "pinned twists: the value after the knot");
        check(bezier.alpha[0] == bezier_start.alpha[0] && bezier.alpha.back() == bezier_start.alpha.back(),
              "pinned twists: the ends after the knot");

        // Several values at once.
        RibbonScalars several = start;
        std::vector<ScalarValue> values(2);
        values[0].s = 0.3;
        values[0].alpha = 1.9;
        values[0].beta = 0.2;
        values[1].s = 0.62;
        values[1].alpha = 0.7;
        values[1].beta = -0.3;
        check(interpolateScalarValues(several, values, 2), "pinned twists: several values");
        checkNear(several.alphaAt(0.3), 1.9, 1e-10, "pinned twists: several values met");
        checkNear(several.betaAt(0.62), -0.3, 1e-10, "pinned twists: several values met (beta)");
        ends = true;
        for (size_t i : {size_t(0), size_t(1), several.size() - 2, several.size() - 1}) {
            ends = ends && several.alpha[i] == start.alpha[i] && several.beta[i] == start.beta[i];
        }
        check(ends, "pinned twists: several values leave the ends");

        // The ribbon: starting from the direction blend itself (the
        // identity), an edit with pinned twists leaves the 2 x 2 corner
        // control points of the input where they are, in the fitted form
        // with its end derivatives kept, and the end value and derivative
        // of the second row in the exact form.
        RibbonScalars free = RibbonScalars::identity(ribbon);
        ControlVector cv;
        cv.s = free.greville()[3];
        cv.vector = controlVector(ribbon, free, 3, cv.s) * 1.6 + frameAt(ribbon, cv.s).rs * 0.3;
        RibbonScalars one_pinned = free;
        check(setControlVector(ribbon, free, 3, cv, 2), "pinned twists: control vector set");
        ConstrainedRibbonOptions options;
        options.form = Form::ApproxNG1;
        options.ng1_keep_end_derivatives = true;
        options.ng1_tolerance = 180.0;
        Ribbon built;
        ConstrainedRibbonReport report;
        check(buildConstrainedRibbon(ribbon, free, options, built, &report) && report.end_derivatives_kept,
              "pinned twists: fitted ribbon built");
        const size_t last = ribbon.numControlPoints()[0] - 1;
        double corner = 0.0, interior = 0.0;
        for (size_t c = 0; c <= last; ++c) {
            const double moved = (built.controlPoint(c, 1) - ribbon.controlPoint(c, 1)).norm();
            (c <= 1 || c + 1 >= last ? corner : interior) = std::max(c <= 1 || c + 1 >= last ? corner : interior, moved);
        }
        checkBelow(corner, 1e-12, "pinned twists: the corner control points of the input stay");
        check(interior > 1e-3, "pinned twists: the interior follows the control vector");
        options.form = Form::ExactG1;
        check(buildConstrainedRibbon(ribbon, free, options, built), "pinned twists: exact ribbon built");
        for (double s : {0.0, 1.0}) {
            const double h = 1e-6, t = s == 0.0 ? h : 1.0 - h;
            const auto row1 = [](const Ribbon& r, double u) {
                const Frame f = frameAt(r, u);
                return f.c + f.dv;
            };
            checkBelow((row1(built, s) - row1(ribbon, s)).norm(), 1e-12, "pinned twists: exact end value");
            checkBelow(((row1(built, t) - row1(built, s)) - (row1(ribbon, t) - row1(ribbon, s))).norm() / h, 1e-5,
                       "pinned twists: exact end derivative");
        }
        // With the end values alone pinned, an edit next to the corner
        // changes the twist there: the second corner column moves.
        cv.s = one_pinned.greville()[1];
        cv.vector = controlVector(ribbon, one_pinned, 3, cv.s) * 1.6;
        options.form = Form::ApproxNG1;
        check(setControlVector(ribbon, one_pinned, 3, cv, 1) &&
                  buildConstrainedRibbon(ribbon, one_pinned, options, built),
              "pinned end values: an edit next to the corner");
        checkBelow((built.controlPoint(0, 1) - ribbon.controlPoint(0, 1)).norm(), 1e-12,
                   "pinned end values: the corner cross derivative stays");
        check((built.controlPoint(1, 1) - ribbon.controlPoint(1, 1)).norm() > 1e-3,
              "pinned end values: the twist does not");
    }

    // Several control vectors at once.
    {
        RibbonScalars edited = start;
        std::vector<ControlVector> cvs;
        for (double s : {0.2, 0.45, 0.8}) {
            Vector3D D, rs;
            directionFrame(ribbon, d, s, D, rs);
            ControlVector cv;
            cv.s = s;
            cv.vector = D * (0.8 + s) + rs * (0.2 - s);
            cvs.push_back(cv);
        }
        check(setControlVectors(ribbon, edited, d, cvs), "several control vectors: set");
        for (const ControlVector& cv : cvs) {
            checkBelow((controlVector(ribbon, edited, d, cv.s) - cv.vector).norm(), 1e-10,
                       "several control vectors: all met");
        }
        check(edited.alpha.front() == start.alpha.front() && edited.alpha.back() == start.alpha.back(),
              "several control vectors: ends pinned");
        // Too many for the freedom of the scalars: refused, with a hint;
        // a knot more and they fit (the paper's "new degrees of freedom").
        RibbonScalars few = RibbonScalars::identity(wavyRibbon(3, bezierKnots(3)), 3);
        const Ribbon bezier = wavyRibbon(3, bezierKnots(3));
        std::string error;
        check(!setControlVectors(bezier, few, d, cvs, true, &error) && !error.empty() && few.isIdentity(),
              "several control vectors: refused without freedom");
        check(insertScalarKnot(few, 0.5) && setControlVectors(bezier, few, d, cvs, true, &error),
              "several control vectors: met after a knot is added");
        // Empty scalars start from the identity.
        RibbonScalars none;
        check(setControlVector(ribbon, none, d, cvs[1]) && !none.empty(), "control vector on empty scalars");
        checkBelow((controlVector(ribbon, none, d, cvs[1].s) - cvs[1].vector).norm(), 1e-11,
                   "control vector on empty scalars: met");
    }
}

void testClosed() {
    for (bool uneven : {false, true}) {
        const std::string name = uneven ? "closed ribbon, uneven knots: " : "closed ribbon: ";
        const Ribbon ribbon = closedRibbon(9, uneven);
        const RibbonScalars scalars = wavyScalars(ribbon, 3, true);
        const size_t d = 3;
        ConstrainedRibbonOptions options;
        options.periodic = true;
        options.cross_degree = d;

        Ribbon exact;
        std::string error;
        if (!buildConstrainedRibbon(ribbon, scalars, options, exact, nullptr, &error)) {
            check(false, name + "exact form: " + error);
            continue;
        }
        const auto& knots = exact.basisU().knots();
        const size_t q = exact.basisU().degree(), n = exact.numControlPoints()[0];
        check(q == 6 && knots[q] == 0.0 && knots[n] == 1.0, name + "exact form over [0, 1]");
        check(n - q == 9 * 5, name + "five knots per knot of the ribbon");
        double wrap = 0.0;
        for (size_t c = 0; c < q; ++c) {
            for (size_t r = 0; r < 2; ++r) {
                wrap = std::max(wrap, (exact.controlPoint(c, r) - exact.controlPoint(n - q + c, r)).norm());
            }
        }
        check(wrap == 0.0, name + "wrapped form: the first columns repeat at the end");
        const Deviation dev = deviation(ribbon, scalars, d, exact);
        checkBelow(dev.boundary, 1e-11, name + "boundary curve kept");
        checkBelow(dev.row, 1e-10, name + "second row exact");
        checkBelow(dev.angle, 1e-7, name + "tangent plane kept");
        // SurfGBS accepts it as a closed ribbon, and the file form of
        // closed ribbons holds it (knots with multiplicities).
        DoubleVector file_knots;
        PointVector file_points;
        SurfGBS::periodicRibbonData(exact, file_knots, file_points);
        Ribbon again;
        bool rebuilt = true;
        try {
            again = SurfGBS::makePeriodicRibbon(q, file_knots, file_points, 2);
        }
        catch (const std::exception&) {
            rebuilt = false;
        }
        check(rebuilt, name + "periodic form with multiple knots");
        if (rebuilt) {
            double gap = 0.0;
            for (size_t i = 0; i <= 300; ++i) {
                const double s = double(i) / 300.0;
                gap = std::max(gap, (again.eval(s, 0.0) - exact.eval(s, 0.0)).norm());
                gap = std::max(gap, (again.eval(s, 1.0) - exact.eval(s, 1.0)).norm());
            }
            checkBelow(gap, 1e-12, name + "periodic form round trip");
        }

        options.form = Form::ApproxNG1;
        options.ng1_max_refinements = 0;
        Ribbon approx;
        ConstrainedRibbonReport report;
        check(buildConstrainedRibbon(ribbon, scalars, options, approx, &report), name + "NG1 form");
        check(sameRibbon(Ribbon(3, 1, approx.basisU().knots(), {0, 0, 1, 1}, ribbon.controlPoints()), ribbon),
              name + "NG1 keeps degree and knots");
        const Deviation approx_dev = deviation(ribbon, scalars, d, approx, 3000);
        checkBelow(approx_dev.boundary, 0.0, name + "NG1 keeps the boundary row");
        checkBelow(approx_dev.angle, report.max_angle * 1.05 + 1e-9, name + "NG1 deviation reported");
        options.ng1_tolerance = 0.0;
        options.ng1_max_refinements = 2;
        Ribbon fine;
        ConstrainedRibbonReport fine_report;
        check(buildConstrainedRibbon(ribbon, scalars, options, fine, &fine_report) && fine_report.refinements == 2,
              name + "NG1 refined");
        check(fine.numControlPoints()[0] - 3 == 36, name + "NG1 refined: every span halved twice");
        checkBelow(deviation(ribbon, scalars, d, fine).boundary, 1e-11, name + "NG1 refined: boundary kept");
        checkBelow(fine_report.max_angle, 0.2 * report.max_angle, name + "NG1 refined: deviation falls");

        // A control vector across the seam.
        RibbonScalars edited = scalars;
        Vector3D D, rs;
        directionFrame(ribbon, d, 0.99, D, rs);
        ControlVector cv;
        cv.s = 0.99;
        cv.vector = D * 1.9 + rs * 0.3;
        check(setControlVector(ribbon, edited, d, cv, true, &error), name + "control vector near the seam");
        check(edited.check().empty(), name + "the copies stay equal");
        checkBelow((controlVector(ribbon, edited, d, 0.99) - cv.vector).norm(), 1e-11, name + "control vector met");
        checkNear(edited.alphaAt(0.0), edited.alphaAt(1.0), 1e-13, name + "edited scalars closed");
    }
}

// Input that is degenerate, invalid, or far from the origin.
void testRobustness() {
    const Ribbon ribbon = wavyRibbon(3, {0, 0, 0, 0, 0.3, 0.6, 1, 1, 1, 1});
    const RibbonScalars scalars = wavyScalars(ribbon, 3, false);

    // A parameter that is not a number must not read out of bounds.
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double at_nan = scalars.alphaAt(nan);
    check(std::isnan(at_nan) || std::isfinite(at_nan), "robustness: alpha at NaN is defined");
    controlVector(ribbon, scalars, 3, nan);
    RibbonScalars edited = scalars;
    ScalarValue bad;
    bad.s = nan;
    check(!setScalarValues(edited, bad) && edited.alpha == scalars.alpha, "robustness: NaN edit refused");

    // Knot vectors the code cannot work with are refused by check().
    RibbonScalars full_end;
    full_end.degree = 1;
    full_end.knots = {0, 0, 0, 1, 1};
    full_end.alpha = {5, 1, 2};
    full_end.beta = {0, 0, 0};
    check(!full_end.check().empty(), "robustness: an over-full end knot is refused");
    RibbonScalars full_seam;
    full_seam.degree = 1;
    full_seam.periodic = true;
    full_seam.knots = {-0.5, 0, 0, 0.5, 1, 1};
    full_seam.alpha = {1, 2, 3, 1};
    full_seam.beta = {0, 0, 0, 0};
    check(!full_seam.check().empty(), "robustness: an over-full periodic knot is refused");
    RibbonScalars steps;
    steps.degree = 0;
    steps.knots = {0, 0.2, 1};
    steps.alpha = {1, 2};
    steps.beta = {0, 0};
    check(!steps.check().empty(), "robustness: piecewise constant scalars are refused");
    RibbonScalars constant;
    constant.degree = 0;
    constant.knots = {0, 1};
    constant.alpha = {0.8};
    constant.beta = {0.1};
    Ribbon built;
    check(constant.check().empty() && buildConstrainedRibbon(ribbon, constant, {}, built) &&
              built.basisU().degree() == 3,
          "robustness: constant scalars of degree 0");
    checkBelow(deviation(ribbon, constant, 3, built).row, 1e-11, "robustness: degree 0, values");

    // A closed ribbon is not an open one.
    {
        const Ribbon closed = closedRibbon(8, false);
        std::string error;
        for (Form form : {Form::ExactG1, Form::ApproxNG1}) {
            ConstrainedRibbonOptions options;
            options.form = form;
            check(!buildConstrainedRibbon(closed, RibbonScalars::constant(closed, 0.5, 0.0), options, built,
                                          nullptr, &error) &&
                      error.find("clamped") != std::string::npos,
                  "robustness: an unclamped ribbon is refused as an open side");
        }
    }

    // The same ribbon far from the origin: the same accuracy relative to its
    // size, and the same verdict on a discontinuous cross derivative.
    {
        const Ribbon c0 = wavyRibbon(3, {0, 0, 0, 0, 0.5, 0.5, 0.5, 1, 1, 1, 1});
        for (double offset : {0.0, 1e3, 1e5}) {
            Ribbon moved = ribbon, moved_c0 = c0;
            for (auto& p : moved.controlPoints()) { p += Vector3D(offset, -offset, 0.5 * offset); }
            for (auto& p : moved_c0.controlPoints()) { p += Vector3D(offset, -offset, 0.5 * offset); }
            const std::string name = "robustness, offset " + std::to_string(int(offset)) + ": ";
            check(buildConstrainedRibbon(moved, scalars, {}, built), name + "built");
            const Deviation dev = deviation(moved, scalars, 3, built);
            checkBelow(dev.row, 1e-10 * std::max(1.0, offset * 1e-3), name + "second row exact");
            check(!buildConstrainedRibbon(moved_c0, RibbonScalars::constant(moved_c0, 0.7, 1e-6), {}, built),
                  name + "a small jump of the cross derivative is refused");
        }
    }

    // Two knots of the ribbon that nearly coincide.
    {
        const Ribbon close = wavyRibbon(3, {0, 0, 0, 0, 0.5, 0.5 + 5e-11, 1, 1, 1, 1});
        const RibbonScalars bezier = wavyScalars(wavyRibbon(3, bezierKnots(3)), 3, false);
        std::string error;
        check(buildConstrainedRibbon(close, bezier, {}, built, nullptr, &error), "robustness: nearly equal knots (" + error + ")");
    }

    // The deviation of an approximate ribbon is not under-reported on a
    // ribbon of higher degree with multiple knots, where it oscillates.
    {
        const Ribbon quintic = wavyRibbon(5, {0, 0, 0, 0, 0, 0, 0.3, 0.3, 0.5, 0.8, 0.8, 1, 1, 1, 1, 1, 1});
        RibbonScalars wild = wavyScalars(quintic, 3, false);
        check(insertScalarKnot(wild, 0.65) && insertScalarKnot(wild, 0.65) && insertScalarKnot(wild, 0.65),
              "robustness: triple scalar knot");
        for (size_t i = 0; i < wild.size(); ++i) {
            wild.alpha[i] = 1.0 + 0.8 * std::sin(1.7 * double(i));
            wild.beta[i] = 0.6 * std::cos(2.3 * double(i));
        }
        ConstrainedRibbonOptions options;
        options.form = Form::ApproxNG1;
        options.ng1_max_refinements = 0;
        ConstrainedRibbonReport report;
        check(buildConstrainedRibbon(quintic, wild, options, built, &report), "robustness: quintic NG1");
        const Deviation dense = deviation(quintic, wild, 3, built, 200000);
        checkBelow(dense.angle, report.max_angle * 1.02 + 1e-9, "robustness: NG1 deviation not under-reported");
    }

    // An edit so close to a pinned end that one coefficient would have to
    // move a hundred times as far as the value is refused.
    {
        RibbonScalars bezier = RibbonScalars::identity(wavyRibbon(3, bezierKnots(3)));
        ScalarValue value;
        value.s = 9e-4;
        value.alpha = 1.1;
        std::string error;
        check(!setScalarValues(bezier, value, true, &error) && bezier.isIdentity(),
              "robustness: an edit next to a pinned end is refused");
        value.s = 0.05;
        check(setScalarValues(bezier, value), "robustness: an edit a little further in is accepted");
    }

    // Sharp knots: where the boundary is only C0 the default scalars have a
    // coefficient of their own, and a fit can make beta vanish there.
    {
        const Ribbon c0 = wavyRibbon(3, {0, 0, 0, 0, 0.4, 0.4, 0.4, 1, 1, 1, 1});
        check(sharpKnots(c0) == std::vector<double>({0.4}) && sharpKnots(ribbon).empty(), "sharp knots found");
        RibbonScalars fitted = RibbonScalars::identity(c0);
        check(fitted.size() == 7 && multiplicity(fitted.knots, 0.4) == 3, "sharp knots: full knot in the scalars");
        std::vector<ScalarValue> samples;
        for (size_t i = 0; i < 50; ++i) {
            const double t = (double(i) + 0.5) / 50.0;
            samples.push_back({t, 1.0 + t, 0.5});
        }
        check(fitScalars(fitted, samples, true, true, 1e-8, nullptr, {0.4}), "sharp knots: fitted");
        check(fitted.betaAt(0.4) == 0.0, "sharp knots: beta vanishes exactly");
        checkNear(fitted.betaAt(0.1), 0.5, 0.1, "sharp knots: beta follows the samples away from the knot");
        checkNear(fitted.alphaAt(0.4), 1.4, 1e-6, "sharp knots: alpha unaffected");
        check(buildConstrainedRibbon(c0, fitted, {}, built), "sharp knots: the exact ribbon exists");
        RibbonScalars smooth = RibbonScalars::identity(ribbon);
        check(!fitScalars(smooth, samples, true, true, 1e-8, nullptr, {0.45}),
              "sharp knots: refused without a coefficient there");
    }
}

// ---- Part 2: in SurfGBS ----------------------------------------------------

// A side of the rectangle from (x0, y0) to (x1, y1): cubic Bezier, with the
// second row `depth` inside (the domain is on the left of the direction of
// travel) and sheared by `shear` along the side.
Ribbon rectangleSide(double x0, double y0, double x1, double y1, double depth, double shear) {
    const double dx = x1 - x0, dy = y1 - y0;
    const double len = std::sqrt(dx * dx + dy * dy);
    const double nx = -dy / len, ny = dx / len;
    PointVector cpts;
    for (size_t c = 0; c < 4; ++c) {
        const double u = double(c) / 3.0;
        const Point3D p(x0 + u * dx, y0 + u * dy, 0.0);
        cpts.push_back(p);
        cpts.push_back(p + Vector3D(nx * depth + dx / len * shear, ny * depth + dy / len * shear, 0.0));
    }
    return Ribbon(3, 1, bezierKnots(3), DoubleVector{0, 0, 1, 1}, cpts);
}

// A 12 x 6 rectangle, counter-clockwise from the origin.
std::vector<std::vector<Ribbon>> rectangle(double depth, double shear) {
    const double w = 12.0, h = 6.0;
    return {{rectangleSide(0, 0, w, 0, depth, shear), rectangleSide(w, 0, w, h, depth, shear),
             rectangleSide(w, h, 0, h, depth, shear), rectangleSide(0, h, 0, 0, depth, shear)}};
}

SurfGBS::InputParams quietParams(double target_length) {
    SurfGBS::InputParams params;
    params.target_length = target_length;
    params.merge_smooth_corners = false;
    // Where a test merges, it compares with the ribbons as given: the
    // merge that keeps their joints.
    params.merge_continuity = 0;
    return params;
}

bool build(SurfGBS& surf, const std::vector<std::vector<Ribbon>>& loops, const SurfGBS::InputParams& params,
           Mesh& mesh, const std::vector<bool>& periodic_loops = {}) {
    return surf.load_ribbons(loops, params, {}, nullptr, periodic_loops) && surf.compute_domain_boundary() &&
           surf.compute_domain_mesh() && surf.compute_local_parameters() && surf.compute_blend_functions() &&
           surf.evaluate_mesh(mesh, true);
}

double meshDifference(const Mesh& a, const Mesh& b) {
    if (a.n_vertices() != b.n_vertices()) { return std::numeric_limits<double>::max(); }
    double gap = 0.0;
    for (const auto v : a.vertices()) {
        gap = std::max(gap, (a.point(v) - b.point(b.vertex_handle(v.idx()))).norm());
    }
    return gap;
}

void testSurfaceUnchanged() {
    const auto loops = rectangle(1.5, 0.3);
    SurfGBS plain, constrained;
    Mesh plain_mesh, mesh;
    check(build(plain, loops, quietParams(0.6), plain_mesh), "patch: built");
    check(plain.direction_ribbons.empty() && plain.constraints.empty(), "patch: no constraints by default");
    check(plain.side_inputs.size() == 1 && plain.side_inputs[0].size() == 4 && plain.side_inputs[0][2].size() == 1,
          "patch: every side is one input ribbon");

    // The identity, set explicitly, changes nothing, to the last bit.
    check(build(constrained, loops, quietParams(0.6), mesh), "patch: built again");
    std::vector<std::vector<RibbonScalars>> identity(1);
    for (size_t side = 0; side < 4; ++side) {
        identity[0].push_back(RibbonScalars::identity(constrained.ribbons[0][side]));
    }
    std::string error;
    check(constrained.set_constraints(identity, &error) && constrained.apply_constraints(&error),
          "patch: identity constraints (" + error + ")");
    check(!constrained.blend_functions.empty(), "patch: the blend functions are kept when the ribbons keep their basis");
    check(constrained.evaluate_mesh(mesh, true) && meshDifference(mesh, plain_mesh) == 0.0,
          "patch: the identity changes nothing");

    // Real constraints: the patch keeps its boundary, the ribbons their
    // tangent planes; the form decides the degree.
    for (Form form : {Form::ExactG1, Form::ApproxNG1}) {
        const std::string name = form == Form::ExactG1 ? "patch, G1: " : "patch, NG1: ";
        SurfGBS surf;
        Mesh edited;
        SurfGBS::InputParams params = quietParams(0.6);
        params.constraint_form = form;
        check(build(surf, loops, params, edited), name + "built");
        RibbonScalars scalars = RibbonScalars::identity(surf.ribbons[0][0]);
        for (size_t i = 0; i < scalars.size(); ++i) {
            scalars.alpha[i] = 0.5 + 0.4 * double(i);
            scalars.beta[i] = 0.2 - 0.1 * double(i);
        }
        check(surf.set_constraint(0, 0, scalars, &error), name + "constraint set");
        check(surf.apply_constraints(&error), name + "applied (" + error + ")");
        check(surf.direction_ribbons.size() == 1 && sameRibbon(surf.direction_ribbons[0][0], loops[0][0]),
              name + "the direction blend is kept");
        check(sameRibbon(surf.ribbons[0][1], loops[0][1]), name + "the other sides keep their ribbons");
        const size_t degree = surf.ribbons[0][0].basisU().degree();
        check(degree == (form == Form::ExactG1 ? 6u : 3u), name + "degree of the constrained ribbon");
        check(surf.num_cols[0][0] == surf.ribbons[0][0].numControlPoints()[0], name + "num_cols follows");
        check(surf.blend_functions.empty() == (form == Form::ExactG1),
              name + "blend functions cleared exactly when the basis changes");
        check(surf.compute_blend_functions() && surf.evaluate_mesh(edited, true), name + "evaluated");
        // Boundary vertices do not move; the interior does.
        double boundary_gap = 0.0;
        for (size_t side = 0; side < 4; ++side) {
            for (const auto& v : surf.domain_boundary_vertices[0][side]) {
                boundary_gap = std::max(boundary_gap, (edited.point(v) - plain_mesh.point(v)).norm());
            }
        }
        checkBelow(boundary_gap, 1e-10, name + "the boundary of the patch stays");
        check(meshDifference(edited, plain_mesh) > 1e-3, name + "the interior follows the ribbon");
        // The sampled cross derivatives are those of the new ribbon.
        const auto& params0 = surf.domain_boundary_params[0][0];
        const size_t mid = params0.size() / 2;
        const Frame g = frameAt(surf.ribbons[0][0], params0[mid]);
        const Eigen::Vector3d sampled = surf.boundary_crossderivatives[0][0][mid];
        checkBelow((Vector3D(sampled[0], sampled[1], sampled[2]) - g.dv).norm(), 1e-13,
                   name + "sampled cross derivatives refreshed");
        // The control vector is what the scalars say, and is settable.
        Point3D base;
        const Vector3D cv = surf.control_vector(0, 0, 0.4, &base);
        const Frame f = frameAt(loops[0][0], 0.4);
        checkBelow((cv - (f.dv * (3.0 * scalars.alphaAt(0.4)) + f.rs * scalars.betaAt(0.4))).norm(), 1e-12,
                   name + "control vector");
        checkBelow((base - f.c).norm(), 1e-13, name + "control vector base");
        const Vector3D wanted = f.dv * 3.0 * 1.3 + f.rs * 0.25 + Vector3D(0, 0, 7.0); // z: out of the plane
        check(surf.set_control_vector(0, 0, 0.4, wanted, true, &error) && surf.apply_constraints(&error),
              name + "control vector set");
        checkBelow((surf.control_vector(0, 0, 0.4) - (f.dv * 3.0 * 1.3 + f.rs * 0.25)).norm(), 1e-11,
                   name + "control vector met in the tangent plane");
        const Frame after = frameAt(surf.ribbons[0][0], 0.4);
        checkBelow((after.dv * 3.0 - surf.control_vector(0, 0, 0.4)).norm(), form == Form::ExactG1 ? 1e-10 : 0.2,
                   name + "the ribbon has the control vector");
        // Back to the identity: the input ribbon, bitwise.
        check(surf.set_constraint(0, 0, RibbonScalars()) && surf.apply_constraints() &&
                  sameRibbon(surf.ribbons[0][0], loops[0][0]),
              name + "clearing a constraint restores the input ribbon");
        check(surf.compute_blend_functions() && surf.evaluate_mesh(edited, true) &&
                  meshDifference(edited, plain_mesh) == 0.0,
              name + "and the patch");
    }

    // Constraints that do not fit are refused and change nothing.
    {
        SurfGBS surf;
        Mesh m;
        check(build(surf, loops, quietParams(0.6), m), "patch: built once more");
        RibbonScalars periodic_scalars = RibbonScalars::identity(closedRibbon(6, false), 3, true);
        check(!surf.set_constraint(0, 1, periodic_scalars, &error) && !error.empty(),
              "patch: periodic scalars on an open side are refused");
        check(!surf.set_constraint(0, 9, RibbonScalars(), &error), "patch: no such side");
        check(!surf.set_constraints({{RibbonScalars()}}, &error), "patch: a table of the wrong shape is refused");
        check(surf.constraints.empty() || surf.constraints[0][1].empty(), "patch: refused constraints change nothing");
        // The base-refined weights and the Displacement GBS patch take the
        // degree-elevated ribbons.
        for (bool displacement : {false, true}) {
            SurfGBS other;
            SurfGBS::InputParams params = quietParams(0.6);
            params.displacement = displacement;
            Mesh a, b;
            check(build(other, loops, params, a), "patch: built for the weights");
            check(other.set_constraint(0, 2, RibbonScalars::constant(other.ribbons[0][2], 0.8, 0.1), &error) &&
                      other.apply_constraints(&error) && other.compute_blend_functions() &&
                      other.evaluate_mesh(b, true),
                  std::string("patch: constrained with ") + (displacement ? "displacement" : "base-refined weights"));
            check(other.side_base.size() == 1 && other.side_base[0][2].valid,
                  "patch: the base of the degree-elevated side");
            double boundary_gap = 0.0;
            for (const auto& v : other.domain_boundary_vertices[0][2]) {
                boundary_gap = std::max(boundary_gap, (a.point(v) - b.point(v)).norm());
            }
            checkBelow(boundary_gap, 1e-10, "patch: boundary kept with these weights");
        }
    }
}

// A side like rectangleSide, of degree 2 with `cols` control columns.
Ribbon quadraticSide(double x0, double y0, double x1, double y1, double depth, size_t cols) {
    const double dx = x1 - x0, dy = y1 - y0;
    const double len = std::sqrt(dx * dx + dy * dy);
    DoubleVector knots(3, 0.0);
    for (size_t i = 1; i + 2 < cols; ++i) { knots.push_back(double(i) / double(cols - 2)); }
    knots.insert(knots.end(), 3, 1.0);
    PointVector cpts;
    for (size_t c = 0; c < cols; ++c) {
        const double u = 0.5 * (knots[c + 1] + knots[c + 2]);
        const Point3D p(x0 + u * dx, y0 + u * dy, 0.3 * std::sin(4.0 * u) * (c > 0 && c + 1 < cols ? 1.0 : 0.0));
        cpts.push_back(p);
        cpts.push_back(p + Vector3D(-dy / len * depth, dx / len * depth, 0.2 * std::cos(3.0 * u)));
    }
    return Ribbon(2, 1, knots, DoubleVector{0, 0, 1, 1}, cpts);
}

void testBookkeeping() {
    // Blend functions kept by apply_constraints are those a fresh
    // computation gives -- also on a quadratic side with many columns,
    // whose base (found by knot removal) depends on the control points.
    {
        auto loops = rectangle(1.5, 0.0);
        loops[0][0] = quadraticSide(0, 0, 12, 0, 1.5, 7);
        SurfGBS surf;
        Mesh mesh, kept, fresh;
        SurfGBS::InputParams params = quietParams(0.6);
        params.constraint_form = Form::ApproxNG1;
        params.ng1_max_refinements = 0;
        check(build(surf, loops, params, mesh), "kept blends: built");
        RibbonScalars scalars = RibbonScalars::identity(surf.ribbons[0][0]);
        for (size_t i = 0; i < scalars.size(); ++i) { scalars.alpha[i] = 0.2 + 3.8 * double((i * 7) % 5) / 4.0; }
        std::string error;
        check(surf.set_constraint(0, 0, scalars, &error) && surf.apply_constraints(&error), "kept blends: applied");
        if (surf.blend_functions.empty()) { surf.compute_blend_functions(); }
        check(surf.evaluate_mesh(kept, true), "kept blends: evaluated");
        check(surf.compute_blend_functions() && surf.evaluate_mesh(fresh, true), "kept blends: evaluated afresh");
        check(meshDifference(kept, fresh) == 0.0, "kept blends: the same patch as with recomputed blends");
        // Applying twice changes nothing.
        const Ribbon once = surf.ribbons[0][0];
        check(surf.apply_constraints() && sameRibbon(surf.ribbons[0][0], once), "apply twice: the same ribbon");
    }
    // The merged sides know their input ribbons also when the last and the
    // first ribbon meet smoothly but cannot be merged (different degrees).
    {
        const std::vector<std::vector<Ribbon>> loops = {
            {rectangleSide(6, 0, 12, 0, 1.5, 0), rectangleSide(12, 0, 12, 6, 1.5, 0),
             rectangleSide(12, 6, 6, 6, 1.5, 0), rectangleSide(6, 6, 0, 6, 1.5, 0),
             rectangleSide(0, 6, 0, 0, 1.5, 0), quadraticSide(0, 0, 6, 0, 1.5, 3)}};
        SurfGBS surf;
        SurfGBS::InputParams params = quietParams(0.6);
        params.merge_smooth_corners = true;
        surf.load_ribbons(loops, params);
        const std::vector<std::vector<size_t>> expected = {{0}, {1}, {2, 3}, {4}, {5}};
        check(surf.num_sides[0] == 5 && surf.side_inputs[0] == expected, "side inputs: after a refused wrap-around merge");
        check(surf.num_segments[0] == std::vector<size_t>({1, 1, 2, 1, 1}), "segments: after a refused wrap-around merge");
    }
    // The wrap-around merge itself: the last ribbon comes first.
    {
        const std::vector<std::vector<Ribbon>> loops = {
            {rectangleSide(6, 0, 12, 0, 1.5, 0), rectangleSide(12, 0, 12, 6, 1.5, 0),
             rectangleSide(12, 6, 0, 6, 1.5, 0), rectangleSide(0, 6, 0, 0, 1.5, 0),
             rectangleSide(0, 0, 6, 0, 1.5, 0)}};
        SurfGBS surf;
        SurfGBS::InputParams params = quietParams(0.6);
        params.merge_smooth_corners = true;
        surf.load_ribbons(loops, params);
        const std::vector<std::vector<size_t>> expected = {{4, 0}, {1}, {2}, {3}};
        check(surf.side_inputs[0] == expected, "side inputs: wrap-around merge");
    }
}

// On a rectangle with straight sides the harmonic parameters are the
// bilinear ones: h is the distance from the side divided by the extent of
// the rectangle across it. With cross-degree 3 the isoline h = 1/3 of the
// bottom side (extent 6) is 2 inside, that of the right side (extent 12) 4.
void testInitialPlacement() {
    const double depth = 1.5, shear = 0.6;
    const double inside[4] = {2.0, 4.0, 2.0, 4.0};
    // Pinned ends: the placement leaves the corner values (1) or the
    // corner values and derivatives (2) of the scalars as they are.
    for (size_t pins : {size_t(1), size_t(2)}) {
        const std::string name = "placement, " + std::to_string(pins) + " pinned: ";
        SurfGBS surf;
        Mesh mesh;
        SurfGBS::InputParams params = quietParams(0.3);
        params.use_h_widths = false;
        check(build(surf, rectangle(depth, shear), params, mesh), name + "built");
        SurfGBS::InitialPlacementOptions options;
        options.pinned_ends = pins;
        std::string error;
        // The sides are cubics without knots: four coefficients each.
        const bool all = surf.compute_initial_placement(options, &error);
        if (pins == 2) {
            check(!all && !error.empty() && !surf.init_placement_report[0][0].placed &&
                      (surf.constraints.empty() || surf.constraints[0][0].empty()),
                  name + "no free coefficient, not placed");
            options.max_refinements = 1; // a knot in the middle: one free coefficient
            check(surf.compute_initial_placement(options, &error), name + "placed with a refinement (" + error + ")");
        }
        else {
            check(all, name + "placed (" + error + ")");
        }
        for (size_t side = 0; side < 4; ++side) {
            const RibbonScalars& scalars = surf.constraints[0][side];
            check(surf.init_placement_report[0][side].placed && scalars.size() == (pins == 2 ? 5u : 4u),
                  name + "side placed");
            bool kept = !scalars.empty();
            for (size_t i = 0; kept && i < scalars.size(); ++i) {
                // (To rounding: a refinement recomputes the coefficients.)
                if (i < pins || i + pins >= scalars.size()) {
                    kept = std::abs(scalars.alpha[i] - 1.0) < 1e-12 && std::abs(scalars.beta[i]) < 1e-12;
                }
            }
            check(kept, name + "the pinned coefficients are those of the input");
            check(std::abs(scalars.alphaAt(0.5) - 1.0) > 0.05, name + "the interior is placed");
        }
        check(surf.apply_constraints(&error), name + "applied");
    }
    for (bool alpha_only : {false, true}) {
        const std::string name = alpha_only ? "placement, alpha only: " : "placement: ";
        SurfGBS surf;
        Mesh mesh;
        SurfGBS::InputParams params = quietParams(0.3);
        params.use_h_widths = false;
        check(build(surf, rectangle(depth, shear), params, mesh), name + "built");
        SurfGBS::InitialPlacementOptions options;
        options.alpha_only = alpha_only;
        std::string error;
        check(surf.compute_initial_placement(options, &error), name + "computed (" + error + ")");
        for (size_t side = 0; side < 4; ++side) {
            const auto& report = surf.init_placement_report[0][side];
            check(report.placed && report.samples >= 30, name + "side placed");
            const RibbonScalars& scalars = surf.constraints[0][side];
            // The second row as the scalars put it, against the isoline.
            double worst_alpha = 0.0, worst_beta = 0.0;
            for (size_t i = 0; i <= 20; ++i) {
                const double s = double(i) / 20.0;
                // Input: first difference (shear, depth) in (along, inward).
                // Wanted: (0, inside) -- alpha = inside / depth and a beta
                // that removes the shear; or, alpha only, the same length
                // along the input's direction.
                const double speed = side % 2 == 0 ? 12.0 : 6.0; // |C'| of the side
                double alpha = inside[side] / depth, beta = -3.0 * alpha * shear / speed;
                if (alpha_only) {
                    alpha = inside[side] / std::sqrt(depth * depth + shear * shear);
                    beta = 0.0;
                }
                worst_alpha = std::max(worst_alpha, std::abs(scalars.alphaAt(s) - alpha) / alpha);
                worst_beta = std::max(worst_beta, std::abs(scalars.betaAt(s) - beta));
            }
            checkBelow(worst_alpha, 1e-6, name + "alpha puts the second row on the isoline");
            checkBelow(worst_beta, 1e-6, name + (alpha_only ? "beta untouched" : "beta removes the shear"));
            checkNear(surf.init_placement_scales[0][side], report.mean_alpha, 0.0, name + "scales reported");
        }
        check(surf.apply_constraints(&error), name + "applied");
        if (!alpha_only) {
            // The ribbon itself: second row parallel to the side, `inside` in.
            const Frame f = frameAt(surf.ribbons[0][0], 0.5);
            checkNear(f.dv[1], 2.0, 1e-6, name + "second row of the bottom side 2 inside");
            checkNear(f.dv[0], 0.0, 1e-6, name + "and not sheared");
            // At a corner it runs along the adjacent side.
            const Frame corner = frameAt(surf.ribbons[0][0], 0.0);
            checkBelow(std::abs(corner.dv[0]), 1e-6, name + "corner: along the adjacent side");
            checkNear(corner.dv[1], 2.0, 1e-6, name + "corner: a third of the adjacent side's extent");
        }
        check(surf.compute_blend_functions() && surf.evaluate_mesh(mesh, true), name + "evaluated");
    }

    // The flag of InputParams does the same within the usual pipeline, and
    // the plane is reproduced well by the placed ribbons.
    {
        SurfGBS surf;
        Mesh mesh;
        SurfGBS::InputParams params = quietParams(0.3);
        params.use_h_widths = false;
        params.ribbon_init_placement = true;
        check(build(surf, rectangle(depth, shear), params, mesh), "placement by flag: built");
        check(!surf.direction_ribbons.empty() && !surf.constraints.empty() && !surf.constraints[0][0].empty() &&
                  surf.ribbons[0][0].basisU().degree() == 6,
              "placement by flag: constrained ribbons in use");
        double off_plane = 0.0;
        for (const auto v : mesh.vertices()) { off_plane = std::max(off_plane, std::abs(mesh.point(v)[2])); }
        checkBelow(off_plane, 1e-12, "placement by flag: the patch stays in the plane");
        // Without the flag, and with it on NG1 ribbons.
        SurfGBS plain;
        Mesh plain_mesh;
        params.ribbon_init_placement = false;
        check(build(plain, rectangle(depth, shear), params, plain_mesh) && plain.constraints.empty(),
              "placement by flag: off by default");
        params.ribbon_init_placement = true;
        params.constraint_form = Form::ApproxNG1;
        SurfGBS approx;
        Mesh approx_mesh;
        check(build(approx, rectangle(depth, shear), params, approx_mesh) &&
                  approx.ribbons[0][0].basisU().degree() == 3,
              "placement by flag: NG1 keeps the degree");
        // By default the NG1 form never refines: every side keeps the
        // representation (degree, knots, boundary row) of the input.
        bool same_representation = approx.ng1_max_refinements == 0;
        for (size_t side = 0; side < approx.ribbons[0].size(); ++side) {
            const Ribbon& in = approx.direction_ribbons[0][side];
            const Ribbon& out = approx.ribbons[0][side];
            same_representation = same_representation && approx.constraint_reports[0][side].refinements == 0 &&
                                  out.basisU().degree() == in.basisU().degree() &&
                                  out.basisU().knots() == in.basisU().knots() &&
                                  out.numControlPoints() == in.numControlPoints();
            for (size_t i = 0; same_representation && i < in.numControlPoints()[0]; ++i) {
                same_representation = (out.controlPoint(i, 0) - in.controlPoint(i, 0)).norm() == 0.0;
            }
        }
        check(same_representation, "placement by flag: NG1 keeps the representation of the input by default");
        checkBelow(approx.constraint_reports[0][0].max_angle, 0.1, "placement by flag: NG1 within tolerance");
    }

    // The flag places once: computing the parameters again keeps an edit.
    {
        SurfGBS surf;
        Mesh mesh;
        SurfGBS::InputParams params = quietParams(0.6);
        params.use_h_widths = false;
        params.ribbon_init_placement = true;
        check(build(surf, rectangle(depth, shear), params, mesh), "placement once: built");
        RibbonScalars edited = surf.constraints[0][0];
        edited.alpha[1] += 0.25;
        check(surf.set_constraint(0, 0, edited) && surf.compute_local_parameters() &&
                  surf.constraints[0][0].alpha == edited.alpha,
              "placement once: later edits survive compute_local_parameters");
    }

    // Other cross-degrees, a drawback, a mirrored (clockwise) domain and a
    // boundary that is longer in 3D than in the domain's parameter.
    {
        // Clockwise: the same rectangle the other way round; the inside is
        // then on the right, i.e. a negative depth for rectangleSide.
        const double w = 12.0, h = 6.0;
        const std::vector<std::vector<Ribbon>> clockwise = {
            {rectangleSide(0, 0, 0, h, -depth, shear), rectangleSide(0, h, w, h, -depth, shear),
             rectangleSide(w, h, w, 0, -depth, shear), rectangleSide(w, 0, 0, 0, -depth, shear)}};
        struct Case {
            const char* name;
            size_t cross_degree;
            double drawback;
            bool mirrored;
        };
        for (const Case& c : {Case{"cross-degree 5", 5, 0.0, false}, Case{"drawback 0.5", 3, 0.5, false},
                              Case{"clockwise", 3, 0.0, true}}) {
            const std::string name = std::string("placement, ") + c.name + ": ";
            SurfGBS surf;
            SurfGBS::InputParams params = quietParams(0.3);
            params.use_h_widths = false;
            params.cross_degree = c.cross_degree;
            // The given ribbons are of cross-degree 3; a higher one rescales
            // their first difference by 3 / d.
            check(surf.load_ribbons(c.mirrored ? clockwise : rectangle(depth, shear), params, {{3, 3, 3, 3}}) &&
                      (c.drawback == 0.0 || surf.set_uniform_drawback(c.drawback)) &&
                      surf.compute_domain_boundary() && surf.compute_domain_mesh() &&
                      surf.compute_local_parameters(),
                  name + "built");
            std::string error;
            check(surf.compute_initial_placement(&error) && surf.apply_constraints(&error),
                  name + "placed (" + error + ")");
            // The isoline of the blend parameter 1 / d: extent x drawback / d
            // inside (extent 6 for the long sides, 12 for the short ones).
            const size_t long_side = c.mirrored ? 1 : 0;
            const double extent = 6.0;
            const double wanted = extent * (c.drawback > 0.0 ? c.drawback : 1.0) / double(c.cross_degree);
            const Frame f = frameAt(surf.ribbons[0][long_side], 0.4);
            checkNear(f.dv.norm(), wanted, 1e-6, name + "second row on the isoline");
            checkBelow(std::abs(f.dv * f.rs) / f.rs.norm(), 1e-6, name + "and square to the side");
            check(f.dv[1] * (c.mirrored ? -1.0 : 1.0) > 0.0, name + "and inside");
        }
    }

    // An L-shaped domain: next to the reflex corner the isoline turns
    // around it. All sides are placed, with positive scaling, and the two
    // sides at the corner say how many samples were extended.
    {
        const std::vector<std::vector<Ribbon>> ell = {
            {rectangleSide(0, 0, 12, 0, 1.5, 0), rectangleSide(12, 0, 12, 6, 1.5, 0),
             rectangleSide(12, 6, 6, 6, 1.5, 0), rectangleSide(6, 6, 6, 12, 1.5, 0),
             rectangleSide(6, 12, 0, 12, 1.5, 0), rectangleSide(0, 12, 0, 0, 1.5, 0)}};
        SurfGBS surf;
        Mesh mesh;
        check(build(surf, ell, quietParams(0.4), mesh), "L shape: built");
        std::string error;
        // By default the scalars are not refined: they keep the knots of
        // the ribbon, also on the two sides at the corner, where they fit
        // the samples poorly.
        check(surf.compute_initial_placement(&error), "L shape: every side placed (" + error + ")");
        for (size_t side = 0; side < 6; ++side) {
            const auto& report = surf.init_placement_report[0][side];
            check(report.placed && report.min_alpha > 0.05, "L shape: positive scaling on side " + std::to_string(side));
            check(surf.constraints[0][side].knots == RibbonScalars::identity(surf.direction_ribbon(0, side)).knots,
                  "L shape: scalars not refined by default on side " + std::to_string(side));
        }
        check(surf.init_placement_report[0][2].extended + surf.init_placement_report[0][3].extended > 0,
              "L shape: samples at the reflex corner extended");
        const double coarse_error = surf.init_placement_report[0][2].fit_error;
        // With refinement allowed the scalars follow the samples there.
        for (size_t side = 0; side < 6; ++side) { surf.set_constraint(0, side, RibbonScalars()); }
        SurfGBS::InitialPlacementOptions refining;
        refining.max_refinements = 2;
        check(surf.compute_initial_placement(refining, &error), "L shape: every side placed, refining (" + error + ")");
        check(surf.constraints[0][2].size() > 4 && surf.constraints[0][3].size() > 4 &&
                  surf.constraints[0][0].size() == 4,
              "L shape: scalars refined at the reflex corner only");
        checkBelow(surf.init_placement_report[0][2].fit_error, 0.6 * coarse_error, "L shape: the refined scalars fit better");
        for (size_t side = 0; side < 6; ++side) {
            const auto& report = surf.init_placement_report[0][side];
            check(report.placed && report.min_alpha > 0.05,
                  "L shape: positive scaling on side " + std::to_string(side) + ", refining");
            // No wild shear at the ends: the cross derivative keeps a clear
            // angle to the boundary.
            for (double s : {0.0, 1.0}) {
                const Vector3D cv = surf.control_vector(0, side, s);
                Vector3D D, rs;
                directionFrame(surf.direction_ribbon(0, side), 3, s, D, rs);
                const double angle = angleDeg(cv, rs);
                check(angle > 14.9 && angle < 165.1, "L shape: no degenerate shear at the ends of side " + std::to_string(side));
            }
        }
        check(surf.init_placement_report[0][2].extended + surf.init_placement_report[0][3].extended > 0,
              "L shape: samples at the reflex corner extended");
        check(surf.apply_constraints(&error) && surf.compute_blend_functions() && surf.evaluate_mesh(mesh, true),
              "L shape: evaluated");
    }

    // A merged side whose pieces run at different speeds (4 + 8 of the
    // bottom side): R_s jumps at the joint, so beta is made to vanish there
    // and the exact ribbon exists.
    {
        const std::vector<std::vector<Ribbon>> loops = {
            {rectangleSide(0, 0, 4, 0, depth, shear), rectangleSide(4, 0, 12, 0, depth, shear),
             rectangleSide(12, 0, 12, 6, depth, shear), rectangleSide(12, 6, 0, 6, depth, shear),
             rectangleSide(0, 6, 0, 0, depth, shear)}};
        SurfGBS surf;
        Mesh mesh;
        SurfGBS::InputParams params = quietParams(0.3);
        params.merge_smooth_corners = true;
        params.use_h_widths = false;
        params.ribbon_init_placement = true;
        check(build(surf, loops, params, mesh), "merged side: built");
        check(surf.num_sides[0] == 4 && surf.side_inputs[0][0].size() == 2, "merged side: merged");
        check(surf.init_placement_report[0][0].placed && surf.constraint_reports[0][0].built &&
                  surf.ribbons[0][0].basisU().degree() == 6,
              "merged side: placed and built exactly");
        checkNear(surf.constraints[0][0].betaAt(0.5), 0.0, 0.0, "merged side: no shear at the joint");
        // A merged side has several spans, so its parameters are deformed
        // by default (centre (1/2, 0)): the isoline is where the DEFORMED h
        // is 1/3, i.e. h - 2 s (1 - s) h (1 - h) = 1/3 with h = y / 6.
        const double s = 0.2, c = 2.0 * s * (1.0 - s);
        const double h = (-(1.0 - c) + std::sqrt((1.0 - c) * (1.0 - c) + 4.0 * c / 3.0)) / (2.0 * c);
        checkNear(SurfGBS::deform_parameters({0.5, 0.0}, s, h)[1], 1.0 / 3.0, 1e-12, "merged side: deformed h");
        const Frame f = frameAt(surf.ribbons[0][0], s);
        checkNear(f.dv[1], 6.0 * h, 0.01, "merged side: second row on the isoline of the deformed h");
    }

    // Before the parameters exist there is nothing to place from.
    {
        SurfGBS surf;
        std::string error;
        surf.load_ribbons(rectangle(depth, shear), quietParams(0.6));
        check(!surf.compute_initial_placement(&error) && !error.empty(), "placement: refused without parameters");
    }
}

void testClosedHole() {
    // A 20 x 20 square with a closed ribbon around a hole in the middle.
    std::vector<std::vector<Ribbon>> loops(2);
    loops[0] = {rectangleSide(-10, -10, 10, -10, 2.0, 0.0), rectangleSide(10, -10, 10, 10, 2.0, 0.0),
                rectangleSide(10, 10, -10, 10, 2.0, 0.0), rectangleSide(-10, 10, -10, -10, 2.0, 0.0)};
    DoubleVector knots;
    PointVector cpts;
    const size_t m = 8;
    for (size_t j = 0; j <= m; ++j) { knots.push_back(double(j) / double(m)); }
    for (size_t j = 0; j < m; ++j) {
        const double a = -2.0 * kPi * double(j) / double(m); // clockwise: the domain is outside
        cpts.push_back({3.0 * std::cos(a), 3.0 * std::sin(a), 0.0});
        cpts.push_back({3.6 * std::cos(a), 3.6 * std::sin(a), 0.0});
    }
    loops[1] = {SurfGBS::makePeriodicRibbon(3, knots, cpts, 2)};
    SurfGBS surf;
    Mesh mesh;
    SurfGBS::InputParams params = quietParams(0.8);
    check(build(surf, loops, params, mesh, {false, true}), "hole: built");
    check(surf.closed_side(1) && !surf.closed_side(0), "hole: closed side");
    const RibbonScalars identity = surf.side_scalars(1, 0);
    check(identity.periodic && identity.freedom() == m && identity.isIdentity(), "hole: periodic default scalars");

    std::string error;
    check(surf.compute_initial_placement(&error), "hole: placement (" + error + ")");
    const auto& report = surf.init_placement_report[1][0];
    check(report.placed && report.min_alpha > 0.0, "hole: the closed side is placed");
    // Around a round hole in a symmetric domain alpha varies little and
    // there is next to no shear.
    checkBelow(report.max_alpha - report.min_alpha, 0.25 * report.mean_alpha, "hole: nearly constant scaling");
    double shear = 0.0;
    for (size_t i = 0; i < 50; ++i) { shear = std::max(shear, std::abs(surf.constraints[1][0].betaAt(double(i) / 50.0))); }
    checkBelow(shear, 0.15, "hole: nearly no shear");
    check(surf.constraints[1][0].check().empty() && surf.constraints[1][0].periodic, "hole: periodic scalars");

    for (Form form : {Form::ExactG1, Form::ApproxNG1}) {
        const std::string name = form == Form::ExactG1 ? "hole, G1: " : "hole, NG1: ";
        surf.constraint_form = form;
        check(surf.apply_constraints(&error), name + "applied (" + error + ")");
        const Ribbon& ribbon = surf.ribbons[1][0];
        const size_t p = ribbon.basisU().degree(), n = ribbon.numControlPoints()[0];
        check(p == (form == Form::ExactG1 ? 6u : 3u), name + "degree");
        double wrap = 0.0;
        for (size_t c = 0; c < p; ++c) {
            wrap = std::max(wrap, (ribbon.controlPoint(c, 1) - ribbon.controlPoint(n - p + c, 1)).norm());
        }
        check(wrap == 0.0 && ribbon.basisU().knots()[p] == 0.0 && ribbon.basisU().knots()[n] == 1.0,
              name + "a closed ribbon in wrapped form");
        Mesh edited;
        check(surf.compute_blend_functions() && surf.evaluate_mesh(edited, true), name + "evaluated");
        double boundary_gap = 0.0, off_plane = 0.0;
        for (const auto& v : surf.domain_boundary_vertices[1][0]) {
            boundary_gap = std::max(boundary_gap, (edited.point(v) - mesh.point(v)).norm());
        }
        for (const auto v : edited.vertices()) { off_plane = std::max(off_plane, std::abs(edited.point(v)[2])); }
        checkBelow(boundary_gap, 1e-10, name + "the hole's boundary stays");
        checkBelow(off_plane, 1e-12, name + "the patch stays in the plane");
        // The .mgbs form of the result can be written and read back.
        const std::string path = scratchPath("hole.mgbs");
        check(surf.writeMGBS(path), name + "written");
        SurfGBS again;
        check(again.readMGBS(path, params) && again.closed_side(1) && sameRibbon(again.ribbons[1][0], ribbon),
              name + "read back as the same closed ribbon");
        std::remove(path.c_str());
    }
}

// Writes a one-loop .ngbs file of the rectangle; side 0 carries the given
// alpha/beta spline, the others the identity.
std::string writeNGBS(const std::string& name, const std::vector<Ribbon>& loop, const RibbonScalars& first) {
    const std::string path = scratchPath(name);
    std::ofstream out(path);
    out << std::setprecision(17);
    out << "# test\n3\n75\n40\n1 30 2\n0\n3\n1\n" << loop.size() << "\n";
    for (size_t side = 0; side < loop.size(); ++side) {
        const Ribbon& rib = loop[side];
        out << rib.basisU().degree() << " 3 2\n";
        for (double k : rib.basisU().knots()) { out << k << " "; }
        out << "\n0 0\n";
        for (size_t row = 0; row < 2; ++row) {
            for (size_t col = 0; col < rib.numControlPoints()[0]; ++col) {
                const Point3D p = rib.controlPoint(col, row);
                out << p[0] << " " << p[1] << " " << p[2] << "\n";
            }
        }
        out << "0 1 3\n";
        const RibbonScalars scalars = side == 0 ? first : RibbonScalars::identity(rib);
        out << scalars.degree << "\n";
        for (double k : scalars.knots) { out << k << " "; }
        out << "\n";
        for (size_t i = 0; i < scalars.size(); ++i) { out << scalars.alpha[i] << " " << scalars.beta[i] << " 0\n"; }
        if (side == 1) {
            out << "2\n0.25 1 2 3\n0.75 4 5 6\n"; // control vectors: kept, not interpreted
        }
        else {
            out << "0\n";
        }
    }
    out << "0\n";
    return path;
}

void testNGBS() {
    const auto loops = rectangle(1.5, 0.3);
    SurfGBS::InputParams params = quietParams(0.6);

    // The identity in the file: the ribbons as stored, no constraints.
    {
        const std::string path = writeNGBS("identity.ngbs", loops[0],
                                           RibbonScalars::identity(loops[0][0]));
        SurfGBS surf;
        check(surf.readNGBS(path, params), "ngbs: identity file read");
        check(surf.direction_ribbons.empty() && sameRibbon(surf.ribbons[0][0], loops[0][0]),
              "ngbs: identity scalars leave the ribbons alone");
        check(surf.input_control_vector_mode == 3, "ngbs: control vector mode kept");
        check(surf.input_control_vectors.size() == 1 && surf.input_control_vectors[0].size() == 4 &&
                  surf.input_control_vectors[0][1].size() == 2 && surf.input_control_vectors[0][0].empty() &&
                  surf.input_control_vectors[0][1][1].s == 0.75 && surf.input_control_vectors[0][1][1].vector[2] == 6.0,
              "ngbs: control vectors kept");
        std::remove(path.c_str());
    }
    // Real scalars: applied to the stored ribbon, the direction blend.
    {
        RibbonScalars scalars = RibbonScalars::identity(loops[0][0]);
        for (size_t i = 0; i < scalars.size(); ++i) {
            scalars.alpha[i] = 0.6 + 0.2 * double(i);
            scalars.beta[i] = 0.3 * double(i) - 0.2;
        }
        const std::string path = writeNGBS("scalars.ngbs", loops[0], scalars);
        for (Form form : {Form::ExactG1, Form::ApproxNG1}) {
            params.constraint_form = form;
            SurfGBS surf;
            check(surf.readNGBS(path, params), "ngbs: file with scalars read");
            check(surf.direction_ribbons.size() == 1 && sameRibbon(surf.direction_ribbons[0][0], loops[0][0]),
                  "ngbs: the stored ribbon is the direction blend");
            check(surf.constraints[0][0].alpha == scalars.alpha && surf.constraints[0][0].beta == scalars.beta,
                  "ngbs: the scalars of the file");
            check(surf.ribbons[0][0].basisU().degree() == (form == Form::ExactG1 ? 6u : 3u), "ngbs: form");
            check(sameRibbon(surf.ribbons[0][1], loops[0][1]), "ngbs: identity sides untouched");
            if (form == Form::ExactG1) {
                checkBelow(deviation(loops[0][0], scalars, 3, surf.ribbons[0][0]).row, 1e-10,
                           "ngbs: alpha D + beta R_s with derivatives (beta / d on the control row)");
            }
            Mesh mesh;
            check(surf.compute_domain_boundary() && surf.compute_domain_mesh() && surf.compute_local_parameters() &&
                      surf.compute_blend_functions() && surf.evaluate_mesh(mesh, true),
                  "ngbs: evaluated");
        }
        std::remove(path.c_str());
    }
    // Merged sides: two halves of the bottom side, each with scalars.
    {
        std::vector<Ribbon> loop = {rectangleSide(0, 0, 6, 0, 1.5, 0.0), rectangleSide(6, 0, 12, 0, 1.5, 0.0),
                                    loops[0][1], loops[0][2], loops[0][3]};
        const std::string path =
            writeNGBS("merged.ngbs", loop, RibbonScalars::constant(loop[0], 0.5, 0.0));
        SurfGBS::InputParams merging = quietParams(0.6);
        merging.merge_smooth_corners = true;
        SurfGBS surf;
        check(surf.readNGBS(path, merging), "ngbs: file with a smooth corner read");
        check(surf.num_sides[0] == 4 && surf.side_inputs[0][0] == std::vector<size_t>({0, 1}) &&
                  surf.side_inputs[0][1] == std::vector<size_t>({2}),
              "ngbs: the merged side knows its input ribbons");
        check(!surf.constraints.empty() && surf.constraints[0][0].size() == 7, "ngbs: scalars joined over the merged side");
        // The halves disagree at the joint (0.5 against 1): the value of
        // the earlier one is kept there, as for the control points.
        checkNear(surf.constraints[0][0].alphaAt(0.2), 0.5, 1e-13, "ngbs: first half scaled");
        checkNear(surf.constraints[0][0].alphaAt(0.5), 0.5, 1e-13, "ngbs: the joint takes the earlier value");
        checkNear(surf.constraints[0][0].alphaAt(1.0), 1.0, 1e-13, "ngbs: second half as stored at its end");
        check(surf.ribbons[0][0].basisU().degree() == 6, "ngbs: the merged side is constrained");
        std::remove(path.c_str());
    }
    // The shipped example has identity scalars throughout.
    {
        SurfGBS surf;
        std::ifstream probe("../examples/VShape.ngbs");
        const std::string example = probe.good() ? "../examples/VShape.ngbs" : "examples/VShape.ngbs";
        if (std::ifstream(example).good()) {
            check(surf.readNGBS(example, quietParams(6.0)) && surf.direction_ribbons.empty(),
                  "ngbs: the example needs no constraints");
        }
    }
}

} // namespace

// A constant scale -- alpha one number, beta zero -- is the ribbon with its
// second row scaled, in the representation it has, in either form; whatever
// the degree of the scalars and the knots of the ribbon.
void testConstantScale() {
    struct Case {
        const char* name;
        Ribbon ribbon;
        bool periodic;
    };
    const std::vector<Case> cases{
        {"Bezier", wavyRibbon(3, bezierKnots(3)), false},
        {"spline of several spans", wavyRibbon(3, {0, 0, 0, 0, 0.2, 0.45, 0.7, 1, 1, 1, 1}), false},
        {"quintic spline", wavyRibbon(5, {0, 0, 0, 0, 0, 0, 0.3, 0.3, 0.6, 1, 1, 1, 1, 1, 1}), false},
        {"merged side (C0 joint)", wavyRibbon(3, {0, 0, 0, 0, 0.5, 0.5, 0.5, 1, 1, 1, 1}), false},
        {"closed", closedRibbon(8, true), true},
    };
    for (const Case& c : cases) {
        const std::string name = std::string("constant scale, ") + c.name;
        const size_t columns = c.ribbon.numControlPoints()[0];
        for (size_t degree : {0, 1, 3}) {
            for (const double factor : {1.5, 0.25, 1.0, -0.5}) {
                const RibbonScalars scalars = RibbonScalars::constant(c.ribbon, factor, 0.0, degree, c.periodic);
                const std::string label = name + ", degree " + std::to_string(degree) + ", " + std::to_string(factor);
                check(scalars.check().empty(), label + ": valid scalars (" + scalars.check() + ")");
                if (degree == 0) { check(scalars.size() == 1, label + ": one coefficient"); }
                double found = 0.0;
                check(scalars.isConstantScale(&found) && found == factor, label + ": recognized");
                check(scalars.isIdentity() == (factor == 1.0), label + ": the identity only for 1");
                for (Form form : {Form::ExactG1, Form::ApproxNG1}) {
                    for (size_t d : {3, 5}) {
                        ConstrainedRibbonOptions options;
                        options.form = form;
                        options.cross_degree = d;
                        options.periodic = c.periodic;
                        options.ng1_tolerance = 1e-9; // (nothing is approximated: it does not count)
                        Ribbon built;
                        ConstrainedRibbonReport report;
                        std::string error;
                        if (!buildConstrainedRibbon(c.ribbon, scalars, options, built, &report, &error)) {
                            check(false, label + ": built (" + error + ")");
                            continue;
                        }
                        // The representation of the input ...
                        check(built.basisU().degree() == c.ribbon.basisU().degree() &&
                                  built.basisU().knots() == c.ribbon.basisU().knots() &&
                                  built.basisV().knots() == c.ribbon.basisV().knots() &&
                                  built.numControlPoints() == c.ribbon.numControlPoints(),
                              label + ": degree, knots and columns of the input");
                        // ... its boundary to the last bit, and the second row scaled.
                        double boundary = 0.0, row = 0.0, scale = 0.0;
                        for (size_t col = 0; col < columns && col < built.numControlPoints()[0]; ++col) {
                            const Point3D p0 = c.ribbon.controlPoint(col, 0), p1 = c.ribbon.controlPoint(col, 1);
                            boundary = std::max(boundary, (built.controlPoint(col, 0) - p0).norm());
                            row = std::max(row, (built.controlPoint(col, 1) - (p0 + (p1 - p0) * factor)).norm());
                            scale = std::max(scale, (p1 - p0).norm());
                        }
                        check(boundary == 0.0, label + ": the boundary row as it is");
                        checkBelow(row, 1e-14 * scale, label + ": the second row scaled");
                        if (factor == 1.0) { check(sameRibbon(built, c.ribbon), label + ": 1 is the input"); }
                        check(report.exact && report.built && report.within_tolerance && report.max_angle == 0.0 &&
                                  report.mean_angle == 0.0 && report.refinements == 0 && report.row_error == 0.0,
                              label + ": reported as exact");
                        // It is the cross derivative alpha D that was asked for.
                        if (factor != 0.0) {
                            const Deviation dev = deviation(c.ribbon, scalars, d, built);
                            checkBelow(dev.boundary, 1e-12, label + ": boundary curve");
                            checkBelow(dev.row, 1e-11, label + ": cross derivative");
                        }
                    }
                }
            }
        }
    }

    // More freedom for a constant scale leaves it one, to the last bit: the
    // degree raised, a knot inserted, the spans halved.
    {
        // Scalars without an alpha are empty, and valid only if they have nothing else.
        RibbonScalars half;
        half.beta = {0.1};
        Ribbon built;
        std::string why;
        check(half.empty() && !half.check().empty(), "scalars with a beta and no alpha: not valid");
        check(!buildConstrainedRibbon(cases[0].ribbon, half, ConstrainedRibbonOptions(), built, nullptr, &why) && !why.empty(),
              "scalars with a beta and no alpha: no ribbon is built (" + why + ")");
        check(RibbonScalars().check().empty(), "scalars with nothing: valid, the identity");
    }
    for (const Case& c : cases) {
        for (const double factor : {1.5, 1.0, 0.3}) {
            const std::string label = std::string("constant scale, ") + c.name + ", " + std::to_string(factor) + ", more freedom";
            RibbonScalars scalars = RibbonScalars::constant(c.ribbon, factor, 0.0, 3, c.periodic);
            const size_t before = scalars.size();
            double found = 0.0;
            check(elevateScalarDegree(scalars) && scalars.isConstantScale(&found) && found == factor && scalars.size() > before,
                  label + ": degree raised");
            check(insertScalarKnot(scalars, 0.37) && scalars.isConstantScale(&found) && found == factor, label + ": knot inserted");
            check(refineScalars(scalars) && scalars.isConstantScale(&found) && found == factor, label + ": spans halved");
            check(scalars.check().empty() && scalars.isIdentity() == (factor == 1.0), label + ": valid, the identity only for 1");
            // A constant shear stays one as well, beside an alpha that varies.
            RibbonScalars mixed = RibbonScalars::constant(c.ribbon, factor, 0.25, 3, c.periodic);
            mixed.alpha[c.periodic ? 0 : 1] += 0.1;
            if (c.periodic) {
                // (The wrapped copies of a periodic function are kept equal.)
                const size_t period = mixed.size() - mixed.degree;
                for (size_t i = 0; i + period < mixed.size(); ++i) { mixed.alpha[i + period] = mixed.alpha[i]; }
            }
            bool beta_kept = elevateScalarDegree(mixed) && refineScalars(mixed);
            for (double b : mixed.beta) { beta_kept = beta_kept && b == 0.25; }
            check(beta_kept && !mixed.isConstantScale(), label + ": a constant beta kept beside a varying alpha");
            // A constant of degree 0 raised: the knot at the seam of a periodic one stays a simple knot.
            RibbonScalars flat = RibbonScalars::constant(c.ribbon, factor, 0.0, 0, c.periodic);
            check(elevateScalarDegree(flat, 2) && flat.degree == 2 && flat.check().empty() && flat.isConstantScale(&found) &&
                      found == factor,
                  label + ": a constant of degree 0 raised by two (" + flat.check() + ")");
        }
    }

    // Scalars that are constant only nearly, or shear as well, are not such
    // a scale: they take the general construction, whose result is the same
    // ribbon as a surface where the functions agree.
    {
        const Ribbon ribbon = wavyRibbon(3, {0, 0, 0, 0, 0.2, 0.45, 0.7, 1, 1, 1, 1});
        const RibbonScalars constant = RibbonScalars::constant(ribbon, 1.5, 0.0);
        RibbonScalars nearly = constant;
        nearly.alpha[2] += 1e-9;
        RibbonScalars sheared = RibbonScalars::constant(ribbon, 1.5, 0.1);
        check(!nearly.isConstantScale() && !sheared.isConstantScale(), "constant scale: nearly constant, or sheared, is not one");
        RibbonScalars empty;
        double factor = 0.0;
        check(empty.isConstantScale(&factor) && factor == 1.0, "constant scale: empty scalars are the identity");
        ConstrainedRibbonOptions options; // ExactG1
        Ribbon simple, general, with_shear;
        check(buildConstrainedRibbon(ribbon, constant, options, simple) &&
                  buildConstrainedRibbon(ribbon, nearly, options, general) &&
                  buildConstrainedRibbon(ribbon, sheared, options, with_shear),
              "constant scale: the three built");
        check(simple.basisU().degree() == 3 && general.basisU().degree() == 6 && with_shear.basisU().degree() == 6,
              "constant scale: the general construction raises the degree");
        double difference = 0.0;
        for (size_t i = 0; i <= 200; ++i) {
            for (const double v : {0.0, 0.5, 1.0}) {
                const double u = double(i) / 200.0;
                difference = std::max(difference, (simple.eval(u, v) - general.eval(u, v)).norm());
            }
        }
        checkBelow(difference, 1e-7, "constant scale: the same surface as the general construction gives");
    }

    // In a patch: the side keeps its ribbon's structure, and the surface is
    // that of the ribbons with the row scaled by hand.
    {
        const auto loops = [] {
            return std::vector<std::vector<Ribbon>>{{
                // A rectangle; the bottom side is a spline of several spans.
                [] {
                    const DoubleVector knots{0, 0, 0, 0, 0.3, 0.6, 1, 1, 1, 1};
                    PointVector cpts;
                    for (size_t col = 0; col + 4 < knots.size(); ++col) {
                        const double g = (knots[col + 1] + knots[col + 2] + knots[col + 3]) / 3.0;
                        cpts.push_back({10.0 * g, 0.0, 0.0});
                        cpts.push_back({10.0 * g, 1.0, 0.6 * std::sin(3.0 * g)});
                    }
                    return Ribbon(3, 1, knots, DoubleVector{0, 0, 1, 1}, cpts);
                }(),
                [] {
                    PointVector cpts;
                    for (size_t col = 0; col < 4; ++col) {
                        const double t = double(col) / 3.0;
                        cpts.push_back({10.0, 6.0 * t, 0.0});
                        cpts.push_back({9.0, 6.0 * t, 0.5});
                    }
                    return Ribbon(3, 1, bezierKnots(3), DoubleVector{0, 0, 1, 1}, cpts);
                }(),
                [] {
                    PointVector cpts;
                    for (size_t col = 0; col < 4; ++col) {
                        const double t = double(col) / 3.0;
                        cpts.push_back({10.0 - 10.0 * t, 6.0, 0.0});
                        cpts.push_back({10.0 - 10.0 * t, 5.0, 0.4});
                    }
                    return Ribbon(3, 1, bezierKnots(3), DoubleVector{0, 0, 1, 1}, cpts);
                }(),
                [] {
                    PointVector cpts;
                    for (size_t col = 0; col < 4; ++col) {
                        const double t = double(col) / 3.0;
                        cpts.push_back({0.0, 6.0 - 6.0 * t, 0.0});
                        cpts.push_back({1.0, 6.0 - 6.0 * t, 0.3});
                    }
                    return Ribbon(3, 1, bezierKnots(3), DoubleVector{0, 0, 1, 1}, cpts);
                }(),
            }};
        };
        const double factor = 1.6;
        for (Form form : {Form::ExactG1, Form::ApproxNG1}) {
            const std::string label = std::string("constant scale in a patch, ") + (form == Form::ExactG1 ? "exact" : "approximate");
            SurfGBS::InputParams params;
            params.target_length = 0.4;
            params.constraint_form = form;
            std::ostringstream quiet;
            std::streambuf* const previous = std::cerr.rdbuf(quiet.rdbuf());
            std::streambuf* const previous_out = std::cout.rdbuf(quiet.rdbuf());
            SurfGBS scaled, by_hand;
            Mesh mesh_scaled, mesh_by_hand;
            std::string error;
            bool ok = scaled.load_ribbons(loops(), params) &&
                      scaled.set_constraint(0, 0, RibbonScalars::constant(scaled.direction_ribbon(0, 0), factor, 0.0), &error) &&
                      scaled.apply_constraints(&error) && scaled.compute_domain_boundary() && scaled.compute_domain_mesh() &&
                      scaled.compute_local_parameters() && scaled.compute_blend_functions() &&
                      scaled.evaluate_mesh(mesh_scaled, true);
            auto changed = loops();
            for (size_t col = 0; col < changed[0][0].numControlPoints()[0]; ++col) {
                const Point3D p0 = changed[0][0].controlPoint(col, 0);
                changed[0][0].controlPoint(col, 1) = p0 + (changed[0][0].controlPoint(col, 1) - p0) * factor;
            }
            ok = ok && by_hand.load_ribbons(changed, params) && by_hand.compute_domain_boundary() &&
                 by_hand.compute_domain_mesh() && by_hand.compute_local_parameters() && by_hand.compute_blend_functions() &&
                 by_hand.evaluate_mesh(mesh_by_hand, true);
            std::cerr.rdbuf(previous);
            std::cout.rdbuf(previous_out);
            check(ok, label + ": both patches evaluated (" + error + ")");
            if (!ok) { continue; }
            check(scaled.ribbons[0][0].basisU().knots() == loops()[0][0].basisU().knots() &&
                      scaled.ribbons[0][0].numControlPoints() == loops()[0][0].numControlPoints(),
                  label + ": the side keeps its knots and columns");
            check(scaled.constraint_reports[0][0].exact && scaled.constraint_reports[0][0].built, label + ": reported as exact");
            check(mesh_scaled.n_vertices() == mesh_by_hand.n_vertices() && mesh_scaled.n_vertices() > 100, label + ": the same mesh");
            double difference = 0.0;
            for (const auto& v : mesh_scaled.vertices()) {
                difference = std::max(difference, double((mesh_scaled.point(v) - mesh_by_hand.point(v)).norm()));
            }
            checkBelow(difference, 1e-12, label + ": the surface of the ribbons scaled by hand");
        }
    }
}

int main() {
    testIdentity();
    testExact();
    testConstantScale();
    testApproximate();
    testScalars();
    testControlVectors();
    testClosed();
    testRobustness();
    testSurfaceUnchanged();
    testBookkeeping();
    testInitialPlacement();
    testClosedHole();
    testNGBS();
    if (failures > 0) {
        std::cerr << failures << " check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "all checks passed" << std::endl;
    return 0;
}
