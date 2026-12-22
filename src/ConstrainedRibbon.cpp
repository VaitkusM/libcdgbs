// Constrained ribbons: see libcdgbs/ConstrainedRibbon.hpp for the model.
//
// HOW THE SPLINES ARE COMPUTED. Every function needed here -- the product
// alpha D + beta R_s, a degree-elevated boundary curve, scalars with an
// added knot -- is a piecewise polynomial whose degree and continuity at
// each knot are known in advance, so the B-spline space that contains it is
// known too. Its coefficients in that space are then found by evaluating
// the function at more points per knot span than the degree needs
// (Chebyshev points, never on a knot) and solving the least-squares
// system, which has the exact coefficients as its unique solution; the
// residual is checked. This replaces the classical chain of Bezier
// extraction, polynomial multiplication and knot removal by one small
// dense solve, and it treats clamped and periodic (wrapped) knot vectors
// alike. The approximate (NG1) form is the same fit in a smaller space.
//
// KNOTS OF THE EXACT PRODUCT. Ribbon of degree p, scalars of degree a,
// result of degree q = p + a. At a knot of multiplicity m_r of the ribbon
// the boundary curve is C^(p - m_r) and its derivative R_s one less, so the
// product needs multiplicity m_r + a + 1; at a knot of multiplicity m_a of
// the scalars it needs m_a + p; the larger of the two, at most q (C0).

#include "libcdgbs/ConstrainedRibbon.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace libcdgbs {

namespace {

using Ribbon = Geometry::BSSurface;
using Geometry::DoubleVector;
using Geometry::Point3D;
using Geometry::Vector3D;

const double kPi = 3.14159265358979323846;
/// Two knots closer than this are the same knot (parameters are in [0, 1]).
const double kKnotTolerance = 1e-10;

void setError(std::string* error, const std::string& text) {
    if (error) { *error = text; }
}

// ---- B-spline basis on any nondecreasing knot vector -----------------------
// Domain [K[p], K[n]] with n = number of basis functions; the knots need not
// be clamped (wrapped periodic form).
struct Basis {
    size_t p = 0;
    DoubleVector K;

    Basis() = default;
    Basis(size_t degree, DoubleVector knots) : p(degree), K(std::move(knots)) {}
    explicit Basis(const Geometry::BSBasis& b) : p(b.degree()), K(b.knots()) {}

    size_t count() const { return K.size() - p - 1; }
    double lo() const { return K[p]; }
    double hi() const { return K[count()]; }

    /// The nonempty span [K[i], K[i+1]) holding u (clamped to the domain;
    /// the last span at its upper end).
    size_t span(double u) const {
        const size_t n = count();
        if (u >= K[n]) {
            size_t i = n - 1;
            while (i > p && K[i] == K[i + 1]) { --i; }
            return i;
        }
        if (!(u > K[p])) { // also for NaN
            size_t i = p;
            while (i + 1 < n && K[i] == K[i + 1]) { ++i; }
            return i;
        }
        return size_t(std::upper_bound(K.begin() + long(p), K.begin() + long(n) + 1, u) - K.begin()) - 1;
    }

    /// The p + 1 basis functions that do not vanish at u: N[k] belongs to
    /// coefficient first + k.
    void values(double u, size_t& first, std::vector<double>& N) const {
        u = std::min(std::max(u, lo()), hi());
        const size_t i = span(u);
        first = i - p;
        N.assign(p + 1, 0.0);
        N[0] = 1.0;
        std::vector<double> left(p + 1), right(p + 1);
        for (size_t j = 1; j <= p; ++j) {
            left[j] = u - K[i + 1 - j];
            right[j] = K[i + j] - u;
            double saved = 0.0;
            for (size_t r = 0; r < j; ++r) {
                const double tmp = N[r] / (right[r + 1] + left[j - r]);
                N[r] = saved + tmp * right[r + 1];
                saved = tmp * left[j - r];
            }
            N[j] = saved;
        }
    }

    double eval(const std::vector<double>& c, double u) const {
        size_t first = 0;
        std::vector<double> N;
        values(u, first, N);
        double sum = 0.0;
        for (size_t k = 0; k <= p; ++k) { sum += N[k] * c[first + k]; }
        return sum;
    }

    /// Greville abscissa of coefficient i.
    double greville(size_t i) const {
        if (p == 0) { return 0.5 * (K[i] + K[i + 1]); }
        double sum = 0.0;
        for (size_t k = 1; k <= p; ++k) { sum += K[i + k]; }
        return sum / double(p);
    }
};

/// A knot with its multiplicity.
struct Break {
    double t = 0.0;
    size_t mult = 0;
};

/// The knots of a basis that shape its functions inside the domain: for an
/// open basis the interior knots, for a wrapped periodic one the knots of
/// one period, [0, 1), starting with the knot at 0.
std::vector<Break> breakList(const Basis& b, bool periodic) {
    std::vector<Break> out;
    const size_t n = b.count();
    const size_t from = periodic ? b.p : b.p + 1;
    for (size_t i = from; i < n; ++i) {
        const double t = b.K[i];
        if (!periodic && !(t > b.lo() && t < b.hi())) { continue; }
        if (!out.empty() && t == out.back().t) {
            ++out.back().mult;
        }
        else {
            out.push_back({t, 1});
        }
    }
    return out;
}

/// The distinct breakpoints of the domain [0, 1], ends included.
DoubleVector breakPoints(const std::vector<Break>& a, const std::vector<Break>& b = {}) {
    DoubleVector points{0.0, 1.0};
    for (const auto* list : {&a, &b}) {
        for (const Break& k : *list) { points.push_back(k.t); }
    }
    std::sort(points.begin(), points.end());
    DoubleVector distinct;
    for (double t : points) {
        if (t < 0.0 || t > 1.0) { continue; }
        if (distinct.empty() || t > distinct.back()) { distinct.push_back(t); }
    }
    return distinct;
}

Basis clampedBasis(size_t degree, const std::vector<Break>& interior) {
    DoubleVector knots(degree + 1, 0.0);
    for (const Break& k : interior) { knots.insert(knots.end(), k.mult, k.t); }
    knots.insert(knots.end(), degree + 1, 1.0);
    return Basis(degree, knots);
}

/// The wrapped form of the periodic basis with the given knots per period
/// (the first at 0): K_i = tau_(i - degree), tau being the periodic
/// extension, so that K[degree] is the first copy of the knot at 0.
Basis periodicBasis(size_t degree, const std::vector<Break>& period) {
    DoubleVector u;
    for (const Break& k : period) { u.insert(u.end(), k.mult, k.t); }
    const long long m = static_cast<long long>(u.size());
    DoubleVector knots;
    for (long long i = 0; i <= m + 2 * static_cast<long long>(degree); ++i) {
        const long long j = i - static_cast<long long>(degree);
        const long long r = ((j % m) + m) % m;
        const long long turns = (j - r) / m; // exact: j - r is a multiple of m
        knots.push_back(u[size_t(r)] + double(turns));
    }
    return Basis(degree, knots);
}

Basis makeBasis(size_t degree, const std::vector<Break>& breaks, bool periodic) {
    return periodic ? periodicBasis(degree, breaks) : clampedBasis(degree, breaks);
}

/// `per_span` Chebyshev points in every interval between breakpoints.
std::vector<double> samplePoints(const DoubleVector& breakpoints, size_t per_span) {
    std::vector<double> at;
    for (size_t i = 0; i + 1 < breakpoints.size(); ++i) {
        const double mid = 0.5 * (breakpoints[i] + breakpoints[i + 1]);
        const double half = 0.5 * (breakpoints[i + 1] - breakpoints[i]);
        for (size_t k = 0; k < per_span; ++k) {
            at.push_back(mid - half * std::cos(kPi * (2.0 * double(k) + 1.0) / (2.0 * double(per_span))));
        }
    }
    return at;
}

/// A coefficient whose value is prescribed in a fit.
struct Fixed {
    size_t index = 0;
    Eigen::RowVectorXd value;
};

/// Least-squares coefficients, in `basis`, of the functions whose values at
/// the parameters `at` are the rows of `values` (one function per column).
/// period > 0: wrapped periodic form, coefficient i equals coefficient
/// i mod period. `fixed` coefficients keep the given values. Returns the
/// largest residual, or infinity if the samples do not determine the
/// coefficients.
double fitCoefficients(const Basis& basis, size_t period, const std::vector<double>& at,
                       const Eigen::MatrixXd& values, const std::vector<Fixed>& fixed,
                       Eigen::MatrixXd& coeffs) {
    const size_t n = basis.count();
    const size_t distinct = period > 0 ? period : n;
    const auto own = [&](size_t i) { return period > 0 ? i % period : i; };
    std::vector<long> column(distinct, -1);
    std::vector<const Fixed*> pinned(distinct, nullptr);
    for (const Fixed& f : fixed) { pinned[own(f.index)] = &f; }
    size_t unknowns = 0;
    for (size_t j = 0; j < distinct; ++j) {
        if (!pinned[j]) { column[j] = long(unknowns++); }
    }
    const Eigen::Index rows = Eigen::Index(at.size()), dim = values.cols();
    Eigen::MatrixXd a = Eigen::MatrixXd::Zero(rows, Eigen::Index(unknowns));
    Eigen::MatrixXd rhs = values;
    std::vector<double> N;
    size_t first = 0;
    for (Eigen::Index r = 0; r < rows; ++r) {
        basis.values(at[size_t(r)], first, N);
        for (size_t k = 0; k <= basis.p; ++k) {
            const size_t j = own(first + k);
            if (pinned[j]) {
                rhs.row(r) -= N[k] * pinned[j]->value;
            }
            else {
                a(r, column[j]) += N[k];
            }
        }
    }
    Eigen::MatrixXd solution = Eigen::MatrixXd::Zero(Eigen::Index(unknowns), dim);
    double residual = 0.0;
    if (unknowns > 0) {
        Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(a);
        if (size_t(qr.rank()) < unknowns) { return std::numeric_limits<double>::infinity(); }
        solution = qr.solve(rhs);
        if (!solution.allFinite()) { return std::numeric_limits<double>::infinity(); }
        residual = (a * solution - rhs).cwiseAbs().maxCoeff();
    }
    else if (rhs.size() > 0) {
        residual = rhs.cwiseAbs().maxCoeff();
    }
    coeffs.resize(Eigen::Index(n), dim);
    for (size_t i = 0; i < n; ++i) {
        const size_t j = own(i);
        if (pinned[j]) {
            coeffs.row(Eigen::Index(i)) = pinned[j]->value;
        }
        else {
            coeffs.row(Eigen::Index(i)) = solution.row(column[j]);
        }
    }
    return residual;
}

Eigen::RowVector3d row3(const Vector3D& v) { return Eigen::RowVector3d(v[0], v[1], v[2]); }

// ---- The direction ribbon --------------------------------------------------

/// Empty if the ribbon can carry constraints, else why not.
std::string checkDirection(const Ribbon& direction, bool periodic) {
    const auto ncp = direction.numControlPoints();
    if (ncp[1] != 2 || direction.basisV().degree() != 1) {
        return "constrained ribbons need exactly two control rows";
    }
    const Basis b(direction.basisU());
    if (b.K.size() < 2 * (b.p + 1) || ncp[0] != b.count()) { return "inconsistent ribbon"; }
    if (std::abs(b.lo()) > 1e-12 || std::abs(b.hi() - 1.0) > 1e-12) {
        return "the ribbon's parameter range must be [0, 1]";
    }
    const auto& kv = direction.basisV().knots();
    if (kv.size() != 4 || kv[0] != 0.0 || kv[1] != 0.0 || kv[2] != 1.0 || kv[3] != 1.0) {
        return "the ribbon's cross direction must be one linear span over [0, 1]";
    }
    const size_t n = b.count();
    if (periodic) {
        if (n <= b.p) { return "not a closed ribbon in wrapped form"; }
        if (b.p > 0 && !(b.K[b.p - 1] < b.K[b.p])) { return "not a closed ribbon in wrapped form"; }
        const size_t m = n - b.p;
        for (size_t i = 0; i + m < b.K.size(); ++i) {
            if (std::abs(b.K[i + m] - b.K[i] - 1.0) > 1e-9) { return "not a closed ribbon in wrapped form"; }
        }
    }
    else {
        for (size_t i = 0; i <= b.p; ++i) {
            if (b.K[i] != b.K[b.p] || b.K[n + i] != b.K[n]) { return "the ribbon's knots must be clamped"; }
        }
        if (!(b.K[b.p] < b.K[b.p + 1]) || !(b.K[n - 1] < b.K[n])) { return "the ribbon's knots must be clamped"; }
    }
    return "";
}

/// Boundary point, first cross difference Q1 - Q0 and derivative C' at s.
struct Frame {
    Point3D c;
    Vector3D dv, rs;
};

Frame frameAt(const Ribbon& direction, double s) {
    Geometry::VectorMatrix der;
    const Point3D c = direction.eval(s, 0.0, 1, der);
    return {c, der[0][1], der[1][0]};
}

double wrapParameter(double s, bool periodic) {
    if (periodic) {
        s -= std::floor(s);
        return s < 1.0 ? s : 0.0;
    }
    return std::min(std::max(s, 0.0), 1.0);
}

/// alpha and beta at s; (1, 0) for empty scalars.
void scalarsAt(const RibbonScalars& scalars, const Basis& basis, double s, double& alpha, double& beta) {
    if (scalars.empty()) {
        alpha = 1.0;
        beta = 0.0;
        return;
    }
    s = wrapParameter(s, scalars.periodic);
    alpha = basis.eval(scalars.alpha, s);
    beta = basis.eval(scalars.beta, s);
}

/// The second control row of the constrained ribbon, as a curve:
/// C + alpha (Q1 - Q0) + (beta / d) C'.
Point3D exactRow(const Frame& f, double alpha, double beta, size_t cross_degree) {
    return f.c + f.dv * alpha + f.rs * (beta / double(cross_degree));
}

/// The fits work in coordinates relative to the first control point, so
/// that their accuracy and their tolerances do not depend on where the
/// ribbon lies. The extent of the ribbon in these coordinates is the scale
/// that residuals are measured against.
double ribbonExtent(const Ribbon& ribbon) {
    const Point3D origin = ribbon.controlPoint(0, 0);
    double extent = 0.0;
    for (const Point3D& p : ribbon.controlPoints()) { extent = std::max(extent, (p - origin).norm()); }
    return std::max(extent, 1e-300);
}

/// The ribbon with the given coefficients (both rows, relative to the first
/// control point of `direction`).
Ribbon makeRibbon(const Basis& basis, const Ribbon& direction, const Eigen::MatrixXd& coeffs) {
    const Point3D origin = direction.controlPoint(0, 0);
    Geometry::PointVector cpts;
    cpts.reserve(2 * basis.count());
    for (size_t i = 0; i < basis.count(); ++i) {
        const Eigen::Index r = Eigen::Index(i);
        cpts.push_back(origin + Vector3D(coeffs(r, 0), coeffs(r, 1), coeffs(r, 2)));
        cpts.push_back(origin + Vector3D(coeffs(r, 3), coeffs(r, 4), coeffs(r, 5)));
    }
    return Ribbon(basis.p, 1, basis.K, direction.basisV().knots(), cpts);
}

/// The scalars in another basis that contains them (higher degree and/or
/// more knots); exact.
bool rebase(RibbonScalars& scalars, size_t new_degree, const std::vector<Break>& new_breaks) {
    const Basis old(scalars.degree, scalars.knots);
    const Basis basis = makeBasis(new_degree, new_breaks, scalars.periodic);
    const std::vector<double> at = samplePoints(breakPoints(new_breaks), new_degree + 2);
    Eigen::MatrixXd values(Eigen::Index(at.size()), 2);
    for (size_t r = 0; r < at.size(); ++r) {
        values(Eigen::Index(r), 0) = old.eval(scalars.alpha, at[r]);
        values(Eigen::Index(r), 1) = old.eval(scalars.beta, at[r]);
    }
    std::vector<Fixed> fixed;
    size_t period = 0;
    if (scalars.periodic) {
        period = basis.count() - basis.p;
    }
    else {
        Eigen::RowVectorXd first(2), last(2);
        first << scalars.alpha.front(), scalars.beta.front();
        last << scalars.alpha.back(), scalars.beta.back();
        fixed.push_back({0, first});
        fixed.push_back({basis.count() - 1, last});
    }
    Eigen::MatrixXd coeffs;
    const double residual = fitCoefficients(basis, period, at, values, fixed, coeffs);
    const double scale = std::max(1.0, values.cwiseAbs().maxCoeff());
    if (!(residual <= 1e-9 * scale)) { return false; }
    // A function that is one number stays that number to the last bit (the
    // fit reproduces it only up to rounding): the identity stays the
    // identity, and a constant scale a constant scale (isConstantScale).
    const auto constant = [](const std::vector<double>& c) {
        for (double x : c) {
            if (x != c.front()) { return false; }
        }
        return !c.empty();
    };
    const bool alpha_constant = constant(scalars.alpha), beta_constant = constant(scalars.beta);
    const double alpha_value = scalars.alpha.front(), beta_value = scalars.beta.front();
    scalars.degree = new_degree;
    scalars.knots = basis.K;
    scalars.alpha.resize(basis.count());
    scalars.beta.resize(basis.count());
    for (size_t i = 0; i < basis.count(); ++i) {
        scalars.alpha[i] = alpha_constant ? alpha_value : coeffs(Eigen::Index(i), 0);
        scalars.beta[i] = beta_constant ? beta_value : coeffs(Eigen::Index(i), 1);
    }
    return true;
}

RibbonScalars constantScalars(const Ribbon& direction, double a, double b, size_t degree, bool periodic) {
    RibbonScalars scalars;
    scalars.degree = degree;
    scalars.periodic = periodic;
    // Simple knots at the breakpoints of the ribbon; where the boundary
    // curve is only C0 (a merged smooth corner) the scalars may have a kink
    // as well, and one coefficient of each gives the value there.
    const size_t ribbon_degree = direction.basisU().degree();
    std::vector<Break> breaks = breakList(Basis(direction.basisU()), periodic);
    for (Break& k : breaks) { k.mult = (k.mult >= ribbon_degree && degree >= 1) ? degree : 1; }
    // Degree 0: one constant over [0, 1]. (Piecewise constants over the
    // breakpoints would be discontinuous functions; check() refuses them.)
    if (degree == 0) { breaks.clear(); }
    if (periodic && breaks.empty()) { breaks.push_back({0.0, 1}); }
    scalars.knots = makeBasis(degree, breaks, periodic).K;
    const size_t count = scalars.knots.size() - degree - 1;
    scalars.alpha.assign(count, a);
    scalars.beta.assign(count, b);
    return scalars;
}

// ---- The exact (G1) form ---------------------------------------------------

bool buildExact(const Ribbon& direction, const RibbonScalars& scalars, const ConstrainedRibbonOptions& options,
                Ribbon& result, std::string* error) {
    const Basis ribbon_basis(direction.basisU());
    const Basis scalar_basis(scalars.degree, scalars.knots);
    const size_t p = ribbon_basis.p, a = scalar_basis.p, q = p + a;
    const bool periodic = options.periodic;
    const Point3D origin = direction.controlPoint(0, 0);

    // The knots of the product: see the file comment.
    const std::vector<Break> of_ribbon = breakList(ribbon_basis, periodic);
    const std::vector<Break> of_scalars = breakList(scalar_basis, periodic);
    std::vector<Break> breaks;
    size_t ir = 0, is = 0;
    while (ir < of_ribbon.size() || is < of_scalars.size()) {
        size_t m_r = 0, m_a = 0;
        double t = 0.0;
        const bool has_r = ir < of_ribbon.size(), has_s = is < of_scalars.size();
        if (has_r && has_s && std::abs(of_ribbon[ir].t - of_scalars[is].t) <= kKnotTolerance) {
            t = of_ribbon[ir].t;
            m_r = of_ribbon[ir++].mult;
            m_a = of_scalars[is++].mult;
        }
        else if (has_r && (!has_s || of_ribbon[ir].t < of_scalars[is].t)) {
            t = of_ribbon[ir].t;
            m_r = of_ribbon[ir++].mult;
        }
        else {
            t = of_scalars[is].t;
            m_a = of_scalars[is++].mult;
        }
        size_t mult = 0;
        if (m_r > 0) { mult = std::max(mult, m_r + a + 1); }
        if (m_a > 0) { mult = std::max(mult, m_a + p); }
        breaks.push_back({t, std::min(mult, std::max<size_t>(q, 1))});
    }
    const Basis basis = makeBasis(q, breaks, periodic);

    // Both rows, sampled: the boundary curve and the exact second row.
    const std::vector<double> at = samplePoints(breakPoints(breaks), q + 2);
    Eigen::MatrixXd values(Eigen::Index(at.size()), 6);
    for (size_t r = 0; r < at.size(); ++r) {
        const Frame f = frameAt(direction, at[r]);
        double alpha = 1.0, beta = 0.0;
        scalarsAt(scalars, scalar_basis, at[r], alpha, beta);
        values.block<1, 3>(Eigen::Index(r), 0) = row3(f.c - origin);
        values.block<1, 3>(Eigen::Index(r), 3) = row3(exactRow(f, alpha, beta, options.cross_degree) - origin);
    }
    std::vector<Fixed> fixed;
    size_t period = 0;
    if (periodic) {
        period = basis.count() - basis.p;
    }
    else {
        // The end control points are the end values; row 0 keeps the
        // input's end points to the last bit.
        const size_t last = direction.numControlPoints()[0] - 1;
        for (int end = 0; end < 2; ++end) {
            const double s = end ? 1.0 : 0.0;
            const Frame f = frameAt(direction, s);
            double alpha = 1.0, beta = 0.0;
            scalarsAt(scalars, scalar_basis, s, alpha, beta);
            Frame exact_end = f;
            exact_end.c = direction.controlPoint(end ? last : 0, 0);
            exact_end.dv = direction.controlPoint(end ? last : 0, 1) - exact_end.c;
            Eigen::RowVectorXd value(6);
            value << row3(exact_end.c - origin), row3(exactRow(exact_end, alpha, beta, options.cross_degree) - origin);
            fixed.push_back({end ? basis.count() - 1 : 0, value});
        }
    }
    Eigen::MatrixXd coeffs;
    const double residual = fitCoefficients(basis, period, at, values, fixed, coeffs);
    if (!std::isfinite(residual)) {
        setError(error, "the constrained ribbon could not be computed (degenerate knots)");
        return false;
    }
    if (!(residual <= 1e-9 * std::max(ribbonExtent(direction), values.cwiseAbs().maxCoeff()))) {
        setError(error, "the cross derivative alpha D + beta R_s is not continuous along the side "
                        "(beta must vanish where the boundary curve is only C0)");
        return false;
    }
    result = makeRibbon(basis, direction, coeffs);
    if (!periodic) { // the end points of the boundary, to the last bit
        const size_t last = direction.numControlPoints()[0] - 1;
        result.controlPoint(0, 0) = direction.controlPoint(0, 0);
        result.controlPoint(basis.count() - 1, 0) = direction.controlPoint(last, 0);
    }
    return true;
}

// ---- The approximate (NG1) form --------------------------------------------

/// Derivative of a clamped B-spline function at an end of [0, 1], from its
/// coefficients (0 for a constant, or a single coefficient).
double endDerivative(const Basis& basis, const std::vector<double>& c, bool at_end) {
    const size_t n = basis.count(), p = basis.p;
    if (p == 0 || n < 2 || c.size() != n) { return 0.0; }
    if (!at_end) { return double(p) * (c[1] - c[0]) / (basis.K[p + 1] - basis.K[1]); }
    return double(p) * (c[n - 1] - c[n - 2]) / (basis.K[n + p - 1] - basis.K[n - 1]);
}

/// The second control point of a clamped B-spline curve from its end point
/// and end derivative (the first two control points of an end give value
/// and derivative there): the offset from the end control point.
double endStep(const Basis& basis, bool at_end) {
    const size_t n = basis.count(), p = basis.p;
    return at_end ? -(basis.K[n + p - 1] - basis.K[n - 1]) / double(p) : (basis.K[p + 1] - basis.K[1]) / double(p);
}

/// Angle between two vectors in degrees; negative if one of them vanishes.
double angleBetween(const Vector3D& a, const Vector3D& b) {
    const double na = a.norm(), nb = b.norm();
    if (!(na > 0.0) || !(nb > 0.0)) { return -1.0; }
    const double c = std::min(std::max((a * b) / (na * nb), -1.0), 1.0);
    // Near 0 the arc cosine loses half the digits: use the sine there.
    const double s = (a ^ b).norm() / (na * nb);
    return (c > 0.5 ? std::asin(std::min(s, 1.0)) : std::acos(c)) * 180.0 / kPi;
}

bool buildApproximate(const Ribbon& direction, const RibbonScalars& scalars,
                      const ConstrainedRibbonOptions& options, Ribbon& result,
                      ConstrainedRibbonReport& report, std::string* error) {
    const Basis scalar_basis(scalars.degree, scalars.knots);
    const bool periodic = options.periodic;
    const double d = double(options.cross_degree);
    const std::vector<Break> of_scalars = breakList(scalar_basis, periodic);
    const size_t q = direction.basisU().degree() + scalars.degree; // degree of the exact row
    const double scale = ribbonExtent(direction);
    const Point3D origin = direction.controlPoint(0, 0);

    Basis basis(direction.basisU());
    std::vector<Break> breaks = breakList(basis, periodic);
    const size_t last_input = direction.numControlPoints()[0] - 1;
    const Point3D ends0[2] = {direction.controlPoint(0, 0), direction.controlPoint(last_input, 0)};
    const Vector3D ends_dv[2] = {direction.controlPoint(0, 1) - ends0[0],
                                 direction.controlPoint(last_input, 1) - ends0[1]};

    /// What one fit gave.
    struct Attempt {
        Ribbon ribbon;
        double max_angle = 0.0, mean_angle = 0.0, row_error = 0.0;
    };

    for (size_t round = 0;; ++round) {
        const size_t period = periodic ? basis.count() - basis.p : 0;
        const DoubleVector points = breakPoints(breaks, of_scalars);
        const std::vector<double> at = samplePoints(points, q + 2);
        Eigen::MatrixXd values(Eigen::Index(at.size()), 6);
        for (size_t r = 0; r < at.size(); ++r) {
            const Frame f = frameAt(direction, at[r]);
            double alpha = 1.0, beta = 0.0;
            scalarsAt(scalars, scalar_basis, at[r], alpha, beta);
            values.block<1, 3>(Eigen::Index(r), 0) = row3(f.c - origin);
            values.block<1, 3>(Eigen::Index(r), 3) = row3(exactRow(f, alpha, beta, options.cross_degree) - origin);
        }
        // Hermite ends need room for two fixed control points at each end.
        const bool can_keep_derivatives =
            options.ng1_keep_end_derivatives && !periodic && basis.p >= 1 && basis.count() >= 4;

        // The fit in the current basis, with or without the end derivatives
        // of the exact row; false (with the error set) if it fails.
        const auto fit = [&](bool keep_derivatives, Attempt& out) {
            std::vector<Fixed> fixed;
            if (!periodic) {
                for (int end = 0; end < 2; ++end) {
                    double alpha = 1.0, beta = 0.0;
                    scalarsAt(scalars, scalar_basis, end ? 1.0 : 0.0, alpha, beta);
                    Frame f = frameAt(direction, end ? 1.0 : 0.0);
                    f.c = ends0[end];
                    f.dv = ends_dv[end];
                    Eigen::RowVectorXd value(6);
                    value << row3(f.c - origin), row3(exactRow(f, alpha, beta, options.cross_degree) - origin);
                    fixed.push_back({end ? basis.count() - 1 : 0, value});
                    // On request the derivative of the exact second row at
                    // the end as well (Hermite ends): the control point next
                    // to the end one. For the boundary row this is the
                    // control point it has anyway.
                    //   E' = C' + alpha' (Q1 - Q0) + alpha (Q1 - Q0)' + (beta' C' + beta C'') / d
                    if (keep_derivatives) {
                        Geometry::VectorMatrix der;
                        direction.eval(end ? 1.0 : 0.0, 0.0, 2, der);
                        const Vector3D c1 = der[1][0], c2 = der[2][0], dv1 = der[1][1];
                        const double alpha1 =
                            scalars.empty() ? 0.0 : endDerivative(scalar_basis, scalars.alpha, end != 0);
                        const double beta1 =
                            scalars.empty() ? 0.0 : endDerivative(scalar_basis, scalars.beta, end != 0);
                        const Vector3D row1 = c1 + f.dv * alpha1 + dv1 * alpha + (c1 * beta1 + c2 * beta) / d;
                        const double step = endStep(basis, end != 0);
                        Eigen::RowVectorXd next(6);
                        next << value.head<3>() + step * row3(c1), value.tail<3>() + step * row3(row1);
                        fixed.push_back({end ? basis.count() - 2 : 1, next});
                    }
                }
            }
            Eigen::MatrixXd coeffs;
            const double residual = fitCoefficients(basis, period, at, values, fixed, coeffs);
            if (!std::isfinite(residual)) {
                setError(error, "the approximate ribbon could not be fitted");
                return false;
            }
            // Row 0 is the boundary curve itself: the input's control points
            // before any refinement, and an exact refinement of them after.
            if (round == 0) {
                for (size_t i = 0; i < basis.count(); ++i) {
                    coeffs.block<1, 3>(Eigen::Index(i), 0) = row3(direction.controlPoint(i, 0) - origin);
                }
            }
            else {
                double boundary_residual = 0.0;
                for (size_t r = 0; r < at.size(); ++r) {
                    size_t first = 0;
                    std::vector<double> N;
                    basis.values(at[r], first, N);
                    Eigen::RowVector3d value = Eigen::RowVector3d::Zero();
                    for (size_t k = 0; k <= basis.p; ++k) {
                        value += N[k] * coeffs.block<1, 3>(Eigen::Index(first + k), 0);
                    }
                    boundary_residual = std::max(
                        boundary_residual, (value - values.block<1, 3>(Eigen::Index(r), 0)).cwiseAbs().maxCoeff());
                }
                if (!(boundary_residual <= 1e-9 * scale)) {
                    setError(error, "the boundary curve could not be refined");
                    return false;
                }
            }
            Ribbon candidate = makeRibbon(basis, direction, coeffs);
            if (round == 0) { // the input's boundary row, to the last bit
                for (size_t i = 0; i < basis.count(); ++i) { candidate.controlPoint(i, 0) = direction.controlPoint(i, 0); }
            }
            else if (!periodic) {
                candidate.controlPoint(0, 0) = ends0[0];
                candidate.controlPoint(basis.count() - 1, 0) = ends0[1];
            }

            // The deviation of the tangent plane, measured between the knots
            // of everything involved and at the ends. The error of a fit of
            // degree p to a product of degree q oscillates within a span:
            // 8 (q + 1) points per span resolve it.
            std::vector<double> probes = samplePoints(points, 8 * (q + 1));
            probes.push_back(0.0);
            probes.push_back(1.0);
            double sum_angle = 0.0;
            size_t measured = 0;
            out = Attempt();
            for (double s : probes) {
                const Frame f = frameAt(direction, s);
                double alpha = 1.0, beta = 0.0;
                scalarsAt(scalars, scalar_basis, s, alpha, beta);
                const Vector3D exact = f.dv * (alpha * d) + f.rs * beta;
                const Frame g = frameAt(candidate, s);
                out.row_error = std::max(out.row_error, (g.dv * d - exact).norm() / d);
                const double angle = angleBetween(f.rs ^ exact, g.rs ^ (g.dv * d));
                if (angle < 0.0) { continue; }
                out.max_angle = std::max(out.max_angle, angle);
                sum_angle += angle;
                ++measured;
            }
            out.mean_angle = measured > 0 ? sum_angle / double(measured) : 0.0;
            out.ribbon = candidate;
            return true;
        };

        Attempt attempt;
        if (!fit(can_keep_derivatives, attempt)) { return false; }
        bool kept = can_keep_derivatives;
        // (Each refinement doubles the columns, and the fit is a dense system in them: beyond
        // some thousands of columns it would not fit into memory, whatever the count asked for.)
        constexpr size_t kMaxRefinedColumns = 4096;
        const bool last = round >= options.ng1_max_refinements || 2 * basis.count() > kMaxRefinedColumns;
        // Hermite ends take freedom from the fit. Where the knots can no
        // longer be refined and the tolerance is still missed, the tangent
        // plane comes first: the fit without them is taken if it deviates
        // less.
        if (kept && last && !(attempt.max_angle <= options.ng1_tolerance)) {
            Attempt plain;
            if (fit(false, plain) && plain.max_angle < attempt.max_angle) {
                attempt = plain;
                kept = false;
            }
        }
        report.max_angle = attempt.max_angle;
        report.mean_angle = attempt.mean_angle;
        report.row_error = attempt.row_error;
        report.refinements = round;
        report.within_tolerance = attempt.max_angle <= options.ng1_tolerance;
        report.end_derivatives_kept = kept;
        result = attempt.ribbon;
        if (report.within_tolerance || last) { break; }

        // Every span halved.
        const DoubleVector current = breakPoints(breaks);
        std::vector<Break> refined;
        size_t next = 0;
        for (size_t i = 0; i + 1 < current.size(); ++i) {
            while (next < breaks.size() && breaks[next].t <= current[i] + kKnotTolerance) {
                refined.push_back(breaks[next++]);
            }
            refined.push_back({0.5 * (current[i] + current[i + 1]), 1});
        }
        while (next < breaks.size()) { refined.push_back(breaks[next++]); }
        breaks = refined;
        basis = makeBasis(basis.p, breaks, periodic);
    }
    return true;
}

/// The weights of a local edit at s: which independent coefficients move,
/// and by how much per unit change of the value (Piegl and Tiller, 11.2,
/// with the proportion taken from the Greville abscissae).
bool editWeights(const RibbonScalars& scalars, double s, size_t pinned_ends, std::vector<double>& weights,
                 std::string* error) {
    const Basis basis(scalars.degree, scalars.knots);
    const size_t n = basis.count();
    const size_t period = scalars.periodic ? n - basis.p : 0;
    const auto own = [&](size_t i) { return period > 0 ? i % period : i; };
    const size_t distinct = period > 0 ? period : n;

    // The two coefficients whose Greville abscissae surround s.
    size_t k = 0;
    while (k + 2 < n && basis.greville(k + 1) <= s) { ++k; }
    double share[2] = {1.0, 0.0};
    if (n >= 2) {
        const double g0 = basis.greville(k), g1 = basis.greville(k + 1);
        const double gamma = g1 > g0 ? std::min(std::max((s - g0) / (g1 - g0), 0.0), 1.0) : 0.0;
        share[0] = gamma > 1.0 - 1e-9 ? 0.0 : 1.0 - gamma;
        share[1] = gamma < 1e-9 ? 0.0 : gamma;
    }
    std::vector<double> W(distinct, 0.0);
    for (int e = 0; e < 2; ++e) {
        const size_t i = k + size_t(e);
        if (i >= n || share[e] == 0.0) { continue; }
        if (!scalars.periodic && (i < pinned_ends || i + pinned_ends >= n)) { continue; }
        W[own(i)] += share[e];
    }
    // The value moves by sum_j W_j N_j(s) per unit of the common factor.
    std::vector<double> N;
    size_t first = 0;
    basis.values(s, first, N);
    double moved = 0.0;
    for (size_t r = 0; r <= basis.p; ++r) { moved += W[own(first + r)] * N[r]; }
    // (Below 1 / 100 the coefficient would move a hundred times as far as
    // the value: an edit that close to a pinned end is refused.)
    if (!(moved > 1e-2)) {
        setError(error, "no free coefficient of the scalar functions controls this parameter "
                        "(the ends are pinned): add a knot or raise the degree");
        return false;
    }
    weights.assign(n, 0.0);
    for (size_t i = 0; i < n; ++i) { weights[i] = W[own(i)] / moved; }
    return true;
}

} // namespace

// ---- RibbonScalars ---------------------------------------------------------

bool RibbonScalars::isIdentity() const {
    for (double a : alpha) {
        if (a != 1.0) { return false; }
    }
    for (double b : beta) {
        if (b != 0.0) { return false; }
    }
    return true;
}

bool RibbonScalars::isConstantScale(double* factor) const {
    const double value = alpha.empty() ? 1.0 : alpha.front();
    for (double a : alpha) {
        if (a != value) { return false; }
    }
    for (double b : beta) {
        if (b != 0.0) { return false; }
    }
    if (factor) { *factor = value; }
    return true;
}

double RibbonScalars::alphaAt(double s) const {
    if (empty()) { return 1.0; }
    return Basis(degree, knots).eval(alpha, wrapParameter(s, periodic));
}

double RibbonScalars::betaAt(double s) const {
    if (empty()) { return 0.0; }
    return Basis(degree, knots).eval(beta, wrapParameter(s, periodic));
}

std::vector<double> RibbonScalars::greville() const {
    std::vector<double> points;
    if (empty()) { return points; }
    const Basis basis(degree, knots);
    for (size_t i = 0; i < basis.count(); ++i) { points.push_back(basis.greville(i)); }
    return points;
}

std::string RibbonScalars::check() const {
    // (Empty means no alpha: with a beta or knots left behind it is not the identity, nor anything.)
    if (empty()) { return beta.empty() && knots.empty() ? "" : "the scalar functions have inconsistent sizes"; }
    const size_t n = alpha.size(), a = degree;
    if (beta.size() != n || knots.size() != n + a + 1 || n < a + 1) {
        return "the scalar functions have inconsistent sizes";
    }
    if (a == 0 && n > 1) { return "scalar functions of degree 0 must be constants"; }
    for (size_t i = 0; i + 1 < knots.size(); ++i) {
        if (!(knots[i] <= knots[i + 1])) { return "the knots of the scalar functions decrease"; }
    }
    for (size_t i = 0; i < n; ++i) {
        if (!std::isfinite(alpha[i]) || !std::isfinite(beta[i])) { return "the scalar functions are not finite"; }
    }
    if (std::abs(knots[a]) > 1e-12 || std::abs(knots[n] - 1.0) > 1e-12) {
        return "the scalar functions must be defined over [0, 1]";
    }
    if (periodic) {
        const size_t m = n - a;
        if (m == 0) { return "periodic scalar functions need at least degree + 1 coefficients"; }
        if (a > 0 && !(knots[a - 1] < knots[a])) { return "the periodic scalar functions are not in wrapped form"; }
        for (size_t i = 0; i + m < knots.size(); ++i) {
            if (std::abs(knots[i + m] - knots[i] - 1.0) > 1e-9) {
                return "the knots of the periodic scalar functions do not repeat";
            }
        }
        for (size_t i = 0; i + m < n; ++i) {
            if (alpha[i + m] != alpha[i] || beta[i + m] != beta[i]) {
                return "the coefficients of the periodic scalar functions do not repeat";
            }
        }
    }
    else {
        for (size_t i = 0; i <= a; ++i) {
            if (knots[i] != knots[a] || knots[n + i] != knots[n]) {
                return "the knots of the scalar functions must be clamped";
            }
        }
        if (!(knots[a] < knots[a + 1]) || !(knots[n - 1] < knots[n])) {
            return "the knots of the scalar functions must be clamped";
        }
    }
    // No knot inside (for periodic functions: none at all) may be fuller
    // than the degree: the functions would be discontinuous.
    size_t run = 1;
    for (size_t i = (periodic ? a : a + 1) + 1; i < n; ++i) {
        run = knots[i] == knots[i - 1] ? run + 1 : 1;
        if (run > a) { return "a knot of the scalar functions is too full"; }
    }
    return "";
}

RibbonScalars RibbonScalars::identity(const Ribbon& direction, size_t degree, bool periodic) {
    return constantScalars(direction, 1.0, 0.0, degree, periodic);
}

RibbonScalars RibbonScalars::constant(const Ribbon& direction, double a, double b, size_t degree,
                                      bool periodic) {
    return constantScalars(direction, a, b, degree, periodic);
}

// ---- More freedom for the scalars ------------------------------------------

bool elevateScalarDegree(RibbonScalars& scalars, size_t times) {
    if (scalars.empty() || !scalars.check().empty()) { return false; }
    if (times == 0) { return true; }
    std::vector<Break> breaks = breakList(Basis(scalars.degree, scalars.knots), scalars.periodic);
    // (A function of degree 0 is one constant: the knot at the seam of a periodic one is no
    // break of it, and stays a simple knot.)
    for (Break& k : breaks) { k.mult = scalars.degree == 0 ? 1 : k.mult + times; }
    return rebase(scalars, scalars.degree + times, breaks);
}

bool insertScalarKnot(RibbonScalars& scalars, double s) {
    if (scalars.empty() || !scalars.check().empty() || !(s > 0.0 && s < 1.0) || scalars.degree == 0) {
        return false;
    }
    std::vector<Break> breaks = breakList(Basis(scalars.degree, scalars.knots), scalars.periodic);
    size_t at = 0;
    while (at < breaks.size() && breaks[at].t < s - kKnotTolerance) { ++at; }
    if (at < breaks.size() && std::abs(breaks[at].t - s) <= kKnotTolerance) {
        if (breaks[at].mult >= scalars.degree) { return false; }
        ++breaks[at].mult;
    }
    else {
        breaks.insert(breaks.begin() + long(at), {s, 1});
    }
    return rebase(scalars, scalars.degree, breaks);
}

bool refineScalars(RibbonScalars& scalars) {
    if (scalars.empty() || !scalars.check().empty() || scalars.degree == 0) { return false; }
    std::vector<Break> breaks = breakList(Basis(scalars.degree, scalars.knots), scalars.periodic);
    const DoubleVector points = breakPoints(breaks);
    for (size_t i = 0; i + 1 < points.size(); ++i) {
        breaks.push_back({0.5 * (points[i] + points[i + 1]), 1});
    }
    std::sort(breaks.begin(), breaks.end(), [](const Break& x, const Break& y) { return x.t < y.t; });
    return rebase(scalars, scalars.degree, breaks);
}

bool joinScalars(const std::vector<RibbonScalars>& pieces, RibbonScalars& merged) {
    if (pieces.empty()) { return false; }
    const size_t a = pieces.front().degree, n = pieces.size();
    for (const RibbonScalars& piece : pieces) {
        if (piece.empty() || piece.periodic || piece.degree != a || !piece.check().empty()) { return false; }
    }
    if (a == 0 && n > 1) { return false; } // piecewise constants are not continuous
    RibbonScalars out;
    out.degree = a;
    out.knots.assign(a + 1, 0.0);
    for (size_t k = 0; k < n; ++k) {
        const RibbonScalars& piece = pieces[k];
        // The interior knots of the piece, in its part of the merged side.
        for (size_t i = a + 1; i < piece.size(); ++i) {
            out.knots.push_back((double(k) + piece.knots[i]) / double(n));
        }
        // The joint is C0: a knot of full multiplicity.
        if (k + 1 < n) { out.knots.insert(out.knots.end(), a, double(k + 1) / double(n)); }
        for (size_t i = k == 0 ? 0 : 1; i < piece.size(); ++i) {
            out.alpha.push_back(piece.alpha[i]);
            out.beta.push_back(piece.beta[i] / double(n));
        }
    }
    out.knots.insert(out.knots.end(), a + 1, 1.0);
    if (!out.check().empty()) { return false; }
    merged = out;
    return true;
}

bool splitScalars(const RibbonScalars& merged, size_t count, std::vector<RibbonScalars>& pieces) {
    if (count == 0 || merged.empty() || merged.periodic || !merged.check().empty()) { return false; }
    const size_t a = merged.degree, n = count;
    if (a == 0 && n > 1) { return false; }
    // A knot of full multiplicity at every joint: the coefficient there is
    // the value, and the functions fall apart into the pieces.
    RibbonScalars whole = merged;
    for (size_t k = 1; k < n; ++k) {
        const double joint = double(k) / double(n);
        size_t mult = 0;
        for (double t : whole.knots) { mult += std::abs(t - joint) <= kKnotTolerance ? 1 : 0; }
        for (; mult < a; ++mult) {
            if (!insertScalarKnot(whole, joint)) { return false; }
        }
    }
    std::vector<RibbonScalars> out(n);
    size_t knot = a + 1; // the next interior knot of the whole
    size_t first = 0;    // the first coefficient of the piece
    for (size_t k = 0; k < n; ++k) {
        RibbonScalars& piece = out[k];
        piece.degree = a;
        piece.knots.assign(a + 1, 0.0);
        const double end = double(k + 1) / double(n);
        while (knot < whole.size() && whole.knots[knot] < end - kKnotTolerance) {
            piece.knots.push_back(std::min(std::max(whole.knots[knot] * double(n) - double(k), 0.0), 1.0));
            ++knot;
        }
        piece.knots.insert(piece.knots.end(), a + 1, 1.0);
        // Past the joint: its knots are the ones within the tolerance,
        // as they were counted above.
        while (knot < whole.size() && whole.knots[knot] <= end + kKnotTolerance) { ++knot; }
        const size_t size = piece.knots.size() - a - 1;
        if (first + size > whole.size()) { return false; }
        for (size_t i = 0; i < size; ++i) {
            piece.alpha.push_back(whole.alpha[first + i]);
            piece.beta.push_back(whole.beta[first + i] * double(n));
        }
        first += size - 1; // the joint coefficient is shared
        if (!piece.check().empty()) { return false; }
    }
    if (first + 1 != whole.size()) { return false; }
    pieces = out;
    return true;
}

std::vector<double> sharpKnots(const Ribbon& direction, bool periodic) {
    std::vector<double> sharp;
    const size_t p = direction.basisU().degree();
    for (const Break& k : breakList(Basis(direction.basisU()), periodic)) {
        if (k.mult >= p) { sharp.push_back(k.t); }
    }
    return sharp;
}

bool fitScalars(RibbonScalars& scalars, const std::vector<ScalarValue>& samples, bool fit_alpha,
                bool fit_beta, double smoothing, double* max_error, const std::vector<double>& beta_zeros,
                size_t pinned_ends) {
    if (scalars.empty() || !scalars.check().empty() || samples.size() < 2 || !(smoothing >= 0.0)) {
        return false;
    }
    const Basis basis(scalars.degree, scalars.knots);
    const size_t n = basis.count();
    const size_t period = scalars.periodic ? n - basis.p : 0;
    const auto own = [&](size_t i) { return period > 0 ? i % period : i; };
    const size_t distinct = period > 0 ? period : n;
    // Coefficients of beta that are its values at the given parameters.
    std::vector<bool> beta_pinned(distinct, false);
    for (double t : beta_zeros) {
        std::vector<double> at_t;
        size_t first_t = 0;
        basis.values(wrapParameter(t, scalars.periodic), first_t, at_t);
        bool found = false;
        for (size_t k = 0; k <= basis.p; ++k) {
            if (at_t[k] >= 1.0 - 1e-12) {
                beta_pinned[own(first_t + k)] = true;
                found = true;
            }
        }
        if (!found) { return false; }
    }
    // Second differences of the coefficients (cyclic on a closed side).
    const size_t penalties = period > 0 ? (distinct >= 3 ? distinct : 0) : (distinct >= 3 ? distinct - 2 : 0);
    const Eigen::Index rows = Eigen::Index(samples.size());
    Eigen::MatrixXd a = Eigen::MatrixXd::Zero(rows + Eigen::Index(penalties), Eigen::Index(distinct));
    Eigen::MatrixXd rhs = Eigen::MatrixXd::Zero(rows + Eigen::Index(penalties), 2);
    const double data_weight = 1.0 / std::sqrt(double(samples.size()));
    std::vector<double> N;
    size_t first = 0;
    for (Eigen::Index r = 0; r < rows; ++r) {
        const ScalarValue& v = samples[size_t(r)];
        if (!std::isfinite(v.s) || !std::isfinite(v.alpha) || !std::isfinite(v.beta)) { return false; }
        basis.values(wrapParameter(v.s, scalars.periodic), first, N);
        for (size_t k = 0; k <= basis.p; ++k) { a(r, Eigen::Index(own(first + k))) += data_weight * N[k]; }
        rhs(r, 0) = data_weight * v.alpha;
        rhs(r, 1) = data_weight * v.beta;
    }
    const double penalty_weight = std::sqrt(smoothing);
    for (size_t k = 0; k < penalties; ++k) {
        const Eigen::Index r = rows + Eigen::Index(k);
        const size_t i0 = k, i1 = (k + 1) % distinct, i2 = (k + 2) % distinct;
        a(r, Eigen::Index(i0)) += penalty_weight;
        a(r, Eigen::Index(i1)) -= 2.0 * penalty_weight;
        a(r, Eigen::Index(i2)) += penalty_weight;
    }
    // Coefficients that keep a value: those at the ends of an open side, on
    // request (their current values), and those of beta at its zeros.
    std::vector<bool> end_pinned(distinct, false);
    bool any_end = false;
    if (!scalars.periodic) {
        for (size_t j = 0; j < n; ++j) {
            if (j < pinned_ends || j + pinned_ends >= n) { end_pinned[j] = any_end = true; }
        }
    }
    Eigen::MatrixXd solution = Eigen::MatrixXd::Zero(Eigen::Index(distinct), 2);
    // One function: the least-squares coefficients with some of them given.
    const auto solve = [&](Eigen::Index function, const std::vector<bool>& given, const Eigen::VectorXd& values) {
        std::vector<Eigen::Index> kept;
        Eigen::VectorXd right = rhs.col(function);
        for (size_t j = 0; j < distinct; ++j) {
            if (given[j]) {
                right -= a.col(Eigen::Index(j)) * values(Eigen::Index(j));
                solution(Eigen::Index(j), function) = values(Eigen::Index(j));
            }
            else {
                kept.push_back(Eigen::Index(j));
            }
        }
        if (kept.empty()) { return true; }
        Eigen::MatrixXd reduced(a.rows(), Eigen::Index(kept.size()));
        for (size_t c = 0; c < kept.size(); ++c) { reduced.col(Eigen::Index(c)) = a.col(kept[c]); }
        Eigen::ColPivHouseholderQR<Eigen::MatrixXd> reduced_qr(reduced);
        if (size_t(reduced_qr.rank()) < kept.size()) { return false; }
        const Eigen::VectorXd part = reduced_qr.solve(right);
        if (!part.allFinite()) { return false; }
        for (size_t c = 0; c < kept.size(); ++c) { solution(kept[c], function) = part(Eigen::Index(c)); }
        return true;
    };
    if (!any_end) {
        // Nothing pinned at the ends: both functions from one factorization
        // (beta again below if it has zeros).
        Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(a);
        if (size_t(qr.rank()) < distinct) { return false; }
        solution = qr.solve(rhs);
        if (!solution.allFinite()) { return false; }
    }
    else if (fit_alpha) {
        Eigen::VectorXd values = Eigen::VectorXd::Zero(Eigen::Index(distinct));
        for (size_t j = 0; j < distinct; ++j) { values(Eigen::Index(j)) = scalars.alpha[j]; }
        if (!solve(0, end_pinned, values)) { return false; }
    }
    if (fit_beta && (any_end || !beta_zeros.empty())) {
        std::vector<bool> given = end_pinned;
        Eigen::VectorXd values = Eigen::VectorXd::Zero(Eigen::Index(distinct));
        for (size_t j = 0; j < distinct; ++j) {
            if (end_pinned[j]) { values(Eigen::Index(j)) = scalars.beta[j]; }
            if (beta_pinned[j]) { // a zero of beta, also at a pinned end
                given[j] = true;
                values(Eigen::Index(j)) = 0.0;
            }
        }
        solution.col(1).setZero();
        if (!solve(1, given, values)) { return false; }
    }
    RibbonScalars fitted = scalars;
    for (size_t i = 0; i < n; ++i) {
        if (fit_alpha) { fitted.alpha[i] = solution(Eigen::Index(own(i)), 0); }
        if (fit_beta) { fitted.beta[i] = solution(Eigen::Index(own(i)), 1); }
    }
    if (max_error) {
        *max_error = 0.0;
        for (const ScalarValue& v : samples) {
            if (fit_alpha) { *max_error = std::max(*max_error, std::abs(fitted.alphaAt(v.s) - v.alpha)); }
            if (fit_beta) { *max_error = std::max(*max_error, std::abs(fitted.betaAt(v.s) - v.beta)); }
        }
    }
    scalars = fitted;
    return true;
}

// ---- Control vectors -------------------------------------------------------

bool directionFrame(const Ribbon& direction, size_t cross_degree, double s, Vector3D& d, Vector3D& rs,
                    Point3D* point) {
    const auto ncp = direction.numControlPoints();
    if (ncp[1] != 2 || direction.basisV().degree() != 1) { return false; }
    const Frame f = frameAt(direction, s);
    d = f.dv * double(cross_degree);
    rs = f.rs;
    if (point) { *point = f.c; }
    return true;
}

Vector3D controlVector(const Ribbon& direction, const RibbonScalars& scalars, size_t cross_degree, double s) {
    Vector3D d, rs;
    if (!directionFrame(direction, cross_degree, s, d, rs)) { return Vector3D(0.0, 0.0, 0.0); }
    return d * scalars.alphaAt(s) + rs * scalars.betaAt(s);
}

bool decomposeControlVector(const Ribbon& direction, size_t cross_degree, double s, const Vector3D& vector,
                            double& alpha, double& beta, double* off_plane) {
    Vector3D d, rs;
    if (!directionFrame(direction, cross_degree, s, d, rs)) { return false; }
    // Least squares in the basis (D, R_s): the normal equations.
    const double dd = d * d, dr = d * rs, rr = rs * rs;
    const double det = dd * rr - dr * dr;
    if (!(det > 1e-12 * dd * rr) || !(dd > 0.0) || !(rr > 0.0)) { return false; }
    alpha = (rr * (d * vector) - dr * (rs * vector)) / det;
    beta = (dd * (rs * vector) - dr * (d * vector)) / det;
    if (off_plane) { *off_plane = (vector - d * alpha - rs * beta).norm(); }
    return true;
}

bool setScalarValues(RibbonScalars& scalars, const ScalarValue& value, size_t pinned_ends, std::string* error) {
    const std::string problem = scalars.empty() ? "no scalar functions to edit" : scalars.check();
    if (!problem.empty()) {
        setError(error, problem);
        return false;
    }
    if (!std::isfinite(value.s) || !std::isfinite(value.alpha) || !std::isfinite(value.beta) ||
        (!scalars.periodic && !(value.s >= 0.0 && value.s <= 1.0))) {
        setError(error, "the parameter of a control vector must be in [0, 1]");
        return false;
    }
    const double s = wrapParameter(value.s, scalars.periodic);
    std::vector<double> weights;
    if (!editWeights(scalars, s, pinned_ends, weights, error)) { return false; }
    const double da = value.alpha - scalars.alphaAt(s), db = value.beta - scalars.betaAt(s);
    for (size_t i = 0; i < scalars.size(); ++i) {
        scalars.alpha[i] += weights[i] * da;
        scalars.beta[i] += weights[i] * db;
    }
    return true;
}

bool interpolateScalarValues(RibbonScalars& scalars, const std::vector<ScalarValue>& values, size_t pinned_ends,
                             std::string* error) {
    const std::string problem = scalars.empty() ? "no scalar functions to edit" : scalars.check();
    if (!problem.empty()) {
        setError(error, problem);
        return false;
    }
    if (values.empty()) { return true; }
    const Basis basis(scalars.degree, scalars.knots);
    const size_t n = basis.count();
    const size_t period = scalars.periodic ? n - basis.p : 0;
    const auto own = [&](size_t i) { return period > 0 ? i % period : i; };
    const size_t distinct = period > 0 ? period : n;
    std::vector<long> column(distinct, -1);
    size_t unknowns = 0;
    for (size_t j = 0; j < distinct; ++j) {
        const bool pinned = !scalars.periodic && (j < pinned_ends || j + pinned_ends >= n);
        if (!pinned) { column[j] = long(unknowns++); }
    }
    Eigen::MatrixXd a = Eigen::MatrixXd::Zero(Eigen::Index(values.size()), Eigen::Index(unknowns));
    Eigen::MatrixXd rhs(Eigen::Index(values.size()), 2);
    for (size_t r = 0; r < values.size(); ++r) {
        const ScalarValue& v = values[r];
        if (!std::isfinite(v.s) || !std::isfinite(v.alpha) || !std::isfinite(v.beta) ||
            (!scalars.periodic && !(v.s >= 0.0 && v.s <= 1.0))) {
            setError(error, "the parameter of a control vector must be in [0, 1]");
            return false;
        }
        const double s = wrapParameter(v.s, scalars.periodic);
        std::vector<double> N;
        size_t first = 0;
        basis.values(s, first, N);
        for (size_t k = 0; k <= basis.p; ++k) {
            const long c = column[own(first + k)];
            if (c >= 0) { a(Eigen::Index(r), c) += N[k]; }
        }
        rhs(Eigen::Index(r), 0) = v.alpha - basis.eval(scalars.alpha, s);
        rhs(Eigen::Index(r), 1) = v.beta - basis.eval(scalars.beta, s);
    }
    // The smallest change of the coefficients that meets every value.
    Eigen::MatrixXd delta = Eigen::MatrixXd::Zero(Eigen::Index(unknowns), 2);
    if (unknowns > 0) {
        Eigen::CompleteOrthogonalDecomposition<Eigen::MatrixXd> cod(a);
        delta = cod.solve(rhs);
    }
    const double scale = std::max(1.0, rhs.cwiseAbs().maxCoeff());
    if (!delta.allFinite() || !((a * delta - rhs).cwiseAbs().maxCoeff() <= 1e-9 * scale)) {
        setError(error, "the scalar functions cannot take all the given values: add knots or raise the degree");
        return false;
    }
    for (size_t i = 0; i < n; ++i) {
        const long c = column[own(i)];
        if (c < 0) { continue; }
        scalars.alpha[i] += delta(c, 0);
        scalars.beta[i] += delta(c, 1);
    }
    return true;
}

bool setControlVector(const Ribbon& direction, RibbonScalars& scalars, size_t cross_degree,
                      const ControlVector& cv, size_t pinned_ends, std::string* error) {
    return setControlVectors(direction, scalars, cross_degree, {cv}, pinned_ends, error);
}

bool setControlVectors(const Ribbon& direction, RibbonScalars& scalars, size_t cross_degree,
                       const std::vector<ControlVector>& cvs, size_t pinned_ends, std::string* error) {
    RibbonScalars edited = scalars.empty() ? RibbonScalars::identity(direction) : scalars;
    std::vector<ScalarValue> values;
    for (const ControlVector& cv : cvs) {
        ScalarValue value;
        value.s = cv.s;
        if (!decomposeControlVector(direction, cross_degree, wrapParameter(cv.s, edited.periodic), cv.vector,
                                    value.alpha, value.beta)) {
            setError(error, "the tangent plane is not defined at the control vector "
                            "(D and R_s are parallel, or the ribbon does not have two rows)");
            return false;
        }
        values.push_back(value);
    }
    // One vector: the local edit of the paper; several: all at once.
    const bool ok = values.size() == 1 ? setScalarValues(edited, values.front(), pinned_ends, error)
                                       : interpolateScalarValues(edited, values, pinned_ends, error);
    if (ok) { scalars = edited; }
    return ok;
}

// ---- The constrained ribbon ------------------------------------------------

bool buildConstrainedRibbon(const Ribbon& direction, const RibbonScalars& scalars,
                            const ConstrainedRibbonOptions& options, Ribbon& result,
                            ConstrainedRibbonReport* report, std::string* error) {
    ConstrainedRibbonReport local;
    if (scalars.empty() && !scalars.check().empty()) {
        setError(error, scalars.check());
        return false;
    }
    if (scalars.isIdentity()) {
        result = direction;
        if (report) { *report = local; }
        return true;
    }
    std::string problem = checkDirection(direction, options.periodic);
    if (problem.empty()) { problem = scalars.check(); }
    if (problem.empty() && scalars.periodic != options.periodic) {
        problem = options.periodic ? "a closed ribbon needs periodic scalar functions"
                                   : "periodic scalar functions need a closed ribbon";
    }
    if (problem.empty() && options.cross_degree == 0) { problem = "the cross-degree must be positive"; }
    if (!problem.empty()) {
        setError(error, problem);
        return false;
    }
    Ribbon built;
    double factor = 1.0;
    if (scalars.isConstantScale(&factor)) {
        // alpha D with one number alpha: the second control row scaled about
        // the first, column by column. The representation of the ribbon is
        // kept (of a closed ribbon, the wrapped columns stay copies of each
        // other), and the result is exact in either form.
        built = direction;
        const auto columns = built.numControlPoints()[0];
        for (size_t c = 0; c < columns; ++c) {
            const Point3D p0 = direction.controlPoint(c, 0);
            built.controlPoint(c, 1) = p0 + (direction.controlPoint(c, 1) - p0) * factor;
        }
    }
    else if (options.form == ConstrainedRibbonOptions::Form::ExactG1) {
        if (!buildExact(direction, scalars, options, built, error)) { return false; }
    }
    else {
        local.exact = false;
        if (!buildApproximate(direction, scalars, options, built, local, error)) { return false; }
    }
    result = built;
    if (report) { *report = local; }
    return true;
}

} // namespace libcdgbs
