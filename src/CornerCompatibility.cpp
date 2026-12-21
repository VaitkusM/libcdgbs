#include "libcdgbs/CornerCompatibility.hpp"

#include <algorithm>
#include <cmath>

namespace libcdgbs {

namespace {

using Geometry::Point3D;
using Ribbon = Geometry::BSSurface;

// The derivative of a clamped B-spline at its ends is degree / (first or
// last knot span) times the difference of its two control points there.
double startFactor(const Ribbon& r) {
    const size_t p = r.basisU().degree();
    const auto& U = r.basisU().knots();
    return double(p) / (U[p + 1] - U[p]);
}
double endFactor(const Ribbon& r) {
    const size_t p = r.basisU().degree(), K = r.numControlPoints()[0];
    const auto& U = r.basisU().knots();
    return double(p) / (U[K] - U[K - 1]);
}

bool usable(const Ribbon& r) {
    const size_t p = r.basisU().degree(), K = r.numControlPoints()[0];
    const auto& U = r.basisU().knots();
    if (p < 1 || K < 2 || r.numControlPoints()[1] < 2 || U.size() != K + p + 1) { return false; }
    // Clamped over a range of positive length, with end spans of positive length.
    for (size_t i = 0; i <= p; ++i) {
        if (U[i] != U[0] || U[K + i] != U[K + p]) { return false; }
    }
    return U[p + 1] > U[p] && U[K] > U[K - 1];
}

double relative(double difference, double a, double b) { return a + b > 0 ? difference / (a + b) : 0.0; }

} // namespace

CornerCompatibilityReport makeCornersCompatible(std::vector<Ribbon>& ribbons, const std::vector<size_t>& cross_degrees,
                                                const CornerCompatibilityOptions& options) {
    CornerCompatibilityReport report;
    const size_t n = ribbons.size();
    if (n < 2 || cross_degrees.size() != n) { return report; }
    const double pi = 3.14159265358979323846;
    const auto skip = [&](size_t side, const std::string& why) {
        CornerCompatibilityReport::Corner corner;
        corner.side = side;
        corner.skipped = true;
        corner.why = why;
        report.corners.push_back(corner);
    };
    // First the directions at every corner, then the twists: a twist is the
    // derivative of a cross derivative whose end the first step may have turned.
    struct Frame {
        bool ok = false;
        size_t a = 0, b = 0;  // the side that ends and the side that starts
        size_t entry = 0;     // in the report
    };
    std::vector<Frame> frames(n);
    for (size_t b = 0; b < n; ++b) {
        const size_t a = (b + n - 1) % n;
        Ribbon &A = ribbons[a], &B = ribbons[b];
        if (!usable(A) || !usable(B)) {
            skip(b, "a ribbon without two control rows, or not clamped");
            continue;
        }
        if (cross_degrees[a] == 0 || cross_degrees[b] == 0) {
            skip(b, "a side without a cross-degree");
            continue;
        }
        const size_t KA = A.numControlPoints()[0];
        const double dA = double(cross_degrees[a]), dB = double(cross_degrees[b]);
        // The boundary curves at the corner.
        const Point3D arriving = (A.controlPoint(KA - 1, 0) - A.controlPoint(KA - 2, 0)) * endFactor(A);  // C_A'(1)
        const Point3D leaving = (B.controlPoint(1, 0) - B.controlPoint(0, 0)) * startFactor(B);            // C_B'(0)
        if (!(arriving.norm() > 0) || !(leaving.norm() > 0)) {
            skip(b, "a boundary curve without a tangent at the corner");
            continue;
        }
        CornerCompatibilityReport::Corner corner;
        corner.side = b;
        corner.angle = std::acos(std::clamp((arriving / arriving.norm()) * (leaving / leaving.norm()), -1.0, 1.0)) * 180.0 / pi;
        if (corner.angle < options.smooth_angle || corner.angle > 180.0 - 1e-6) {
            corner.skipped = true;
            corner.why = corner.angle < options.smooth_angle ? "the sides join smoothly there" : "the boundary turns back on itself there";
            report.corners.push_back(corner);
            continue;
        }
        const Point3D crossB = (B.controlPoint(0, 1) - B.controlPoint(0, 0)) * dB;            // T_B(0)
        const Point3D crossA = (A.controlPoint(KA - 1, 1) - A.controlPoint(KA - 1, 0)) * dA;  // T_A(1)
        if (!(crossA.norm() > 0) || !(crossB.norm() > 0)) {
            corner.skipped = true;
            corner.why = "a ribbon without a cross derivative at the corner";
            report.corners.push_back(corner);
            continue;
        }
        // (By the tangent, not the cosine: an angle near 0 is then as exact as the vectors are.)
        const auto angle = [pi](const Point3D& x, const Point3D& y) { return std::atan2((x ^ y).norm(), x * y) * 180.0 / pi; };
        corner.direction_gap = std::max(angle(crossB, arriving * -1.0), angle(crossA, leaving));
        // The rates: how long the cross derivatives are against the tangents of the other curves.
        corner.rate_b = crossB.norm() / arriving.norm();
        corner.rate_a = crossA.norm() / leaving.norm();
        if (options.directions) {
            // Turned onto the other curve, at the length it has.
            const Point3D newB = B.controlPoint(0, 0) - arriving * (corner.rate_b / dB);
            const Point3D newA = A.controlPoint(KA - 1, 0) + leaving * (corner.rate_a / dA);
            corner.direction_move = std::max((newB - B.controlPoint(0, 1)).norm(), (newA - A.controlPoint(KA - 1, 1)).norm());
            // (Not for a difference that is rounding: ribbons that agree stay as they are.)
            if (corner.direction_gap > 1e-9) {
                B.controlPoint(0, 1) = newB;
                A.controlPoint(KA - 1, 1) = newA;
                corner.changed = true;
            } else {
                corner.direction_move = 0.0;
            }
        }
        frames[b].ok = true;
        frames[b].a = a;
        frames[b].b = b;
        frames[b].entry = report.corners.size();
        report.corners.push_back(corner);
    }
    for (size_t b = 0; b < n; ++b) {
        if (!frames[b].ok) { continue; }
        Ribbon &A = ribbons[frames[b].a], &B = ribbons[b];
        CornerCompatibilityReport::Corner& corner = report.corners[frames[b].entry];
        const size_t KA = A.numControlPoints()[0], KB = B.numControlPoints()[0];
        const double dA = double(cross_degrees[frames[b].a]), dB = double(cross_degrees[b]);
        const double fA = endFactor(A), fB = startFactor(B);
        if (KA < 2 || KB < 2) { continue; }
        // The twists in the coordinates of the corner, each at the rate of its ribbon:
        // T_B'(0) / lB and -T_A'(1) / lA.
        const double lB = corner.rate_b, lA = corner.rate_a;
        const Point3D twistB =
            ((B.controlPoint(1, 1) - B.controlPoint(1, 0)) - (B.controlPoint(0, 1) - B.controlPoint(0, 0))) * (dB * fB / lB);
        const Point3D twistA =
            ((A.controlPoint(KA - 1, 1) - A.controlPoint(KA - 1, 0)) - (A.controlPoint(KA - 2, 1) - A.controlPoint(KA - 2, 0))) *
            (-dA * fA / lA);
        corner.twist_gap = relative((twistB - twistA).norm(), twistB.norm(), twistA.norm());
        if (!options.twists) { continue; }
        if (KA < 4 || KB < 4) {
            // (Reported, not treated: with fewer columns the twist point of this end is that
            // of the other end, or an end point.)
            corner.why = "the twists are left: a ribbon with fewer than four control columns";
            continue;
        }
        const Point3D mean = (twistA + twistB) / 2;
        // Q1_B[1] moves by lB (mean - twistB) / (dB fB); Q1_A[KA - 2] by lA (mean - twistA) / (dA fA).
        const Point3D moveB = (mean - twistB) * (lB / (dB * fB)), moveA = (mean - twistA) * (lA / (dA * fA));
        corner.twist_move = std::max(moveA.norm(), moveB.norm());
        // (Not for a difference that is rounding.)
        if (corner.twist_gap > 1e-12 && corner.twist_move > 0) {
            B.controlPoint(1, 1) = B.controlPoint(1, 1) + moveB;
            A.controlPoint(KA - 2, 1) = A.controlPoint(KA - 2, 1) + moveA;
            corner.changed = true;
        } else {
            corner.twist_move = 0.0;
        }
    }
    return report;
}

} // namespace libcdgbs
