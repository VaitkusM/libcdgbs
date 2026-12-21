#include "libcdgbs/CornerCompatibility.hpp"

#include <algorithm>
#include <cmath>

namespace libcdgbs {

namespace {

using Geometry::Point3D;
using Ribbon = Geometry::BSSurface;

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
    // First the derivatives at every corner, then the twists: a twist is the
    // derivative of a cross derivative whose end the first step may have set.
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
        const double pA = double(A.basisU().degree()), pB = double(B.basisU().degree());
        // The boundary curves at the corner, in the parameters of their end spans:
        // dC_A/dv = -pA (Q0_A[last] - Q0_A[last - 1]) and dC_B/du = pB (Q0_B[1] - Q0_B[0]).
        const Point3D arriving = (A.controlPoint(KA - 1, 0) - A.controlPoint(KA - 2, 0)) * pA;
        const Point3D leaving = (B.controlPoint(1, 0) - B.controlPoint(0, 0)) * pB;
        if (!(arriving.norm() > 0) || !(leaving.norm() > 0)) {
            skip(b, "a boundary curve without a tangent at the corner");
            continue;
        }
        CornerCompatibilityReport::Corner corner;
        corner.side = b;
        // (By the tangent, not the cosine: an angle near 0 is then as exact as the vectors are.)
        corner.angle = std::atan2((arriving ^ leaving).norm(), arriving * leaving) * 180.0 / pi;
        if (corner.angle < options.smooth_angle || corner.angle > 180.0 - 1e-6) {
            corner.skipped = true;
            corner.why = corner.angle < options.smooth_angle ? "the sides join smoothly there" : "the boundary turns back on itself there";
            report.corners.push_back(corner);
            continue;
        }
        const Point3D crossB = (B.controlPoint(0, 1) - B.controlPoint(0, 0)) * dB;            // T_B at the corner
        const Point3D crossA = (A.controlPoint(KA - 1, 1) - A.controlPoint(KA - 1, 0)) * dA;  // T_A at the corner
        // T_B = -arriving, T_A = leaving.
        corner.derivative_gap = std::max(relative((crossB + arriving).norm(), crossB.norm(), arriving.norm()),
                                         relative((crossA - leaving).norm(), crossA.norm(), leaving.norm()));
        // The rates: how long the cross derivatives are against what is asked for.
        corner.rate_b = crossB.norm() > 0 ? crossB.norm() / arriving.norm() : 1.0;
        corner.rate_a = crossA.norm() > 0 ? crossA.norm() / leaving.norm() : 1.0;
        if (options.derivatives) {
            const Point3D newB = B.controlPoint(0, 0) - arriving / dB;
            const Point3D newA = A.controlPoint(KA - 1, 0) + leaving / dA;
            corner.derivative_move = std::max((newB - B.controlPoint(0, 1)).norm(), (newA - A.controlPoint(KA - 1, 1)).norm());
            // (Not for a difference that is rounding: ribbons that agree stay as they are.)
            if (corner.derivative_gap > 1e-12) {
                B.controlPoint(0, 1) = newB;
                A.controlPoint(KA - 1, 1) = newA;
                corner.changed = true;
            } else {
                corner.derivative_move = 0.0;
            }
        }
        // The rates at which the twists are taken: those of the ribbons as they now are.
        {
            const double nowB = ((B.controlPoint(0, 1) - B.controlPoint(0, 0)) * dB).norm();
            const double nowA = ((A.controlPoint(KA - 1, 1) - A.controlPoint(KA - 1, 0)) * dA).norm();
            if (options.derivatives) {
                corner.twist_rate_b = nowB > 0 ? nowB / arriving.norm() : 1.0;
                corner.twist_rate_a = nowA > 0 ? nowA / leaving.norm() : 1.0;
            } else {
                corner.twist_rate_b = corner.rate_b;
                corner.twist_rate_a = corner.rate_a;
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
        const double pA = double(A.basisU().degree()), pB = double(B.basisU().degree());
        if (KA < 2 || KB < 2) { continue; }
        // The twists in the parameters of the end spans, each at the rate of its ribbon:
        // (dT_B/du) / rB and (dT_A/dv) / rA.
        const double rB = corner.twist_rate_b, rA = corner.twist_rate_a;
        const Point3D twistB =
            ((B.controlPoint(1, 1) - B.controlPoint(1, 0)) - (B.controlPoint(0, 1) - B.controlPoint(0, 0))) * (dB * pB / rB);
        const Point3D twistA =
            ((A.controlPoint(KA - 2, 1) - A.controlPoint(KA - 2, 0)) - (A.controlPoint(KA - 1, 1) - A.controlPoint(KA - 1, 0))) *
            (dA * pA / rA);
        corner.twist_gap = relative((twistB - twistA).norm(), twistB.norm(), twistA.norm());
        if (!options.twists) { continue; }
        if (KA < 4 || KB < 4) {
            // (Reported, not treated: with fewer columns the twist point of this end is that
            // of the other end, or an end point.)
            corner.why = "the twists are left: a ribbon with fewer than four control columns";
            continue;
        }
        const Point3D mean = (twistA + twistB) / 2;
        // Q1_B[1] moves by rB (mean - twistB) / (dB pB); Q1_A[last - 1] by rA (mean - twistA) / (dA pA).
        const Point3D moveB = (mean - twistB) * (rB / (dB * pB)), moveA = (mean - twistA) * (rA / (dA * pA));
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
