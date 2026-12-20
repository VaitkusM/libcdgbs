#pragma once

/// @file CornerCompatibility.hpp
/// Making the ribbons that meet at a corner agree there.
///
/// THE CONDITIONS. At a corner side A ends (at its parameter s = 1) and side
/// B starts (s = 0). With C the boundary curve of a ribbon, its first
/// control row, and T(s) = d (Q1(s) - Q0(s)) its cross derivative (d the
/// cross-degree of the side, Q0 and Q1 its first two control rows), the
/// patch near the corner is made of both ribbons, and they describe one
/// surface there to the second order across the corner only if
///
///     T_B(0) = -C_A'(1)        the cross derivative of B is the direction
///     T_A(1) =  C_B'(0)        in which A arrives, and that of A the one in
///                              which B leaves                 (DERIVATIVES)
///
///     T_B'(0) = -T_A'(1)       the mixed derivatives, taken along the one
///                              side and across the other, are the same
///                              vector                              (TWISTS)
///
/// (In the coordinates u along B and v back along A: Su = C_B' = T_A,
/// Sv = T_B = -C_A', Suv = T_B' = -T_A'.) Where they fail, the patch has
/// derivatives at the corner that depend on the direction from which it is
/// approached: first derivatives if the first pair fails, the curvature if
/// only the twists do.
///
/// WHAT IS CHANGED. Control points of the second rows only; the boundary
/// curves stay.
///  - Derivatives: the end points of the second rows, Q1_B[first] and
///    Q1_A[last], are set so that the first pair holds. (The boundary curves
///    being kept, there is nothing to share out: each ribbon takes the
///    direction of the other's curve.) The tangent plane at the corner is
///    that of the two curves.
///  - Twists: the control points next to those, Q1_B[second] and
///    Q1_A[last but one] -- the twist points --, are moved so that both
///    twists become the mean of the two: each ribbon gives way by half of
///    the difference.
/// Both change the tangent planes along the sides near the corner: these are
/// changes of the input, not of what is blended from it (the scalar
/// functions of ConstrainedRibbon.hpp keep the tangent planes and cannot
/// make twists agree).
///
/// WHICH CORNERS. Those of loops with corners (not a closed ribbon), where
/// the two boundary curves meet at an angle: a joint that is smooth (the
/// curves turn by less than `smooth_angle` there) is not a corner, and its
/// conditions would be others. A ribbon needs two control rows; for the
/// twists both ribbons need four control columns, so that the twist point
/// of one end is not that of the other or a point of the first pair.

#include <geometry.hh>

#include <cstddef>
#include <string>
#include <vector>

namespace libcdgbs {

struct CornerCompatibilityOptions {
    bool derivatives = false;  ///< make the first pair of conditions hold
    bool twists = true;        ///< make the twists agree
    /// A joint where the boundary curves turn by less than this, in degrees,
    /// is not treated.
    double smooth_angle = 5.0;
};

struct CornerCompatibilityReport {
    struct Corner {
        /// The corner where side `side` of the loop starts (and the one before it ends).
        size_t side = 0;
        /// Not treated, and why.
        bool skipped = false;
        std::string why;
        /// The angle by which the boundary turns at the corner, in degrees.
        double angle = 0.0;
        /// Before the change: |T_B(0) + C_A'(1)| and |T_A(1) - C_B'(0)|, the
        /// larger of them relative to the lengths of the two vectors
        /// compared; and |T_B'(0) + T_A'(1)| relative to the lengths of the
        /// two twists (0: they agree; 1: opposite or one of them missing).
        double derivative_gap = 0.0, twist_gap = 0.0;
        /// How far control points were moved: the end points of the second
        /// rows (the larger of the two), and the twist points (the same
        /// change of the twist for both; the distance is the larger).
        double derivative_move = 0.0, twist_move = 0.0;
        bool changed = false;
    };
    std::vector<Corner> corners;
    size_t changed() const {
        size_t n = 0;
        for (const Corner& c : corners) { n += c.changed ? 1 : 0; }
        return n;
    }
};

/// Makes the ribbons of one loop agree at its corners as `options` say
/// (see the file comment); `cross_degrees` are those of its sides. The
/// ribbons are clamped B-spline surfaces over [0, 1] in the side parameter.
/// Returns what it found and did, one entry per corner (none for a loop of
/// one side). With neither option set nothing is changed and the gaps are
/// reported.
CornerCompatibilityReport makeCornersCompatible(std::vector<Geometry::BSSurface>& ribbons,
                                                const std::vector<size_t>& cross_degrees,
                                                const CornerCompatibilityOptions& options = {});

} // namespace libcdgbs
