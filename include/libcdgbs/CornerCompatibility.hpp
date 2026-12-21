#pragma once

/// @file CornerCompatibility.hpp
/// Making the ribbons that meet at a corner agree there.
///
/// THE CONDITIONS. At a corner side A ends (at its parameter s = 1) and side
/// B starts (s = 0). With C the boundary curve of a ribbon, its first
/// control row, and T(s) = d (Q1(s) - Q0(s)) its cross derivative (d the
/// cross-degree of the side, Q0 and Q1 its first two control rows), the
/// patch near the corner is made of both ribbons, and they describe one
/// surface there only if
///
///     T_B(0) = -lB C_A'(1)     the cross derivative of B points along the
///     T_A(1) =  lA C_B'(0)     curve of A, and that of A along the curve of
///                              B, with some lB, lA > 0          (DIRECTIONS)
///
///     T_B'(0) / lB = -T_A'(1) / lA                                 (TWISTS)
///
/// The LENGTH of a cross derivative is not prescribed: it is the rate at
/// which the ribbon reaches into the patch -- how far along its neighbour
/// its h runs --, and that is a matter of the ribbon (a multiplier, a
/// scalar function alpha of ConstrainedRibbon.hpp, and the h-widths of the
/// local parameters all change it). lB and lA are these rates as the two
/// ribbons have them: the ratios of the lengths |T_B(0)| / |C_A'(1)| and
/// |T_A(1)| / |C_B'(0)|. Moving along A at the corner is moving across B at
/// the rate 1 / lB, so the mixed derivative of the surface -- along the one
/// side and across the other -- is T_B'(0) / lB as B has it and
/// -T_A'(1) / lA as A has it: the twists that are compared are these. For
/// ribbons that are the outer rows of a tensor-product Bezier patch
/// lA = lB = 1, and the conditions are the familiar ones. Scaling a ribbon
/// by one number changes none of them.
///
/// Where the directions fail, the first derivatives of the patch at the
/// corner depend on the direction from which it is approached; where only
/// the twists fail, its curvature does.
///
/// WHAT IS CHANGED. Control points of the second rows only; the boundary
/// curves stay.
///  - Directions: the end points of the second rows, Q1_B[first] and
///    Q1_A[last], are turned about their boundary points onto the lines of
///    the other curves, at the distance they have: the cross derivatives
///    keep their lengths. (The boundary curves being kept, there is
///    nothing to share out: each ribbon takes the direction of the other's
///    curve.) The tangent plane at the corner is that of the two curves.
///  - Twists: the control points next to those, Q1_B[second] and
///    Q1_A[last but one] -- the twist points --, are moved so that both
///    twists, each at its own rate, become the mean of the two: each
///    ribbon gives way by half of the difference.
/// Both change the tangent planes along the sides near the corner: these are
/// changes of the input, not of what is blended from it (the scalar
/// functions of ConstrainedRibbon.hpp keep the tangent planes; they can
/// turn a cross derivative in its plane, but cannot make twists agree).
///
/// WHICH CORNERS. Those of loops with corners (not a closed ribbon), where
/// the two boundary curves meet at an angle: a joint that is smooth (the
/// curves turn by less than `smooth_angle` there) is not a corner, and its
/// conditions would be others. A ribbon needs two control rows and a cross
/// derivative at the corner; for the twists both ribbons need four control
/// columns, so that the twist point of one end is not that of the other or
/// an end point.

#include <geometry.hh>

#include <cstddef>
#include <string>
#include <vector>

namespace libcdgbs {

struct CornerCompatibilityOptions {
    bool directions = false;  ///< turn the cross derivatives onto the other curves
    bool twists = true;       ///< make the twists agree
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
        /// Before the change: the larger of the angles, in degrees, between
        /// T_B(0) and -C_A'(1) and between T_A(1) and C_B'(0) (0: the cross
        /// derivatives point along the other curves); and the difference of
        /// the two twists, each at its own rate, relative to their lengths
        /// (0: they agree; 1: opposite, or one of them missing).
        double direction_gap = 0.0, twist_gap = 0.0;
        /// The rates lB and lA: the lengths of the cross derivatives of B
        /// and of A at the corner over those of the tangents of the other
        /// curves.
        double rate_b = 0.0, rate_a = 0.0;
        /// How far control points were moved: the end points of the second
        /// rows (the larger of the two), and the twist points (the larger).
        double direction_move = 0.0, twist_move = 0.0;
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
