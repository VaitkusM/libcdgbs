#pragma once

/// @file CornerCompatibility.hpp
/// Making the ribbons that meet at a corner agree there.
///
/// THE CONDITIONS. At a corner side A ends and side B starts. Each ribbon
/// has its boundary curve (its first control row, Q0) and its second row
/// (Q1), and near the corner the patch is made of both ribbons. They
/// describe one surface there if their control points at the corner are
/// those of ONE control net, as the two outer rows of a tensor-product
/// patch are on its two sides:
///
///        Q0_A[last - 1]  =  Q1_B[0]          the point next to the corner
///        Q0_B[1]         =  Q1_A[last]       on each curve is the end of
///                                            the other's second row
///                                                             (DERIVATIVES)
///        Q1_A[last - 1]  =  Q1_B[1]          the two twist points are one
///                                            point                 (TWISTS)
///
/// That is the case of equal degrees: p along both sides, and cross-degree
/// d = p. In general, with T(s) = d (Q1(s) - Q0(s)) the cross derivative of
/// a ribbon and C its boundary curve, taken in the parameter of the END
/// KNOT SPAN of each side (u along B from the corner, v back along A),
///
///        T_B = dC_A/dv         T_A = dC_B/du                  (derivatives)
///        dT_B/du = dT_A/dv                                        (twists)
///
/// so a second-row end point is at p_A / d_B (or p_B / d_A) of the way to
/// the other curve's control point, measured from the corner, and the twist
/// points correspond in the same proportions.
///
/// Why the end knot span: a side of several spans (a B-spline curve, or
/// ribbons merged at smooth corners) is near its end the Bezier piece over
/// its last span, and it is that piece which the other ribbon has to
/// continue -- not the side as a whole, whose parameter runs faster by one
/// over the length of the span. (The cross derivative of B is then the
/// derivative of A's curve in the parameter of the whole side, times that
/// length: the ribbon reaches as far along its neighbour as the neighbour's
/// last span is long -- the h-widths of SurfGBS::set_knot_span_h_widths.)
/// Inserting a knot into a side does not keep the conditions: a shorter
/// end span asks for a shorter ribbon on the neighbour.
///
/// Where the derivatives fail, the first derivatives of the patch at the
/// corner depend on the direction from which it is approached; where only
/// the twists fail, its curvature does.
///
/// WHAT IS CHANGED. Control points of the second rows only; the boundary
/// curves stay.
///  - Derivatives: the end points of the second rows, Q1_B[0] and
///    Q1_A[last], are put where the first pair of conditions has them.
///    (The boundary curves being kept, there is nothing to share out: each
///    ribbon takes what the other's curve says.) The tangent plane at the
///    corner is that of the two curves.
///  - Twists: the control points next to those, Q1_B[1] and
///    Q1_A[last - 1] -- the twist points --, are moved so that both twists
///    become the mean of the two: each ribbon gives way by half of the
///    difference. For equal degrees the two points become one point, the
///    middle of the two if the derivatives agree. (Where the derivatives
///    do not agree and are left -- a cross derivative shorter or longer
///    than the first pair asks -- each twist is taken at the rate of its
///    ribbon: divided by the ratio of the two lengths.)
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
/// of one end is not that of the other or an end point.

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
        /// Before the change: how far the end points of the second rows are
        /// from where the first pair of conditions has them, and how far
        /// the two twists are from each other (with `derivatives` the twists
        /// as they are once the end points have been moved, before the
        /// twists themselves are), each relative to the sizes
        /// of the two vectors compared (0: they agree; 1: opposite, or one
        /// of them missing).
        double derivative_gap = 0.0, twist_gap = 0.0;
        /// How long the cross derivatives of B and of A are at the corner
        /// against what the first pair of conditions asks for: 1 where the
        /// end of the second row is as far from the corner as the other
        /// curve's control point is (in proportion to the degrees). The
        /// twists are compared each divided by its rate, so that ribbons
        /// that are only shorter or longer than the conditions ask -- scaled
        /// by a number -- are not taken to disagree in their twists as well.
        double rate_b = 1.0, rate_a = 1.0;
        /// (The rates the twists were taken at: those above, or 1 where
        /// the derivatives were made to agree first.)
        double twist_rate_b = 1.0, twist_rate_a = 1.0;
        /// How far control points were moved: the end points of the second
        /// rows (the larger of the two), and the twist points (the larger).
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
