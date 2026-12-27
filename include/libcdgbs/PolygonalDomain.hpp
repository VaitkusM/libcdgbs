#pragma once

#include <Eigen/Core>
#include <cstddef>
#include <string>
#include <vector>

namespace libcdgbs {

  /// Polygons for the domain of a patch with a perimeter of three sides or
  /// more (SurfGBS::domain_type), after the domains of the transfinite
  /// library. A polygon is the list of its corners: side k runs from corner
  /// k to corner k + 1 (cyclically). Both constructions give a polygon that
  /// runs counter-clockwise, in the units of the lengths they are given.
  namespace PolygonalDomain {

    using Vec2 = Eigen::Vector2d;

    /// The regular polygon of @p sides sides (three or more) whose
    /// perimeter is @p perimeter, centred at the origin, corner 0 on the
    /// positive x axis (transfinite's DomainRegular, but for the size).
    /// Empty if there are fewer than three sides or the perimeter is not
    /// positive.
    std::vector<Vec2> regular(std::size_t sides, double perimeter);

    /// The polygon whose sides have the lengths @p lengths and whose
    /// interior angle at corner k + 1 -- between side k and side k + 1 --
    /// is @p interior_angles[k], in radians (transfinite's DomainAngular):
    ///  - the angles are scaled by a common factor so that their sum is
    ///    (n - 2) pi;
    ///  - the sides are laid one after the other from the origin, side 0
    ///    along the x axis, turning to the left by pi minus the angle at
    ///    every corner;
    ///  - the gap that is left between the end of the last side and the
    ///    origin is closed by moving every corner back by the gap times
    ///    the fraction of the perimeter that lies before it.
    /// Unlike DomainAngular the result is neither rescaled nor replaced if
    /// it is not convex: angles above pi are allowed, and the polygon keeps
    /// the lengths it was given (up to the closing). It may intersect
    /// itself: see simple(). Empty if there are fewer than three sides,
    /// the two lists differ in size, a length is not positive or the sum
    /// of the angles is not.
    std::vector<Vec2> angular(const std::vector<double>& lengths, const std::vector<double>& interior_angles);

    /// Whether @p polygon can bound a domain: three corners or more, a
    /// positive (counter-clockwise) area, no side shorter than
    /// 1e-9 of the perimeter, and no two sides that meet anywhere but
    /// neighbours at their common corner. If not, @p why (if given) says
    /// what is wrong.
    bool simple(const std::vector<Vec2>& polygon, std::string* why = nullptr);

  } // namespace PolygonalDomain

} // namespace libcdgbs
