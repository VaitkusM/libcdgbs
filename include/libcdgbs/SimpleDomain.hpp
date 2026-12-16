#pragma once

#include <array>
#include <cstddef>
#include <string>
#include <vector>

#include <Eigen/Core>

namespace libcdgbs {

/// A simplified domain: the curved domain of a patch (the developed boundary
/// loops, SurfGBS::domain_boundary_curves) approximated by straight lines and
/// conic sections.
///
///  - Every side of the perimeter (loop 0) becomes the straight line between
///    its end points or, if it curves into the domain far enough, a parabolic
///    arc between them: a quadratic Bezier curve whose middle control point is
///    fitted to the samples of the side by least squares. A side that curves
///    away from the domain becomes a straight line.
///  - Every hole (loop 1 and up) becomes a circle: its centre is the mean of
///    the samples of the loop, its radius their mean distance from the centre.
///
/// The polylines keep their number of samples, so sample i of a side still
/// belongs to sample i of the boundary in 3D. On the perimeter the end points
/// of the sides stay where they are and the samples between them are placed
/// at uniform parameters of the line or parabola. The samples of a hole are
/// spread uniformly over its circle, starting in the direction of the first
/// sample and running the way the loop ran: nothing of a hole stays in place,
/// and each of its sides gets the arc that its share of the samples gives.
///
/// After P. Salvi's SimpleDomain::init (github.com/salvipeter/libcdgbs, branch
/// side-params). The lines and parabolas are the same; the circles run in the
/// direction of the loop they replace (there: always clockwise), and a result
/// that is not a valid domain is refused (see simplifyDomain).
struct SimpleDomain {
  using Vec3 = Eigen::Vector3d;
  using Edge = std::vector<Vec3>;   ///< the samples of one side
  using Loop = std::vector<Edge>;   ///< the sides of one loop; a side ends where the next begins

  /// A side of the perimeter.
  struct Side {
    /// Parabolic arc (quadratic Bezier curve) if set, else a straight line.
    bool parabola = false;
    /// The Bezier control points. Of a straight line: its two ends, with the
    /// point halfway in the middle (the same line as a quadratic curve).
    std::array<Vec3, 3> points{Vec3::Zero(), Vec3::Zero(), Vec3::Zero()};
    /// The point at parameter @p u in [0, 1].
    Vec3 eval(double u) const;
  };

  /// A hole.
  struct Circle {
    Vec3 center = Vec3::Zero();
    double radius = 0.0;
    /// Direction of the first sample of the loop as seen from the centre:
    /// the angle from the x axis, in radians.
    double start_angle = 0.0;
    /// The way the samples run: +1 counter-clockwise, -1 clockwise.
    double turn = 1.0;
    /// Number of distinct samples of the loop.
    std::size_t samples = 0;
    /// The point at @p t turns from the start (sample i is at i / samples).
    Vec3 eval(double t) const;
  };

  struct Options {
    /// A side becomes a parabola if the middle control point of the fitted
    /// curve lies at least this far from the chord of the side, towards the
    /// inside of the domain, as a fraction of the length of the chord. (The
    /// arc itself then departs half as far from the chord.)
    double min_bulge = 0.1;
  };

  std::vector<Side> sides;    ///< of loop 0, in order
  std::vector<Circle> holes;  ///< holes[k] replaces loop k + 1

  /// Fits the lines, parabolas and circles to @p loops (loop 0: the
  /// perimeter, which may run either way). False, with the reason in
  /// @p why, if the loops cannot be fitted: no loops, a side with fewer than
  /// two samples or one that does not end where the next begins, a side of
  /// the perimeter that is closed, samples that are not finite, or a loop
  /// that encloses no area.
  bool fit(const std::vector<Loop>& loops, const Options& options, std::string* why = nullptr);
  bool fit(const std::vector<Loop>& loops, std::string* why = nullptr) { return fit(loops, Options(), why); }

  /// Places the samples of @p loops on the fitted curves (see above). The
  /// loops must be the ones given to fit(), or have the same numbers of
  /// sides and samples; false, with nothing changed, if they do not.
  bool sample(std::vector<Loop>& loops) const;
};

/// Whether @p loops bound a domain: every loop is a simple polygon that
/// encloses area, no two loops touch, every hole (loop 1 and up) lies inside
/// loop 0 and outside every other hole. If not, @p why tells what is wrong.
bool isValidDomain(const std::vector<SimpleDomain::Loop>& loops, std::string* why = nullptr);

/// Replaces @p loops by their simplified domain: fit, sample, and a check
/// that the result is still a valid domain whose loops run as before
/// (straightening the sides can make them cross, as can a circle that is
/// wider than the hole it replaces). On failure the loops are left as they
/// are, @p shape is empty and @p why tells the reason.
bool simplifyDomain(std::vector<SimpleDomain::Loop>& loops, SimpleDomain& shape,
                    const SimpleDomain::Options& options = SimpleDomain::Options(),
                    std::string* why = nullptr);

} // namespace libcdgbs
