#pragma once

#include <array>
#include <cstddef>
#include <iosfwd>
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
///    Or an ellipse, if the ellipse that fits the samples best is longer or
///    shorter than that circle is wide by more than Options::min_ellipse.
///
/// The polylines keep their number of samples, so sample i of a side still
/// belongs to sample i of the boundary in 3D. On the perimeter the end points
/// of the sides stay where they are and the samples between them are placed
/// at uniform parameters of the line or parabola -- or, by choice, at equal
/// arc lengths along it (Options::arc_length_samples). The samples of a hole are
/// spread uniformly over its circle, starting in the direction of the first
/// sample and running the way the loop ran: nothing of a hole stays in place,
/// and each of its sides gets the arc that its share of the samples gives.
/// On an ellipse they are spread uniformly in its eccentric anomaly (the
/// angle t of (a cos t, b sin t)), starting where the hyperbola through the
/// first sample that has the foci of the ellipse meets it.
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
    /// The arc length of the side from its start to the parameter @p u
    /// (taken within [0, 1]) as a fraction of its whole length: in closed
    /// form, with a square root and an inverse hyperbolic sine for a
    /// parabola; @p u itself for a straight line.
    double arcFraction(double u) const;
    /// The same for any @p u, not brought into [0, 1]: beyond the ends of
    /// the side the (signed) length along the parabola continued, below 0
    /// before its start and above 1 past its end; @p u for a straight line.
    double arcAlong(double u) const;
    /// The parameter at which that fraction is @p fraction (within [0, 1]):
    /// the inverse of arcFraction, by iteration.
    double parameterAtArc(double fraction) const;
    /// A REVERSED parabola: one that bulges out of the domain, so that the
    /// domain is in its hollow -- with T0 = P1 - P0 and T1 = P2 - P1,
    /// T0 x T1 >= 0 where the domain is to the left of the side
    /// (@p inward = +1; -1: to the right, the sign the other way). False for
    /// a straight line. See SimpleDomain::Distance for what it means for the
    /// implicit parameters.
    bool reversed(double inward) const;
  };

  /// A hole: a circle, or an ellipse (`ellipse`).
  struct Circle {
    Vec3 center = Vec3::Zero();
    /// Of a circle its radius. Of an ellipse its mean radius: the mean
    /// distance of its points from the centre, taken uniformly in the
    /// eccentric anomaly.
    double radius = 0.0;
    /// Of a circle: the direction of the first sample of the loop as seen
    /// from the centre, the angle from the x axis, in radians. Of an
    /// ellipse: the eccentric anomaly at which the samples start -- the
    /// angle t of the point (major cos t, minor sin t) in the frame of the
    /// axes.
    double start_angle = 0.0;
    /// The way the samples run: +1 counter-clockwise, -1 clockwise.
    double turn = 1.0;
    /// Number of distinct samples of the loop.
    std::size_t samples = 0;
    /// An ellipse with the semi-axes `major` >= `minor`, the major axis at
    /// the angle `axis_angle` from the x axis (radians). Not set: a circle,
    /// and the three are not read.
    bool ellipse = false;
    double major = 0.0, minor = 0.0, axis_angle = 0.0;
    /// The point at @p t turns from the start (sample i is at i / samples):
    /// turns of the angle around a circle, of the eccentric anomaly around
    /// an ellipse.
    Vec3 eval(double t) const;
    /// The semi-axes (the radius twice for a circle) and the direction of
    /// the major axis (the x axis for a circle), whichever the hole is.
    double semiMajor() const { return ellipse ? major : radius; }
    double semiMinor() const { return ellipse ? minor : radius; }
    double axisAngle() const { return ellipse ? axis_angle : 0.0; }
    /// The parameter of @p point around the hole, in turns from the start,
    /// in [0, 1), increasing the way the loop runs: for a circle the angle
    /// of the direction from the centre; for an ellipse the eccentric
    /// anomaly of the point where it is met by the hyperbola through
    /// @p point that has its foci (those hyperbolas leave the ellipse at
    /// right angles). Where there is none: 0 on the segment between the
    /// foci of an ellipse; at the centre of a circle, the parameter of the
    /// direction of the x axis.
    double parameter(const Vec3& point) const;
    /// Whether @p point is inside the hole or on its edge.
    bool covers(const Vec3& point) const;
  };

  /// The ellipse that fits @p points best in the algebraic sense: of the
  /// conics f = A x^2 + B x y + C y^2 + D x + E y + F with
  /// 4 A C - B^2 = 1, the one with the smallest sum of f^2 over the points
  /// (Fitzgibbon's direct least-squares fit, solved in the form of Halir
  /// and Flusser, in coordinates in which the points fill [-1, 1]^2; after
  /// the note "Ellipszis lyukak", v1.3, section 2). Gives `center`, `major`,
  /// `minor`, `axis_angle` (in (-pi/2, pi/2]) and `radius` of @p ellipse,
  /// and sets its `ellipse`; the rest is left. False, with nothing changed,
  /// if there are fewer than five points or they have no such ellipse
  /// (points on a line, values that are not finite).
  static bool fitEllipse(const std::vector<Vec3>& points, Circle& ellipse);

  struct Options {
    /// A side becomes a parabola if the middle control point of the fitted
    /// curve lies at least this far from the chord of the side, towards the
    /// inside of the domain, as a fraction of the length of the chord. (The
    /// arc itself then departs half as far from the chord.)
    double min_bulge = 0.1;
    /// The same for a side that curves the other way, out of the domain: it
    /// becomes a reversed parabola (Side::reversed) if the middle control
    /// point lies at least this far from the chord, away from the inside of
    /// the domain. Small by default: such a side is a straight line only if
    /// it is very nearly straight. (Infinity: never a reversed parabola.)
    double min_reverse_bulge = 0.01;
    /// A hole becomes an ellipse instead of a circle if
    ///     | 1 - (the major axis of the best ellipse) / (the diameter of the circle) |
    /// is above this: the ellipse is fitEllipse() of the samples of the
    /// loop, the circle the one described above. 0: every hole that has
    /// such an ellipse; infinity: none.
    double min_ellipse = 0.05;
    /// Whether simplifyDomain() also repairs the reversed parabolas that have
    /// a zone node in the domain (see acceptable()): needed for the distance
    /// of ReversedOverlap::Quarters, the note's; not for
    /// ReversedOverlap::Normals, which has no such nodes.
    bool repair_zone_nodes = false;
    /// How the middle control point of a parabola is fitted.
    enum class Fit {
      /// By least squares with every sample of the side at a parameter
      /// given in advance (the centripetal one). On a side that turns far
      /// -- a U -- the parabola's own parameter runs very unevenly along
      /// it, and this drags the curve away from the samples.
      Parameter,
      /// To the shape of the side: starting from the fit above, every
      /// sample gets the parameter of its nearest point of the arc, the
      /// control point is fitted by least squares with those, and again,
      /// until it stays (at most fit_iterations times). Which sides are
      /// parabolas is decided by the fit above, as it is without this.
      Distance
    };
    Fit fit = Fit::Parameter;
    std::size_t fit_iterations = 200;
    /// The samples of a parabolic side at equal arc lengths along it
    /// instead of at uniform parameters: evenly spaced in the domain, as
    /// the samples of the boundary are in 3D.
    bool arc_length_samples = false;
  };

  std::vector<Side> sides;    ///< of loop 0, in order
  std::vector<Circle> holes;  ///< holes[k] replaces loop k + 1
  /// +1 if the domain is to the left of the perimeter's direction (it runs
  /// counter-clockwise), -1 if to the right. Set by fit().
  double perimeter_inward = 1.0;
  /// How sample() places the samples of the parabolic sides: see
  /// Options::arc_length_samples. Set by fit().
  bool arc_length_samples = false;

  /// A reversed parabola that simplifyDomain() has pulled towards its chord
  /// (see acceptable()): the arc's middle point M went to C + lambda (M - C),
  /// C the middle of the chord; with lambda = 0 the side has become the
  /// straight chord.
  struct Repair {
    std::size_t side = 0;
    double lambda = 1.0;
    /// Why, of the side as it was: behindNormal(), a zone node in the domain.
    bool behind_normal = false;
    bool zone_node = false;
  };
  /// What simplifyDomain() repaired, in the order of the sides; empty if
  /// nothing.
  std::vector<Repair> repairs;

  /// Whether @p point is in the domain these curves bound: inside the
  /// perimeter (its parabolas taken as polygons of 64 chords) and outside
  /// every hole.
  bool contains(const Vec3& point) const;

  /// The zone nodes of a reversed parabolic side that matter (after the note
  /// "Forditott parabola elek", v1.3, 2026): with N0, N1 the rays from the
  /// two ends of the side along its normals into the domain, and T0, T1 the
  /// rays from its ends along its tangents away from the side, the points
  /// where N0 meets T1 and where N1 meets T0, as far as they exist. At these
  /// the distance of the implicit parameters from the side (Distance) has
  /// two different values prescribed. Empty for any other side.
  std::vector<Vec3> zoneNodes(std::size_t side) const;

  /// Whether a reversed parabolic side passes behind the normal at one of
  /// its own ends: with h the chord, T0 . h < 0 or T1 . h < 0 -- the arc
  /// turns by more than a quarter turn between that end and its chord, and
  /// its far part lies beyond the normal line there. The distance of the
  /// implicit parameters from a reversed parabola takes what is beyond that
  /// line as beyond the end of the arc, so such a side cannot have it (a
  /// piece that an h-width cuts off a side and that does this has the
  /// distance without its caps: see doc/local-parameters.md). False for any
  /// other side.
  bool behindNormal(std::size_t side) const;

  /// Whether a side can be used as it is: it does not pass behind its own
  /// normals (behindNormal()) and, with @p zone_nodes -- the acceptance
  /// criterion of the note --, no zone node of it is in the domain
  /// (contains()). True for a side that is not a reversed parabola.
  /// simplifyDomain() makes every side acceptable, with zone_nodes as
  /// Options::repair_zone_nodes says.
  bool acceptable(std::size_t side, bool zone_nodes = true) const;

  /// The parameter, on side @p side of the perimeter, of sample @p i of
  /// @p n + 1 (i = 0 and i = n are the ends): i / n, or with
  /// arc_length_samples the parameter at the arc length fraction i / n.
  /// What sample() evaluates the side at, and what On::u of a boundary
  /// sample is.
  double sampleParameter(std::size_t side, std::size_t i, std::size_t n) const;

  /// Fits the lines, parabolas, circles and ellipses to @p loops (loop 0: the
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

  // ---- Implicit (side-based) local parameters ---------------------------
  //
  // The local parameters of every side at a point of the domain, in closed
  // form from the distances d of the point to the sides: no mesh and no
  // linear system, unlike the harmonic parameters of SurfGBS. After
  // P. Salvi's SimpleDomain::computeParameters (same fork and branch).
  //
  //   s of side i of the perimeter:  d[i-1] / (d[i-1] + d[i+1])
  //       (the blended s; or, by choice, mixed with the parameter of the
  //       side's point nearest to the point: see SideParameter)
  //   h of side i of the perimeter:  1 - (w[i] + w[i+1]) / sum of all w,
  //       with w[j] = 1 / (d[j-1] d[j]) for a side of the perimeter and,
  //       for a hole, w[k] = 1 / (d[k] (d[k] + r[k])) or 1 / d[k]^2
  //       (HoleWeight); in the sum, the sides far from side i can count
  //       for more (FarSides)
  //   s of a hole:  Circle::parameter -- the angle around a circle from the
  //       start, in turns, in [0, 1), increasing the way the loop runs
  //   h of a hole:  1 - w[k] / sum of all w, or the square root of that
  //       with w[k] = 1 / d[k]^2 (HoleWeight)
  //
  // h-widths: if a width of side i is below 1, its h is computed on a
  // perimeter in which the neighbour on that side is cut in two at the
  // width (as a fraction of the neighbour's curve parameter, from the
  // shared corner), so that only the near piece counts as the neighbour.

  /// How the distance of a point from a side of the perimeter is measured.
  /// The choice is for parabolas: a straight side has the distance of
  /// LineDistance, and a hole that of HoleDistance.
  enum class Distance {
    /// The distance from the nearest point of the arc.
    Euclidean,
    /// The implicit equation of the parabola, scaled to about 1 at unit
    /// distance from the arc, where the point is beside the arc; blended
    /// into the distance from the end point beyond an end of the arc
    /// (quintic blend over the quarter turn from the end normal), and a
    /// distance from the chord behind it.
    Algebraic,
    /// As Algebraic, with the implicit equation replaced by a distance
    /// measured along a line through the point: towards the centre of the
    /// osculating circle of the arc where the line from the focus through
    /// the point meets it. Not defined everywhere: where it is not, the
    /// parameters are not finite (computeParameters returns false).
    Radial
  };

  /// What s of a side of the perimeter is.
  enum class SideParameter {
    /// d[i-1] / (d[i-1] + d[i+1]): 0 on the previous side, 1 on the next.
    Blended,
    /// A mix of the blended s and the parameter t of the foot point -- the
    /// point of the side's line or parabola that the point's distance is
    /// measured to:
    ///     s = (1 - lambda) blended + lambda foot,
    ///     lambda = d[i-1] d[i+1] / (d[i-1] d[i+1] + d[i]^2).
    /// On the side itself (lambda = 1) s is the parameter of the side's
    /// curve, and the lines of constant s leave the side at right angles;
    /// on the two neighbours (lambda = 0) it is the blended s, 0 and 1.
    ///
    /// The foot point: of a straight side, the orthogonal projection on
    /// its line; of a parabola, with the Radial distance the point that
    /// the radial distance is measured to (the nearest point of the
    /// parabola where that construction gives none), otherwise the nearest
    /// point of the parabola. The line and the parabola are taken beyond
    /// their ends, and t is then brought into [0, 1] softly:
    ///     foot = (sqrt(t^2 + e^2) - sqrt((t - 1)^2 + e^2) + 1) / 2,
    ///     e = foot_softness * d[i] / (the length of the side's chord),
    /// which is t clamped to [0, 1] on the side (e = 0) and rounds the
    /// bend that clamping would leave along the normals at the ends of the
    /// side the more, the farther the point is from the side.
    ///
    /// For a point far beyond the hollow side of a parabola the nearest
    /// point can jump from one part of the arc to another; s then jumps
    /// with it, by at most lambda.
    Foot,
    /// As Foot, with another parameter t along a parabolic side: that of
    /// the point where the side is met by the parabola through the point
    /// that has the same focus and axis and opens the other way. These
    /// confocal parabolas cross the side at right angles, as the normals
    /// that the foot point follows do, but t is one expression, without a
    /// root to be chosen: in the frame of the side's parabola -- focus F,
    /// axis direction a, u across it --, with X = (p - F) . u,
    /// Y = (p - F) . a and r = |p - F|,
    ///     t = (tau0 X / sqrt(r - Y) - X0) / (c . u),
    /// where X0 and tau0 = sqrt(r - Y) belong to the first end of the side
    /// (tau0 is the same all along it) and c = 2 (P1 - P0). On the side
    /// and near it this is the foot parameter. It is smooth everywhere but
    /// on the axis of the parabola beyond its focus -- the ray inside the
    /// hollow of the arc --, across which it jumps. A straight side has
    /// the projection on its line, as with Foot.
    Confocal,
    /// The blended s, corrected only on the sides where it runs badly, and
    /// there with the confocal parameter, by a weight of the blended s
    /// itself. With sA the blended s of side i and tau the parameter of the
    /// point where the side's curve -- taken beyond its ends -- is met by
    /// the confocal parabola through the point (the t of Confocal, not
    /// brought into [0, 1]; of a straight side the projection on its line):
    ///
    ///     s = (1 - w) sA + w tau,    w = 2 sA (1 - sA),
    ///
    /// the quadratic Bernstein form in sA with sA at its two ends and tau
    /// in the middle: on the two neighbours (sA = 0, 1) w vanishes and s is
    /// 0 and 1 exactly, whatever tau is there; near them s runs as the
    /// blended s does; half way between them the lines of constant s are
    /// half way to the confocal parabolas, which leave the side at right
    /// angles. tau is not clamped (a bend would be left along the parabolas
    /// tau = 0 and 1); s is in [0, 1] wherever tau is in
    /// [1 - sqrt(2), sqrt(2)], and is clamped to it beyond.
    ///
    /// Which sides: the blended s is measured on the side itself against
    /// the parameter of the side,
    ///
    ///     delta = max over t = 1/16 ... 15/16 of | sA(side(t)) - t |
    ///
    /// (with the distances as the options have them: sideDeviations()), and
    /// a side takes the form above if its delta is above
    /// ParameterOptions::deviation_threshold; the others keep the blended
    /// s. The decision is one for a side and a domain: s does not jump
    /// within a domain, but all of the s of a side changes when its delta
    /// crosses the threshold as the domain changes. On the side itself
    /// s - t = (1 - w)(sA - t): the deviation is reduced (w is at most
    /// 1/2), not removed.
    ///
    /// After the note "Konfokalis s koordinata" (v2.8, 2026). foot_softness,
    /// arc_length and blend_power are not used.
    ConfocalBezier,
    /// The confocal parameter of the side, 0 and 1 interpolated by the
    /// inverses of the distances from the three sides (Shepard's
    /// interpolation; the first form of the confocal s, section 4.2 of
    /// that note):
    ///
    ///     s = (tau d[i]^-p + d[i+1]^-p) / (d[i-1]^-p + d[i]^-p + d[i+1]^-p),
    ///
    /// with the values 0 on the previous side, tau on the side itself and
    /// 1 on the next, each counted by the distance from its side to the
    /// power -p, p = ParameterOptions::shepard_power (2 by default; the
    /// note has 1 and 2). tau is the confocal parameter of ConfocalBezier,
    /// as it is: where the curve of the side, taken beyond its ends, is
    /// met by the confocal parabola through the point (of a straight side
    /// the projection on its line), not brought into [0, 1]. On the side
    /// itself s is the parameter of the side, exactly; on the two
    /// neighbours 0 and 1. Which sides take the form is decided as for
    /// ConfocalBezier: those whose delta is above
    /// ParameterOptions::deviation_threshold; the others keep the blended
    /// s. Where tau is beyond
    /// [0, 1] s can be too, and is clamped to it (which leaves a bend
    /// there). With arc_length tau is replaced by the arc length up to it
    /// as a fraction of the length of the side (Side::arcAlong: beyond the
    /// ends along the parabola continued). foot_softness and blend_power
    /// are not used.
    ConfocalShepard,
    /// The blended s with one of its two distances scaled, by a factor
    /// that is a function along the side and makes s the parameter of the
    /// side on the side itself:
    ///
    ///     s = c d[i-1] / (c d[i-1] + d[i+1]),    c = c_i(tau),
    ///     c_i(t) = t / (1 - t) * d[i+1](Q) / d[i-1](Q),  Q = the point t of side i,
    ///
    /// with tau the confocal parameter of the point (as for Confocal:
    /// where the side is met by the parabola through the point that has
    /// its focus and axis and opens the other way). On the side c is what
    /// makes the blended s equal to t there; off it, the two distances
    /// count by how they have changed from the point of the side that the
    /// point belongs to. So s is the parameter of the side on the side, 0
    /// on the previous side and 1 on the next -- each reached with a slope,
    /// as the blended s reaches them --, and strictly between them
    /// elsewhere, without a clamp. What makes the blended s useless along a
    /// side that turns far -- both neighbours across its hollow, their
    /// distances growing together -- is the same at the point and at Q and
    /// cancels. The lines of constant s do not, as a rule, leave the side
    /// at right angles.
    ///
    /// c_i is a function of the side and the domain: log c_i is sampled
    /// along the side and taken between the samples by a spline
    /// (SideCalibration; a cubic one, twice continuously differentiable,
    /// unless ParameterOptions::calibration_order asks for more). Beyond
    /// the ends of the side -- tau below 0 or above 1, in the part of the
    /// domain that a neighbour leaning away from the side leaves there --
    /// c_i(tau) has no meaning, and the factor is the spline's continued:
    /// tau is levelled off, as smoothly as the spline is, within a
    /// quarter of the side's parameter range, so that the spline is
    /// evaluated at most an eighth beyond an end. The factor is positive
    /// whatever tau is, so s stays between 0 and 1 there too.
    ///
    /// For the parabolas that bulge into the domain. A straight side and a
    /// reversed parabola keep the blended s (the confocal parameter of a
    /// reversed parabola jumps on its axis, which runs through the
    /// domain), and so does a side without a calibration
    /// (SideCalibration::applied). reparameterization applies as to any
    /// other s: on a calibrated side g is then a function of the side's
    /// own parameter. foot_softness, arc_length, blend_power and the
    /// deviations are not used.
    Calibrated
  };

  /// How the distance of a point from a hole is measured. All four are 0 on
  /// the edge of the hole, positive outside it and negative inside. u, v are
  /// the coordinates of the point in the frame of the hole -- from its
  /// centre, u along the major axis --, a >= b its semi-axes and
  /// f = u^2 / a^2 + v^2 / b^2 - 1. A circle is the ellipse with a = b.
  enum class HoleDistance {
    /// The distance from the nearest point of the edge. Of an ellipse it is
    /// found by iteration (the root of the foot point's equation, by
    /// bisection).
    Euclidean,
    /// f scaled to about 1 at unit distance outside the hole, as the
    /// implicit equation of a parabola is with Distance::Algebraic: divided
    /// by the mean of its values one unit beyond the four ends of the axes,
    /// ((2 a + 1) / a^2 + (2 b + 1) / b^2) / 2. It grows with the square of
    /// the distance far from the hole.
    Algebraic,
    /// f over the length of its gradient: f / |grad f|,
    /// grad f = (2 u / a^2, 2 v / b^2). The distance next to the edge, half
    /// of it far away. Not finite at the centre.
    AlgebraicGradient,
    /// The "simple radial" distance of the note "A simple radial tavolsag"
    /// (v1.0, 2026): the distance from the osculating circle of the ellipse
    /// at the point E where the hyperbola through the point that has the
    /// foci of the ellipse meets it. With c^2 = a^2 - b^2,
    ///     A^2 = (u^2 + v^2 + c^2 + sqrt((u^2 + v^2 + c^2)^2 - 4 c^2 u^2)) / 2,
    ///     B^2 = A^2 - c^2
    /// (the semi-axes of the confocal ellipse through the point),
    ///     cos t = u / A,  sin t = v / B,  E = (a cos t, b sin t),
    ///     d0 = |X - E| = sqrt((A - a)^2 cos^2 t + (B - b)^2 sin^2 t),
    ///     N = sqrt(b^2 cos^2 t + a^2 sin^2 t),   rho = N^3 / (a b),
    ///     cos phi = ((A - a) b cos^2 t + (B - b) a sin^2 t) / (d0 N),
    ///     d = (d0^2 + 2 rho d0 cos phi) / (sqrt(rho^2 + d0^2 + 2 rho d0 cos phi) + rho).
    /// In closed form, no constant to tune; within a few percent of the
    /// Euclidean distance (the note measures at most 0.1%, 2.0% and 4.8%
    /// for a : b = 2, 5 and 8), and exactly that distance for a circle. Not defined on the segment between the foci
    /// (inside the hole).
    Radial
  };

  /// What a hole counts for in h -- of the sides and of the hole itself --
  /// with d its distance (HoleDistance).
  enum class HoleWeight {
    /// w = 1 / d^2, and h of the hole sqrt(1 - w / sum of all w): the form
    /// of P. Salvi's implementation ("M5" in v1.3 of the note below). (With an exact distance the
    /// weight alone would make h of the hole start level at its edge, hence
    /// the root.)
    Square,
    /// The hole has a partner, as a side has its neighbour ("M6", and the
    /// holes of "M8", of the note "Ellipszis lyukak", v1.4, 2026):
    ///     w = 1 / (d (d + r)),   r = hole_partner * Circle::radius,
    /// and h of the hole 1 - w / sum of all w, without a root. Next to the
    /// hole w is about 1 / (d r), as the weight of a corner is next to one
    /// of its sides, so h starts linearly; far from it w is about 1 / d^2.
    /// With hole_partner = 0: 1 / d^2 without the root (the note's "M3").
    /// The weight goes by the size of d, as 1 / d^2 does: a point of a
    /// domain mesh between an edge of the polygon of a hole and its arc is
    /// just inside the hole, where d is negative.
    Partner
  };

  /// The pullback (ParameterOptions::pullback): for a side i with an h-width
  /// below 1, the far sides count as nearer than they are in h of the side
  /// -- their distances are divided by 1 + pullback * d[i] / L, L the mean
  /// length of the near pieces of the two neighbours of side i. This says
  /// which sides are far.
  enum class FarSides {
    /// All but the side itself and its two neighbours: the form of
    /// P. Salvi's implementation.
    Pullback,
    /// All but the side itself and the two sides on either side of it: the
    /// sides more than two places away around the perimeter, as in "M8" of
    /// the note "Ellipszis lyukak" (v1.4, section 4.2). None in a perimeter
    /// of five sides or fewer. (Of M8 this is the choice of the sides only:
    /// when the pullback acts, its factor and its strength are the same for
    /// both. M8 itself pulls back for every side, with the whole neighbours
    /// in L and a strength of 1; that made h of a long side between two
    /// short ones rise too soon, and is not implemented any more.)
    M8
  };

  /// How the distance of a point from a straight side is measured.
  enum class LineDistance {
    /// The Euclidean distance from the segment: from its line beside the
    /// side, from the nearer end beyond the perpendicular through that
    /// end. Its second derivative jumps across those perpendiculars, and
    /// with it the curvature of a patch, along the two lines, wherever
    /// the domain reaches beyond them (at a corner of more than a quarter
    /// turn). This is the distance of P. Salvi's implementation.
    Segment,
    /// The distance from the line beside the side, blended into the
    /// distance from the end over the quarter turn from the perpendicular
    /// to the line beyond the end: with r the distance from the end and
    /// phi the angle from the perpendicular, r (cos(phi) (1 - w) + w),
    /// w = W(phi / (pi / 2)), W the step of
    /// ParameterOptions::line_blend_order (6 t^5 - 15 t^4 + 10 t^3 by
    /// default) -- the end of a parabola of Distance::Algebraic and
    /// Radial, for a line. As many times continuously differentiable away
    /// from the side as that order says, twice by default; between the
    /// distance from the line and that from the segment.
    Smooth
  };

  /// The distance from a REVERSED parabola (Side::reversed), with
  /// Distance::Algebraic or Radial. See doc/local-parameters.md.
  enum class ReversedDistance {
    /// After the note "Forditott parabola elek" (v1.3, 2026): between the
    /// normals at the two ends of the arc q, its implicit equation over the
    /// length of its gradient, and beyond them the caps of ReversedCap,
    /// ReversedOverlap and ReversedSeam. It follows the Euclidean distance
    /// from the arc, and so has that distance's ridge beyond the centres of
    /// curvature of the arc, where it hardly grows: the blended s of the
    /// neighbouring sides can stall or turn back there.
    Capped,
    /// The distance from a straight side (LineDistance::Smooth, with
    /// ParameterOptions::line_blend_order, whatever line_distance is) in a
    /// picture in which the arc is straight: every point is shifted along
    /// the line through it across the mean of the two end tangents of the
    /// arc, by what takes the arc to its chord, less with the distance from
    /// the arc and not at all from ParameterOptions::reversed_reach on.
    /// Beside the arc it is q as above, to the first order; beyond an end,
    /// q blended into the distance from the end; beyond the reach the
    /// distance from the chord as a straight side, exactly. No ridge, no
    /// caps that overlap, no zone nodes (SimpleDomain::acceptable), and none
    /// of ReversedCap, ReversedOverlap, ReversedSeam is read. Not for arcs
    /// whose ends make more than about 50 degrees with their chord: of those
    /// it is a valid distance (0 on the arc only), but not an even one.
    Straightened
  };

  /// ReversedDistance::Straightened: how the arc goes on beyond its two
  /// ends in the picture (it has to: the points beside the tangents there
  /// are measured from that line, and the parabola itself would curve back
  /// into the domain). Either way the distance is as smooth as
  /// ParameterOptions::line_blend_order says.
  enum class ReversedContinuation {
    /// Into its tangent at the end, within half the chord (in the
    /// coordinate across the fibres). The line leaves the end with the
    /// curvature of the arc and comes back to the tangent, so it bends the
    /// other way in between, more sharply than the arc is curved (1.4 times
    /// for an arc with legs of one length, over twice at the end of the
    /// shorter leg of a skew one): the iso-lines of the distance beside it,
    /// on the outer side of the arc, ripple.
    Tangent,
    /// Its curvature goes to 0 without changing its sign, within a quarter
    /// of the chord, and then it is straight in the direction it has got to:
    /// a few degrees off the tangent (about 6 for an arc with legs of one
    /// length and ends at 30 degrees to the chord). No ripples.
    Faded
  };

  /// ReversedDistance::Capped: what the distance from a reversed parabola is
  /// beyond an end of the arc -- in the half plane past the normal there.
  /// See doc/local-parameters.md.
  enum class ReversedCap {
    /// As beyond the ends of the other sides: the distance of the arc
    /// blended into the distance from the end over the quarter turn from
    /// the normal to the tangent, with the step of
    /// ParameterOptions::parabola_blend_order; and over the next quarter
    /// turn, which a reflex corner has in the domain too, back into the
    /// distance of the arc by a quintic Hermite interpolant.
    Blend,
    /// The caps of the note "Forditott parabola elek" (v1.3, 2026): over
    /// the first quarter turn the distance of the arc at the point of the
    /// same circle about the end at the angle sin(alpha) instead of alpha;
    /// over the next, the quintic Hermite interpolant from there. On the
    /// tangent beyond the end this is about 0.54 of the distance from the
    /// end, where Blend and every other side have that distance itself.
    Sinus
  };

  /// ReversedDistance::Capped: how the distance from a reversed parabola is made of q, its implicit
  /// equation over the length of its gradient, and delta, how far the point
  /// is beyond the strip between the two ends of the arc, across the axis of
  /// the parabola (0 in the strip). In the strip it is q, and on the parabola
  /// continued, where q is 0, delta: that is what delta is for. The note has
  /// sqrt(q^2 + delta^2), whose second derivative jumps on the two lines
  /// where delta sets in -- lines that run through the caps, and so through
  /// the domain.
  enum class ReversedSeam {
    /// The note's value rho = sqrt(q^2 + delta^2) everywhere but in a band
    /// next to the two lines, where it is blended into q:
    /// d = q + (rho - q) S(theta / band), theta = atan2(delta, q), for
    /// theta below ParameterOptions::reversed_band; S the step of
    /// ParameterOptions::parabola_blend_order. Smooth where delta sets in
    /// (the order of S plus two times differentiable), as differentiable
    /// as the order of S where the band ends, and the note's distance
    /// beyond. The band must be narrow: a wide one does what a power does
    /// (see Power).
    Band,
    /// d = (q^p + delta^p)^(1 / p) with p of
    /// ParameterOptions::reversed_delta_power. 2 is the note's. With an
    /// even p above it the distance is p - 1 times differentiable where
    /// delta sets in, but it then hardly depends on the smaller of q and
    /// delta anywhere, not only next to the lines: the blended s of
    /// neighbouring sides can stall where a side is seen from beyond its
    /// end (doc/local-parameters.md).
    Power
  };

  /// ReversedDistance::Capped: what the distance from a reversed parabola is where the caps of its two
  /// ends overlap: beyond the point where the normals at the two ends meet.
  enum class ReversedOverlap {
    /// (1 - w) e0 + w e1 of the values of the two caps all over the overlap,
    /// w = S(a1 / (a0 + a1)), with a_k the distance past the normal line of
    /// end k: the value of the other cap on either normal, and no line or
    /// point in the domain at which two values are prescribed.
    Normals,
    /// The rule of the note "Forditott parabola elek" and its program, by
    /// the quarters of the two caps (see doc/local-parameters.md). Along the
    /// normal of one end beyond its crossing with the tangent of the other
    /// it does not have the value of what is beside it: those crossings, the
    /// zone nodes, must not be in the domain (SimpleDomain::acceptable;
    /// Options::repair_zone_nodes).
    Quarters
  };

  /// What s of a side is brought to on the side itself by
  /// ParameterOptions::reparameterization.
  enum class Reparameterization {
    /// s is left as SideParameter makes it.
    None,
    /// The parameter of the side's own curve (of a parabola its Bezier
    /// parameter, of a straight side the fraction of its length).
    Parabola,
    /// The arc length along the side as a fraction of its length.
    ArcLength,
    /// The parameter of the boundary curve that the side stands for (of
    /// the ribbon): ParameterOptions::ribbon_parameter.
    Ribbon
  };

  /// The function of one variable that re-parameterizes the s of one side:
  /// a cubic B-spline g on [0, 1] with uniform knots (twice continuously
  /// differentiable), g(0) = 0 and g(1) = 1; s becomes g(s).
  struct SideSpline {
    /// The control values of g, at least four (their number less three is
    /// the number of its spans); empty if there is none.
    std::vector<double> coefficients;
    /// Whether the side has one: not if its s does not rise all along the
    /// side from 0 to 1 (then no function of s gives the parameter wanted),
    /// nor if the fit misses the parameter wanted by more than 0.02
    /// somewhere (the s of the side stalls along it: what is wanted there
    /// is a jump). (g itself always rises: control values that the fit
    /// would have fall are tied to their neighbours, and g is level there.)
    bool applied = false;
    /// How far g(s) is, at worst, from the parameter wanted at the samples
    /// of the side it was fitted to (also of a fit that was not taken).
    double residual = 0.0;
    /// g at @p s (taken within [0, 1]).
    double eval(double s) const;
  };

  /// SideParameter::Calibrated: the factor c of one side as a function of
  /// the parameter along it -- its logarithm at 65 evenly spaced
  /// parameters, 0 ... 1, and between them the natural spline through
  /// these: of degree 3 for the order 2 (twice continuously
  /// differentiable), of degree 5 for the orders 3 and 4 (four times), of
  /// degree 7 for 5 and 6 (six times). See
  /// ParameterOptions::calibration_order.
  struct SideCalibration {
    /// log c at t = k / 64, k = 0 ... 64 (at the two ends, where c is the
    /// limit of 0 / 0, taken 1e-6 inside); empty if there is none.
    std::vector<double> values;
    /// Order 2: the second derivatives of the cubic spline at those
    /// parameters. Empty with a higher order.
    std::vector<double> second;
    /// Orders above 2: the spline piece by piece. Piece k, between the
    /// samples k and k + 1, is the polynomial
    ///     sum over r = 0 .. degree of pieces[k (degree + 1) + r] v^r,   v = 64 t - k.
    /// Empty with the order 2.
    std::vector<double> pieces;
    /// Orders above 2: the spline beyond t = 1, where a natural spline of
    /// degree 2m - 1 is a polynomial of degree m - 1:
    ///     sum over r = 0 .. m - 1 of after[r] v^r,   v = 64 (t - 1).
    /// (Below t = 0 it is the first m terms of piece 0.)
    std::vector<double> after;
    /// The order it was made for, 2 ... 6 (ParameterOptions::calibration_order).
    int order = 2;
    /// The degree of the spline: 3, 5 or 7.
    int degree() const;
    /// Whether the side has one: a parabola that bulges into the domain,
    /// with finite values all along.
    bool applied = false;
    /// How far the calibrated s is, at worst, from the parameter of the
    /// side at the parameters half way between the samples (what the
    /// spline leaves).
    double residual = 0.0;
    /// log c at @p t. For t beyond [0, 1]: with the order 2 the first or
    /// the last piece of the cubic carried on; with a higher order the
    /// polynomial that the natural spline is there (the spline is then as
    /// smooth at the two ends as it is at the samples). 0 without values.
    double eval(double t) const;
    /// @p t levelled off beyond [0, 1]: t itself within it; beyond an end
    /// it goes on for a quarter, slowing down, and stays an eighth beyond
    /// the end from there on. @p order times continuously differentiable
    /// (2 ... 6; other values: the nearer of the two): with x the way
    /// beyond the end in quarters, the level is x - I(x) quarters beyond
    /// it, I the integral of the step of the order less one (for the order
    /// 2: x - x^3 + x^4 / 2).
    static double level(double t, int order = 2);
  };

  struct ParameterOptions {
    Distance distance = Distance::Radial;
    HoleDistance hole_distance = HoleDistance::Radial;
    HoleWeight hole_weight = HoleWeight::Partner;
    /// HoleWeight::Partner: r as a multiple of the (mean) radius of the
    /// hole; 0 or more. 1 in the note: smaller, and h of the hole starts
    /// more level at its edge (0: with a level start); larger, and it
    /// starts more steeply and is crowded there.
    double hole_partner = 1.0;
    FarSides far_sides = FarSides::Pullback;
    LineDistance line_distance = LineDistance::Smooth;
    ReversedDistance reversed_distance = ReversedDistance::Capped;
    /// ReversedDistance::Straightened: how far from the arc it still
    /// matters, as a fraction of the length of its control polygon; from
    /// 0.05 to 10 (other values: the nearer of the two). Beyond it the
    /// distance is that of the chord. Never taken as less than what keeps
    /// the picture from folding: 1.25 times the largest slope of the step of
    /// line_blend_order (1.875 for order 2) times the largest shift, which
    /// is about the height of the arc over its chord. Small: the arc is
    /// felt next to itself only, and the iso-lines turn from following it to
    /// following the chord within a short way; large: the ridge of the
    /// Euclidean distance comes back (from about twice the distance at
    /// which the normals of the two ends meet).
    double reversed_reach = 0.75;
    /// ReversedDistance::Straightened: see ReversedContinuation.
    ReversedContinuation reversed_continuation = ReversedContinuation::Tangent;
    ReversedCap reversed_cap = ReversedCap::Blend;
    ReversedOverlap reversed_overlap = ReversedOverlap::Normals;
    /// How q and delta make the distance from a reversed parabola: see
    /// ReversedSeam.
    ReversedSeam reversed_seam = ReversedSeam::Band;
    /// ReversedSeam::Band: the angle of the band, in degrees; from 1 to 90
    /// (other values: the nearer of the two).
    double reversed_band = 6.0;
    /// ReversedSeam::Power: p. Even, from 2 to 8 (other values: the nearest
    /// of these, an odd one the even one above it). 2 is the note's.
    int reversed_delta_power = 4;
    SideParameter side_parameter = SideParameter::Blended;
    /// See SideParameter::Foot; 0 or more (0: t is clamped, which leaves a
    /// bend in s along the end normals of the sides).
    double foot_softness = 0.5;
    /// Foot and Confocal: the parameter along a parabolic side by arc
    /// length. After the soft clamp, t is replaced by the length of the
    /// arc up to t as a fraction of the length of the side
    /// (Side::arcFraction): s then runs evenly along the side, as the
    /// parameter of a boundary curve usually does, where the parabola's
    /// own parameter is slow around its apex and fast along its legs.
    /// ConfocalShepard: the same for its tau, which is not clamped
    /// (Side::arcAlong).
    bool arc_length = false;
    /// Foot and Confocal: the exponent k of the weight of the parameter
    /// along the side,
    ///     lambda = P^k / (P^k + d[i]^(2 k)),  P = d[i-1] d[i+1];
    /// 1 is the form given above. Larger: the parameter of the side holds
    /// farther into the domain and gives way to the blended s more
    /// abruptly near the neighbours; smaller: the reverse. Above 0.
    double blend_power = 1.0;
    /// ConfocalShepard: the exponent p of the distances in the weights
    /// d^-p. Larger: s keeps the value of the nearest of the three sides
    /// farther from it and passes to the next more abruptly; smaller: the
    /// reverse. With p above 1 the lines of constant s leave the side as
    /// the lines of the parameter along it do (the weights of the two
    /// neighbours vanish there with their first derivatives); with 1 they
    /// are turned by the neighbours. Above 0.
    double shepard_power = 2.0;
    /// ConfocalBezier and ConfocalShepard: the sides whose delta is above
    /// this take the confocal form; 0.2 in the note. 1 or more: none does (delta is below
    /// 1); below 0: all of them.
    double deviation_threshold = 0.2;
    /// ConfocalBezier and ConfocalShepard: the delta of every side of the perimeter, as
    /// sideDeviations() gives them for these options. They belong to the
    /// domain, not to a point: computed once and given here, they save
    /// computeParameters computing them at every point, which it does if
    /// this is empty (some thirty distances a side). Of another size than
    /// the number of sides: computeParameters fails.
    std::vector<double> side_deviation;
    /// Only for a side with an h-width below 1: the distances of the far
    /// sides (FarSides: by default the sides
    /// of the perimeter that are neither the side itself nor one of its two
    /// neighbours) are divided by 1 + pullback * d / L, d being the distance
    /// from the side and L the mean length of the two neighbours (of their
    /// near pieces). The far sides then seem nearer the farther the point
    /// is from the side, and h reaches 1 sooner. 0: off. (Not to be
    /// confused with the drawback of the blend functions,
    /// SurfGBS::drawback, which scales h itself in the blends.)
    double pullback = 2.0;
    /// The h-widths taken up gradually. At a width of 1 a neighbour is
    /// whole; just below, it is cut in two, the piece cut off counts as a
    /// side of its own however short it is, and the pullback sets in at its
    /// full value: h jumps. With cut_fade > 0 both come in over the widths
    /// from 1 down to 1 - cut_fade instead. With
    ///     mu = smoothstep((1 - width) / cut_fade), 0 at width 1, 1 from 1 - cut_fade on
    /// (the step of cut_fade_order below),
    /// the sum of the weights is the mean of the sum with the piece cut
    /// off (weight mu) and the sum without it (1 - mu) -- where the
    /// corners the piece has with its two neighbours contribute
    /// 1 / (d_a d_f) + 1 / (d_f d_b), their neighbours' own corner
    /// 1 / (d_a d_b) --, and the pullback is multiplied by the larger mu of
    /// the two widths of the side. The same kind of terms as without, so
    /// as smooth in the point; continuous in the widths. Widths of
    /// 1 - cut_fade and below are as with cut_fade = 0 (the default: off).
    /// From 0 to 1.
    double cut_fade = 0.0;
    /// s of every side of the perimeter re-parameterized, whatever
    /// SideParameter it is: s becomes g(s) with a function g of one
    /// variable per side (SideSpline), fitted so that ON the side itself
    /// g(s) is the parameter chosen here -- the s of the side is sampled
    /// along the side at 65 points, and g is the least-squares fit, with
    /// g(0) = 0 and g(1) = 1, of the parameter wanted there against it.
    /// On the two neighbours s stays 0 and 1 exactly; inside the domain the
    /// lines of constant s are the same lines, with other values. A side
    /// whose s does not rise all along it (the blended s of a side that
    /// turns far can stall or fall back), or whose fit is not close, has
    /// no such function and keeps its s: SideSpline::applied says so. None
    /// by default.
    Reparameterization reparameterization = Reparameterization::None;
    /// The functions of the sides for these options, as sideSplines() gives
    /// them. As side_deviation: they belong to the domain; given here they
    /// save computeParameters fitting them at every point, which it does
    /// if this is empty. Of another size than the number of sides:
    /// computeParameters fails.
    std::vector<SideSpline> side_spline;
    /// SideParameter::Calibrated: how many times continuously
    /// differentiable the factor of a side is as a function of the
    /// confocal parameter, and with it the calibrated s where the
    /// distances and the confocal parameter are as smooth: 2 ... 6 (other
    /// values: the nearer of the two). It sets the degree of the spline
    /// through the samples of log c -- natural splines of an odd degree: 3
    /// for the order 2, 5 for 3 and 4, 7 for 5 and 6 -- and the order of
    /// the levelling of the confocal parameter beyond the ends of the side
    /// (SideCalibration::level). As a rule the spline of a higher degree
    /// also follows log c more closely between the samples
    /// (SideCalibration::residual); next to an end where log c bends
    /// sharply it can follow it a little less closely, since more of its
    /// derivatives are 0 at the ends.
    int calibration_order = 2;
    /// SideParameter::Calibrated: the calibrations of the sides, as
    /// sideCalibrations() gives them. As side_spline: they belong to the
    /// domain; given here they save computeParameters making them at every
    /// point, which it does if this is empty. Of another size than the
    /// number of sides: computeParameters fails.
    std::vector<SideCalibration> side_calibration;
    /// Reparameterization::Ribbon: per side of the perimeter, the parameter
    /// of the boundary curve at parameters of the side's own curve: pairs
    /// {u, parameter}, u rising from 0 to 1 (between them it is taken
    /// linearly). A side without pairs has u itself.
    std::vector<std::vector<std::array<double, 2> > > ribbon_parameter;
    /// The weight of a corner of the perimeter taken by the angle under
    /// which the point sees the corner's two sides. With g[j] the gradient
    /// of the distance from side j at the point -- the direction away from
    /// where the side is nearest --, the corner weights of h become
    ///
    ///     w[j] = C[j] / (d[j-1] d[j]),
    ///     C[j] = 1 - rho[j] (1 - sin^2 (the angle from g[j-1] to g[j])),
    ///     rho[j] = t[j-1] t[j],   t[k] = S[k] / (1 + S[k]),
    ///     S[k] = the sum of (d[k] / d[l])^2 over the sides l that are
    ///            neither k nor one of its two neighbours, and the holes.
    ///
    /// The sine is the factor that the weights of Wachspress's coordinates
    /// have and the formula of h leaves out (there it is the sine of the
    /// corner's own angle; on a convex polygon, beside all its sides, the
    /// angle between the gradients is that angle), squared so that it does
    /// not change its sign at a corner that turns the other way. Far from
    /// a corner its two sides lie in nearly the same direction, and the
    /// corner then counts for little: a side that the point sees from
    /// beyond its end, or across the domain, no longer has the share of a
    /// side that faces the point. t[k] is 0 on side k and near 1 where
    /// another part of the boundary is much nearer than the side; rho then
    /// brings C back to 1 where the point is on one of the corner's two
    /// sides: h on the boundary is what it is without the option, on a
    /// side, at a corner and along the neighbours. (The neighbours of a
    /// side are left out of its S so that t goes to 0 towards the ends of
    /// the side too, and h keeps its gradient at the corners of the
    /// perimeter. A perimeter of three sides without holes, whose
    /// h-widths are all 1, has no such other sides: the option changes
    /// nothing there.) C is 1 as well
    /// where an h-width has cut a side in two (not a corner of the
    /// perimeter; the pieces count as sides in S), and where a gradient
    /// cannot be had. The same weights count in h of the holes. s is not
    /// affected.
    ///
    /// The gradients are those of the distances as ParameterOptions measures
    /// them (before the pullback), taken by central differences over a step
    /// of 3e-5 of the size of the perimeter: h is then as many times
    /// differentiable as the distances are, but with the option its
    /// derivatives of the highest order change within that step where
    /// those of the distances jump -- across the end normals of the sides
    /// and the lines beyond their ends --, so that in effect h has one
    /// continuous derivative less than without the option (a blend order
    /// higher by one makes up for it: line_blend_order, parabola_blend_order).
    /// Five times the distances per point. Off by default.
    bool angle_weighted_corners = false;

    // ---- The smoothness of the blends ----
    // Three of the formulas go over from one expression into another with
    // a step function. Its order k, from 1 to 6 (other values count as the
    // nearer of the two), is the number of its derivatives that vanish at
    // both ends: the step is the polynomial of degree 2k + 1
    //     S_k(t) = t^(k+1) * sum over j = 0..k of (-1)^j C(k+j, j) C(2k+1, k-j) t^j
    // (S_1 = 3 t^2 - 2 t^3, S_2 = 10 t^3 - 15 t^4 + 6 t^5, ...), and what
    // it blends is k times continuously differentiable where the blend
    // starts and ends. A higher order is smoother there and steeper in
    // between: the largest slope of S_k is 1.5, 1.875, 2.19, 2.46, 2.71,
    // 2.93 for k = 1 ... 6.

    /// LineDistance::Smooth: the order of w, the step from the distance
    /// from the line to the distance from the end. The distance is then
    /// k times continuously differentiable off the side.
    int line_blend_order = 2;
    /// Distance::Algebraic and Radial: the order of the step from the
    /// distance of the parabola to the distance from its end, beyond an end
    /// of the arc. (Not the Euclidean distance, which has no blend, nor the
    /// distance behind the chord.)
    int parabola_blend_order = 2;
    /// cut_fade: the order of the smoothstep that mu is; the parameters are
    /// then k times continuously differentiable in an h-width at 1 and at
    /// 1 - cut_fade.
    int cut_fade_order = 1;
  };

  /// A point that is known to lie on the boundary: its distance from that
  /// side is then taken as exactly zero, whatever rounding makes of it, so
  /// that h is exactly 0 there.
  struct On {
    std::size_t loop = 0;  ///< 0: the perimeter
    std::size_t side = 0;  ///< of the perimeter (unused for a hole)
    /// Parameter of the point on its side of the perimeter, in [0, 1]:
    /// sample i of n + 1 is at sampleParameter(side, i, n) -- i / n, unless
    /// the samples of a parabola are at equal arc lengths. 0 and 1 are the corners, which lie
    /// on the neighbouring side as well.
    double u = 0.0;
  };

  /// The sectors of the plane in which the distance from a curve of the
  /// domain (Distance, LineDistance and what goes with them) is formed in
  /// one way: for inspection. See doc/local-parameters.md.
  enum class DistanceZone {
    /// A hole: the distance from its circle or ellipse (HoleDistance),
    /// everywhere.
    Circle,
    /// A straight side, between the perpendiculars through its two ends: the
    /// distance from its line.
    Beside,
    /// A straight side, beyond its start or its end: the distance from the
    /// line blended into the distance from the end (LineDistance::Smooth),
    /// or the distance from the end.
    BeyondStart,
    BeyondEnd,
    /// A parabola, where the distance is that of the arc as it is: for one
    /// that bulges into the domain, what is neither behind its chord nor in
    /// a cap; for a reversed one, between the normals at its two ends
    /// (ReversedDistance::Straightened: between the borders of its two
    /// ends, which leave the arc along those normals). With
    /// Distance::Euclidean (which goes by the nearest point, and has no such
    /// sectors): not past the normal at either end.
    Arc,
    /// A parabola that bulges into the domain, beyond its start or its end
    /// on the domain's side of the tangent there: the distance of the arc
    /// blended into the distance from the end. (With Distance::Euclidean:
    /// past the normal at that end.) Also a reversed parabola with
    /// ReversedDistance::Straightened, beyond the border of that end: q
    /// blended into the distance from the end.
    StartCap,
    EndCap,
    /// A parabola that bulges into the domain: behind its chord, between the
    /// tangents at its two ends continued, where a distance from the chord
    /// is used.
    Behind,
    /// A reversed parabola (ReversedDistance::Capped, as the next three),
    /// beyond one of its ends only: within a quarter
    /// turn of the normal there (the cap of ReversedCap), or beyond that,
    /// behind the tangent (the Hermite interpolant).
    StartInner,
    StartOuter,
    EndInner,
    EndOuter,
    /// A reversed parabola, beyond both of its ends: the two caps blended
    /// (ReversedOverlap).
    Overlap,
    /// A reversed parabola that passes behind the normal at one of its own
    /// ends (a piece cut off a deep arc can): its distance without caps,
    /// everywhere.
    Uncapped
  };
  /// The sector @p point is in for the distance from side @p side of the
  /// perimeter (@p loop = 0) or from hole @p loop - 1 (@p side is not read).
  /// Circle for a loop or side there is not.
  DistanceZone distanceZone(const Vec3& point, std::size_t loop, std::size_t side, const ParameterOptions& options) const;

  /// A line between two sectors of a curve's distance, or one along which
  /// the distance changes its form otherwise.
  struct ZoneSeparator {
    enum class Kind {
      Ray,     ///< from `from` along `direction`, without end
      Line,    ///< through `from` along `direction`, both ways
      Segment  ///< from `from` to `to`
    };
    Kind kind = Kind::Ray;
    Vec3 from = Vec3::Zero(), direction = Vec3::Zero(), to = Vec3::Zero();
    /// Not a border between two of the sectors above: for a reversed
    /// parabola, one of the two lines along its axis through the ends of the
    /// arc, beyond which delta sets in (ReversedSeam), or with
    /// ReversedDistance::Straightened the closed line at the reach, outside
    /// which the distance is that of the chord, and the arc continued beyond
    /// its ends, where the blend into the distance from the end is complete;
    /// for a straight side with LineDistance::Smooth, its line beyond an
    /// end, where that blend is complete.
    bool within = false;
  };
  /// The separators of the sectors of distanceZone() for that curve (none
  /// for a hole).
  std::vector<ZoneSeparator> zoneSeparators(std::size_t loop, std::size_t side, const ParameterOptions& options) const;

  /// What the parameters at a point are formed from, for inspection.
  struct ParameterDetails {
    /// A curve that distances are measured from: side `side` of the
    /// perimeter (loop 0), or its part between the parameters `from` and
    /// `to` of the side where an h-width has cut it; or hole `loop - 1`
    /// (side 0, from 0 to 1).
    struct Entry {
      std::size_t loop = 0, side = 0;
      double from = 0.0, to = 1.0;
      /// The distance of the point from the curve as the formulas take
      /// it: measured the way ParameterOptions::distance (hole_distance) says, zero on the
      /// curve the point is known to be on (On), and for the sides that
      /// the pullback acts on (FarSides) divided by its factor.
      double distance = 0.0;
      /// The weight of the entry as a share of the sum of all weights of
      /// the view: 1 / (d of the entry before * d of the entry) for a
      /// piece of the perimeter (the entry before the first is the last
      /// piece) -- the weight of the corner the piece starts at --, and
      /// 1 / d^2 or 1 / (d (d + r)) for a hole (HoleWeight). On the boundary, where weights are infinite,
      /// the limit of the share.
      double weight = 0.0;
      /// The factor C of the corner the piece starts at (see
      /// ParameterOptions::angle_weighted_corners), which the weight
      /// contains; 1 without the option and for a hole. (With cut_fade,
      /// where a neighbour counts as cut in part: the factor in the
      /// perimeter with the piece cut off, one of those the weight is a
      /// mean over.)
      double corner = 1.0;
    };
    /// The plain distances: distance[j] from side j of the perimeter,
    /// then from the holes in order. The blended s of side i of the
    /// perimeter is distance[i - 1] / (distance[i - 1] + distance[i + 1]).
    std::vector<double> distance;
    /// Only with SideParameter::Foot or Confocal, per side of the perimeter:
    /// the parameter along the side in [0, 1] (after the soft clamp, and by
    /// arc length if that is chosen) and its weight lambda;
    ///     s = (1 - foot_weight) * (the blended s) + foot_weight * foot.
    /// Where the weight is 0 the foot is not computed and given as 0.
    /// With ConfocalBezier: tau, as it is (not brought into [0, 1]), and
    /// the weight w, for the sides that take the confocal form; 0 and 0 for
    /// those that keep the blended s.
    /// With Calibrated, for the sides that take the form: tau, as it is,
    /// and the factor c (0 and 0 for the others, and on a neighbour, where
    /// s is the blended one).
    /// With ConfocalShepard: tau, as it is (by arc length if that is
    /// chosen), and the share of the side's own weight d[i]^-p in the three,
    /// for the sides that take the form (0 and 0 for the others);
    ///     s = foot_weight * foot + (the share of the next side).
    std::vector<double> foot, foot_weight;
    /// views[0][i]: what h of side i of the perimeter is formed from: the
    /// side itself first, then the other pieces of the perimeter in its
    /// direction -- the neighbours cut at the h-widths of side i where
    /// these are below 1 --, then the holes;
    ///     h = 1 - (weight of entry 0 + weight of entry 1).
    /// views[k][0], k >= 1: the same for hole k - 1: the sides of the
    /// perimeter from side 0 on, uncut, then the holes;
    ///     h = 1 - weight of the entry of the hole, or with
    ///     HoleWeight::Square the square root of that.
    std::vector<std::vector<std::vector<Entry> > > views;
  };

  /// The local parameters at @p p: s[0][i], h[0][i] for side i of the
  /// perimeter; s[k][j], h[k][j] for every side j of loop k (hole k - 1)
  /// out of @p hole_sides[k - 1] sides, all of which get the same pair
  /// (the loop is taken as closed, without corners). @p h_width: per side
  /// of the perimeter, the widths towards the previous and the next side,
  /// each in (0, 1]; empty: all 1. @p on: see On. Needs a perimeter of at
  /// least three sides. False if the arguments do not fit the domain (the
  /// pullback, the partner of the holes or the foot softness
  /// negative, a blend power that is not above 0, a cut fade outside [0, 1]
  /// among them) or a
  /// parameter is not finite (s and h are then not to be used). @p details,
  /// if given, receives what the parameters were formed from (complete
  /// only if the function returns true).
  using HWidth = std::array<double, 2>;
  bool computeParameters(const Vec3& p, const std::vector<HWidth>& h_width,
                         const std::vector<std::size_t>& hole_sides,
                         const ParameterOptions& options,
                         std::vector<std::vector<double> >& s,
                         std::vector<std::vector<double> >& h,
                         const On* on = nullptr,
                         ParameterDetails* details = nullptr) const;

  /// SideParameter::ConfocalBezier and ConfocalShepard: how far the blended s of every side of
  /// the perimeter is, on the side itself, from the parameter of the side:
  /// delta[i] = max over t = k / 16, k = 1 ... 15, of
  /// | d[i-1] / (d[i-1] + d[i+1]) - t | at the point t of side i, with the
  /// distances of @p options (those the blended s is formed from: of the
  /// whole sides, whatever the h-widths). In [0, 1). Empty for a perimeter
  /// of fewer than three sides.
  std::vector<double> sideDeviations(const ParameterOptions& options) const;

  /// SideParameter::Calibrated: the calibration of every side of the
  /// perimeter, with the distances of @p options (of the whole sides,
  /// whatever the h-widths; its side_calibration is not read). Empty for a
  /// perimeter of fewer than three sides.
  std::vector<SideCalibration> sideCalibrations(const ParameterOptions& options) const;

  /// ParameterOptions::reparameterization: the function g of every side of
  /// the perimeter for @p options (its side_spline is not read; with
  /// Reparameterization::None, and for a perimeter of fewer than three
  /// sides, nothing).
  std::vector<SideSpline> sideSplines(const ParameterOptions& options) const;
};

/// Whether @p loops bound a domain: every loop is a simple polygon that
/// encloses area, no two loops touch, every hole (loop 1 and up) lies inside
/// loop 0 and outside every other hole. If not, @p why tells what is wrong.
bool isValidDomain(const std::vector<SimpleDomain::Loop>& loops, std::string* why = nullptr);

/// Replaces @p loops by their simplified domain: fit, repair, sample, and a
/// check that the result is still a valid domain whose loops run as before
/// (straightening the sides can make them cross, as can a circle that is
/// wider than the hole it replaces, or an ellipse). If the result is not
/// valid with holes that are ellipses, it is made with all holes as circles
/// instead (the best ellipse of a hole that is no ellipse -- a slot -- is
/// longer than the hole, and than its circle). On failure the loops are
/// left as they are, @p shape is empty and @p why tells the reason (that of
/// the first attempt).
///
/// The repair: a reversed parabola that is not acceptable
/// (SimpleDomain::acceptable, with zone nodes if
/// Options::repair_zone_nodes) is pulled towards its chord -- the middle
/// point M of its arc to C + lambda (M - C), C the middle of the chord --
/// by the largest lambda in [0, 1] with which it is acceptable, found by 24
/// steps of bisection, each with the domain as the side then leaves it; the
/// sides one after another, each with what was repaired before it.
/// @p shape.repairs lists what was done.
bool simplifyDomain(std::vector<SimpleDomain::Loop>& loops, SimpleDomain& shape,
                    const SimpleDomain::Options& options = SimpleDomain::Options(),
                    std::string* why = nullptr);

/// Writes the curves of @p shape as a .dom file (after writeDomain of
/// P. Salvi's SimpleDomain.cpp, github.com/salvipeter/libcdgbs, branch
/// side-params; doc/format_specs/dom_format.txt): a line with the number of
/// sides of the perimeter and the number of holes; then a line per side, in
/// the order of the perimeter -- its degree, 1 or 2, and the x and y of its
/// two ends or of its three Bezier control points --; then a line per hole,
/// in the order of the loops -- the number of its foci and their x and y
/// (1: the centre of a circle; 2: the foci of an ellipse, first the one in
/// the direction of the major axis from the centre), and then the sum of the
/// distances of a point of the curve from them: the radius of a circle,
/// twice the major semi-axis of an ellipse. A hole marked as an ellipse
/// whose semi-axes are equal is written as the circle it is. Numbers have 17
/// significant digits, so that reading them gives the same curves again;
/// the way the loops run and where the samples of a hole start are not in
/// the format. False, with nothing written, if @p shape has no sides or a
/// number in it is not finite; false also if @p out fails.
bool writeDomain(const SimpleDomain& shape, std::ostream& out);

/// The lines, parabolas, circles and ellipses of a simplified domain as GIVEN -- set by
/// hand, say -- in place of the fitted ones. In the plane of the domain (the
/// third coordinates are taken as 0).
struct SimpleDomainGiven {
  struct Side {
    /// A parabolic arc with the three control points below; else the
    /// straight line from the first to the last (the middle one is not read).
    bool parabola = false;
    std::array<Eigen::Vector3d, 3> points{Eigen::Vector3d::Zero(), Eigen::Vector3d::Zero(), Eigen::Vector3d::Zero()};
  };
  struct Hole {
    Eigen::Vector3d center = Eigen::Vector3d::Zero();
    /// Of a circle its radius; of an ellipse one of its semi-axes.
    double radius = 0.0;
    /// Above 0: an ellipse, this its other semi-axis (the larger of the two
    /// is its major one, whichever it is), with the axis of `radius` at the
    /// angle `axis_angle` from the x axis, in radians. Two equal semi-axes:
    /// the circle.
    double other_radius = 0.0;
    double axis_angle = 0.0;
  };
  std::vector<Side> sides;  ///< of the perimeter, in its order
  std::vector<Hole> holes;  ///< holes[k] replaces loop k + 1
};

/// simplifyDomain() with the curves @p given instead of fitted: the samples
/// of @p loops are placed on them as on fitted ones (the corners of the
/// perimeter go where the given sides have them; a hole keeps the direction
/// of its first sample -- as it is seen from the mean of the samples of the
/// loop, the centre of its fitted circle --, and the way it runs; an
/// ellipse that has the axes of the fitted one -- moved, at most -- keeps
/// the eccentric anomaly at which its samples start, so that the fitted
/// curves given again are the fitted domain exactly). What is given must have the
/// sides and holes of @p loops and be finite; every side must have a length
/// and end exactly where the next one begins; a radius must be positive (the
/// other radius of a hole not negative);
/// and the result must be a valid domain whose loops run as before.
/// Otherwise the loops are left as they are, @p shape is empty and @p why
/// tells the reason. A parabola may bulge either way (out of the domain: a
/// reversed one); one whose middle control point is on its chord is taken as
/// the straight line. Reversed parabolas are repaired as fitted ones are, so
/// the curves of @p shape need not be the given ones: @p shape.repairs tells.
/// Of @p options arc_length_samples and repair_zone_nodes have a say;
/// min_ellipse only in that the fitted hole must be an ellipse for the same
/// ellipse given again to be recognized.
bool simplifyDomain(std::vector<SimpleDomain::Loop>& loops, const SimpleDomainGiven& given, SimpleDomain& shape,
                    const SimpleDomain::Options& options = SimpleDomain::Options(),
                    std::string* why = nullptr);

} // namespace libcdgbs
