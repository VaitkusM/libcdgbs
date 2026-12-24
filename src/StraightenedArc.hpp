#pragma once

// SimpleDomain::ReversedDistance::Straightened: the distance of the implicit
// local parameters from a parabola that bulges out of the domain, as the
// distance from a straight side seen in a picture in which the arc is
// straight.
//
// WHY. Whatever follows the Euclidean distance from an arc that the domain
// is in the hollow of has that distance's ridge: beyond the centres of
// curvature of the arc the nearest point jumps, the distance hardly grows
// any more, and the blended s of the neighbouring sides, a quotient of such
// distances, stalls or turns back there. A straight side has no such place.
// So the arc is to matter next to itself only, and far from it the distance
// is to be that of its chord, the straight side between its two ends
// (LineDistance::Smooth).
//
// THE PICTURE. With P0, P1, P2 the control points, c = P2 - P0 the chord and
// a = P0 - 2 P1 + P2: let n be the mean of the two unit end tangents, made a
// unit vector, and
//
//     sigma(P) = n . (P - P0) / (n . c),
//
// which is 0 at P0, 1 at P2 and constant on the lines across n, the FIBRES.
// On the arc sigma = (1 - gamma) t + gamma t^2 with gamma = n . a / (n . c)
// = (l1 - l0) / (l1 + l0), l0 and l1 the lengths of the two legs of the
// control polygon: below 1 in size for every arc, so that every arc is a
// graph over its fibres (over the lines along its axis as well, but those
// are next to useless for an arc that is nearly straight and skew: its axis
// is nearly along it). The point of the arc on the fibre sigma is at
//
//     t = 2 sigma / ((1 - gamma) + sqrt((1 - gamma)^2 + 4 gamma sigma)),
//
// and it is P0 + sigma c - B a_f with the BULGE B = t (1 - t) and
// a_f = a - gamma c, a vector along the fibres. So
//
//     Psi(P) = P + lambda B(sigma(P)) a_f
//
// shifts every fibre along itself, and with lambda = 1 it takes the arc to
// its chord (lambda = 0: nothing moves). Its Jacobian has determinant 1. For
// an arc with legs of one length gamma = 0, the fibres run along the axis
// and B = sigma (1 - sigma).
//
// Beyond the ends (sigma below 0 or above 1) the arc is not continued by
// the parabola, which would curve back into the domain, but made straight,
// in one of two ways (SimpleDomain::ReversedContinuation):
//
//   Tangent: B goes over into the straight line with the slope it has at
//     the end, B = ray + (B - ray) (1 - S(excess / width)), over a width of
//     0.5 in sigma (less where the parabola stops being a graph sooner). The
//     arc then goes on along its own tangent at the end -- which it leaves
//     with its curvature and has to come back to, so that it bends the
//     other way in between, by more than it is curved itself, and the
//     iso-lines beside it show that as ripples.
//   Faded: the second derivative of B, which is -2 / R^3 with R^2 =
//     (1 - gamma)^2 + 4 gamma sigma, goes to 0 over the width without
//     changing its sign: B'' = p(e) (1 - S(e / width)), e the excess and p
//     the Taylor polynomial of the degree order - 1 of what B'' is on the
//     parabola. The arc goes on bending the way it does, less and less, and
//     then straight in the direction it has by then: a few degrees off its
//     tangent at the end (about 6 for an arc with legs of one length). The
//     width is 0.25 in sigma, and at most a quarter of the way to where the
//     parabola stops being a graph. B and its two integrals are polynomials
//     in e.
//
// THE DISTANCE. In the picture, with e1 along the chord and e2 across it:
//
//     f  = e2 . (Psi(P) - P0),      q = f / |grad f|  (lambda held fixed),
//     xi = e1 . (Psi(P) - P0).
//
// Beside the chord the distance is |q|: on the arc itself (lambda = 1) f is
// an implicit equation of the arc, so that is the distance to the first
// order, with a gradient of length 1. Beyond an end v it is, as for a
// straight side,
//
//     |q| (1 - w) + r w,   w = S(atan2(past, |q|) / (pi / 2)),
//
// with r the distance from v as it is, in the plane, and `past` how far the
// point is beyond the border of that end. The border is not the fibre of
// the end but leans over to the normal of the arc there, which is where a
// distance from the arc has its border: with N the unit normal of the
// picture's arc at the end and g = grad xi there,
//
//     past = (+-(xi - xi_end) + L x / sqrt(1 + 4 x^2)) / |g . T|,
//     x = -+(g . N) q / L,   L = |c|,  T across N,
//
// which is the normal line to the first order next to the end, and never
// farther than half the chord from the fibre: the borders of the two ends
// cannot meet, and no point is beyond both. Where q = 0 the lean is 0.
//
// THE FADE. lambda = 1 - S(d1 / H), d1 the distance above with lambda = 1
// and H the REACH: beyond a distance H the arc has gone and the value is
// the distance from the chord (LineDistance::Smooth) and nothing else. H is
// a factor (ParameterOptions::reversed_reach) times the length l0 + l1 of
// the control polygon, and at least 1.25 S'max |a_f| / 4 -- S'max the
// largest slope of the step and |a_f| / 4 the largest shift: lambda falls by
// at most about S'max / H per unit length, and the shift it takes away must
// not outrun the point, or the picture would fold over itself.
//
// WHAT HOLDS. The value is 0 on the arc and nowhere else: f is 0 only where
// Psi(P) is on the line of the chord, which along a fibre happens once, and
// beyond the ends the value is r there. It is as many times continuously
// differentiable off the arc as the order of S says (Tangent: S of one
// order more ends the bulge, as its slope is in |grad f|; with the highest
// order there is no such step, and the value is one time less
// differentiable there. Faded: B is order + 2 times, with every order).
//
// WHAT DOES NOT. The reach has to be above the bulge (or the picture
// folds) and below the distance at which the normals of the two ends meet
// (or the distance has the ridge after all). For an arc whose ends make
// more than about 50 degrees with its chord there is no such reach: the
// value then stops growing along some rays from the ends. It stays a valid
// distance (0 on the arc only), but not a good one.
//
// For any scalar with the arithmetic of a number (SmoothStep.hpp) that
// Eigen takes as one. Internal to the library (src/): not installed.

#include "SmoothStep.hpp"

#include <algorithm>
#include <array>
#include <cmath>

#include <Eigen/Dense>

namespace libcdgbs {

/// The largest slope of the step of an order (smoothStep), which it has at
/// 1/2: (2k + 1)! / (k!^2 4^k) -- 1.5, 1.875, 2.1875, ...
inline double smoothStepMaxSlope(int order) {
  const int k = blendOrder(order);
  double slope = 1.0;
  for (int i = 1; i <= k; ++i) { slope *= double(2 * i + 1) / double(2 * i); }
  return slope;
}

/// What ParameterOptions::reversed_reach is taken as.
inline double straightenedReach(double reach) { return std::isnan(reach) ? 0.75 : std::clamp(reach, 0.05, 10.0); }

template <class T>
class StraightenedArc {
public:
  using Vec = Eigen::Matrix<T, 3, 1>;

  /// @p arc: the control points, in the plane z = 0. @p reach: the factor of
  /// the length of the control polygon (as straightenedReach gives it).
  /// @p order: of the steps.
  /// @p faded: how the arc goes on beyond its ends (see bulgeAt): into its
  /// tangents there (false), or with its curvature faded out (true).
  StraightenedArc(const std::array<Vec, 3>& arc, double reach, int order, bool faded = false)
      : order_(blendOrder(order)), faded_(faded) {
    using std::sqrt;
    start_ = arc[0];
    end_ = arc[2];
    const Vec a = arc[0] - arc[1] * 2.0 + arc[2], chord = arc[2] - arc[0];
    chord_length_ = chord.norm();
    const T l0 = Vec(arc[1] - arc[0]).norm(), l1 = Vec(arc[2] - arc[1]).norm();
    Vec n = (arc[1] - arc[0]) / l0 + (arc[2] - arc[1]) / l1;
    n = n / n.norm();
    const T across = n.dot(chord);
    gamma_ = n.dot(a) / across;
    grad_sigma_ = n / across;
    const Vec shift = a - chord * gamma_;
    e1_ = chord / chord_length_;
    e2_ = Vec(T(-e1_[1]), e1_[0], T(0.0));
    kappa_ = e2_.dot(shift);
    along_ = e1_.dot(shift);
    end_slope_[0] = 1.0 / (1.0 - gamma_);
    end_slope_[1] = -1.0 / (1.0 + gamma_);
    // The bulge ends within 0.5 of sigma beyond an end, and well before the
    // parabola stops being a graph over the fibres (where the root below
    // vanishes: (1 - gamma)^2 / (4 gamma) before the start for a positive
    // gamma, (1 + gamma)^2 / (-4 gamma) past the end for a negative one).
    width_[0] = width_[1] = T(0.5);
    if (gamma_ > 1e-12) {
      const T limit = (1.0 - gamma_) * (1.0 - gamma_) / (4.0 * gamma_) * 0.8;
      if (limit < width_[0]) { width_[0] = limit; }
    }
    if (gamma_ < -1e-12) {
      const T limit = (1.0 + gamma_) * (1.0 + gamma_) / (-4.0 * gamma_) * 0.8;
      if (limit < width_[1]) { width_[1] = limit; }
    }
    if (faded_) {
      // The second derivative of the bulge is -2 / R^3 with R^2 = (1 - gamma)^2
      // + 4 gamma sigma, which is R_e^2 (1 - c e) at an excess e beyond an
      // end: R_e = 1 - gamma, c = 4 gamma / R_e^2 at the start, R_e = 1 +
      // gamma, c = -4 gamma / R_e^2 at the end. Where c is positive the
      // parabola stops being a graph at e = 1 / c, and the curvature is to
      // have gone well before that: within a quarter of the way.
      const T r0 = 1.0 - gamma_, r1 = 1.0 + gamma_;
      curvature_[0] = -2.0 / (r0 * r0 * r0);
      curvature_[1] = -2.0 / (r1 * r1 * r1);
      rate_[0] = 4.0 * gamma_ / (r0 * r0);
      rate_[1] = -4.0 * gamma_ / (r1 * r1);
      for (int k = 0; k < 2; ++k) {
        width_[k] = T(kFadedWidth);
        if (rate_[k] > 1.0) { width_[k] = kFadedWidth / rate_[k]; }
      }
    }
    reach_ = (l0 + l1) * reach;
    const T least = shift.norm() * (1.25 * smoothStepMaxSlope(order_) / 4.0);
    if (reach_ < least) { reach_ = least; }
  }

  /// A point in the picture: q, and how far it is past the border of either
  /// end (not past it: 0 or below; never past both).
  struct Picture {
    T q;
    std::array<T, 2> past;
    /// The end the point is beyond: 0 or 1; -1: beside the arc.
    int beyond() const { return past[1] > 0 ? 1 : past[0] > 0 ? 0 : -1; }
  };
  Picture picture(const Vec& p, const T& lambda) const {
    using std::abs;
    using std::sqrt;
    const Vec d = p - start_;
    T bulge, slope;
    bulgeAt(T(grad_sigma_.dot(d)), bulge, slope);
    Picture result;
    const T f = e2_.dot(d) + lambda * bulge * kappa_;
    result.q = f / Vec(e2_ + grad_sigma_ * (lambda * slope * kappa_)).norm();
    const T xi = e1_.dot(d) + lambda * bulge * along_;
    for (int k = 0; k < 2; ++k) {
      const double way = k == 0 ? -1.0 : 1.0;
      // The normal and the tangent of the picture's arc at the end, and the gradient of xi there.
      Vec normal = e2_ + grad_sigma_ * (lambda * end_slope_[k] * kappa_);
      normal = normal / normal.norm();
      const Vec tangent(normal[1], T(-normal[0]), T(0.0));
      const Vec grad_xi = e1_ + grad_sigma_ * (lambda * end_slope_[k] * along_);
      const T x = -way * grad_xi.dot(normal) * result.q / chord_length_;
      const T from_end = k == 0 ? xi : T(xi - chord_length_);
      result.past[k] = (way * from_end + chord_length_ * x / sqrt(1.0 + 4.0 * x * x)) / abs(grad_xi.dot(tangent));
    }
    return result;
  }

  /// The distance with the arc as far in the picture as @p lambda says.
  T value(const Vec& p, const T& lambda) const {
    using std::abs;
    using std::atan2;
    const Picture at = picture(p, lambda);
    const T size = abs(at.q);
    const int k = at.beyond();
    if (k < 0) { return size; }
    const T r = Vec(p - (k == 0 ? start_ : end_)).norm();
    if (!(r > 0)) { return T(0.0); }
    const T w = smoothStep<T>(T(atan2(at.past[k], size) / (kHalfPi)), order_);
    return size * (1 - w) + r * w;
  }

  /// lambda at @p p: 1 on the arc, 0 from the reach on.
  T fade(const Vec& p) const {
    const T x = value(p, T(1.0)) / reach_;
    if (x >= 1.0) { return T(0.0); }
    return T(1.0 - smoothStep<T>(x, order_));
  }

  /// The distance of @p p from the arc.
  T distance(const Vec& p) const { return value(p, fade(p)); }
  /// q there: beside the arc the distance with a sign, positive on the left of the arc.
  T signedHeight(const Vec& p) const { return picture(p, fade(p)).q; }

  /// H, as a length.
  const T& reach() const { return reach_; }
  /// The point of the fibre @p sigma at which q is 0 with @p lambda: of the
  /// arc (within [0, 1], lambda = 1) or of its continuation.
  Vec onFibre(const T& sigma, const T& lambda) const {
    T bulge, slope;
    bulgeAt(sigma, bulge, slope);
    return start_ + e1_ * (chord_length_ * sigma - lambda * bulge * along_) - e2_ * (lambda * bulge * kappa_);
  }

private:
  static constexpr double kHalfPi = 1.57079632679489661923132169163975144;
  // Faded: the width of sigma over which the curvature goes, and the same as a part of 1 / c.
  static constexpr double kFadedWidth = 0.25;

  // B and its derivative at sigma.
  void bulgeAt(const T& sigma, T& bulge, T& slope) const {
    using std::sqrt;
    const auto inside = [this](const T& x, T& b, T& db) {
      const T t = 2.0 * x / ((1.0 - gamma_) + sqrt((1.0 - gamma_) * (1.0 - gamma_) + 4.0 * gamma_ * x));
      const T u = 1.0 - 2.0 * t;
      b = t * (1.0 - t);
      db = u / (1.0 - gamma_ * u);
    };
    if (!(sigma < 0) && !(sigma > 1)) {
      inside(sigma, bulge, slope);
      return;
    }
    const int k = sigma > 1 ? 1 : 0;
    const T from_end = k == 1 ? T(sigma - 1.0) : sigma;
    const T excess = k == 1 ? from_end : T(-from_end);
    const T ray = end_slope_[k] * from_end;
    if (faded_) {
      // The second derivative of the bulge goes to 0 over the width without
      // changing its sign: it is p(e) (1 - S(e / width)), p the Taylor
      // polynomial of degree order - 1 of what it is on the parabola,
      //
      //     p(e) = B''_end sum of a_i (c e)^i,  a_0 = 1, a_i = a_(i-1) (2i + 1) / (2i),
      //
      // so that the bulge is order + 1 times continuously differentiable at
      // the end, as the step ends it. From the width on the arc goes on
      // straight, in the direction it then has. With x = e / width the two
      // integrals are polynomials: of p alone, and of p S, which is
      // sum of g_i s_j x^(i + j + order + 1), s_j the coefficients of the step.
      const T x = excess >= width_[k] ? T(1.0) : T(excess / width_[k]);
      const auto binomial = [](int n, int m) {
        double c = 1.0;
        for (int i = 1; i <= m; ++i) { c = c * double(n - m + i) / double(i); }
        return c;
      };
      double step[kMaxBlendOrder + 1];
      for (int j = 0; j <= order_; ++j) { step[j] = (j % 2 == 0 ? 1.0 : -1.0) * binomial(order_ + j, j) * binomial(2 * order_ + 1, order_ - j); }
      T first = T(0.0), second = T(0.0); // of p (1 - S), over x: once and twice
      T g = curvature_[k], power = x;    // g_i, and x^(i + 1)
      T high = x;                        // x^(order + 2)
      for (int j = 0; j <= order_; ++j) { high = high * x; }
      double a = 1.0;
      for (int i = 0; i < order_; ++i) {
        if (i > 0) {
          a *= double(2 * i + 1) / double(2 * i);
          g = curvature_[k] * a;
          for (int n = 0; n < i; ++n) { g = g * (rate_[k] * width_[k]); }
          power = power * x;
        }
        T once = T(0.0), twice = T(0.0);
        for (int j = order_; j >= 0; --j) {
          const double n = double(i + j + order_ + 2);
          once = once * x + step[j] / n;
          twice = twice * x + step[j] / (n * (n + 1.0));
        }
        first = first + g * (power / double(i + 1) - high * once);
        second = second + g * (power * x / double((i + 1) * (i + 2)) - high * x * twice);
        high = high * x;
      }
      const double way = k == 1 ? 1.0 : -1.0;
      T extra = second * width_[k] * width_[k];
      if (excess >= width_[k]) { extra = extra + first * width_[k] * (excess - width_[k]); }
      bulge = ray + extra;
      slope = end_slope_[k] + first * width_[k] * way;
      return;
    }
    if (excess >= width_[k]) {
      bulge = ray;
      slope = end_slope_[k];
      return;
    }
    T b, db;
    inside(sigma, b, db);
    // (One order more than the other steps: the slope is in the distance, through |grad f|.)
    const std::array<T, 3> step = smoothStepDerivatives<T>(T(excess / width_[k]), order_ + 1);
    bulge = ray + (b - ray) * (1.0 - step[0]);
    slope = end_slope_[k] + (db - end_slope_[k]) * (1.0 - step[0]) - (b - ray) * (step[1] / width_[k]) * (k == 1 ? 1.0 : -1.0);
  }

  int order_;
  bool faded_;
  std::array<T, 2> curvature_, rate_; // faded: B'' at either end, and c there
  Vec start_, end_, e1_, e2_, grad_sigma_;
  T chord_length_, gamma_, kappa_, along_, reach_;
  std::array<T, 2> end_slope_, width_;
};

} // namespace libcdgbs
