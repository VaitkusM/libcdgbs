// The implicit (side-based) local parameters of a simplified domain:
// SimpleDomain::computeParameters. See SimpleDomain.hpp.
//
// The distance functions and the formulas are P. Salvi's (SimpleDomain.cpp in
// the side-params branch of github.com/salvipeter/libcdgbs), kept as they are
// there; what differs is said where it does.

#include "SmoothStep.hpp"
#include "StraightenedArc.hpp"
#include "libcdgbs/SimpleDomain.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <optional>
#include <variant>

#include <Eigen/Dense>

namespace libcdgbs {

namespace {

using Vec2 = Eigen::Vector2d;
using Vec3 = SimpleDomain::Vec3;
using Segment = std::array<Vec3, 2>;
using Parabola = std::array<Vec3, 3>;
using EdgeCurve = std::variant<Segment, Parabola>;

const double kPi = 3.14159265358979323846264338327950288;

// ---- From the fork, unchanged ---------------------------------------------

// Selects the real root of smallest absolute value
double selectSmallestRoot(const Eigen::VectorXcd &roots, double tol = 1e-9) {
  double best = 0;
  double min_abs = std::numeric_limits<double>::max();
  for (int i = 0; i < roots.size(); ++i)
    if (std::abs(roots[i].imag()) < tol) {
      double r = roots[i].real();
      if (std::abs(r) < min_abs) {
        min_abs = std::abs(r);
        best = r;
      }
    }
  return best;
}

// Solves cN x^N + ... + c1 x + c0 = 0
template<size_t N>
auto generalSolver(const std::array<double, N+1> &coeffs) {
  if (std::abs(coeffs[N]) < 1e-10) {
    if constexpr (N == 1)
      throw std::runtime_error("constant polynomial");
    else {
      std::array<double, N> smaller;
      std::copy(coeffs.begin(), coeffs.begin() + N, smaller.begin());
      return generalSolver<N-1>(smaller);
    }
  }
  Eigen::MatrixXd companion = Eigen::MatrixXd::Zero(N, N);
  for (size_t i = 0; i < N; ++i) {
    if (i > 0)
      companion(i, i - 1) = 1;
    companion(i, N - 1) = -coeffs[i] / coeffs[N];
  }
  Eigen::EigenSolver<Eigen::MatrixXd> es(companion);
  return es.eigenvalues();
}

struct ImplicitConic {
  double A, B, C, D, E, F;
  double eval(double x, double y) const {
    return A * x * x + B * x * y + C * y * y + D * x + E * y + F;
  }
  Vec2 grad(double x, double y) const {
    return { 2 * A * x + B * y + D, 2 * C * y + B * x + E };
  }
  double normeval(double x, double y) const {
    return eval(x, y) / grad(x, y).norm();
  }
  ImplicitConic operator+(const ImplicitConic &c) const {
    return { A + c.A, B + c.B, C + c.C, D + c.D, E + c.E, F + c.F };
  }
  ImplicitConic operator*(double s) const {
    return { A * s, B * s, C * s, D * s, E * s, F * s };
  }
};

// Based on Sederberg'84
auto implicitize(const Parabola &p) {
  Vec3 q0 = p[0], q1 = 2 * (p[1] - p[0]), q2 = p[0] - 2 * p[1] + p[2];
  double a0 = q0[0], a1 = q1[0], a2 = q2[0];
  double b0 = q0[1], b1 = q1[1], b2 = q2[1];
  // A x^2 + B xy + C y^2 + D x + E y + F = 0
  auto A = b2 * b2, B = -2 * a2 * b2, C = a2 * a2;
  auto D = -2 * a0 * b2 * b2 + a1 * b1 * b2 - a2 * b1 * b1 + 2 * a2 * b0 * b2;
  auto E = -2 * b0 * a2 * a2 + b1 * a1 * a2 - b2 * a1 * a1 + 2 * b2 * a0 * a2;
  Eigen::Matrix4d m;
  m << a2, a1, a0, 0,
        0, a2, a1, a0,
       b2, b1, b0, 0,
        0, b2, b1, b0;
  auto F = m.determinant();
  return ImplicitConic{A, B, C, D, E, F};
}

Vec3 evalEdgeCurve(const EdgeCurve &c, double u) {
  if (std::holds_alternative<Segment>(c)) {
    const auto &p = std::get<Segment>(c);
    return p[0] * (1 - u) + p[1] * u;
  }
  const auto &p = std::get<Parabola>(c);
  return p[0] * (1 - u) * (1 - u) + p[1] * 2 * (1 - u) * u + p[2] * u * u;
}

double edgeLength(const EdgeCurve &curve) {
  if (std::holds_alternative<Segment>(curve)) {
    const auto &p = std::get<Segment>(curve);
    return (p[1] - p[0]).norm();
  }
  const auto &p = std::get<Parabola>(curve);
  Vec3 A = p[0] - p[1] * 2 + p[2], D = p[1] - p[0];
  auto a = A.dot(A), b = A.dot(D) * 2, c = D.dot(D);
  if (std::abs(a) < 1e-8)
    return 2 * std::sqrt(c);

  double disc = 4 * a * c - b * b;
  auto F = [&](double t) {
    double q = a * t * t + b * t + c;
    double s = std::sqrt(q);
    return (2 * a * t + b) * s / (4 * a)
      + disc / (8 * a * std::sqrt(a))
      * std::log(2 * std::sqrt(a) * s + 2 * a * t + b);
  };
  return 2 * (F(1) - F(0));
}

double eucLineDistance(const Vec3 &p, const Segment &edge, bool infinite) {
  auto t = (edge[1] - edge[0]).normalized();
  auto dev = p - edge[0];
  auto d = (dev - t * dev.dot(t)).norm();
  if (infinite)
    return d;
  if (t.dot(p - edge[0]) < 0)
    return dev.norm();
  if (t.dot(p - edge[1]) > 0)
    return (p - edge[1]).norm();
  return d;
}

// SimpleDomain::LineDistance::Smooth: the distance of p from a straight
// side, twice continuously differentiable away from the side.
//
// Beside the side (between the perpendiculars through its ends) it is the
// distance from its line. Beyond an end v it is, with r the distance from v
// and phi the angle of p - v from the perpendicular there (0 on the
// perpendicular, a quarter turn on the line beyond the end),
//
//     r (cos(phi) (1 - w) + w),    w = W(phi / (pi / 2)),
//     W the step of the given order (smoothStep; 6 t^5 - 15 t^4 + 10 t^3 for 2)
//
// that is the distance from the line (r cos(phi)) blended into the distance
// from the end (r). This is computeCapDistance, the end of a parabola,
// with the line in place of the parabola: there d_alg = r cos(phi) and
// d_r = r, and d_alg (1 - w) + d_r w (1 - w) + r w^2 is the expression above.
//
// With the order 2: W has two vanishing derivatives at 0 and at 1, so the
// value agrees with the distance from the line to the fourth order at the
// perpendicular, and with r to the second order at the line beyond the
// end, where the two sides of the line mirror each other: the second
// derivatives are continuous everywhere but on the side itself. With the
// order k: to the order k + 2 at the perpendicular, and to the order k at
// the line beyond the end (k + 1 for an odd k: the first term there is in
// the power k + 1 of the distance from that line, which is smooth across
// it if the power is even). (The distance from the
// segment, eucLineDistance, is r beyond the perpendicular: its second
// derivative across the perpendicular jumps from 0 to 1 / r.) The value is
// between the distance from the line and that from the segment, and 0 only
// on the side.
//
// The angle is taken with atan2, not as the acos of the cosine, which has
// no derivative at the perpendicular. With the order 2, the third derivative across the line
// beyond an end jumps: with y the distance from that line the value is
// r - 10 (2 / pi)^3 |y|^3 / r^2 + ..., so by 120 (2 / pi)^3 / r^2, about 31 / r^2.
double smoothLineDistance(const Vec3 &p, const Segment &edge, int order) {
  const Vec3 t = (edge[1] - edge[0]).normalized();
  const Vec3 from_start = p - edge[0], from_end = p - edge[1];
  const double along_start = t.dot(from_start), along_end = t.dot(from_end);
  // The distance from the line, as the size of a signed distance: the norm
  // of the part of p - a across the line has the same value, but as a
  // square root at 0 its derivatives are lost to rounding near the line
  // beyond an end, where this one is needed. (The domain is in the plane z = 0.)
  const Vec3 n(-t[1], t[0], 0.0);
  const double across = std::abs(n.dot(from_start));
  const bool before = along_start < 0, after = along_end > 0;
  if (!before && !after) { return across; }
  const double beyond = before ? -along_start : along_end; // how far past the end, along the line
  const double r = (before ? from_start : from_end).norm();
  if (!(r > 0)) { return 0.0; }
  const double phi = std::atan2(beyond, across);
  const double u = phi / (kPi / 2);
  const double w = smoothStep<double>(u, order);
  return across * (1 - w) + r * w;
}

double eucParabolaDistance(const Vec3 &p, const Parabola &edge, bool infinite) {
  auto A = edge[0] - 2 * edge[1] + edge[2];
  auto B = 2 * (edge[1] - edge[0]);
  auto C = edge[0];
  auto D = C - p;

  auto c0 = B.dot(D);
  auto c1 = B.dot(B) + 2 * A.dot(D);
  auto c2 = 3 * A.dot(B);
  auto c3 = 2 * A.dot(A);

  double t = selectSmallestRoot(generalSolver<3>({c0, c1, c2, c3}));
  if (infinite)
    return (p - evalEdgeCurve(edge, t)).norm();
  return (p - evalEdgeCurve(edge, std::clamp(t, 0.0, 1.0))).norm();
}

double computeCapDistance(const Vec3 &p, const std::function<double(double,double)> &C,
                          const Vec3 &v, const Vec3 &n, int order) {
  // (ParameterOptions::parabola_blend_order; 2, the quintic, is the fork's.)
  const auto w = [order](double t) { return smoothStep<double>(t, order); };

  auto r = (p - v).norm();
  Vec3 p_r = v + n * r;
  auto phi = std::acos(std::clamp(n.dot((p - v) / r), -1.0, 1.0));
  auto d_r = std::abs(C(p_r[0], p_r[1]));
  auto d_alg = std::abs(C(p[0], p[1]));
  auto wt = w(phi / (kPi / 2));
  auto d = d_alg * (1 - wt) + d_r * wt * (1 - wt) + r * wt * wt;
  return d;
}

double computeConnectingDistance(const Vec3 &p,
                                 const Vec3 &vl, const Vec3 &vr,
                                 const Vec3 &tl, const Vec3 &tr,
                                 const Vec3 &nl, const Vec3 &nr,
                                 const Vec3 &b, const Vec3 &bn) {
  // Segment ("hippodrome") distance
  auto t = b.dot(p - vl) / b.dot(b);
  auto c = std::abs(bn.dot(p - vl)), d = c;
  if (t < 0)
    d = (p - vl).norm();
  else if (t > 1)
    d = (p - vr).norm();

  if (tl.dot(b) < 0) {
    // Left side under base
    auto u = -tl.normalized().dot(p - vl);
    auto al = -nl.dot(p - vl), ar = -nl.dot(p - vr);
    auto w = 1.0 / (1 + al * al * (1 / (ar * ar) + 1 / (c * c)));
    return d * (1 - w) + u * w;
  }

  if (tr.dot(b) < 0) {
    // Right side under base
    auto u = tr.normalized().dot(p - vl);
    auto al = -nl.dot(p - vl), ar = -nl.dot(p - vr);
    auto w = 1.0 / (1 + ar * ar * (1 / (al * al) + 1 / (c * c)));
    return d * (1 - w) + u * w;
  }

  // Normal case
  return d;
}

namespace bezier_parabola {

  inline double cross2D(const Eigen::Vector2d& a, const Eigen::Vector2d& b) {
    return a.x() * b.y() - a.y() * b.x();
  }

  // Solves a * t^2 + b * t + c = 0 for real roots.
  inline std::vector<double> solveQuadratic(double a, double b, double c, double eps = 1e-12) {
    std::vector<double> roots;
    if (std::abs(a) <= eps) {
      if (std::abs(b) > eps) {
        roots.push_back(-c / b);
      }
      return roots;
    }
    double disc = b * b - 4.0 * a * c;
    if (disc < -eps) {
      return roots;
    }
    if (disc < 0.0) {
      disc = 0.0;
    }
    double sqrt_disc = std::sqrt(disc);
    roots.push_back((-b - sqrt_disc) / (2.0 * a));
    if (sqrt_disc > eps) {
      roots.push_back((-b + sqrt_disc) / (2.0 * a));
    }
    return roots;
  }

  inline Eigen::Vector2d computeFocus(const Eigen::Vector2d& p0,
                                      const Eigen::Vector2d& p1,
                                      const Eigen::Vector2d& p2) {
    Eigen::Vector2d d0 = p0 - p1;
    Eigen::Vector2d d2 = p2 - p1;
    Eigen::Vector2d w = p0 - 2.0 * p1 + p2;
    double denom = w.squaredNorm();
    return p1 + (d2.squaredNorm() * d0 + d0.squaredNorm() * d2) / denom;
  }

  // Finds parameter t where segment [segStart, segEnd] intersects B(t) = c0 + c1*t + c2*t^2.
  inline std::optional<double> intersectSegmentWithParabola(const Eigen::Vector2d& c0,
                                                            const Eigen::Vector2d& c1,
                                                            const Eigen::Vector2d& c2,
                                                            const Eigen::Vector2d& segStart,
                                                            const Eigen::Vector2d& segEnd) {
    Eigen::Vector2d dir = segEnd - segStart;
    double dir_len_sq = dir.squaredNorm();
    if (dir_len_sq <= 1e-24) {
      return std::nullopt;
    }

    // (c0 - segStart + c1*t + c2*t^2) x dir = 0
    double qa = cross2D(c2, dir);
    double qb = cross2D(c1, dir);
    double qc = cross2D(c0 - segStart, dir);

    auto roots = solveQuadratic(qa, qb, qc);

    double best_t = 0.0;
    double best_score = std::numeric_limits<double>::infinity();
    bool found = false;

    for (double t : roots) {
      Eigen::Vector2d pt = c0 + c1 * t + c2 * (t * t);
      double s = (pt - segStart).dot(dir) / dir_len_sq;
      if (s >= -1e-7 && s <= 1.0 + 1e-7) {
        // Prefer t inside [0, 1] if two roots happen to lie on the segment.
        double outside_t = (t < 0.0) ? -t : (t > 1.0 ? t - 1.0 : 0.0);
        double score = outside_t * 1e6 + std::abs(s - 0.5);
        if (!found || score < best_score) {
          found = true;
          best_score = score;
          best_t = t;
        }
      }
    }

    return found ? std::optional<double>(best_t) : std::nullopt;
  }

  inline Eigen::Vector2d osculatingCenter(const Eigen::Vector2d& c0,
                                          const Eigen::Vector2d& c1,
                                          const Eigen::Vector2d& c2,
                                          double t) {
    Eigen::Vector2d pos = c0 + c1 * t + c2 * (t * t);
    Eigen::Vector2d vel = c1 + 2.0 * c2 * t;
    Eigen::Vector2d acc = 2.0 * c2;

    double cross_va = cross2D(vel, acc);
    if (std::abs(cross_va) <= 1e-18) {
      return pos;
    }

    Eigen::Vector2d normal_dir(-vel.y(), vel.x());
    return pos + (vel.squaredNorm() / cross_va) * normal_dir;
  }

  // Computes distance from q to the closest intersection of segment [center, q]
  // with the quadratic Bezier parabola (assuming z == 0 for p and q).
  inline double distanceFromQToClosestIntersection(const std::array<Eigen::Vector3d, 3>& p,
                                                   const Eigen::Vector3d& q) {
    Eigen::Vector2d p0 = p[0].head<2>();
    Eigen::Vector2d p1 = p[1].head<2>();
    Eigen::Vector2d p2 = p[2].head<2>();
    Eigen::Vector2d q2 = q.head<2>();

    Eigen::Vector2d focus = computeFocus(p0, p1, p2);

    // Power-basis coefficients: B(t) = c0 + c1*t + c2*t^2
    Eigen::Vector2d c0 = p0;
    Eigen::Vector2d c1 = 2.0 * (p1 - p0);
    Eigen::Vector2d c2 = p0 - 2.0 * p1 + p2;

    auto t0_opt = intersectSegmentWithParabola(c0, c1, c2, focus, q2);
    if (!t0_opt.has_value()) {
      return std::numeric_limits<double>::quiet_NaN(); // no focal intersection
    }

    Eigen::Vector2d osc_center = osculatingCenter(c0, c1, c2, *t0_opt);

    // Intersect segment [osc_center, q2] with the parabola
    Eigen::Vector2d dir = q2 - osc_center;
    double dir_len_sq = dir.squaredNorm();
    if (dir_len_sq <= 1e-24) {
      return std::numeric_limits<double>::quiet_NaN(); // no osculating circle intersection
    }

    auto roots = solveQuadratic(cross2D(c2, dir),
                                cross2D(c1, dir),
                                cross2D(c0 - osc_center, dir));

    double min_dist = std::numeric_limits<double>::infinity();
    for (double t : roots) {
      Eigen::Vector2d pt = c0 + c1 * t + c2 * (t * t);
      double s = (pt - osc_center).dot(dir) / dir_len_sq;
      if (s >= -1e-7 && s <= 1.0 + 1e-7) {
        min_dist = std::min(min_dist, (q2 - pt).norm());
      }
    }

    if (!std::isfinite(min_dist)) {
      return std::numeric_limits<double>::quiet_NaN(); // no finite root
    }
    return min_dist;
  }

} // namespace bezier_parabola

double tomiParabolaDistance(const Vec3 &p, const Parabola &edge, bool radial, int order) {
  // Compute important quantities
  auto vl = edge[0], vr = edge[2];
  auto tl = edge[1] - edge[0], tr = edge[2] - edge[1];
  Vec3 nl(-tl[1], tl[0], 0); nl.normalize();
  Vec3 nr(-tr[1], tr[0], 0); nr.normalize();
  Vec3 b = vr - vl, bn(-b[1], b[0], 0); bn.normalize();

  std::function<double(double,double)> F;
  if (radial)
    F = [&](double x, double y) {
      return bezier_parabola::distanceFromQToClosestIntersection(edge, {x, y, 0});
    };
  else {
    auto C = implicitize(edge);
    // Scale the algebraic distance so that the point 1 unit from the center gives 1
    Vec3 tm = edge[2] - edge[0];
    Vec3 nm(-tm[1], tm[0], 0); nm.normalize();
    auto pm = edge[0] / 4 + edge[1] / 2 + edge[2] / 4 + nm;
    auto pl = edge[0] + nl, pr = edge[2] + nr;
    C = C * (3.0 / (C.eval(pl[0], pl[1]) + C.eval(pm[0], pm[1]) + C.eval(pr[0], pr[1])));
    F = [=](double x, double y) { return C.eval(x, y); };
  }

  // Lower region
  if (bn.dot(edge[1] - vl) * bn.dot(p - vl) < 0 && // "below" the parabola base
      nl.dot(p - vl) < 0 && nr.dot(p - vr) < 0)
    return computeConnectingDistance(p, vl, vr, tl, tr, nl, nr, b, bn);

  // Left line
  if (tl.dot(p - vl) < 0 && nl.dot(p - vl) >= 0)
    return computeCapDistance(p, F, vl, nl, order);

  // Right line
  if (tr.dot(p - vr) > 0 && nr.dot(p - vr) >= 0)
    return computeCapDistance(p, F, vr, nr, order);

  // Inside normal region
  return std::abs(F(p[0], p[1]));
}

// ---- Reversed parabolas ----------------------------------------------------
//
// A parabola that bulges out of the domain, so that the domain is in its
// hollow (SimpleDomain::Side::reversed): after the note "Forditott parabola
// elek" (v1.3, 2026) and the function distToEdgeAlgebraic0 of ContourExplorer
// v5.67 that it describes. The distances above are not made for such an arc:
// the pole of the radial one is in the domain, and the continuation of the
// parabola beyond its ends, where the implicit equation vanishes as well,
// curves into the domain.

// With the domain to the left: T0 x T1 >= 0.
bool isReversed(const Parabola& edge) {
  const Vec3 t0 = edge[1] - edge[0], t1 = edge[2] - edge[1];
  return t0[0] * t1[1] - t0[1] * t1[0] >= 0;
}

inline Vec2 perp(const Vec2& a) { return Vec2(-a[1], a[0]); }

// The even power p that ParameterOptions::reversed_delta_power stands for.
int deltaPower(int power) {
  const int p = std::clamp(power, 2, 8);
  return p + p % 2;
}

// How ReversedParabola makes its distance of q and delta: what
// SimpleDomain::ReversedSeam and the options that go with it say.
struct ReversedSeamOptions {
  bool by_band = true;
  double band = 6.0 * kPi / 180;   // in radians
  int power = 4;                   // 2, 4, 6 or 8
  int order = 2;                   // of the step of the band

  ReversedSeamOptions() = default;
  explicit ReversedSeamOptions(const SimpleDomain::ParameterOptions& options)
      : by_band(options.reversed_seam == SimpleDomain::ReversedSeam::Band),
        band(std::clamp(std::isnan(options.reversed_band) ? 6.0 : options.reversed_band, 1.0, 90.0) * kPi / 180),
        power(deltaPower(options.reversed_delta_power)),
        order(options.parabola_blend_order) {}
};

// The distance of a reversed parabola as it is between the normals at its
// two ends (zone 0), a function of the whole plane, made of
//
//     q = f / |grad f|    and    delta
//
// f(X) = (a_perp . e)^2 + D (b_perp . e), e = X - v0, D = a_perp . b is the
// implicit equation of the arc v0 + b t + a t^2; f / |grad f| is the
// distance to the first order next to the arc (so no scale is fitted), and
// the gradient vanishes nowhere. delta is how far X is, across the axis of
// the parabola, beyond the strip between the two ends of the arc: it is
// what keeps the distance from vanishing on the parabola continued, where
// the distance is delta. In the strip the distance is q. Off it
// (SimpleDomain::ReversedSeam):
//
//  - Band: rho = sqrt(q^2 + delta^2), the note's value, but for
//    theta = atan2(delta, q) below the band q + (rho - q) S(theta / band).
//    The second derivative of rho jumps where delta sets in; this is flat
//    there, and rho from the end of the band on.
//  - Power: (q^p + delta^p)^(1 / p). p = 2 is rho; an even p above it is
//    p - 1 times differentiable where delta sets in and smooth through the
//    parabola continued (q^p is a power of f^2).
struct ReversedParabola {
  Vec2 v0, ap, bp, across;
  double D, apap, apbp, bpbp, low, high;
  ReversedSeamOptions seam;

  ReversedParabola(const Parabola& edge, const ReversedSeamOptions& seam_options) : seam(seam_options) {
    v0 = edge[0].head<2>();
    const Vec2 v1 = edge[2].head<2>(), p1 = edge[1].head<2>();
    const Vec2 a = v0 - 2.0 * p1 + v1, b = 2.0 * (p1 - v0);
    ap = perp(a);
    bp = perp(b);
    D = ap.dot(b);
    apap = ap.squaredNorm();
    apbp = ap.dot(bp);
    bpbp = bp.squaredNorm();
    // (Across the axis, whose direction is a: the coordinate is linear in the parameter of the arc.)
    across = ap / std::sqrt(apap);
    const double x0 = across.dot(v0), x1 = across.dot(v1);
    low = std::min(x0, x1);
    high = std::max(x0, x1);
  }

  double at(const Vec2& X) const {
    const Vec2 e = X - v0;
    const double A = ap.dot(e), f = A * A + D * bp.dot(e);
    const double g2 = 4 * A * A * apap + 4 * A * D * apbp + D * D * bpbp;
    const double q = std::abs(f) / std::sqrt(g2);
    const double x = across.dot(X);
    // (Between the two lines: the size of f / |grad f| as it is.)
    const double delta = x < low ? low - x : x > high ? x - high : 0.0;
    if (!(delta > 0)) { return q; }
    if (seam.by_band) {
      const double rho = std::sqrt(q * q + delta * delta), theta = std::atan2(delta, q);
      if (!(theta < seam.band)) { return rho; }
      return q + (rho - q) * smoothStep<double>(theta / seam.band, seam.order);
    }
    if (seam.power == 2) { return std::sqrt(q * q + delta * delta); }
    return std::pow(std::pow(q, seam.power) + std::pow(delta, seam.power), 1.0 / seam.power);
  }

  // The distance on the circle of radius r about v, as a function of the
  // angle: of at(v + r (cos(angle) n + sin(angle) t)), the value and the
  // first and second derivatives by the angle.
  std::array<double, 3> around(const Vec2& v, const Vec2& n, const Vec2& t, double r, double angle) const {
    const double c = std::cos(angle), s = std::sin(angle);
    const Vec2 offset = r * (c * n + s * t);          // P - v
    const Vec2 first = r * (-s * n + c * t);          // P'
    const Vec2 second = -offset;                      // P''
    const Vec2 e = v + offset - v0;
    const double A = ap.dot(e), A1 = ap.dot(first), A2 = ap.dot(second);
    const double B = bp.dot(e), B1 = bp.dot(first), B2 = bp.dot(second);
    const double f = A * A + D * B, f1 = 2 * A * A1 + D * B1, f2 = 2 * A1 * A1 + 2 * A * A2 + D * B2;
    const double g = 4 * A * A * apap + 4 * A * D * apbp + D * D * bpbp;
    const double g1 = 8 * A * A1 * apap + 4 * A1 * D * apbp;
    const double g2 = 8 * (A1 * A1 + A * A2) * apap + 4 * A2 * D * apbp;
    // Q = f^2 / g
    const double u = f * f, u1 = 2 * f * f1, u2 = 2 * f1 * f1 + 2 * f * f2;
    const double Q = u / g, Q1 = (u1 - Q * g1) / g, Q2 = (u2 - 2 * Q1 * g1 - Q * g2) / g;
    const double x = across.dot(v + offset), x1 = across.dot(first), x2 = across.dot(second);
    double delta = 0, delta1 = 0, delta2 = 0;
    if (x < low) {
      delta = low - x;
      delta1 = -x1;
      delta2 = -x2;
    } else if (x > high) {
      delta = x - high;
      delta1 = x1;
      delta2 = x2;
    }
    if (seam.by_band || seam.power == 2 || !(delta > 0)) {
      // rho = sqrt(Q + delta^2) (q itself in the strip).
      const double E = Q + delta * delta, E1 = Q1 + 2 * delta * delta1, E2 = Q2 + 2 * delta1 * delta1 + 2 * delta * delta2;
      const double rho = std::sqrt(E);
      if (!(rho > 0)) { return {0.0, 0.0, 0.0}; }
      const double rho1 = E1 / (2 * rho), rho2 = E2 / (2 * rho) - E1 * E1 / (4 * rho * rho * rho);
      const double q = std::sqrt(Q);
      const double theta = seam.by_band && delta > 0 && q > 0 ? std::atan2(delta, q) : seam.band;
      if (!(theta < seam.band)) { return {rho, rho1, rho2}; }
      // In the band: q + (rho - q) S(theta / band).
      const double q1 = Q1 / (2 * q), q2 = Q2 / (2 * q) - Q1 * Q1 / (4 * q * q * q);
      const double cross = q * delta1 - delta * q1;                    // theta' = cross / E
      const double theta1 = cross / E;
      const double theta2 = ((q * delta2 - delta * q2) * E - cross * E1) / (E * E);
      const std::array<double, 3> S = smoothStepDerivatives<double>(theta / seam.band, seam.order);
      const double u1 = theta1 / seam.band, u2 = theta2 / seam.band;
      return {q + (rho - q) * S[0], q1 + (rho1 - q1) * S[0] + (rho - q) * S[1] * u1,
              q2 + (rho2 - q2) * S[0] + 2 * (rho1 - q1) * S[1] * u1 + (rho - q) * (S[2] * u1 * u1 + S[1] * u2)};
    }
    // E = Q^k + delta^p, k = p / 2 (Q = q^2), and d = E^(1 / p).
    const int power = seam.power;
    const int k = power / 2;
    const double Qk2 = std::pow(Q, k - 2), Qk1 = Qk2 * Q;
    const double P = Qk1 * Q, P1 = k * Qk1 * Q1, P2 = k * (k - 1) * Qk2 * Q1 * Q1 + k * Qk1 * Q2;
    const double dp2 = std::pow(delta, power - 2), dp1 = dp2 * delta;
    const double R = dp1 * delta, R1 = power * dp1 * delta1, R2 = power * (power - 1) * dp2 * delta1 * delta1 + power * dp1 * delta2;
    const double E = P + R, E1 = P1 + R1, E2 = P2 + R2;
    const double d = std::pow(E, 1.0 / power), inverse = 1.0 / power;
    return {d, d * inverse * E1 / E, d * (inverse * E2 / E + inverse * (inverse - 1) * E1 * E1 / (E * E))};
  }
};

// The distance of p from a reversed parabola (the domain to the left).
//
// Between the normals at the two ends: ReversedParabola::at. Beyond an end
// v -- in the half plane past the normal there, the "cap" of v -- with r the
// distance from v and alpha the angle from the normal N into the domain
// towards the tangent t away from the arc:
//
//  - the inner quarter, alpha in [0, 90 degrees].
//    ReversedCap::Sinus (the note's): the value of at() at the point of the
//    same circle about v at the angle sin(alpha). At the normal that is the
//    point itself, to the second order.
//    ReversedCap::Blend (as computeCapDistance, the cap of the other
//    parabolas): d (1 - w) + d_R w (1 - w) + r w^2, w = S(alpha / 90
//    degrees), with d = at() of the point and d_R = at() of the point of
//    the circle on the normal: the distance from the end, r, on the tangent;
//  - the outer quarter, alpha in [90, 180 degrees], which is in the domain
//    as well where the corner at v is reflex: the quintic Hermite
//    interpolant, in alpha, between the inner quarter at 90 degrees --
//    Sinus: value G(1), slope 0, second derivative -G'(1), with G(phi) the
//    value of at() at the angle phi; Blend: value r, slope 0, second
//    derivative S''(1) (2 r - d - d_R) per quarter turn squared, which is 0
//    unless the order of S is 1 -- and at() itself at 180 degrees, which is
//    what there is beyond: value, slope and second derivative. The
//    derivatives are exact (the note has central differences);
//  - where the caps of both ends overlap -- beyond the point where the two
//    normals meet --, (1 - w) e0 + w e1 of the values of the two caps.
//    ReversedOverlap::Normals: w = S(a1 / (a0 + a1)) with a_k the distance
//    past the normal line of v_k, all over the overlap: on the normal of
//    either end the value of the other cap, which is what there is beside
//    it. Each cap is one twice differentiable function over its half
//    plane, so this is one too; where the normals meet w has no limit, but
//    both caps are the distance between the normals there to the second
//    order.
//    ReversedOverlap::Quarters (the note's): in both inner quarters
//    w = S(A1 / (A0 + A1)), A_k = s_k u_k, with s_k = |(p - v_k) . T_k|
//    (T_k as it is, not of unit length) from the normal of v_k and u_k the
//    distance from its tangent; in one inner quarter only, the value of
//    that cap; in both outer quarters the same blend with A0 = s0 u1,
//    A1 = s1 u0. Along the normal ray of one end, beyond where it meets
//    the tangent ray of the other, this is the cap's own value and not
//    what is beside it: SimpleDomain::acceptable, which simplifyDomain()
//    sees to on request.
//    S: the step of `order` (ParameterOptions::parabola_blend_order; 2,
//    the quintic, is the note's).
//
// All this takes what is past the normal line of an end as beyond that end
// of the arc. An arc that passes behind the normal at one of its own ends
// (T_k . h < 0 with h the chord: SimpleDomain::behindNormal) has part of
// itself there, where a cap does not vanish; it has the distance between
// the normals everywhere, without caps. (simplifyDomain() leaves no side
// like that; a piece that an h-width cuts off a side can be one.)
double reversedParabolaDistance(const Vec3& p, const Parabola& edge, int order, bool sinus, bool by_normals, const ReversedSeamOptions& seam) {
  const ReversedParabola curve(edge, seam);
  const Vec2 X = p.head<2>(), v0 = edge[0].head<2>(), p1 = edge[1].head<2>(), v1 = edge[2].head<2>();
  const Vec2 T0 = p1 - v0, T1 = v1 - p1;
  const Vec2 h = v1 - v0;
  if (T0.dot(h) < 0 || T1.dot(h) < 0) { return curve.at(X); }
  const bool in_start = (X - v0).dot(T0) < 0, in_end = (X - v1).dot(T1) > 0;
  if (!in_start && !in_end) { return curve.at(X); }

  const double T0l = T0.norm(), T1l = T1.norm();
  const Vec2 N0 = perp(T0) / T0l, N1 = perp(T1) / T1l, t0 = -T0 / T0l, t1 = T1 / T1l;
  const double dn0 = (X - v0).dot(N0), dn1 = (X - v1).dot(N1);

  struct Cap {
    bool inner;
    double value;
  };
  const auto cap = [&](const Vec2& v, const Vec2& t, const Vec2& n) -> Cap {
    const Vec2 dq = X - v;
    const double r = dq.norm();
    if (!(r > 0)) { return {true, 0.0}; }
    const double dn = dq.dot(n), along = dq.dot(t);
    const Vec2 tangent = along >= 0 ? t : Vec2(-t);
    const double alpha = std::atan2(std::abs(along), dn);
    if (dn < 0) {
      // The inner quarter where it ends, at the tangent: its value, and its second derivative
      // by alpha times L^2 (its slope is 0).
      const double L = kPi / 2;
      double value = r, second = 0.0;
      if (sinus) {
        const std::array<double, 3> G = curve.around(v, n, tangent, r, 1.0);
        value = G[0];
        second = -G[1] * L * L;
      } else if (blendOrder(order) == 1) {
        // (The second derivative of the step of order 1 at its end: -6; of the others: 0.)
        second = -6.0 * (2 * r - curve.at(Vec2(v + r * tangent)) - curve.at(Vec2(v + r * n)));
      }
      const std::array<double, 3> H = curve.around(v, n, tangent, r, kPi);
      const double x = std::clamp((alpha - L) / L, 0.0, 1.0), x2 = x * x, x3 = x2 * x, x4 = x3 * x, x5 = x4 * x;
      const double h0 = 1 - 10 * x3 + 15 * x4 - 6 * x5, h2 = 0.5 * x2 - 1.5 * x3 + 1.5 * x4 - 0.5 * x5,
                   h3 = 0.5 * x3 - x4 + 0.5 * x5, h4 = -4 * x3 + 7 * x4 - 3 * x5, h5 = 10 * x3 - 15 * x4 + 6 * x5;
      return {false, h0 * value + h2 * second + h3 * H[2] * L * L + h4 * H[1] * L + h5 * H[0]};
    }
    if (sinus) {
      // (The sine of alpha, by the two sides of its triangle.)
      const double phi = std::abs(along) / r;
      return {true, curve.at(Vec2(v + r * (std::cos(phi) * n + std::sin(phi) * tangent)))};
    }
    const double w = smoothStep<double>(std::clamp(alpha / (kPi / 2), 0.0, 1.0), order);
    return {true, curve.at(X) * (1 - w) + curve.at(Vec2(v + r * n)) * w * (1 - w) + r * w * w};
  };
  if (!(in_start && in_end)) { return in_start ? cap(v0, t0, N0).value : cap(v1, t1, N1).value; }

  const Cap e0 = cap(v0, t0, N0), e1 = cap(v1, t1, N1);
  if (by_normals) {
    const double a0 = (X - v0).dot(t0), a1 = (X - v1).dot(t1);
    const double w = smoothStep<double>(a0 + a1 > 0 ? a1 / (a0 + a1) : 0.5, order);
    return (1 - w) * e0.value + w * e1.value;
  }
  if (e0.inner != e1.inner) { return e0.inner ? e0.value : e1.value; }
  const double s0 = std::abs((X - v0).dot(T0)), s1 = std::abs((X - v1).dot(T1));
  const double u0 = std::abs(dn0), u1 = std::abs(dn1);
  const double A0 = e0.inner ? s0 * u0 : s0 * u1, A1 = e0.inner ? s1 * u1 : s1 * u0;
  const double w = smoothStep<double>(A0 + A1 > 0 ? A1 / (A0 + A1) : 0.5, order);
  return (1 - w) * e0.value + w * e1.value;
}

std::pair<EdgeCurve, EdgeCurve> divideEdge(const EdgeCurve &e, double t) {
  if (std::holds_alternative<Segment>(e)) {
    auto s = std::get<Segment>(e);
    auto q = s[0] * (1 - t) + s[1] * t;
    return std::make_pair<EdgeCurve, EdgeCurve>(Segment{s[0], q}, Segment{q, s[1]});
  }
  auto p = std::get<Parabola>(e);
  auto q0 = p[0] * (1 - t) + p[1] * t;
  auto q2 = p[1] * (1 - t) + p[2] * t;
  auto q1 = q0 * (1 - t) + q2 * t;
  return std::make_pair<EdgeCurve, EdgeCurve>(Parabola{p[0], q0, q1}, Parabola{q1, q2, p[2]});
}

// ---- The parameters -------------------------------------------------------

double sideDistance(const Vec3& p, const EdgeCurve& curve, const SimpleDomain::ParameterOptions& options) {
  const SimpleDomain::Distance distance = options.distance;
  if (std::holds_alternative<Segment>(curve)) {
    return options.line_distance == SimpleDomain::LineDistance::Smooth
               ? smoothLineDistance(p, std::get<Segment>(curve), options.line_blend_order)
               : eucLineDistance(p, std::get<Segment>(curve), false);
  }
  const Parabola& parabola = std::get<Parabola>(curve);
  if (distance == SimpleDomain::Distance::Euclidean) { return eucParabolaDistance(p, parabola, false); }
  // (A parabola that bulges out of the domain has a distance of its own, whichever of the two is chosen.)
  if (isReversed(parabola)) {
    if (options.reversed_distance == SimpleDomain::ReversedDistance::Straightened) {
      return StraightenedArc<double>(parabola, straightenedReach(options.reversed_reach), options.line_blend_order,
                                     options.reversed_continuation == SimpleDomain::ReversedContinuation::Faded)
          .distance(p);
    }
    return reversedParabolaDistance(p, parabola, options.parabola_blend_order, options.reversed_cap == SimpleDomain::ReversedCap::Sinus,
                                    options.reversed_overlap == SimpleDomain::ReversedOverlap::Normals, ReversedSeamOptions(options));
  }
  return tomiParabolaDistance(p, parabola, distance == SimpleDomain::Distance::Radial, options.parabola_blend_order);
}

// ---- The distance from a hole (SimpleDomain::HoleDistance) ----------------

// The distance of (y0, y1), both 0 or more, from the ellipse with the
// semi-axes e0 >= e1 > 0 along the coordinate axes: the foot point (x0, x1)
// has x0 = e0^2 y0 / (t + e0^2) and x1 = e1^2 y1 / (t + e1^2) with the root t
// of (e0 y0 / (t + e0^2))^2 + (e1 y1 / (t + e1^2))^2 = 1, found by bisection
// in the scaled form of D. Eberly ("Distance from a point to an ellipse",
// Geometric Tools), which ends when the interval cannot be halved any more.
double ellipseFootDistance(double e0, double e1, double y0, double y1) {
  if (y1 > 0) {
    if (y0 > 0) {
      const double z0 = y0 / e0, z1 = y1 / e1, g = z0 * z0 + z1 * z1 - 1;
      if (g == 0) { return 0.0; }
      const double r0 = (e0 / e1) * (e0 / e1), n0 = r0 * z0;
      double s0 = z1 - 1, s1 = g < 0 ? 0.0 : std::hypot(n0, z1) - 1, s = 0;
      for (int iteration = 0; iteration < 1100; ++iteration) {
        s = 0.5 * (s0 + s1);
        if (s == s0 || s == s1) { break; }
        const double ratio0 = n0 / (s + r0), ratio1 = z1 / (s + 1);
        const double value = ratio0 * ratio0 + ratio1 * ratio1 - 1;
        if (value > 0) {
          s0 = s;
        } else if (value < 0) {
          s1 = s;
        } else {
          break;
        }
      }
      return std::hypot(r0 * y0 / (s + r0) - y0, y1 / (s + 1) - y1);
    }
    return std::abs(y1 - e1);
  }
  const double numerator = e0 * y0, denominator = e0 * e0 - e1 * e1;
  if (numerator < denominator) {
    const double x = numerator / denominator;
    return std::hypot(e0 * x - y0, e1 * std::sqrt(std::max(0.0, 1 - x * x)));
  }
  return std::abs(y0 - e0);
}

// The distance of a point from a hole: 0 on its edge, positive outside,
// negative inside. See SimpleDomain::HoleDistance.
double holeDistance(const SimpleDomain::Circle& hole, const Vec3& point, SimpleDomain::HoleDistance kind) {
  using Kind = SimpleDomain::HoleDistance;
  // (A circle: its radial distance is the Euclidean one, as it always was.)
  if (!hole.ellipse && (kind == Kind::Euclidean || kind == Kind::Radial)) { return (hole.center - point).norm() - hole.radius; }
  const double a = hole.semiMajor(), b = hole.semiMinor(), angle = hole.axisAngle();
  const double ca = std::cos(angle), sa = std::sin(angle);
  const double x = point[0] - hole.center[0], y = point[1] - hole.center[1];
  const double u = ca * x + sa * y, v = -sa * x + ca * y;
  const double f = (u / a) * (u / a) + (v / b) * (v / b) - 1;
  switch (kind) {
  case Kind::Euclidean: {
    const double distance = ellipseFootDistance(a, b, std::abs(u), std::abs(v));
    return f < 0 ? -distance : distance;
  }
  case Kind::Algebraic:
    // (The mean of f one unit beyond the four ends of the axes.)
    return f / (0.5 * ((2 * a + 1) / (a * a) + (2 * b + 1) / (b * b)));
  case Kind::AlgebraicGradient:
    return f / (2 * std::hypot(u / (a * a), v / (b * b)));
  case Kind::Radial:
    break;
  }
  // The confocal ellipse through the point (semi-axes A, B), the point E of
  // the hole at the same eccentric anomaly t, and the distance from the
  // osculating circle there. (The discriminant
  // (u^2 + v^2 + c^2)^2 - 4 c^2 u^2 without the difference.)
  const double c2 = a * a - b * b;
  const double q = u * u + v * v - c2, root = std::sqrt(q * q + 4 * c2 * v * v);
  // (B^2 = (q + root) / 2; beside the segment between the foci, where q < 0, in the form
  // without the difference.)
  const double A = std::sqrt(0.5 * (u * u + v * v + c2 + root)), B = std::sqrt(q < 0 ? 2 * c2 * v * v / (root - q) : 0.5 * (q + root));
  const double ct = u / A, st = v / B;
  const double d0_squared = (A - a) * (A - a) * ct * ct + (B - b) * (B - b) * st * st;
  const double N = std::sqrt(b * b * ct * ct + a * a * st * st);
  const double rho = N * N * N / (a * b);
  // d0 cos(phi): signed, negative inside the hole, and without the division
  // by d0 that the note's cos(phi) has (0 / 0 on the edge).
  const double along = ((A - a) * b * ct * ct + (B - b) * a * st * st) / N;
  const double twice = d0_squared + 2 * rho * along;
  return twice / (std::sqrt(std::max(0.0, rho * rho + twice)) + rho);
}

// The weights of the fork's computeH_1side: for the first n distances (the
// sides of a perimeter, in order) w[j] = 1 / (d[j-1] d[j]), for the others
// (holes) w[j] = 1 / d[j]^2 (or with a partner: see below). Returns (the sum of the weights listed in
// `which`) / (the sum of all weights).
//
// With all distances non-zero this is the fork's arithmetic. A distance of
// exactly zero -- a point on the boundary -- makes weights infinite there;
// the share is then computed with all weights multiplied by the product of
// the distances that occur in them, which gives its limit: on a side, the
// share of that side's two weights is 1; at a corner, the weight of the
// corner is all there is.
//
// @p shares, if given, receives every weight divided by the sum.
// @p corner, if given: the factors of the first n weights (cornerFactors,
// ParameterOptions::angle_weighted_corners); they are finite and 1 for the
// weights that a distance of zero makes infinite.
// @p partner, if given (SimpleDomain::HoleWeight::Partner): r of every hole,
// in their order; the weight of a hole is then 1 / (d (d + r)). (With r = 0
// that is 1 / d^2 again.)
double weightShare(const std::vector<double>& d, std::size_t n, std::initializer_list<std::size_t> which,
                   std::vector<double>* shares = nullptr, const std::vector<double>* corner = nullptr,
                   const std::vector<double>* partner = nullptr) {
  const std::size_t m = d.size();
  const bool regular = std::all_of(d.begin(), d.end(), [](double x) { return x != 0; });
  // (A hole with a partner has a weight that grows as 1 / d next to it, not as 1 / d^2.)
  const auto partnerOf = [&](std::size_t j) { return partner ? (*partner)[j - n] : 0.0; };
  std::vector<double> w(m);
  double sum = 0;
  for (std::size_t j = 0; j < m; ++j) {
    if (regular) {
      if (j < n) {
        std::size_t j_1 = (j + n - 1) % n;
        w[j] = 1 / (d[j_1] * d[j]);
        if (corner) { w[j] *= (*corner)[j]; }
      } else if (partner) {
        // (By the size of the distance, as 1 / d^2 goes: a point of the mesh between an edge
        // of a hole's polygon and its arc is just inside the hole, where the distance is negative.)
        const double size = std::abs(d[j]);
        w[j] = 1 / (size * (size + partnerOf(j)));
      } else
        w[j] = 1 / (d[j] * d[j]);
    } else {
      double product = 1;
      for (std::size_t k = 0; k < m; ++k) {
        if (k < n) {
          if (j < n && (k == j || k == (j + n - 1) % n)) { continue; }
          product *= d[k];
        } else {
          if (k == j) { continue; }
          product *= partnerOf(k) > 0 ? std::abs(d[k]) : d[k] * d[k];
        }
      }
      w[j] = product;
      if (corner && j < n) { w[j] *= (*corner)[j]; }
      // (What is left of the weight of a hole with a partner, the pole 1 / d taken out.)
      if (j >= n && partnerOf(j) > 0) { w[j] /= std::abs(d[j]) + partnerOf(j); }
    }
    sum += w[j];
  }
  if (shares) {
    shares->resize(m);
    for (std::size_t j = 0; j < m; ++j) { (*shares)[j] = w[j] / sum; }
  }
  double part = 0;
  for (std::size_t j : which) { part += w[j]; }
  return part / sum;
}

// ---- The corner factors (ParameterOptions::angle_weighted_corners) --------

// The direction of the gradient of the distance from a curve at p, by central
// differences over `step`: of unit length, or zero where it cannot be had
// (the distance is not finite next to p, or does not change).
Vec2 distanceDirection(const Vec3& p, const EdgeCurve& curve, const SimpleDomain::ParameterOptions& options, double step) {
  const auto at = [&](double dx, double dy) { return sideDistance(Vec3(p[0] + dx, p[1] + dy, p[2]), curve, options); };
  const Vec2 g(at(step, 0) - at(-step, 0), at(0, step) - at(0, -step));
  const double size = g.norm();
  if (!(size > 0) || !std::isfinite(size)) { return Vec2::Zero(); }
  return g / size;
}

// What the factors of the corners of a perimeter are formed from, per piece
// of it: the direction of the gradient of its distance (distanceDirection)
// and the side of the domain's perimeter it is a piece of.
struct Corners {
  std::vector<Vec2> direction;
  std::vector<std::size_t> side;
};

// The factors C of the weights of the corners of a perimeter of n pieces:
// C[j] of the corner between the pieces j - 1 and j, the one that
// w[j] = 1 / (d[j-1] d[j]) of weightShare belongs to. `d`: the distances
// as weightShare takes them, of the n pieces and then of the holes.
//
//     C[j] = 1 - rho (1 - sin^2 (the angle between the two directions)),
//     rho = t[j-1] t[j],   t[k] = S / (1 + S),
//     S = the sum of (d[k] / d[l])^2 over the pieces l that are neither k
//         nor next to k, and over the holes
//
// t[k] is 0 on piece k and goes to 1 where some other part of the boundary
// is much nearer than the piece, so rho is 0 -- and C is 1 -- on the two
// pieces of the corner. The neighbours of a piece are left out of its S so
// that t[k] goes to 0 towards the ends of piece k too, where a neighbour is
// as near as the piece is: with them, rho would have no limit at a corner of
// the perimeter, and h no gradient there. As it is, rho is a smooth function
// of the distances on the pieces and at their corners. C is 1 as well
// between two pieces of one side -- the cut of an h-width, not a corner --
// and where a direction is not known.
std::vector<double> cornerFactors(const std::vector<double>& d, std::size_t n, const Corners& corners) {
  const std::size_t m = d.size();
  std::vector<double> factor(n, 1.0), nearness(n, 0.0);
  for (std::size_t k = 0; k < n; ++k) {
    if (d[k] == 0) { continue; }
    const std::size_t before = (k + n - 1) % n, after = (k + 1) % n;
    double sum = 0;
    bool on_another = false;
    for (std::size_t l = 0; l < m; ++l) {
      if (l == k || (l < n && (l == before || l == after))) { continue; }
      if (d[l] == 0) {
        on_another = true;
        break;
      }
      const double ratio = d[k] / d[l];
      sum += ratio * ratio;
    }
    // (A sum that is not finite: another piece is nearer beyond all measure.)
    nearness[k] = on_another || !std::isfinite(sum) ? 1.0 : sum / (1 + sum);
  }
  for (std::size_t j = 0; j < n; ++j) {
    const std::size_t a = (j + n - 1) % n;
    if (corners.side[a] == corners.side[j]) { continue; }
    const Vec2 &ga = corners.direction[a], &gb = corners.direction[j];
    if (ga.isZero() || gb.isZero()) { continue; }
    const double rho = nearness[a] * nearness[j];
    if (!(rho > 0)) { continue; }
    const double cross = ga[0] * gb[1] - ga[1] * gb[0];
    factor[j] = 1 - rho * (1 - std::min(1.0, cross * cross));
  }
  return factor;
}

// ---- The foot parameter (SimpleDomain::SideParameter::Foot) ---------------

// The parameter of the point of the parabola nearest to p, the parabola
// taken beyond its ends. From the nearest of a row of samples over
// [-1, 2], by Newton's method on (C(t) - p) . C'(t) = 0, which stays within
// a step of that sample unless the sample is the first or the last of the
// row. (Seen from its outer side -- where the domain is next to the arc --
// a parabola has one nearest point, and the sample next to it is found.)
double nearestParabolaParameter(const Vec3& p, const Parabola& edge) {
  const Vec3 A = edge[0] - 2 * edge[1] + edge[2], B = 2 * (edge[1] - edge[0]);
  const auto at = [&](double t) { return Vec3(edge[0] + B * t + A * (t * t)); };
  const int kSteps = 300;
  const double step = 3.0 / kSteps;
  int best = 0;
  double best_distance = std::numeric_limits<double>::infinity();
  for (int k = 0; k <= kSteps; ++k) {
    const double distance = (at(-1 + k * step) - p).squaredNorm();
    if (distance < best_distance) {
      best_distance = distance;
      best = k;
    }
  }
  double t = -1 + best * step;
  const double lo = best == 0 ? -std::numeric_limits<double>::infinity() : t - step;
  const double hi = best == kSteps ? std::numeric_limits<double>::infinity() : t + step;
  for (int iteration = 0; iteration < 60; ++iteration) {
    const Vec3 r = at(t) - p, v = B + 2 * A * t;
    const double f = r.dot(v), df = v.dot(v) + 2 * r.dot(A);
    if (!(df > 0)) { break; }  // not near a minimum of the distance
    const double next = std::clamp(t - f / df, lo, hi);
    if (!std::isfinite(next)) { break; }
    const bool settled = std::abs(next - t) <= 1e-15 * std::max(1.0, std::abs(t));
    t = next;
    if (settled) { break; }
  }
  return t;
}

// The parameter of the point that the radial distance of q is measured to:
// the construction and the choice of roots of
// bezier_parabola::distanceFromQToClosestIntersection, which gives only the
// distance. Nothing where that construction gives no point.
std::optional<double> radialParabolaParameter(const Vec3& q, const Parabola& p) {
  using namespace bezier_parabola;
  const Vec2 p0 = p[0].head<2>(), p1 = p[1].head<2>(), p2 = p[2].head<2>(), q2 = q.head<2>();
  const Vec2 c0 = p0, c1 = 2.0 * (p1 - p0), c2 = p0 - 2.0 * p1 + p2;
  if (!(c2.squaredNorm() > 0)) { return std::nullopt; }
  const Vec2 focus = computeFocus(p0, p1, p2);
  const auto t0 = intersectSegmentWithParabola(c0, c1, c2, focus, q2);
  if (!t0.has_value()) { return std::nullopt; }
  const Vec2 centre = osculatingCenter(c0, c1, c2, *t0);
  const Vec2 dir = q2 - centre;
  const double dir_len_sq = dir.squaredNorm();
  if (dir_len_sq <= 1e-24) { return std::nullopt; }
  std::optional<double> best;
  double min_dist = std::numeric_limits<double>::infinity();
  for (double t : solveQuadratic(cross2D(c2, dir), cross2D(c1, dir), cross2D(c0 - centre, dir))) {
    const Vec2 pt = c0 + c1 * t + c2 * (t * t);
    const double along = (pt - centre).dot(dir) / dir_len_sq;
    if (along >= -1e-7 && along <= 1.0 + 1e-7) {
      const double dist = (q2 - pt).norm();
      if (dist < min_dist) {
        min_dist = dist;
        best = t;
      }
    }
  }
  if (best.has_value() && !std::isfinite(*best)) { return std::nullopt; }
  return best;
}

// The foot parameter of p on a side, not yet brought into [0, 1].
double footParameter(const Vec3& p, const EdgeCurve& curve, SimpleDomain::Distance distance) {
  if (std::holds_alternative<Segment>(curve)) {
    const Segment& segment = std::get<Segment>(curve);
    const Vec3 along = segment[1] - segment[0];
    return (p - segment[0]).dot(along) / along.squaredNorm();
  }
  const Parabola& parabola = std::get<Parabola>(curve);
  if (distance == SimpleDomain::Distance::Radial) {
    if (const auto t = radialParabolaParameter(p, parabola)) { return *t; }
  }
  return nearestParabolaParameter(p, parabola);
}

// SideParameter::Confocal: the parameter of the point where the parabola is
// met by the confocal parabola through p that opens the other way (see
// SimpleDomain.hpp). In parabolic coordinates about the focus and the axis,
// r - Y is the same all along the side and X / sqrt(r - Y) all along such a
// confocal parabola; and X is linear in the parameter of the side. Nothing
// for a parabola without curvature.
std::optional<double> confocalParabolaParameter(const Vec3& p, const Parabola& edge) {
  const Vec2 p0 = edge[0].head<2>(), p1 = edge[1].head<2>(), p2 = edge[2].head<2>(), q = p.head<2>();
  const Vec2 d0 = p0 - p1, d2 = p2 - p1, w = p0 - 2.0 * p1 + p2;
  const double ww = w.squaredNorm();
  if (!(ww > 0)) { return std::nullopt; }
  // The focus: the tangents at the ends meet in P1, and the circle through
  // P1 and the two points of tangency passes through it.
  const Vec2 focus = p1 + (d2.squaredNorm() * d0 + d0.squaredNorm() * d2) / ww;
  const Vec2 axis = w / std::sqrt(ww);        // towards the hollow of the arc
  Vec2 across(-axis[1], axis[0]);
  const Vec2 c = 2.0 * (p1 - p0);              // the derivative at the first end
  double speed = c.dot(across);                // dX / dt, the same all along
  if (speed < 0) {
    across = -across;
    speed = -speed;
  }
  if (!(speed > 0)) { return std::nullopt; }
  const auto frame = [&](const Vec2& x) {
    const Vec2 v = x - focus;
    return std::array<double, 3>{v.dot(across), v.dot(axis), v.norm()};
  };
  const auto f0 = frame(p0), f = frame(q);
  const double tau0 = std::sqrt(std::max(f0[2] - f0[1], 0.0)), tau = std::sqrt(std::max(f[2] - f[1], 0.0));
  // (On the axis beyond the focus tau is 0 and so is X: the value between
  // the two that t jumps between there.)
  const double sigma = tau > 0 ? f[0] / tau : 0.0;
  const double t = (tau0 * sigma - f0[0]) / speed;
  if (!std::isfinite(t)) { return std::nullopt; }
  return t;
}

// The parameter along a side for SideParameter::Foot or Confocal, not yet
// brought into [0, 1].
double alongParameter(const Vec3& p, const EdgeCurve& curve, const SimpleDomain::ParameterOptions& options) {
  if (options.side_parameter == SimpleDomain::SideParameter::Confocal && std::holds_alternative<Parabola>(curve)) {
    if (const auto t = confocalParabolaParameter(p, std::get<Parabola>(curve))) { return *t; }
  }
  return footParameter(p, curve, options.distance);
}

// SideParameter::ConfocalBezier: the parameter of the point where the curve of a side, taken
// beyond its ends, is met by the confocal parabola through p; of a straight side (and of a
// parabola without curvature, by its chord) the projection on its line. Not brought into [0, 1].
double exitParameter(const Vec3& p, const EdgeCurve& curve) {
  if (std::holds_alternative<Parabola>(curve)) {
    const Parabola& parabola = std::get<Parabola>(curve);
    if (const auto t = confocalParabolaParameter(p, parabola)) { return *t; }
    const Vec3 along = parabola[2] - parabola[0];
    return (p - parabola[0]).dot(along) / along.squaredNorm();
  }
  const Segment& segment = std::get<Segment>(curve);
  const Vec3 along = segment[1] - segment[0];
  return (p - segment[0]).dot(along) / along.squaredNorm();
}

// The sides of a perimeter as the distance functions take them: with the domain to the left
// (a perimeter that runs the other way is looked at in the mirror).
std::vector<EdgeCurve> perimeterCurves(const SimpleDomain& domain) {
  const double mirror = domain.perimeter_inward < 0 ? -1.0 : 1.0;
  const auto mirrored = [mirror](const Vec3& q) { return Vec3(q[0], mirror * q[1], q[2]); };
  std::vector<EdgeCurve> boundaries;
  for (const SimpleDomain::Side& side : domain.sides) {
    if (side.parabola) {
      boundaries.push_back(Parabola{mirrored(side.points[0]), mirrored(side.points[1]), mirrored(side.points[2])});
    } else {
      boundaries.push_back(Segment{mirrored(side.points[0]), mirrored(side.points[2])});
    }
  }
  return boundaries;
}

// SimpleDomain::sideDeviations for the sides as perimeterCurves() gives them.
std::vector<double> deviationsOf(const std::vector<EdgeCurve>& boundaries, const SimpleDomain::ParameterOptions& options) {
  const std::size_t n = boundaries.size();
  std::vector<double> deviation;
  if (n < 3) { return deviation; }
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t im = (i + n - 1) % n, ip = (i + 1) % n;
    double delta = 0.0;
    for (int k = 1; k <= 15; ++k) {
      const double t = k / 16.0;
      const Vec3 q = evalEdgeCurve(boundaries[i], t);
      const double before = sideDistance(q, boundaries[im], options), after = sideDistance(q, boundaries[ip], options);
      const double blended = before == 0 && after == 0 ? 0.5 : before / (before + after);
      // (A distance that is not a number says nothing about the side: it does not count.)
      if (std::isfinite(blended)) { delta = std::max(delta, std::abs(blended - t)); }
    }
    deviation.push_back(delta);
  }
  return deviation;
}

// The arc length of a side up to the parameter t, as a fraction of its length.
double arcFraction(const EdgeCurve& curve, double t) {
  if (std::holds_alternative<Segment>(curve)) { return std::clamp(t, 0.0, 1.0); }
  const Parabola& parabola = std::get<Parabola>(curve);
  SimpleDomain::Side side;
  side.parabola = true;
  side.points = {parabola[0], parabola[1], parabola[2]};
  return side.arcFraction(t);
}

// ConfocalShepard with arc_length: the arc length up to the parameter t as a fraction of the
// length of the side, t taken as it is -- beyond the ends along the parabola continued.
double arcAlong(const EdgeCurve& curve, double t) {
  if (std::holds_alternative<Segment>(curve)) { return t; }
  const Parabola& parabola = std::get<Parabola>(curve);
  SimpleDomain::Side side;
  side.parabola = true;
  side.points = {parabola[0], parabola[1], parabola[2]};
  return side.arcAlong(t);
}

double chordLength(const EdgeCurve& curve) {
  if (std::holds_alternative<Segment>(curve)) {
    const Segment& segment = std::get<Segment>(curve);
    return (segment[1] - segment[0]).norm();
  }
  const Parabola& parabola = std::get<Parabola>(curve);
  return (parabola[2] - parabola[0]).norm();
}

// ---- SimpleDomain::SideParameter::Calibrated ------------------------------

const std::size_t kCalibrationSpans = 64;
const double kCalibrationInset = 1e-6;   // the ends of a side, where c is 0 / 0, are taken this far inside

// ParameterOptions::calibration_order as it is taken, and what it asks of the spline: the natural
// spline of degree 2m - 1 has 2m - 2 continuous derivatives.
int calibrationOrder(int order) { return std::clamp(order, 2, 6); }
int calibrationHalfOrder(int order) { return (calibrationOrder(order) + 1) / 2 + 1; }   // m: 2, 3, 3, 4, 4

// The derivatives up to `count` of the p + 1 B-splines of degree p that are not zero in the knot
// span `span` of the knots U, at u in that span: result[r][j], the r-th derivative of the j-th of
// them (The NURBS Book, algorithm A2.3).
std::vector<std::vector<double> > splineBasisDerivatives(int span, double u, int p, int count, const std::vector<double>& U) {
  std::vector<std::vector<double> > ndu(p + 1, std::vector<double>(p + 1, 0.0)), result(count + 1, std::vector<double>(p + 1, 0.0));
  std::vector<std::vector<double> > a(2, std::vector<double>(p + 1, 0.0));
  std::vector<double> left(p + 1, 0.0), right(p + 1, 0.0);
  ndu[0][0] = 1.0;
  for (int j = 1; j <= p; ++j) {
    left[j] = u - U[span + 1 - j];
    right[j] = U[span + j] - u;
    double saved = 0.0;
    for (int r = 0; r < j; ++r) {
      ndu[j][r] = right[r + 1] + left[j - r];
      const double temp = ndu[r][j - 1] / ndu[j][r];
      ndu[r][j] = saved + right[r + 1] * temp;
      saved = left[j - r] * temp;
    }
    ndu[j][j] = saved;
  }
  for (int j = 0; j <= p; ++j) { result[0][j] = ndu[j][p]; }
  for (int r = 0; r <= p; ++r) {
    int s1 = 0, s2 = 1;
    a[0][0] = 1.0;
    for (int k = 1; k <= count; ++k) {
      double d = 0.0;
      const int rk = r - k, pk = p - k;
      if (r >= k) {
        a[s2][0] = a[s1][0] / ndu[pk + 1][rk];
        d = a[s2][0] * ndu[rk][pk];
      }
      const int j1 = rk >= -1 ? 1 : -rk, j2 = r - 1 <= pk ? k - 1 : p - r;
      for (int j = j1; j <= j2; ++j) {
        a[s2][j] = (a[s1][j] - a[s1][j - 1]) / ndu[pk + 1][rk + j];
        d += a[s2][j] * ndu[rk + j][pk];
      }
      if (r <= pk) {
        a[s2][k] = -a[s1][k - 1] / ndu[pk + 1][r];
        d += a[s2][k] * ndu[r][pk];
      }
      result[k][r] = d;
      std::swap(s1, s2);
    }
  }
  double factor = p;
  for (int k = 1; k <= count; ++k) {
    for (int j = 0; j <= p; ++j) { result[k][j] *= factor; }
    factor *= double(p - k);
  }
  return result;
}

// The natural spline of degree 2m - 1 through the values at the parameters k / n, k = 0 ... n: the
// one with 2m - 2 continuous derivatives whose derivatives of the orders m ... 2m - 2 are 0 at the
// two ends (for m = 2 the natural cubic spline). As a B-spline with the samples as knots it has
// n + 2m - 1 coefficients, which the n + 1 values and the 2 (m - 1) end conditions give. Returned
// piece by piece and beyond t = 1, as SideCalibration has them; false if the system has no
// solution to speak of.
bool naturalSpline(const std::vector<double>& values, int m, std::vector<double>& pieces, std::vector<double>& after) {
  const int n = int(values.size()) - 1, p = 2 * m - 1, count = n + p;
  if (n < p) { return false; }
  std::vector<double> U;
  for (int k = 0; k <= p; ++k) { U.push_back(0.0); }
  for (int k = 1; k < n; ++k) { U.push_back(double(k) / double(n)); }
  for (int k = 0; k <= p; ++k) { U.push_back(1.0); }
  const double step = 1.0 / double(n);
  Eigen::MatrixXd A = Eigen::MatrixXd::Zero(count, count);
  Eigen::VectorXd b = Eigen::VectorXd::Zero(count);
  int row = 0;
  for (int i = 0; i <= n; ++i, ++row) {
    const int span = i < n ? p + i : p + n - 1;
    const auto basis = splineBasisDerivatives(span, double(i) / double(n), p, 0, U);
    for (int j = 0; j <= p; ++j) { A(row, span - p + j) = basis[0][j]; }
    b[row] = values[i];
  }
  for (int end = 0; end < 2; ++end) {
    const int span = end == 0 ? p : p + n - 1;
    const auto basis = splineBasisDerivatives(span, double(end), p, p, U);
    // (In units of the spans, so that the rows are of a size.)
    for (int r = m; r <= 2 * m - 2; ++r, ++row) {
      for (int j = 0; j <= p; ++j) { A(row, span - p + j) = basis[r][j] * std::pow(step, r); }
    }
  }
  const Eigen::PartialPivLU<Eigen::MatrixXd> lu(A);
  const Eigen::VectorXd coefficient = lu.solve(b);
  if (!coefficient.allFinite() || !((A * coefficient - b).cwiseAbs().maxCoeff() <= 1e-9 * (1.0 + b.cwiseAbs().maxCoeff()))) { return false; }
  // The Taylor coefficients of the spline at `at`, in the knot span `span`, in units of the spans.
  const auto taylor = [&](int span, double at) {
    const auto basis = splineBasisDerivatives(span, at, p, p, U);
    std::vector<double> c(p + 1, 0.0);
    double factorial = 1.0, scale = 1.0;
    for (int r = 0; r <= p; ++r) {
      double derivative = 0.0;
      for (int j = 0; j <= p; ++j) { derivative += basis[r][j] * coefficient[span - p + j]; }
      c[r] = derivative * scale / factorial;
      factorial *= double(r + 1);
      scale *= step;
    }
    return c;
  };
  pieces.clear();
  for (int k = 0; k < n; ++k) {
    std::vector<double> c = taylor(p + k, double(k) / double(n));
    // (The end conditions, exactly: the polynomial below 0 is then the first piece less its last term.)
    if (k == 0) {
      for (int r = m; r <= 2 * m - 2; ++r) { c[r] = 0.0; }
    }
    pieces.insert(pieces.end(), c.begin(), c.end());
  }
  const std::vector<double> last = taylor(p + n - 1, 1.0);
  after.assign(last.begin(), last.begin() + m);
  return true;
}

// The calibrated s from the two distances and log c.
double calibratedS(double before, double after, double log_c) {
  const double c = std::exp(log_c);
  return c * before / (c * before + after);
}

// The calibrations of the sides: see SimpleDomain::SideParameter::Calibrated.
std::vector<SimpleDomain::SideCalibration> calibrationsOf(const SimpleDomain& domain, const std::vector<EdgeCurve>& boundaries,
                                                          const SimpleDomain::ParameterOptions& options) {
  const std::size_t n = boundaries.size();
  std::vector<SimpleDomain::SideCalibration> result;
  if (n < 3) { return result; }
  result.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    // (A parabola that bulges into the domain, and one that has a confocal parameter.)
    if (!std::holds_alternative<Parabola>(boundaries[i]) || domain.sides[i].reversed(domain.perimeter_inward)) { continue; }
    if (!confocalParabolaParameter(evalEdgeCurve(boundaries[i], 0.5), std::get<Parabola>(boundaries[i]))) { continue; }
    const std::size_t im = (i + n - 1) % n, ip = (i + 1) % n;
    const auto ratio = [&](double t, double& before, double& after) {
      const Vec3 q = evalEdgeCurve(boundaries[i], t);
      before = sideDistance(q, boundaries[im], options);
      after = sideDistance(q, boundaries[ip], options);
      return before > 0 && after > 0 && std::isfinite(before) && std::isfinite(after);
    };
    SimpleDomain::SideCalibration calibration;
    bool sound = true;
    for (std::size_t k = 0; k <= kCalibrationSpans && sound; ++k) {
      const double t = std::clamp(double(k) / double(kCalibrationSpans), kCalibrationInset, 1.0 - kCalibrationInset);
      double before = 0.0, after = 0.0;
      sound = ratio(t, before, after);
      const double value = sound ? std::log(t / (1.0 - t)) + std::log(after / before) : 0.0;
      sound = sound && std::isfinite(value);
      calibration.values.push_back(value);
    }
    if (!sound) { continue; }
    // The natural cubic spline through the values: its second derivatives, by the tridiagonal system.
    const std::size_t m = calibration.values.size();
    const double step = 1.0 / double(kCalibrationSpans);
    std::vector<double> second(m, 0.0), work(m, 0.0);
    for (std::size_t k = 1; k + 1 < m; ++k) {
      const double pivot = 0.5 * second[k - 1] + 2.0;
      second[k] = -0.5 / pivot;
      const double slope_change = (calibration.values[k + 1] - 2.0 * calibration.values[k] + calibration.values[k - 1]) / step;
      work[k] = (6.0 * slope_change / (2.0 * step) - 0.5 * work[k - 1]) / pivot;
    }
    for (std::size_t k = m - 1; k-- > 0;) { second[k] = second[k] * second[k + 1] + work[k]; }
    calibration.second = std::move(second);
    calibration.applied = true;
    // A higher order: the natural spline of the degree that it asks for, in place of the cubic.
    calibration.order = calibrationOrder(options.calibration_order);
    if (calibration.order > 2) {
      calibration.second.clear();
      calibration.applied = naturalSpline(calibration.values, calibrationHalfOrder(calibration.order), calibration.pieces, calibration.after);
    }
    // What the spline leaves: s on the side, half way between the samples, against the parameter.
    for (std::size_t k = 0; k < kCalibrationSpans && calibration.applied; ++k) {
      const double t = (double(k) + 0.5) / double(kCalibrationSpans);
      double before = 0.0, after = 0.0;
      if (!ratio(t, before, after)) {
        calibration.applied = false;
        break;
      }
      const double s = calibratedS(before, after, calibration.eval(t));
      if (!std::isfinite(s)) { calibration.applied = false; }
      calibration.residual = std::max(calibration.residual, std::abs(s - t));
    }
    if (!calibration.applied) {
      calibration.values.clear();
      calibration.second.clear();
      calibration.pieces.clear();
      calibration.after.clear();
      calibration.residual = 0.0;
    }
    result[i] = std::move(calibration);
  }
  return result;
}

// t brought into [0, 1]: clamped if e is 0, else softly (see SideParameter).
double softClamp(double t, double e) {
  if (!(e > 0)) { return std::clamp(t, 0.0, 1.0); }
  // hypot: no overflow or underflow of the squares.
  return std::clamp(0.5 * (std::hypot(t, e) - std::hypot(t - 1, e) + 1), 0.0, 1.0);
}

// ParameterOptions::cut_fade: weightShare for a perimeter in which some
// pieces count only in part. `d` and `n` as for weightShare; `partial`: the
// indices (below n, in increasing order, at most two) of the pieces that are
// there with the weight mu in (0, 1) each. The sum of the weights is the
// mean, over the perimeters with and without each of these pieces, of the
// sums of their weights; the weights listed in `which` must be those of
// pieces before the first partial one, and not of the piece after a partial
// one (they are then the same in all of these perimeters, at the same
// indices, so that the share is their sum over that mean).
// @p shares: every weight over that mean, a partial piece's own weight
// counted where it is there.
// @p corners, if given: the pieces of the perimeter, for the factors of the
// corners (cornerFactors) of each of these perimeters.
double fadedShare(const std::vector<double>& d, std::size_t n, std::initializer_list<std::size_t> which,
                  const std::vector<std::pair<std::size_t, double> >& partial, std::vector<double>* shares,
                  const Corners* corners = nullptr, const std::vector<double>* partner = nullptr) {
  const std::size_t m = d.size(), configurations = std::size_t(1) << partial.size();
  // Per perimeter: its probability, the share in it, and its shares at the indices of the whole list.
  std::vector<double> probability, share;
  std::vector<std::vector<double> > all;
  for (std::size_t c = 0; c < configurations; ++c) {
    double p = 1;
    std::vector<bool> there(m, true);
    for (std::size_t k = 0; k < partial.size(); ++k) {
      const bool in = (c >> k) & 1;
      p *= in ? partial[k].second : 1 - partial[k].second;
      there[partial[k].first] = in;
    }
    if (!(p > 0)) { continue; }
    std::vector<double> kept;
    std::vector<std::size_t> index(m, m);
    std::size_t sides = 0;
    Corners kept_corners;
    for (std::size_t j = 0; j < m; ++j) {
      if (!there[j]) { continue; }
      index[j] = kept.size();
      kept.push_back(d[j]);
      if (j < n) {
        ++sides;
        if (corners) {
          kept_corners.direction.push_back(corners->direction[j]);
          kept_corners.side.push_back(corners->side[j]);
        }
      }
    }
    std::vector<double> local, factor;
    if (corners) { factor = cornerFactors(kept, sides, kept_corners); }
    // (`which` comes before the partial pieces: the same indices in every
    // perimeter. The share as weightShare forms it: exactly 1 where it is 1.)
    // (The partial pieces are pieces of the perimeter: the holes are all kept, in their order.)
    const double part = weightShare(kept, sides, which, &local, corners ? &factor : nullptr, partner);
    std::vector<double> spread(m, 0.0);
    for (std::size_t j = 0; j < m; ++j) {
      if (index[j] < m) { spread[j] = local[index[j]]; }
    }
    probability.push_back(p);
    share.push_back(part);
    all.push_back(std::move(spread));
  }
  // (A distance that is not defined: no share, as without the fade.)
  if (std::any_of(share.begin(), share.end(), [](double x) { return std::isnan(x); })) {
    if (shares) { shares->assign(m, std::numeric_limits<double>::quiet_NaN()); }
    return std::numeric_limits<double>::quiet_NaN();
  }
  // The sums are as 1 / share to one another. A share of zero (the point
  // is on another piece, where a weight is infinite) is all there is.
  const bool zero = std::any_of(share.begin(), share.end(), [](double x) { return !(x > 0); });
  // (The probabilities are summed as the terms are, so that a share of 1
  // in every perimeter -- the point is on the side -- gives exactly 1.)
  double total = 0, whole = 0;
  std::vector<double> mixed(m, 0.0);
  for (std::size_t c = 0; c < share.size(); ++c) {
    if (zero && share[c] > 0) { continue; }
    const double r = zero ? probability[c] : probability[c] / share[c];
    total += r;
    whole += probability[c];
    for (std::size_t j = 0; j < m; ++j) { mixed[j] += r * all[c][j]; }
  }
  if (shares) {
    shares->assign(m, 0.0);
    for (std::size_t j = 0; j < m; ++j) { (*shares)[j] = total > 0 ? mixed[j] / total : 0.0; }
  }
  return zero || !(total > 0) ? 0.0 : std::min(1.0, whole / total);
}

// How far a neighbour cut at `width` counts as cut: see ParameterOptions::cut_fade.
double cutShare(double width, double fade, int order) {
  if (!(width < 1)) { return 0.0; }
  if (!(fade > 0)) { return 1.0; }
  const double t = std::clamp((1 - width) / fade, 0.0, 1.0);
  return smoothStep<double>(t, order);
}

struct Piece {
  EdgeCurve curve;
  std::size_t side; // of the perimeter
  double from, to;  // part of that side's parameter range
};

// The perimeter as seen from side i (the fork's divideBoundaries): side i
// first, then the others in order, the next side cut at hr and the previous
// one at 1 - hl where these are below 1.
std::vector<Piece> dividedPerimeter(const std::vector<EdgeCurve>& boundaries, std::size_t i, double hl, double hr) {
  const std::size_t n = boundaries.size();
  std::size_t j = i;
  std::vector<Piece> result;
  result.push_back({boundaries[j], j, 0.0, 1.0});
  j = (j + 1) % n;
  if (hr < 1) {
    auto [l, r] = divideEdge(boundaries[j], hr);
    result.push_back({l, j, 0.0, hr});
    result.push_back({r, j, hr, 1.0});
  } else
    result.push_back({boundaries[j], j, 0.0, 1.0});
  j = (j + 1) % n;
  while ((j + 1) % n != i) {
    result.push_back({boundaries[j], j, 0.0, 1.0});
    j = (j + 1) % n;
  }
  if (hl < 1) {
    auto [l, r] = divideEdge(boundaries[j], 1 - hl);
    result.push_back({l, j, 0.0, 1 - hl});
    result.push_back({r, j, 1 - hl, 1.0});
  } else
    result.push_back({boundaries[j], j, 0.0, 1.0});
  return result;
}

// ---- The re-parameterization of s (ParameterOptions::reparameterization) ---

// The cubic B-spline basis functions that are not zero at x in [0, 1] for
// `spans` uniform spans with clamped ends: values[0..3] belong to the
// coefficients first .. first + 3.
void cubicBasis(double x, std::size_t spans, std::size_t& first, std::array<double, 4>& values) {
  const double scaled = std::clamp(x, 0.0, 1.0) * double(spans);
  std::size_t span = std::min(std::size_t(scaled), spans - 1);
  // The knots: 0 four times, 1 / spans ... (spans - 1) / spans, 1 four times; in units of a span.
  const auto knot = [&](std::size_t k) { return double(std::clamp<long>(long(k) - 3, 0, long(spans))); };
  const std::size_t i = span + 3;  // the knot interval [knot(i), knot(i + 1))
  std::array<double, 4> left{}, right{};
  values = {1.0, 0.0, 0.0, 0.0};
  for (std::size_t j = 1; j <= 3; ++j) {
    left[j] = scaled - knot(i + 1 - j);
    right[j] = knot(i + j) - scaled;
    double saved = 0.0;
    for (std::size_t r = 0; r < j; ++r) {
      const double temp = values[r] / (right[r + 1] + left[j - r]);
      values[r] = saved + right[r + 1] * temp;
      saved = left[j - r] * temp;
    }
    values[j] = saved;
  }
  first = span;
}

const std::size_t kSplineSpans = 16, kSplineSamples = 64;
const double kSplineTolerance = 0.02;

// The functions of the sides: see ParameterOptions::reparameterization.
std::vector<SimpleDomain::SideSpline> splinesOf(const SimpleDomain& domain, const SimpleDomain::ParameterOptions& options) {
  using Target = SimpleDomain::Reparameterization;
  const std::size_t n = domain.sides.size();
  std::vector<SimpleDomain::SideSpline> result;
  if (options.reparameterization == Target::None || n < 3) { return result; }
  result.resize(n);
  // The s as it is without this, on the sides themselves.
  SimpleDomain::ParameterOptions plain = options;
  plain.reparameterization = Target::None;
  plain.side_spline.clear();
  // (The deviations of the sides, if they are needed and not given: once, not at every sample.)
  if ((plain.side_parameter == SimpleDomain::SideParameter::ConfocalBezier ||
       plain.side_parameter == SimpleDomain::SideParameter::ConfocalShepard) &&
      plain.side_deviation.empty()) {
    plain.side_deviation = deviationsOf(perimeterCurves(domain), plain);
  }
  if (plain.side_parameter == SimpleDomain::SideParameter::Calibrated && plain.side_calibration.empty()) {
    plain.side_calibration = calibrationsOf(domain, perimeterCurves(domain), plain);
  }
  const std::vector<std::size_t> hole_sides(domain.holes.size(), 1);
  const std::size_t count = kSplineSpans + 3;
  for (std::size_t i = 0; i < n; ++i) {
    std::vector<double> current, wanted;
    bool rising = true;
    for (std::size_t k = 0; k <= kSplineSamples && rising; ++k) {
      const double t = double(k) / double(kSplineSamples);
      const SimpleDomain::On on{0, i, t};
      std::vector<std::vector<double> > s, h;
      if (!domain.computeParameters(domain.sides[i].eval(t), {}, hole_sides, plain, s, h, &on)) {
        rising = false;
        break;
      }
      double target = t;
      if (options.reparameterization == Target::ArcLength) { target = domain.sides[i].arcFraction(t); }
      if (options.reparameterization == Target::Ribbon && i < options.ribbon_parameter.size() && options.ribbon_parameter[i].size() >= 2) {
        const auto& pairs = options.ribbon_parameter[i];
        std::size_t j = 0;
        while (j + 2 < pairs.size() && pairs[j + 1][0] < t) { ++j; }
        const double width = pairs[j + 1][0] - pairs[j][0];
        const double part = width > 0 ? std::clamp((t - pairs[j][0]) / width, 0.0, 1.0) : 0.0;
        target = pairs[j][1] + part * (pairs[j + 1][1] - pairs[j][1]);
      }
      // (Rising all along: no function of s otherwise. Within rounding.)
      if (!current.empty() && !(s[0][i] >= current.back() - 1e-12)) { rising = false; }
      current.push_back(s[0][i]);
      wanted.push_back(target);
    }
    if (!rising || current.size() != kSplineSamples + 1 || std::abs(current.front()) > 1e-9 || std::abs(current.back() - 1) > 1e-9) { continue; }
    // Least squares for the coefficients between the first (0) and the last (1), with a
    // little of the second differences of the coefficients, which settles the spans that the
    // samples of s leave empty (where s jumps ahead along the side).
    const std::size_t unknowns = count - 2;
    Eigen::MatrixXd A = Eigen::MatrixXd::Zero(unknowns, unknowns);
    Eigen::VectorXd b = Eigen::VectorXd::Zero(unknowns);
    const auto add = [&](const std::array<double, 4>& values, std::size_t first, std::size_t terms, double right_side, double weight) {
      // A row sum over j of values[j] c[first + j] = right_side, with c[0] = 0 and c[count - 1] = 1 known.
      double rhs = right_side;
      for (std::size_t j = 0; j < terms; ++j) {
        if (first + j == count - 1) { rhs -= values[j]; }
      }
      for (std::size_t j = 0; j < terms; ++j) {
        const std::size_t cj = first + j;
        if (cj == 0 || cj == count - 1) { continue; }
        b[long(cj - 1)] += weight * values[j] * rhs;
        for (std::size_t l = 0; l < terms; ++l) {
          const std::size_t cl = first + l;
          if (cl == 0 || cl == count - 1) { continue; }
          A(long(cj - 1), long(cl - 1)) += weight * values[j] * values[l];
        }
      }
    };
    for (std::size_t k = 0; k <= kSplineSamples; ++k) {
      std::size_t first = 0;
      std::array<double, 4> values{};
      cubicBasis(current[k], kSplineSpans, first, values);
      add(values, first, 4, wanted[k], 1.0);
    }
    for (std::size_t j = 0; j + 2 < count; ++j) { add({1.0, -2.0, 1.0, 0.0}, j, 3, 0.0, 1e-6 * double(kSplineSamples)); }
    // The coefficients must rise for g to rise. Where the fit as it is has one below the one
    // before it, the two are tied (one unknown for both) and the fit is repeated, until none
    // falls: g is then level over a span rather than falling.
    SimpleDomain::SideSpline& spline = result[i];
    std::vector<std::size_t> group(count);   // of every coefficient: the unknown it is; the first and the last are known
    for (std::size_t j = 0; j < count; ++j) { group[j] = j; }
    bool sound = false;
    for (std::size_t round = 0; round < count && !sound; ++round) {
      // The unknowns: the groups other than those of the first and the last coefficient.
      std::vector<long> column(count, -1);
      long columns = 0;
      for (std::size_t j = 0; j < count; ++j) {
        if (group[j] == group[0] || group[j] == group[count - 1]) { continue; }
        if (j > 0 && group[j] == group[j - 1]) {
          column[j] = column[j - 1];
        } else {
          column[j] = columns++;
        }
      }
      spline.coefficients.assign(count, 0.0);
      for (std::size_t j = 0; j < count; ++j) {
        if (group[j] == group[count - 1]) { spline.coefficients[j] = 1.0; }
      }
      if (columns > 0) {
        // The normal equations with the tied coefficients added up, the known ones on the right.
        Eigen::MatrixXd R = Eigen::MatrixXd::Zero(columns, columns);
        Eigen::VectorXd r = Eigen::VectorXd::Zero(columns);
        for (std::size_t a = 1; a + 1 < count; ++a) {
          // (Row a - 1 of A c = b is for the coefficient a; a coefficient tied to the last one is 1.)
          double right_side = b[long(a - 1)];
          for (std::size_t l = 1; l + 1 < count; ++l) {
            if (column[l] < 0 && group[l] == group[count - 1]) { right_side -= A(long(a - 1), long(l - 1)); }
          }
          if (column[a] < 0) { continue; }
          r[column[a]] += right_side;
          for (std::size_t l = 1; l + 1 < count; ++l) {
            if (column[l] >= 0) { R(column[a], column[l]) += A(long(a - 1), long(l - 1)); }
          }
        }
        const Eigen::VectorXd z = R.ldlt().solve(r);
        if (!z.allFinite()) { break; }
        for (std::size_t j = 0; j < count; ++j) {
          if (column[j] >= 0) { spline.coefficients[j] = z[column[j]]; }
        }
      }
      // Tie what falls; done if nothing does.
      sound = true;
      for (std::size_t j = 0; j + 1 < count; ++j) {
        if (spline.coefficients[j + 1] < spline.coefficients[j]) {
          sound = false;
          const std::size_t from = group[j + 1], to = group[j];
          for (std::size_t l = 0; l < count; ++l) {
            if (group[l] == from) { group[l] = to; }
          }
        }
      }
    }
    if (!sound) {
      spline = SimpleDomain::SideSpline();
      continue;
    }
    for (std::size_t k = 0; k <= kSplineSamples; ++k) { spline.residual = std::max(spline.residual, std::abs(spline.eval(current[k]) - wanted[k])); }
    // (A function that does not come near: the s of the side stalls along it, and what is wanted
    // there is a jump. The side keeps its s; the residual says by how much it was missed.)
    spline.applied = spline.residual <= kSplineTolerance;
    if (!spline.applied) { spline.coefficients.clear(); }
  }
  return result;
}

} // namespace

double SimpleDomain::SideSpline::eval(double s) const {
  if (coefficients.size() < 4) { return s; }
  if (!(s > 0)) { return coefficients.front(); }
  if (!(s < 1)) { return coefficients.back(); }
  std::size_t first = 0;
  std::array<double, 4> values{};
  cubicBasis(s, coefficients.size() - 3, first, values);
  double value = 0.0;
  for (std::size_t j = 0; j < 4; ++j) { value += values[j] * coefficients[first + j]; }
  return value;
}

int SimpleDomain::SideCalibration::degree() const { return 2 * calibrationHalfOrder(order) - 1; }

double SimpleDomain::SideCalibration::eval(double t) const {
  const std::size_t m = values.size();
  if (m < 2 || !std::isfinite(t)) { return 0.0; }
  if (calibrationOrder(order) > 2) {
    // The natural spline of a higher degree: its piece, or the polynomial that it is beyond an end.
    const std::size_t spans = m - 1, half = std::size_t(calibrationHalfOrder(order)), terms = 2 * half;
    if (pieces.size() != spans * terms || after.size() != half) { return 0.0; }
    const auto polynomial = [](const double* c, std::size_t count, double v) {
      double sum = 0.0;
      for (std::size_t r = count; r-- > 0;) { sum = sum * v + c[r]; }
      return sum;
    };
    const double scaled = t * double(spans);
    if (t < 0) { return polynomial(pieces.data(), half, scaled); }
    if (t > 1) { return polynomial(after.data(), half, scaled - double(spans)); }
    const std::size_t k = std::min(std::size_t(scaled), spans - 1);
    return polynomial(pieces.data() + k * terms, terms, scaled - double(k));
  }
  if (second.size() != m) { return 0.0; }
  const double scaled = t * double(m - 1);
  // (The piece of t; beyond the ends the first or the last, carried on.)
  const std::size_t k = scaled <= 0 ? 0 : std::min(std::size_t(scaled), m - 2);
  const double step = 1.0 / double(m - 1);
  const double b = scaled - double(k), a = 1.0 - b;
  return a * values[k] + b * values[k + 1] + ((a * a * a - a) * second[k] + (b * b * b - b) * second[k + 1]) * step * step / 6.0;
}

double SimpleDomain::SideCalibration::level(double t, int order) {
  // Beyond an end, by x = (how far) / (a quarter): x - x^3 + x^4 / 2 quarters, which leaves the
  // end with the slope 1 and no curvature and is level, without curvature, at x = 1 (at a half).
  // With an order k above 2: x less the integral of the step of the order k - 1, whose slope
  // 1 - S(x) goes from 1 to 0 with k - 1 vanishing derivatives at both ends (the same for k = 2).
  const double reach = 0.25;
  const int k = calibrationOrder(order);
  const auto beyond = [&](double far) {
    const double x = std::min(far / reach, 1.0);
    if (k > 2) {
      // (Near x = 1 as 1/2 less the integral from the other end, which is exact to rounding there.)
      return reach * (x > 0.5 ? 0.5 - smoothStepIntegral<double>(1.0 - x, k - 1) : x - smoothStepIntegral<double>(x, k - 1));
    }
    return reach * (x - x * x * x + 0.5 * x * x * x * x);
  };
  if (t < 0) { return -beyond(-t); }
  if (t > 1) { return 1.0 + beyond(t - 1.0); }
  return t;
}

std::vector<SimpleDomain::SideCalibration> SimpleDomain::sideCalibrations(const ParameterOptions& options) const {
  return calibrationsOf(*this, perimeterCurves(*this), options);
}

std::vector<SimpleDomain::SideSpline> SimpleDomain::sideSplines(const ParameterOptions& options) const {
  return splinesOf(*this, options);
}

std::vector<double> SimpleDomain::sideDeviations(const ParameterOptions& options) const {
  return deviationsOf(perimeterCurves(*this), options);
}

bool SimpleDomain::computeParameters(const Vec3& point, const std::vector<HWidth>& h_width,
                                     const std::vector<std::size_t>& hole_sides,
                                     const ParameterOptions& options,
                                     std::vector<std::vector<double> >& s,
                                     std::vector<std::vector<double> >& h,
                                     const On* on, ParameterDetails* details) const {
  const std::size_t n = sides.size(), num_holes = holes.size();
  s.assign(num_holes + 1, {});
  h.assign(num_holes + 1, {});
  if (details) { *details = ParameterDetails(); }
  if (n < 3 || hole_sides.size() != num_holes || (!h_width.empty() && h_width.size() != n)) { return false; }
  if (!point.allFinite() || !(options.pullback >= 0 && std::isfinite(options.pullback))) { return false; }
  if (!(options.cut_fade >= 0 && options.cut_fade <= 1)) { return false; }
  if (!(options.hole_partner >= 0 && std::isfinite(options.hole_partner))) { return false; }
  // (ConfocalBezier: the blended s, with the confocal parameter mixed in on the sides that need it.)
  const bool bezier = options.side_parameter == SideParameter::ConfocalBezier;
  // (ConfocalShepard: the confocal parameter as it is, with 0 and 1 by the distances from the
  // three sides, on the sides that ConfocalBezier would correct.)
  const bool shepard = options.side_parameter == SideParameter::ConfocalShepard;
  if (shepard && !(options.shepard_power > 0 && std::isfinite(options.shepard_power))) { return false; }
  if ((bezier || shepard) && !options.side_deviation.empty() && options.side_deviation.size() != n) { return false; }
  // (Calibrated: the blended s with a factor along the side, on the parabolas that bulge into the domain.)
  const bool calibrated = options.side_parameter == SideParameter::Calibrated;
  if (calibrated && !options.side_calibration.empty() && options.side_calibration.size() != n) { return false; }
  // (With a parameter along the side itself: the foot point's or the confocal one.)
  const bool with_foot = options.side_parameter != SideParameter::Blended && !bezier && !shepard && !calibrated;
  if (with_foot && !(options.foot_softness >= 0 && std::isfinite(options.foot_softness))) { return false; }
  if (with_foot && !(options.blend_power > 0 && std::isfinite(options.blend_power))) { return false; }
  for (const HWidth& width : h_width) {
    if (!(width[0] > 0) || !(width[1] > 0)) { return false; }
  }
  if (on && (on->loop > num_holes || (on->loop == 0 && (on->side >= n || !(on->u >= 0 && on->u <= 1))))) { return false; }

  // The distance functions take the domain to the left of the perimeter: a
  // perimeter that runs the other way is looked at in the mirror.
  const double mirror = perimeter_inward < 0 ? -1.0 : 1.0;
  const auto mirrored = [mirror](const Vec3& q) { return Vec3(q[0], mirror * q[1], q[2]); };
  const Vec3 p = mirrored(point);
  const std::vector<EdgeCurve> boundaries = perimeterCurves(*this);

  // Where the point is on the perimeter, if it is: on side on->side at
  // on->u, and at a corner on the neighbouring side too.
  std::vector<std::pair<std::size_t, double> > places;
  if (on && on->loop == 0) {
    places.emplace_back(on->side, on->u);
    if (on->u == 0) { places.emplace_back((on->side + n - 1) % n, 1.0); }
    if (on->u == 1) { places.emplace_back((on->side + 1) % n, 0.0); }
  }
  const auto onPiece = [&](std::size_t side, double from, double to) {
    for (const auto& place : places) {
      if (place.first == side && place.second >= from && place.second <= to) { return true; }
    }
    return false;
  };

  // The distances from the holes, then from the sides of the perimeter.
  std::vector<double> hole_distance;
  for (std::size_t k = 0; k < num_holes; ++k) {
    hole_distance.push_back(on && on->loop == k + 1 ? 0.0 : holeDistance(holes[k], point, options.hole_distance));
  }
  // HoleWeight::Partner: r of every hole.
  std::vector<double> partner_radius;
  if (options.hole_weight == HoleWeight::Partner) {
    for (const Circle& hole : holes) { partner_radius.push_back(options.hole_partner * hole.radius); }
  }
  const std::vector<double>* partner = options.hole_weight == HoleWeight::Partner ? &partner_radius : nullptr;
  // FarSides::M8: the sides up to two places from a side are not pulled back.
  const bool beyond_two = options.far_sides == FarSides::M8;
  std::vector<double> d;
  for (std::size_t i = 0; i < n; ++i) {
    d.push_back(onPiece(i, 0.0, 1.0) ? 0.0 : sideDistance(p, boundaries[i], options));
  }
  d.insert(d.end(), hole_distance.begin(), hole_distance.end());

  // ParameterOptions::angle_weighted_corners: the directions of the
  // gradients of the distances from the sides (not of a side the point is
  // on: its corners have the factor 1 whatever the direction), and the
  // factors of the corners of the perimeter as it is, for h of the sides
  // without an h-width below 1 and of the holes.
  const bool angles = options.angle_weighted_corners;
  double step = 0;
  Corners whole;
  std::vector<double> whole_factor;
  if (angles) {
    Vec3 low = Vec3::Constant(std::numeric_limits<double>::infinity()), high = -low;
    for (const EdgeCurve& curve : boundaries) {
      std::visit([&](const auto& points) {
        for (const Vec3& q : points) {
          low = low.cwiseMin(q);
          high = high.cwiseMax(q);
        }
      }, curve);
    }
    // (The step: rounding in the distances is divided by it, and the error of
    // the difference grows with its square. This one keeps both below about
    // 1e-8 of the direction for distances that are good to 1e-13.)
    step = 3e-5 * (high - low).norm();
    if (!(step > 0) || !std::isfinite(step)) { return false; }
    for (std::size_t i = 0; i < n; ++i) {
      whole.direction.push_back(onPiece(i, 0.0, 1.0) ? Vec2(Vec2::Zero()) : distanceDirection(p, boundaries[i], options, step));
      whole.side.push_back(i);
    }
    whole_factor = cornerFactors(d, n, whole);
  }
  const std::vector<double>* whole_corner = angles ? &whole_factor : nullptr;

  // For inspection: the entries of a view (see ParameterDetails).
  std::vector<double> shares;
  using Entry = ParameterDetails::Entry;
  const auto holeEntries = [&](std::vector<Entry>& view, std::size_t first_share) {
    for (std::size_t k = 0; k < num_holes; ++k) {
      view.push_back({k + 1, 0, 0.0, 1.0, hole_distance[k], shares[first_share + k], 1.0});
    }
  };
  if (details) {
    details->distance = d;
    details->views.assign(num_holes + 1, {});
  }

  // h of the sides of the perimeter.
  for (std::size_t i = 0; i < n; ++i) {
    const double hl = h_width.empty() ? 1.0 : h_width[i][0], hr = h_width.empty() ? 1.0 : h_width[i][1];
    if (!(hl < 1) && !(hr < 1)) {
      h[0].push_back(1 - weightShare(d, n, {i, (i + 1) % n}, details ? &shares : nullptr, whole_corner, partner));
      if (details) {
        std::vector<Entry> view;
        for (std::size_t k = 0; k < n; ++k) {
          const std::size_t j = (i + k) % n;
          view.push_back({0, j, 0.0, 1.0, d[j], shares[j], angles ? whole_factor[j] : 1.0});
        }
        holeEntries(view, n);
        details->views[0].push_back(std::move(view));
      }
      continue;
    }
    const std::vector<Piece> b = dividedPerimeter(boundaries, i, hl, hr);
    std::vector<double> d1;
    for (const Piece& piece : b) {
      // (A side that is not cut is the side whose distance is there already.)
      const bool whole_side = piece.from == 0.0 && piece.to == 1.0;
      d1.push_back(whole_side ? d[piece.side] : onPiece(piece.side, piece.from, piece.to) ? 0.0 : sideDistance(p, piece.curve, options));
    }
    // How far the two neighbours count as cut (1: as they are cut).
    const double mu_l = cutShare(hl, options.cut_fade, options.cut_fade_order), mu_r = cutShare(hr, options.cut_fade, options.cut_fade_order);
    const double pullback = options.cut_fade > 0 ? options.pullback * std::max(mu_l, mu_r) : options.pullback;
    if (pullback > 0) {
      // The fork scales d1[3 .. size - 3] of the distances that include the
      // holes', which is this set only when both neighbours are cut and
      // there are no holes; here it is always the sides that are not the
      // side or its neighbours, and never a hole. With FarSides::M8: not the
      // two sides beyond the neighbours either.
      const double L = (edgeLength(b.back().curve) + edgeLength(b[1].curve)) / 2;
      const std::size_t next = (i + 1) % n, previous = (i + n - 1) % n;
      for (std::size_t k = 1; k < b.size(); ++k) {
        const std::size_t ahead = (b[k].side + n - i) % n;
        const bool far = beyond_two ? std::min(ahead, n - ahead) > 2 : b[k].side != next && b[k].side != previous;
        if (far) { d1[k] /= 1 + pullback * d1[0] / L; }
      }
    }
    const std::size_t pieces = d1.size();
    d1.insert(d1.end(), hole_distance.begin(), hole_distance.end());
    // The corners of this perimeter: a whole side has its direction
    // already; a piece of a side has the direction of its own distance.
    Corners cut;
    std::vector<double> cut_factor;
    if (angles) {
      for (const Piece& piece : b) {
        cut.side.push_back(piece.side);
        if (piece.from == 0.0 && piece.to == 1.0) {
          cut.direction.push_back(whole.direction[piece.side]);
        } else {
          cut.direction.push_back(onPiece(piece.side, piece.from, piece.to) ? Vec2(Vec2::Zero())
                                                                            : distanceDirection(p, piece.curve, options, step));
        }
      }
      cut_factor = cornerFactors(d1, pieces, cut);
    }
    // The pieces cut off: the third one (of the next side) and the last
    // but one (of the previous side).
    std::vector<std::pair<std::size_t, double> > partial;
    if (hr < 1 && mu_r < 1) { partial.emplace_back(2, mu_r); }
    if (hl < 1 && mu_l < 1) { partial.emplace_back(pieces - 2, mu_l); }
    if (partial.empty()) {
      h[0].push_back(1 - weightShare(d1, pieces, {0, 1}, details ? &shares : nullptr, angles ? &cut_factor : nullptr, partner));
    } else {
      h[0].push_back(1 - fadedShare(d1, pieces, {0, 1}, partial, details ? &shares : nullptr, angles ? &cut : nullptr, partner));
    }
    if (details) {
      std::vector<Entry> view;
      for (std::size_t k = 0; k < pieces; ++k) {
        view.push_back({0, b[k].side, b[k].from, b[k].to, d1[k], shares[k], angles ? cut_factor[k] : 1.0});
      }
      holeEntries(view, pieces);
      details->views[0].push_back(std::move(view));
    }
  }

  // s of the sides of the perimeter. (Where both neighbours are at distance
  // zero -- the corner opposite a side of a three-sided perimeter -- s has
  // no limit; the middle value stands in.)
  //
  // With a parameter along the side (SideParameter::Foot, Confocal): its weight is 1 on the
  // side and 0 on the two neighbours, where s is then the blended s as it
  // is, 0 or 1 exactly. At the two corners of the side the weight has no
  // limit, but both parts have the same value there (0 or 1).
  if (details && (with_foot || bezier || shepard || calibrated)) {
    details->foot.assign(n, 0.0);
    details->foot_weight.assign(n, 0.0);
  }
  // ConfocalBezier: which sides take the confocal form is a matter of the domain, given with
  // the options or found here.
  std::vector<double> deviation;
  if (bezier || shepard) { deviation = options.side_deviation.empty() ? deviationsOf(boundaries, options) : options.side_deviation; }
  // Calibrated: the calibrations of the sides likewise.
  std::vector<SideCalibration> made;
  if (calibrated && options.side_calibration.empty()) { made = calibrationsOf(*this, boundaries, options); }
  const std::vector<SideCalibration>& calibration = options.side_calibration.empty() ? made : options.side_calibration;
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t im = (i + n - 1) % n, ip = (i + 1) % n;
    const double blended = d[im] == 0 && d[ip] == 0 ? 0.5 : d[im] / (d[im] + d[ip]);
    // A reversed parabola keeps the blended s, whatever is chosen: the parameters along it
    // (foot point, confocal) jump on its axis, which runs through the domain.
    if (sides[i].reversed(perimeter_inward)) {
      s[0].push_back(blended);
      continue;
    }
    if (calibrated) {
      double value = blended;
      // (On a neighbour s is the blended one, 0 or 1 exactly.)
      if (calibration[i].applied && d[im] > 0 && d[ip] > 0) {
        // On the side itself the parameter is known, and is s.
        bool known = false;
        for (const auto& place : places) {
          if (place.first == i) {
            value = place.second;
            known = true;
            if (details) {
              details->foot[i] = place.second;
              details->foot_weight[i] = std::exp(calibration[i].eval(place.second));
            }
          }
        }
        if (!known) {
          if (const auto tau = confocalParabolaParameter(p, std::get<Parabola>(boundaries[i]))) {
            const double log_c = calibration[i].eval(SideCalibration::level(*tau, calibration[i].order));
            const double made_s = calibratedS(d[im], d[ip], log_c);
            if (std::isfinite(made_s)) {
              value = made_s;
              if (details) {
                details->foot[i] = *tau;
                details->foot_weight[i] = std::exp(log_c);
              }
            }
          }
        }
      }
      s[0].push_back(value);
      continue;
    }
    if (bezier) {
      double value = blended;
      if (deviation[i] > options.deviation_threshold) {
        // On the side itself the parameter is known.
        double tau = 0.0;
        bool known = false;
        for (const auto& place : places) {
          if (place.first == i) {
            tau = place.second;
            known = true;
          }
        }
        if (!known) { tau = exitParameter(p, boundaries[i]); }
        const double w = 2.0 * blended * (1.0 - blended);
        // (On the two neighbours w is 0 and s the blended s, 0 or 1, whatever tau is.)
        const double mixed = w > 0 ? (1.0 - w) * blended + w * tau : blended;
        if (std::isfinite(mixed)) {
          value = std::clamp(mixed, 0.0, 1.0);
          if (details) {
            details->foot[i] = tau;
            details->foot_weight[i] = w;
          }
        }
      }
      s[0].push_back(value);
      continue;
    }
    if (shepard) {
      // On the sides whose blended s runs badly (as for ConfocalBezier):
      // s = (tau d[i]^-p + d[i+1]^-p) / (d[i-1]^-p + d[i]^-p + d[i+1]^-p): 0, tau and 1 by the
      // weights of the three sides, here divided by that of the nearest (no overflow of a
      // power). On a neighbour (and at the corners) it is the blended s, 0 or 1; on the side
      // itself tau, which is known there. The other sides keep the blended s.
      double value = blended;
      if (deviation[i] > options.deviation_threshold && d[im] > 0 && d[ip] > 0) {
        double tau = 0.0;
        bool known = false;
        for (const auto& place : places) {
          if (place.first == i) {
            tau = place.second;
            known = true;
          }
        }
        if (!known) { tau = exitParameter(p, boundaries[i]); }
        if (options.arc_length) { tau = arcAlong(boundaries[i], tau); }
        double share = 1.0, mixed = tau;
        if (d[i] > 0) {
          const double least = std::min({d[im], d[i], d[ip]});
          const double before = std::pow(least / d[im], options.shepard_power), own = std::pow(least / d[i], options.shepard_power),
                       after = std::pow(least / d[ip], options.shepard_power);
          const double sum = before + own + after;
          share = own / sum;
          mixed = (tau * own + after) / sum;
        }
        if (std::isfinite(mixed)) {
          value = std::clamp(mixed, 0.0, 1.0);
          if (details) {
            details->foot[i] = tau;
            details->foot_weight[i] = share;
          }
        }
      }
      s[0].push_back(value);
      continue;
    }
    if (!with_foot) {
      s[0].push_back(blended);
      continue;
    }
    const double product = d[im] * d[ip], total = product + d[i] * d[i];
    const double chord = chordLength(boundaries[i]);
    if (!(product > 0) || !(total > 0) || !std::isfinite(total) || !(chord > 0)) {
      s[0].push_back(blended);
      continue;
    }
    double lambda = product / total;
    if (options.blend_power != 1.0) {
      // P^k / (P^k + d^(2 k)) = 1 / (1 + (d^2 / P)^k)
      lambda = 1.0 / (1.0 + std::pow(d[i] * d[i] / product, options.blend_power));
      if (!std::isfinite(lambda)) {
        s[0].push_back(blended);
        continue;
      }
    }
    // On the side itself the parameter is known.
    double t = 0.0;
    bool known = false;
    for (const auto& place : places) {
      if (place.first == i) {
        t = place.second;
        known = true;
      }
    }
    if (!known) { t = alongParameter(p, boundaries[i], options); }
    double foot = softClamp(t, options.foot_softness * d[i] / chord);
    if (options.arc_length) { foot = arcFraction(boundaries[i], foot); }
    s[0].push_back(std::clamp((1 - lambda) * blended + lambda * foot, 0.0, 1.0));
    if (details) {
      details->foot[i] = foot;
      details->foot_weight[i] = lambda;
    }
  }

  // ParameterOptions::reparameterization: s of every side through the function of the side.
  if (options.reparameterization != Reparameterization::None) {
    std::vector<SideSpline> fitted;
    if (options.side_spline.empty()) { fitted = splinesOf(*this, options); }
    const std::vector<SideSpline>& splines = options.side_spline.empty() ? fitted : options.side_spline;
    if (splines.size() != n) { return false; }
    for (std::size_t i = 0; i < n; ++i) {
      if (splines[i].applied) { s[0][i] = std::clamp(splines[i].eval(s[0][i]), 0.0, 1.0); }
    }
  }

  // The holes: one pair for all the sides of a hole.
  for (std::size_t k = 0; k < num_holes; ++k) {
    // (The perimeter as it is: not cut, and no side nearer than it is.)
    const double rest = 1 - weightShare(d, n, {n + k}, details ? &shares : nullptr, whole_corner, partner);
    const double hole_h = partner ? rest : std::sqrt(rest);
    if (details) {
      std::vector<Entry> view;
      for (std::size_t j = 0; j < n; ++j) { view.push_back({0, j, 0.0, 1.0, d[j], shares[j], angles ? whole_factor[j] : 1.0}); }
      holeEntries(view, n);
      details->views[k + 1].push_back(std::move(view));
    }
    const double hole_s = holes[k].parameter(point);
    s[k + 1].assign(hole_sides[k], hole_s);
    h[k + 1].assign(hole_sides[k], hole_h);
  }

  for (std::size_t loop = 0; loop < s.size(); ++loop) {
    for (std::size_t side = 0; side < s[loop].size(); ++side) {
      if (!std::isfinite(s[loop][side]) || !std::isfinite(h[loop][side])) { return false; }
    }
  }
  return true;
}

} // namespace libcdgbs
