#include "libcdgbs/SimpleDomain.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <ostream>
#include <sstream>

#include <Eigen/Dense>

namespace libcdgbs {

namespace {

using Vec3 = SimpleDomain::Vec3;
using Edge = SimpleDomain::Edge;
using Loop = SimpleDomain::Loop;

const double kTwoPi = 6.283185307179586476925286766559;

bool fail(std::string* why, const std::string& reason) {
  if (why) { *why = reason; }
  return false;
}

std::string loopName(std::size_t loop) {
  return loop == 0 ? std::string("the perimeter") : "hole " + std::to_string(loop);
}

// The loop as a polygon in the plane: the samples of its sides, the joint of
// two sides once.
std::vector<Eigen::Vector2d> polygonOf(const Loop& loop) {
  std::vector<Eigen::Vector2d> polygon;
  for (const Edge& edge : loop) {
    for (std::size_t i = 0; i + 1 < edge.size(); ++i) { polygon.emplace_back(edge[i][0], edge[i][1]); }
  }
  return polygon;
}

// Enclosed area, positive for a counter-clockwise polygon.
double signedArea(const std::vector<Eigen::Vector2d>& polygon) {
  double area = 0.0;
  for (std::size_t i = 0; i < polygon.size(); ++i) {
    const Eigen::Vector2d& a = polygon[i];
    const Eigen::Vector2d& b = polygon[(i + 1) % polygon.size()];
    area += 0.5 * (a.x() * b.y() - a.y() * b.x());
  }
  return area;
}

// Square of the diagonal of the bounding box: the scale areas are compared to.
double extentSquared(const std::vector<Eigen::Vector2d>& polygon) {
  if (polygon.empty()) { return 0.0; }
  Eigen::Vector2d low = polygon[0], high = polygon[0];
  for (const Eigen::Vector2d& p : polygon) {
    low = low.cwiseMin(p);
    high = high.cwiseMax(p);
  }
  return (high - low).squaredNorm();
}

// An area below this fraction of the squared extent is none: what rounding
// leaves of a loop that runs back over itself.
const double kNoArea = 1e-9;

// Two sides join if their ends are within this fraction of the loop's extent.
const double kJoint = 1e-6;

double orientation(const Eigen::Vector2d& a, const Eigen::Vector2d& b, const Eigen::Vector2d& c) {
  return (b.x() - a.x()) * (c.y() - a.y()) - (b.y() - a.y()) * (c.x() - a.x());
}

// c on the segment ab, given that the three are collinear.
bool within(const Eigen::Vector2d& a, const Eigen::Vector2d& b, const Eigen::Vector2d& c) {
  return std::min(a.x(), b.x()) <= c.x() && c.x() <= std::max(a.x(), b.x()) &&
         std::min(a.y(), b.y()) <= c.y() && c.y() <= std::max(a.y(), b.y());
}

// The segments ab and cd have a point in common (crossing, touching or
// overlapping).
bool segmentsMeet(const Eigen::Vector2d& a, const Eigen::Vector2d& b,
                  const Eigen::Vector2d& c, const Eigen::Vector2d& d) {
  if (std::max(a.x(), b.x()) < std::min(c.x(), d.x()) || std::max(c.x(), d.x()) < std::min(a.x(), b.x()) ||
      std::max(a.y(), b.y()) < std::min(c.y(), d.y()) || std::max(c.y(), d.y()) < std::min(a.y(), b.y())) {
    return false;
  }
  const double o1 = orientation(a, b, c), o2 = orientation(a, b, d);
  const double o3 = orientation(c, d, a), o4 = orientation(c, d, b);
  if (((o1 > 0 && o2 < 0) || (o1 < 0 && o2 > 0)) && ((o3 > 0 && o4 < 0) || (o3 < 0 && o4 > 0))) { return true; }
  return (o1 == 0 && within(a, b, c)) || (o2 == 0 && within(a, b, d)) ||
         (o3 == 0 && within(c, d, a)) || (o4 == 0 && within(c, d, b));
}

// p inside the polygon (even-odd rule; p is not on its boundary).
bool inside(const std::vector<Eigen::Vector2d>& polygon, const Eigen::Vector2d& p) {
  bool in = false;
  for (std::size_t i = 0, j = polygon.size() - 1; i < polygon.size(); j = i++) {
    const Eigen::Vector2d& a = polygon[i];
    const Eigen::Vector2d& b = polygon[j];
    if ((a.y() > p.y()) != (b.y() > p.y()) &&
        p.x() < (b.x() - a.x()) * (p.y() - a.y()) / (b.y() - a.y()) + a.x()) {
      in = !in;
    }
  }
  return in;
}

// The form of the loops that fit() and sample() rely on.
bool wellFormed(const std::vector<Loop>& loops, std::string* why) {
  if (loops.empty() || loops[0].empty()) { return fail(why, "the domain has no perimeter"); }
  for (std::size_t loop = 0; loop < loops.size(); ++loop) {
    if (loops[loop].empty()) { return fail(why, loopName(loop) + " has no sides"); }
    for (std::size_t side = 0; side < loops[loop].size(); ++side) {
      const Edge& edge = loops[loop][side];
      if (edge.size() < 2) {
        return fail(why, "side " + std::to_string(side) + " of " + loopName(loop) + " has fewer than two samples");
      }
      for (const Vec3& p : edge) {
        if (!p.allFinite()) { return fail(why, loopName(loop) + " has samples that are not finite"); }
      }
    }
  }
  return true;
}

// The length of the quadratic Bezier arc from its start to the parameter t:
// the integral of |C'| = 2 sqrt(a t^2 + b t + c) in closed form.
double parabolaLength(const std::array<Vec3, 3>& p, double t) {
  const Vec3 A = p[0] - 2 * p[1] + p[2], D = p[1] - p[0];
  const double a = A.dot(A), b = 2 * A.dot(D), c = D.dot(D);
  // (No curvature to speak of: a straight line at constant speed.)
  if (!(a > 1e-24 * (c + a))) { return 2 * std::sqrt(c) * t; }
  const double disc = 4 * a * c - b * b;  // >= 0; 0: the control points are in line
  const auto F = [&](double x) {
    const double w = 2 * a * x + b;
    const double q = std::max(a * x * x + b * x + c, 0.0);
    if (!(disc > 1e-14 * a * (c + a))) { return w * std::abs(w) / (8 * a * std::sqrt(a)); }
    return w * std::sqrt(q) / (4 * a) + disc / (8 * a * std::sqrt(a)) * std::asinh(w / std::sqrt(disc));
  };
  return 2 * (F(t) - F(0));
}

// The row of samples of the arc that nearestOnArc() starts from: the same for every point
// that is asked for on one arc.
const int kArcSteps = 600;
std::vector<Vec3> arcRow(const std::array<Vec3, 3>& p) {
  const Vec3 A = p[0] - 2 * p[1] + p[2], B = 2 * (p[1] - p[0]);
  std::vector<Vec3> row;
  row.reserve(kArcSteps + 1);
  for (int k = 0; k <= kArcSteps; ++k) {
    const double t = double(k) / kArcSteps;
    row.push_back(Vec3(p[0] + B * t + A * (t * t)));
  }
  return row;
}

// The parameter in [0, 1] of the point of the arc nearest to q: from the
// nearest of a row of samples (`row`: arcRow(p)), by Newton's method within a step of it.
double nearestOnArc(const std::array<Vec3, 3>& p, const std::vector<Vec3>& row, const Vec3& q) {
  const Vec3 A = p[0] - 2 * p[1] + p[2], B = 2 * (p[1] - p[0]);
  const auto at = [&](double t) { return Vec3(p[0] + B * t + A * (t * t)); };
  const int kSteps = kArcSteps;
  int best = 0;
  double best_distance = std::numeric_limits<double>::infinity();
  for (int k = 0; k <= kSteps; ++k) {
    const double distance = (row[std::size_t(k)] - q).squaredNorm();
    if (distance < best_distance) {
      best_distance = distance;
      best = k;
    }
  }
  double t = double(best) / kSteps;
  const double lo = std::max(0.0, t - 1.0 / kSteps), hi = std::min(1.0, t + 1.0 / kSteps);
  for (int iteration = 0; iteration < 40; ++iteration) {
    const Vec3 r = at(t) - q, v = B + 2 * A * t;
    const double f = r.dot(v), df = v.dot(v) + 2 * r.dot(A);
    if (!(df > 0)) { break; }
    const double next = std::clamp(t - f / df, lo, hi);
    const bool settled = std::abs(next - t) <= 1e-15;
    t = next;
    if (settled) { break; }
  }
  return t;
}

// The largest distance of the samples of a side from the arc.
double deviation(const std::array<Vec3, 3>& p, const Edge& e) {
  double worst = 0;
  const std::vector<Vec3> row = arcRow(p);
  for (const Vec3& q : e) {
    const double t = nearestOnArc(p, row, q);
    worst = std::max(worst, (p[0] * (1 - t) * (1 - t) + p[1] * 2 * (1 - t) * t + p[2] * t * t - q).norm());
  }
  return worst;
}

// Options::Fit::Distance: the middle control point of the parabola refitted
// to the shape of the side. Kept only if it is finite and no farther from
// the samples than the parabola it started from.
void refitByDistance(SimpleDomain::Side& side, const Edge& e, std::size_t iterations) {
  if (!side.parabola || e.size() < 3) { return; }
  const double scale = (side.points[2] - side.points[0]).norm();
  std::array<Vec3, 3> p = side.points;
  for (std::size_t round = 0; round < iterations; ++round) {
    double AtA = 0;
    Vec3 Atb = Vec3::Zero();
    const std::vector<Vec3> row = arcRow(p);
    for (const Vec3& q : e) {
      const double t = nearestOnArc(p, row, q);
      const double A = 2 * t * (1 - t);
      AtA += A * A;
      Atb += A * (q - (1 - t) * (1 - t) * p[0] - t * t * p[2]);
    }
    if (!(AtA > 0)) { return; }
    Vec3 p1 = Atb / AtA;
    p1[2] = 0;
    if (!p1.allFinite()) { return; }
    const double moved = (p1 - p[1]).norm();
    p[1] = p1;
    if (!(moved > 1e-12 * scale)) { break; }
  }
  if (deviation(p, e) <= deviation(side.points, e)) { side.points = p; }
}

// The straight line or parabola of a side of the perimeter; `inward` is +1 if
// the domain is to the left of the side's direction, -1 if to the right.
SimpleDomain::Side fitSide(const Edge& e, double inward, double min_bulge, double min_reverse_bulge) {
  const Vec3 p0 = e.front(), p2 = e.back();
  SimpleDomain::Side line;
  line.points = {p0, (p0 + p2) / 2, p2};
  if (e.size() < 3) { return line; }

  // Least-squares fit of the middle control point, the ends kept, over the
  // centripetal parameters of the samples.
  std::vector<double> t;
  t.push_back(0);
  for (std::size_t i = 1; i < e.size(); ++i) {
    auto d = std::sqrt((e[i] - e[i-1]).norm());
    t.push_back(t.back() + d);
  }
  if (!(t.back() > 0)) { return line; }
  for (std::size_t i = 1; i < e.size(); ++i) { t[i] /= t.back(); }
  double AtA = 0, Atx = 0, Aty = 0;
  for (std::size_t i = 0; i < e.size(); ++i) {
    auto t1 = (1 - t[i]) * (1 - t[i]), t2 = t[i] * t[i];
    double A = 2 * t[i] * (1 - t[i]);
    AtA += A * A;
    Atx += A * (e[i][0] - t1 * p0[0] - t2 * p2[0]);
    Aty += A * (e[i][1] - t1 * p0[1] - t2 * p2[1]);
  }
  if (!(AtA > 0)) { return line; }
  Vec3 p1(Atx / AtA, Aty / AtA, 0);
  if (!p1.allFinite()) { return line; }

  // A straight line if the control point is close to the chord: on the
  // domain's side of it nearer than min_bulge, on the other side (a reversed
  // parabola) nearer than min_reverse_bulge.
  Vec3 d = (p2 - p0).normalized(), n(-d[1], d[0], 0);
  double signed_distance = inward * (p1 - p0).dot(n);
  const double chord = (p2 - p0).norm();
  if (signed_distance < chord * min_bulge && !(signed_distance < 0 && -signed_distance >= chord * min_reverse_bulge)) { return line; }
  SimpleDomain::Side parabola;
  parabola.parabola = true;
  parabola.points = {p0, p1, p2};
  return parabola;
}

SimpleDomain::Circle fitCircle(const Loop& loop, double turn) {
  SimpleDomain::Circle circle;
  Vec3 center(0, 0, 0);
  std::size_t k = 0;
  for (const Edge& edge : loop) {
    k += edge.size() - 1;
    for (std::size_t i = 1; i < edge.size(); ++i) { center += edge[i]; }
  }
  center /= double(k);
  double r = 0;
  for (const Edge& edge : loop) {
    for (std::size_t i = 1; i < edge.size(); ++i) { r += (edge[i] - center).norm(); }
  }
  r /= double(k);
  Vec3 dev = (loop[0][0] - center).normalized();
  circle.center = center;
  circle.radius = r;
  circle.start_angle = std::atan2(dev[1], dev[0]);
  circle.turn = turn;
  circle.samples = k;
  circle.major = circle.minor = r;
  return circle;
}

// The mean distance of the points of an ellipse from its centre, uniformly
// in the eccentric anomaly: (2 a / pi) E(k), k^2 = 1 - b^2 / a^2, with the
// complete elliptic integral of the second kind by the arithmetic-geometric
// mean.
double meanRadius(double a, double b) {
  double x = 1.0, y = b / a, c = std::sqrt(std::max(0.0, 1.0 - y * y)), sum = 0.5 * c * c, power = 1.0;
  for (int n = 0; n < 40 && std::abs(c) > 1e-17; ++n) {
    const double next = 0.5 * (x + y);
    c = 0.5 * (x - y);
    y = std::sqrt(x * y);
    x = next;
    sum += power * c * c;
    power *= 2.0;
  }
  // E = K (1 - sum), K = pi / (2 x); so (2 a / pi) E = a (1 - sum) / x.
  return a * (1.0 - sum) / x;
}

// The point of an ellipse at the eccentric anomaly phi.
Vec3 ellipsePoint(const SimpleDomain::Circle& e, double phi) {
  const double ca = std::cos(e.axis_angle), sa = std::sin(e.axis_angle);
  const double u = e.major * std::cos(phi), v = e.minor * std::sin(phi);
  return e.center + Vec3(ca * u - sa * v, sa * u + ca * v, 0);
}

// The eccentric anomaly, in (-pi, pi], of the point where an ellipse is met
// by the hyperbola through `point` that has its foci: with (u, v) the point
// in the frame of the axes and A >= B the semi-axes of the confocal ellipse
// through it, cos t = u / A and sin t = v / B. False on the segment between
// the foci, where there is none (B = 0).
bool confocalAnomaly(const SimpleDomain::Circle& e, const Vec3& point, double& t) {
  const double ca = std::cos(e.axis_angle), sa = std::sin(e.axis_angle);
  const double x = point[0] - e.center[0], y = point[1] - e.center[1];
  const double u = ca * x + sa * y, v = -sa * x + ca * y;
  const double c2 = e.major * e.major - e.minor * e.minor;
  // (The discriminant (u^2 + v^2 + c^2)^2 - 4 c^2 u^2, without the difference.)
  const double q = u * u + v * v - c2, root = std::sqrt(q * q + 4 * c2 * v * v);
  // (B^2 = (q + root) / 2; beside the segment between the foci, where q < 0, in the form
  // without the difference.)
  const double A2 = 0.5 * (u * u + v * v + c2 + root), B2 = q < 0 ? 2 * c2 * v * v / (root - q) : 0.5 * (q + root);
  if (!(B2 > 0) || !(A2 > 0) || !std::isfinite(A2)) { return false; }
  t = std::atan2(v * std::sqrt(A2), u * std::sqrt(B2));
  return std::isfinite(t);
}

// The hole as an ellipse if its best ellipse is far enough from the circle.
void fitHole(const Loop& loop, double min_ellipse, SimpleDomain::Circle& hole) {
  std::vector<Vec3> points;
  for (const Edge& edge : loop) {
    for (std::size_t i = 1; i < edge.size(); ++i) { points.push_back(edge[i]); }
  }
  SimpleDomain::Circle ellipse = hole;
  if (!SimpleDomain::fitEllipse(points, ellipse)) { return; }
  if (!(std::abs(1 - ellipse.major / hole.radius) > min_ellipse)) { return; }
  // (A first sample between the foci has no place on the ellipse: the circle then.)
  if (!confocalAnomaly(ellipse, loop[0][0], ellipse.start_angle)) { return; }
  hole = ellipse;
}

} // namespace

SimpleDomain::Vec3 SimpleDomain::Side::eval(double u) const {
  if (!parabola) { return points[0] * (1 - u) + points[2] * u; }
  return points[0] * (1 - u) * (1 - u) + points[1] * 2 * (1 - u) * u + points[2] * u * u;
}

bool SimpleDomain::Side::reversed(double inward) const {
  if (!parabola) { return false; }
  const Vec3 t0 = points[1] - points[0], t1 = points[2] - points[1];
  return (inward < 0 ? -1.0 : 1.0) * (t0[0] * t1[1] - t0[1] * t1[0]) >= 0;
}

bool SimpleDomain::contains(const Vec3& point) const {
  const Eigen::Vector2d p(point[0], point[1]);
  for (const Circle& hole : holes) {
    if (hole.covers(point)) { return false; }
  }
  std::vector<Eigen::Vector2d> polygon;
  for (const Side& side : sides) {
    const int steps = side.parabola ? 64 : 1;
    for (int k = 0; k < steps; ++k) {
      const Vec3 q = side.eval(double(k) / steps);
      polygon.emplace_back(q[0], q[1]);
    }
  }
  return polygon.size() >= 3 && inside(polygon, p);
}

std::vector<SimpleDomain::Vec3> SimpleDomain::zoneNodes(std::size_t side) const {
  std::vector<Vec3> nodes;
  if (side >= sides.size() || !sides[side].reversed(perimeter_inward)) { return nodes; }
  using Vec2 = Eigen::Vector2d;
  const auto& points = sides[side].points;
  const Vec2 v0(points[0][0], points[0][1]), p1(points[1][0], points[1][1]), v1(points[2][0], points[2][1]);
  const Vec2 t0 = p1 - v0, t1 = v1 - p1;
  if (!(t0.norm() > 0) || !(t1.norm() > 0)) { return nodes; }
  const double inward = perimeter_inward < 0 ? -1.0 : 1.0;
  // The normals into the domain; the tangents away from the side.
  const Vec2 n0 = inward * Vec2(-t0[1], t0[0]), n1 = inward * Vec2(-t1[1], t1[0]);
  // Where the ray from a along u meets the ray from b along w, if it does.
  const auto meet = [&](const Vec2& a, const Vec2& u, const Vec2& b, const Vec2& w) {
    const double det = u[0] * (-w[1]) - u[1] * (-w[0]);
    if (det == 0 || !std::isfinite(det)) { return; }
    const Vec2 r = b - a;
    const double s = (r[0] * (-w[1]) - r[1] * (-w[0])) / det;
    const double t = (u[0] * r[1] - u[1] * r[0]) / det;
    if (!(s >= 0) || !(t >= 0) || !std::isfinite(s) || !std::isfinite(t)) { return; }
    const Vec2 at = a + s * u;
    nodes.emplace_back(at[0], at[1], 0.0);
  };
  meet(v0, n0, v1, t1);
  meet(v1, n1, v0, Vec2(-t0));
  return nodes;
}

bool SimpleDomain::behindNormal(std::size_t side) const {
  if (side >= sides.size() || !sides[side].reversed(perimeter_inward)) { return false; }
  const auto& points = sides[side].points;
  const Vec3 t0 = points[1] - points[0], t1 = points[2] - points[1], chord = points[2] - points[0];
  return t0.dot(chord) < 0 || t1.dot(chord) < 0;
}

bool SimpleDomain::acceptable(std::size_t side, bool zone_nodes) const {
  if (behindNormal(side)) { return false; }
  if (!zone_nodes) { return true; }
  for (const Vec3& node : zoneNodes(side)) {
    if (contains(node)) { return false; }
  }
  return true;
}

double SimpleDomain::Side::arcFraction(double u) const {
  u = std::clamp(u, 0.0, 1.0);
  if (!parabola) { return u; }
  const double whole = parabolaLength(points, 1.0);
  if (!(whole > 0) || !std::isfinite(whole)) { return u; }
  return std::clamp(parabolaLength(points, u) / whole, 0.0, 1.0);
}

double SimpleDomain::Side::arcAlong(double u) const {
  if (!parabola) { return u; }
  const double whole = parabolaLength(points, 1.0);
  if (!(whole > 0) || !std::isfinite(whole)) { return u; }
  return parabolaLength(points, u) / whole;
}

double SimpleDomain::Side::parameterAtArc(double fraction) const {
  fraction = std::clamp(fraction, 0.0, 1.0);
  if (!parabola || fraction == 0.0 || fraction == 1.0) { return fraction; }
  // The fraction increases with the parameter: bisection, then Newton's
  // steps kept within the bracket.
  double lo = 0.0, hi = 1.0, u = fraction;
  const Vec3 A = points[0] - 2 * points[1] + points[2], B = 2 * (points[1] - points[0]);
  const double whole = parabolaLength(points, 1.0);
  if (!(whole > 0) || !std::isfinite(whole)) { return fraction; }
  for (int iteration = 0; iteration < 200; ++iteration) {
    const double f = arcFraction(u) - fraction;
    if (f == 0.0) { break; }
    (f > 0 ? hi : lo) = u;
    if (!(hi - lo > 1e-16)) { break; }
    const double speed = (B + 2 * A * u).norm() / whole;
    double next = speed > 0 ? u - f / speed : 0.5 * (lo + hi);
    if (!(next > lo && next < hi)) { next = 0.5 * (lo + hi); }
    if (next == u) { break; }
    u = next;
  }
  return u;
}

double SimpleDomain::sampleParameter(std::size_t side, std::size_t i, std::size_t n) const {
  if (n == 0 || i == 0) { return 0.0; }
  if (i >= n) { return 1.0; }
  const double u = double(i) / double(n);
  if (!arc_length_samples || side >= sides.size()) { return u; }
  return sides[side].parameterAtArc(u);
}

SimpleDomain::Vec3 SimpleDomain::Circle::eval(double t) const {
  const double phi = start_angle + turn * (kTwoPi * t);
  if (ellipse) { return ellipsePoint(*this, phi); }
  return center + Vec3(std::cos(phi), std::sin(phi), 0) * radius;
}

double SimpleDomain::Circle::parameter(const Vec3& point) const {
  double angle = 0;
  if (ellipse) {
    if (!confocalAnomaly(*this, point, angle)) { return 0.0; }
  } else {
    const Vec3 dev = (point - center).normalized();
    angle = std::atan2(dev[1], dev[0]);
  }
  // (P. Salvi's circles run clockwise: turn = -1 gives his expression.)
  double s = std::fmod(turn * (angle - start_angle) + 10 * kTwoPi, kTwoPi) / kTwoPi;
  if (!(s < 1)) { s = 0; }
  return s;
}

bool SimpleDomain::Circle::covers(const Vec3& point) const {
  const double x = point[0] - center[0], y = point[1] - center[1];
  if (!ellipse) { return !(Eigen::Vector2d(x, y).norm() > radius); }
  const double ca = std::cos(axis_angle), sa = std::sin(axis_angle);
  const double u = (ca * x + sa * y) / major, v = (-sa * x + ca * y) / minor;
  return !(u * u + v * v > 1);
}

bool SimpleDomain::fitEllipse(const std::vector<Vec3>& points, Circle& ellipse) {
  if (points.size() < 5) { return false; }
  // Coordinates in which the points fill [-1, 1]^2: the numbers stay of one size.
  Eigen::Vector2d low = points[0].head<2>(), high = low;
  double z = 0;
  for (const Vec3& p : points) {
    if (!p.allFinite()) { return false; }
    low = low.cwiseMin(p.head<2>());
    high = high.cwiseMax(p.head<2>());
    z += p[2];
  }
  const Eigen::Vector2d middle = 0.5 * (low + high);
  const double sigma = 0.5 * (high - low).maxCoeff();
  if (!(sigma > 0) || !std::isfinite(sigma)) { return false; }
  // The scatter matrix of (x^2, x y, y^2 | x, y, 1) in blocks.
  Eigen::Matrix3d S1 = Eigen::Matrix3d::Zero(), S2 = S1, S3 = S1;
  for (const Vec3& p : points) {
    const double x = (p[0] - middle[0]) / sigma, y = (p[1] - middle[1]) / sigma;
    const Eigen::Vector3d quadratic(x * x, x * y, y * y), linear(x, y, 1);
    S1 += quadratic * quadratic.transpose();
    S2 += quadratic * linear.transpose();
    S3 += linear * linear.transpose();
  }
  // (D, E, F) = T (A, B, C); S3 is singular only for points on a line.
  const Eigen::FullPivLU<Eigen::Matrix3d> lu(S3);
  if (!lu.isInvertible()) { return false; }
  const Eigen::Matrix3d T = -lu.solve(S2.transpose());
  const Eigen::Matrix3d M = S1 + S2 * T;
  // C1^-1 M with the matrix C1 of the constraint 4 A C - B^2 = 1. It is not
  // symmetric: the eigenvectors of a general matrix.
  Eigen::Matrix3d reduced;
  reduced.row(0) = 0.5 * M.row(2);
  reduced.row(1) = -M.row(1);
  reduced.row(2) = 0.5 * M.row(0);
  if (!reduced.allFinite()) { return false; }
  const Eigen::EigenSolver<Eigen::Matrix3d> solver(reduced);
  if (solver.info() != Eigen::Success) { return false; }
  // The one eigenvector with 4 A C - B^2 > 0 is the ellipse.
  Eigen::Vector3d a1 = Eigen::Vector3d::Zero();
  double best = 0;
  for (int k = 0; k < 3; ++k) {
    const Eigen::Vector3cd complex = solver.eigenvectors().col(k);
    // (A real vector up to a common factor: turned so that its largest entry is real.)
    int at = 0;
    complex.cwiseAbs().maxCoeff(&at);
    if (!(std::abs(complex[at]) > 0)) { continue; }
    const Eigen::Vector3cd turned = complex / complex[at];
    if (turned.imag().norm() > 1e-8) { continue; }
    const Eigen::Vector3d v = turned.real().normalized();
    const double condition = 4 * v[0] * v[2] - v[1] * v[1];
    if (condition > best) {
      best = condition;
      a1 = v;
    }
  }
  if (!(best > 0)) { return false; }
  const Eigen::Vector3d a2 = T * a1;
  const double A = a1[0], B = a1[1], C = a1[2], D = a2[0], E = a2[1], F = a2[2];
  // The centre: where the gradient vanishes. Then f = f0 + (the quadratic part about it).
  const double det = 4 * A * C - B * B;
  const double x0 = (B * E - 2 * C * D) / det, y0 = (B * D - 2 * A * E) / det;
  double f0 = A * x0 * x0 + B * x0 * y0 + C * y0 * y0 + D * x0 + E * y0 + F;
  Eigen::Matrix2d Q;
  Q << A, 0.5 * B, 0.5 * B, C;
  const Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> axes(Q);
  if (axes.info() != Eigen::Success) { return false; }
  // (Both eigenvalues have one sign; with the other sign for f0 the conic is a real ellipse.)
  Eigen::Vector2d lambda = axes.eigenvalues();
  int major_index = 0;
  if (lambda[0] < 0) {
    lambda = -lambda;
    f0 = -f0;
    major_index = 1;  // now the smaller of the two
    std::swap(lambda[0], lambda[1]);
  }
  if (!(lambda[0] > 0) || !(f0 < 0)) { return false; }
  const double major = sigma * std::sqrt(-f0 / lambda[0]), minor = sigma * std::sqrt(-f0 / lambda[1]);
  const Eigen::Vector2d direction = axes.eigenvectors().col(major_index);
  if (!(minor > 0) || !(major >= minor) || !std::isfinite(major) || !std::isfinite(x0) || !std::isfinite(y0)) { return false; }
  double angle = std::atan2(direction[1], direction[0]);
  // (A direction, not a vector: in (-pi/2, pi/2].)
  if (angle > 0.25 * kTwoPi) { angle -= 0.5 * kTwoPi; }
  if (angle <= -0.25 * kTwoPi) { angle += 0.5 * kTwoPi; }
  ellipse.center = Vec3(middle[0] + sigma * x0, middle[1] + sigma * y0, z / double(points.size()));
  ellipse.major = major;
  ellipse.minor = minor;
  ellipse.axis_angle = angle;
  ellipse.radius = meanRadius(major, minor);
  ellipse.ellipse = true;
  return true;
}

bool SimpleDomain::fit(const std::vector<Loop>& loops, const Options& options, std::string* why) {
  sides.clear();
  holes.clear();
  if (!wellFormed(loops, why)) { return false; }
  if (!(options.min_bulge >= 0)) { return fail(why, "the smallest bulge of a parabola must not be negative"); }
  if (!(options.min_reverse_bulge >= 0)) { return fail(why, "the smallest bulge of a reversed parabola must not be negative"); }
  if (!(options.min_ellipse >= 0)) { return fail(why, "the threshold of the elliptic holes must not be negative"); }

  std::vector<Side> fitted_sides;
  std::vector<Circle> fitted_holes;
  for (std::size_t loop = 0; loop < loops.size(); ++loop) {
    const std::size_t n = loops[loop].size();
    const auto polygon = polygonOf(loops[loop]);
    const double area = signedArea(polygon);
    // (The joint of two sides is one vertex of the domain, the first sample
    // of the later side; rounding may keep the two copies a little apart.)
    const double joint = kJoint * std::sqrt(extentSquared(polygon));
    for (std::size_t side = 0; side < n; ++side) {
      if (!((loops[loop][side].back() - loops[loop][(side + 1) % n].front()).norm() <= joint)) {
        return fail(why, "side " + std::to_string(side) + " of " + loopName(loop) +
                         " does not end where the next side begins");
      }
    }
    if (polygon.size() < 3 || !(std::abs(area) > kNoArea * extentSquared(polygon))) {
      return fail(why, loopName(loop) + " encloses no area");
    }
    if (loop == 0) {
      // The domain is to the left of a counter-clockwise perimeter.
      const double inward = area > 0 ? 1.0 : -1.0;
      for (std::size_t side = 0; side < n; ++side) {
        const Edge& edge = loops[0][side];
        if (!((edge.back() - edge.front()).norm() > 0)) {
          return fail(why, "side " + std::to_string(side) + " of the perimeter is closed");
        }
        fitted_sides.push_back(fitSide(edge, inward, options.min_bulge, options.min_reverse_bulge));
        if (options.fit == Options::Fit::Distance) { refitByDistance(fitted_sides.back(), edge, options.fit_iterations); }
      }
    } else {
      fitted_holes.push_back(fitCircle(loops[loop], area > 0 ? 1.0 : -1.0));
      if (!(fitted_holes.back().radius > 0) || !std::isfinite(fitted_holes.back().start_angle)) {
        return fail(why, loopName(loop) + " has no extent");
      }
      fitHole(loops[loop], options.min_ellipse, fitted_holes.back());
    }
  }
  sides = std::move(fitted_sides);
  holes = std::move(fitted_holes);
  repairs.clear();
  perimeter_inward = signedArea(polygonOf(loops[0])) > 0 ? 1.0 : -1.0;
  arc_length_samples = options.arc_length_samples;
  return true;
}

bool SimpleDomain::sample(std::vector<Loop>& loops) const {
  if (loops.empty() || loops.size() != holes.size() + 1 || loops[0].size() != sides.size()) { return false; }
  for (std::size_t loop = 0; loop < loops.size(); ++loop) {
    std::size_t distinct = 0;
    for (const Edge& edge : loops[loop]) {
      if (edge.size() < 2) { return false; }
      distinct += edge.size() - 1;
    }
    if (loop > 0 && distinct != holes[loop - 1].samples) { return false; }
  }

  for (std::size_t side = 0; side < sides.size(); ++side) {
    Edge& edge = loops[0][side];
    const std::size_t n = edge.size() - 1;
    // (The end points stay as they are, to the last bit.)
    for (std::size_t i = 1; i < n; ++i) {
      double u = arc_length_samples ? sampleParameter(side, i, n) : (double)i / n;
      edge[i] = sides[side].eval(u);
    }
  }
  for (std::size_t loop = 1; loop < loops.size(); ++loop) {
    const Circle& c = holes[loop - 1];
    std::size_t index = 0;
    for (Edge& edge : loops[loop]) {
      for (std::size_t i = 0; i < edge.size(); ++i) {
        // The last sample of the loop is its first one again, exactly.
        const std::size_t k = index == c.samples ? 0 : index;
        double phi = c.start_angle + c.turn * (kTwoPi * k / c.samples);
        edge[i] = c.ellipse ? ellipsePoint(c, phi) : Vec3(c.center + Vec3(std::cos(phi), std::sin(phi), 0) * c.radius);
        index++;
      }
      index--; // the next side begins with this sample
    }
  }
  return true;
}

bool isValidDomain(const std::vector<SimpleDomain::Loop>& loops, std::string* why) {
  if (!wellFormed(loops, why)) { return false; }

  std::vector<std::vector<Eigen::Vector2d> > polygons;
  for (std::size_t loop = 0; loop < loops.size(); ++loop) {
    polygons.push_back(polygonOf(loops[loop]));
    const auto& polygon = polygons.back();
    if (polygon.size() < 3 || !(std::abs(signedArea(polygon)) > kNoArea * extentSquared(polygon))) {
      return fail(why, loopName(loop) + " encloses no area");
    }
    for (std::size_t i = 0; i < polygon.size(); ++i) {
      if (polygon[i] == polygon[(i + 1) % polygon.size()]) {
        return fail(why, loopName(loop) + " has samples that coincide");
      }
    }
  }

  // No two edges may meet, except neighbours along a loop at their joint.
  for (std::size_t la = 0; la < polygons.size(); ++la) {
    const auto& pa = polygons[la];
    for (std::size_t lb = la; lb < polygons.size(); ++lb) {
      const auto& pb = polygons[lb];
      for (std::size_t i = 0; i < pa.size(); ++i) {
        for (std::size_t j = (la == lb ? i + 2 : 0); j < pb.size(); ++j) {
          if (la == lb && i == 0 && j == pb.size() - 1) { continue; } // neighbours around the end
          if (segmentsMeet(pa[i], pa[(i + 1) % pa.size()], pb[j], pb[(j + 1) % pb.size()])) {
            return fail(why, la == lb ? loopName(la) + " intersects itself"
                                      : loopName(la) + " and " + loopName(lb) + " intersect");
          }
        }
      }
    }
  }

  // The loops do not meet, so one sample tells where a whole hole is.
  for (std::size_t loop = 1; loop < polygons.size(); ++loop) {
    if (!inside(polygons[0], polygons[loop][0])) {
      return fail(why, loopName(loop) + " is outside the perimeter");
    }
    for (std::size_t other = 1; other < polygons.size(); ++other) {
      if (other != loop && inside(polygons[other], polygons[loop][0])) {
        return fail(why, loopName(loop) + " is inside " + loopName(other));
      }
    }
  }
  return true;
}

namespace {
// The samples of `simplified` (the loops as they were, the corners of the perimeter where the
// curves have them) put on the curves of `fitted`, and checked: the end of simplifyDomain().
bool sampleAndCheck(std::vector<SimpleDomain::Loop>& loops, std::vector<SimpleDomain::Loop>& simplified,
                    SimpleDomain& fitted, SimpleDomain& shape, std::string* why);

// Whether no zone node of a side is in the domain.
bool nodesOutside(const SimpleDomain& shape, std::size_t side) {
  for (const Vec3& node : shape.zoneNodes(side)) {
    if (shape.contains(node)) { return false; }
  }
  return true;
}

// The repair of simplifyDomain(): every reversed parabola that is not acceptable pulled
// towards its chord as far as it must be (see SimpleDomain.hpp).
void repairReversedSides(SimpleDomain& fitted, bool zone_nodes) {
  fitted.repairs.clear();
  for (std::size_t i = 0; i < fitted.sides.size(); ++i) {
    if (fitted.acceptable(i, zone_nodes)) { continue; }
    SimpleDomain::Repair repair;
    repair.side = i;
    repair.behind_normal = fitted.behindNormal(i);
    repair.zone_node = zone_nodes && !nodesOutside(fitted, i);
    SimpleDomain::Side& side = fitted.sides[i];
    const Vec3 chord_middle = (side.points[0] + side.points[2]) / 2;
    const Vec3 arc_middle = (side.points[0] + 2 * side.points[1] + side.points[2]) / 4;
    // (The control point of the arc whose middle point is C + lambda (M - C).)
    const auto control = [&](double lambda) { return Vec3(chord_middle + 2 * lambda * (arc_middle - chord_middle)); };
    double lo = 0.0, hi = 1.0;
    for (int step = 0; step < 24; ++step) {
      const double mid = (lo + hi) / 2;
      side.points[1] = control(mid);
      if (fitted.acceptable(i, zone_nodes)) {
        lo = mid;
      } else {
        hi = mid;
      }
    }
    if (lo > 0) {
      side.points[1] = control(lo);
    } else {
      side.parabola = false;
      side.points[1] = chord_middle;
    }
    repair.lambda = lo;
    fitted.repairs.push_back(repair);
  }
}
} // namespace

bool simplifyDomain(std::vector<SimpleDomain::Loop>& loops, SimpleDomain& shape,
                    const SimpleDomain::Options& options, std::string* why) {
  shape = SimpleDomain();
  SimpleDomain fitted;
  if (!fitted.fit(loops, options, why)) { return false; }
  repairReversedSides(fitted, options.repair_zone_nodes);
  std::vector<SimpleDomain::Loop> simplified = loops;
  std::string problem;
  if (sampleAndCheck(loops, simplified, fitted, shape, &problem)) { return true; }
  // An ellipse reaches farther than the circle of its hole (the best ellipse of a hole that is
  // no ellipse -- a slot -- is longer than the hole): where the domain is not valid with the
  // ellipses, the holes are circles, as they are without them.
  const bool ellipses = std::any_of(fitted.holes.begin(), fitted.holes.end(), [](const SimpleDomain::Circle& hole) { return hole.ellipse; });
  if (ellipses) {
    SimpleDomain::Options circles = options;
    circles.min_ellipse = std::numeric_limits<double>::infinity();
    SimpleDomain round;
    if (round.fit(loops, circles, nullptr)) {
      repairReversedSides(round, options.repair_zone_nodes);
      simplified = loops;
      if (sampleAndCheck(loops, simplified, round, shape, nullptr)) { return true; }
    }
  }
  shape = SimpleDomain();
  return fail(why, problem);
}

bool simplifyDomain(std::vector<SimpleDomain::Loop>& loops, const SimpleDomainGiven& given, SimpleDomain& shape,
                    const SimpleDomain::Options& options, std::string* why) {
  shape = SimpleDomain();
  // The fit says what the loops are -- which way they run, how many samples a hole has and
  // where its first one lies --, and whether they are loops that can be simplified at all.
  SimpleDomain fitted;
  if (!fitted.fit(loops, options, why)) { return false; }
  const std::size_t n = fitted.sides.size();
  if (given.sides.size() != n || given.holes.size() != fitted.holes.size()) {
    return fail(why, "the simplified domain given does not have the sides and holes of the domain");
  }
  // (The holes as circles: where the first sample of a hole lies as seen from its centre,
  // whatever the hole was fitted as.)
  SimpleDomain round;
  {
    SimpleDomain::Options circles = options;
    circles.min_ellipse = std::numeric_limits<double>::infinity();
    if (!round.fit(loops, circles, why)) { return false; }
  }
  const auto flat = [](const Vec3& p) { return Vec3(p[0], p[1], 0.0); };
  std::vector<SimpleDomain::Loop> simplified = loops;
  for (std::size_t i = 0; i < n; ++i) {
    const std::string name = "side " + std::to_string(i) + " of the simplified domain given";
    const SimpleDomainGiven::Side& side = given.sides[i];
    const Vec3 p0 = flat(side.points[0]), p2 = flat(side.points[2]);
    Vec3 p1 = flat(side.points[1]);
    if (!p0.allFinite() || !p2.allFinite() || (side.parabola && !p1.allFinite())) { return fail(why, name + " is not finite"); }
    if (!((p2 - p0).norm() > 0)) { return fail(why, name + " has no length"); }
    if (p2 != flat(given.sides[(i + 1) % n].points[0])) { return fail(why, name + " does not end where the next side begins"); }
    // (A parabola without a bulge is the straight line.)
    const Vec3 d = (p2 - p0).normalized(), normal(-d[1], d[0], 0);
    const bool parabola = side.parabola && std::abs((p1 - p0).dot(normal)) > 1e-12 * (p2 - p0).norm();
    if (!parabola) { p1 = (p0 + p2) / 2; }
    fitted.sides[i].parabola = parabola;
    fitted.sides[i].points = {p0, p1, p2};
    // (sample() leaves the ends of the sides where they are: they go where the curves end.)
    simplified[0][i].front() = p0;
    simplified[0][i].back() = p2;
  }
  for (std::size_t k = 0; k < given.holes.size(); ++k) {
    const Vec3 center = flat(given.holes[k].center);
    const double radius = given.holes[k].radius, other = given.holes[k].other_radius, angle = given.holes[k].axis_angle;
    if (!center.allFinite() || !(radius > 0) || !std::isfinite(radius)) {
      return fail(why, "hole " + std::to_string(k + 1) + " of the simplified domain given needs a finite centre and a radius above 0");
    }
    if (!(other >= 0) || !std::isfinite(other) || !std::isfinite(angle)) {
      return fail(why, "hole " + std::to_string(k + 1) + " of the simplified domain given needs a finite other radius, 0 or more, and a finite angle");
    }
    SimpleDomain::Circle& hole = fitted.holes[k];
    // (The direction of the first sample: as it is seen from the mean of the samples of the loop.)
    const double direction = round.holes[k].start_angle;
    hole.center = center;
    if (other > 0 && other != radius) {
      const double major = std::max(radius, other), minor = std::min(radius, other);
      // (The major axis: that of `radius`, or the one across it; a direction, in (-pi/2, pi/2].)
      double axis = std::remainder(other > radius ? angle + 0.25 * kTwoPi : angle, 0.5 * kTwoPi);
      if (axis <= -0.25 * kTwoPi) { axis += 0.5 * kTwoPi; }
      // (The fitted ellipse given again, wherever its centre is put: its samples start where
      // they did around it, so that the fitted curves given back are the fitted domain.)
      const bool same = hole.ellipse && hole.major == major && hole.minor == minor && hole.axis_angle == axis;
      hole.ellipse = true;
      hole.major = major;
      hole.minor = minor;
      hole.axis_angle = axis;
      hole.radius = meanRadius(major, minor);
      // (Else: at the point of the ellipse in that direction from its centre.)
      if (!same) { hole.start_angle = std::atan2(major * std::sin(direction - axis), minor * std::cos(direction - axis)); }
    } else {
      hole.ellipse = false;
      hole.radius = radius;
      hole.major = hole.minor = radius;
      hole.axis_angle = 0.0;
      hole.start_angle = direction;
    }
  }
  repairReversedSides(fitted, options.repair_zone_nodes);
  return sampleAndCheck(loops, simplified, fitted, shape, why);
}

namespace {
bool sampleAndCheck(std::vector<SimpleDomain::Loop>& loops, std::vector<SimpleDomain::Loop>& simplified,
                    SimpleDomain& fitted, SimpleDomain& shape, std::string* why) {
  if (!fitted.sample(simplified)) { return fail(why, "the simplified domain could not be sampled"); }
  std::string problem;
  if (!isValidDomain(simplified, &problem)) {
    return fail(why, "the simplified domain is not valid: " + problem);
  }
  for (std::size_t loop = 0; loop < loops.size(); ++loop) {
    if ((signedArea(polygonOf(loops[loop])) > 0) != (signedArea(polygonOf(simplified[loop])) > 0)) {
      return fail(why, "the simplified domain is not valid: " + loopName(loop) + " is turned inside out");
    }
  }
  loops = std::move(simplified);
  shape = std::move(fitted);
  return true;
}
} // namespace

bool writeDomain(const SimpleDomain& shape, std::ostream& out) {
  if (shape.sides.empty()) { return false; }
  // Everything is checked and formatted first: nothing is written of a
  // shape that cannot be written whole.
  std::ostringstream text;
  text.imbue(std::locale::classic());
  text << std::setprecision(17);
  bool finite = true;
  const auto number = [&text, &finite](double value) {
    finite = finite && std::isfinite(value);
    text << ' ' << value;
  };
  text << shape.sides.size() << ' ' << shape.holes.size() << '\n';
  for (const auto& side : shape.sides) {
    text << (side.parabola ? 2 : 1);
    for (std::size_t i = 0; i < 3; ++i) {
      if (i == 1 && !side.parabola) { continue; }  // a line has its two ends only
      number(side.points[i][0]);
      number(side.points[i][1]);
    }
    text << '\n';
  }
  for (const auto& hole : shape.holes) {
    // (The square root of the product, not of the difference of the
    // squares: exactly 0 for equal semi-axes.)
    const double focal = hole.ellipse
        ? std::sqrt(std::max(0.0, (hole.major - hole.minor) * (hole.major + hole.minor))) : 0.0;
    if (focal > 0.0) {
      const double dx = focal * std::cos(hole.axis_angle), dy = focal * std::sin(hole.axis_angle);
      text << 2;
      number(hole.center[0] + dx);
      number(hole.center[1] + dy);
      number(hole.center[0] - dx);
      number(hole.center[1] - dy);
      number(2.0 * hole.major);
    } else {
      text << 1;
      number(hole.center[0]);
      number(hole.center[1]);
      number(hole.ellipse ? hole.major : hole.radius);
    }
    text << '\n';
  }
  if (!finite || !out) { return false; }
  out << text.str();
  out.flush();
  return bool(out);
}

} // namespace libcdgbs
