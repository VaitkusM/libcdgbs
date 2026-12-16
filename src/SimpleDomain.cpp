#include "libcdgbs/SimpleDomain.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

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

// The straight line or parabola of a side of the perimeter; `inward` is +1 if
// the domain is to the left of the side's direction, -1 if to the right.
SimpleDomain::Side fitSide(const Edge& e, double inward, double min_bulge) {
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

  // A straight line if the control point is close to the chord, or on the
  // side of it that is away from the domain.
  Vec3 d = (p2 - p0).normalized(), n(-d[1], d[0], 0);
  double signed_distance = inward * (p1 - p0).dot(n);
  if (signed_distance < (p2 - p0).norm() * min_bulge) { return line; }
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
  return circle;
}

} // namespace

SimpleDomain::Vec3 SimpleDomain::Side::eval(double u) const {
  if (!parabola) { return points[0] * (1 - u) + points[2] * u; }
  return points[0] * (1 - u) * (1 - u) + points[1] * 2 * (1 - u) * u + points[2] * u * u;
}

SimpleDomain::Vec3 SimpleDomain::Circle::eval(double t) const {
  const double phi = start_angle + turn * (kTwoPi * t);
  return center + Vec3(std::cos(phi), std::sin(phi), 0) * radius;
}

bool SimpleDomain::fit(const std::vector<Loop>& loops, const Options& options, std::string* why) {
  sides.clear();
  holes.clear();
  if (!wellFormed(loops, why)) { return false; }
  if (!(options.min_bulge >= 0)) { return fail(why, "the smallest bulge of a parabola must not be negative"); }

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
        fitted_sides.push_back(fitSide(edge, inward, options.min_bulge));
      }
    } else {
      fitted_holes.push_back(fitCircle(loops[loop], area > 0 ? 1.0 : -1.0));
      if (!(fitted_holes.back().radius > 0) || !std::isfinite(fitted_holes.back().start_angle)) {
        return fail(why, loopName(loop) + " has no extent");
      }
    }
  }
  sides = std::move(fitted_sides);
  holes = std::move(fitted_holes);
  perimeter_inward = signedArea(polygonOf(loops[0])) > 0 ? 1.0 : -1.0;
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
      double u = (double)i / n;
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
        edge[i] = c.center + Vec3(std::cos(phi), std::sin(phi), 0) * c.radius;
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

bool simplifyDomain(std::vector<SimpleDomain::Loop>& loops, SimpleDomain& shape,
                    const SimpleDomain::Options& options, std::string* why) {
  shape = SimpleDomain();
  SimpleDomain fitted;
  if (!fitted.fit(loops, options, why)) { return false; }
  std::vector<SimpleDomain::Loop> simplified = loops;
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

} // namespace libcdgbs
