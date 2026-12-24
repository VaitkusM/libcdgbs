// The sectors of the distances of the implicit local parameters, for
// inspection: SimpleDomain::distanceZone and zoneSeparators. See
// SimpleDomain.hpp.
//
// The conditions are those by which the distance functions choose their
// formulas (tomiParabolaDistance, smoothLineDistance, the distance of a
// reversed parabola); tests/simple_domain_test.cpp checks that the two agree.

#include "libcdgbs/SimpleDomain.hpp"

#include "StraightenedArc.hpp"

#include <array>
#include <cmath>

namespace libcdgbs {

namespace {

using Vec3 = SimpleDomain::Vec3;
using Zone = SimpleDomain::DistanceZone;
using Separator = SimpleDomain::ZoneSeparator;

Vec3 left(const Vec3& v) { return Vec3(-v[1], v[0], 0.0); }

StraightenedArc<double> straightened(const Vec3& v0, const Vec3& p1, const Vec3& v1, const SimpleDomain::ParameterOptions& options) {
  return StraightenedArc<double>(std::array<Vec3, 3>{v0, p1, v1}, straightenedReach(options.reversed_reach), options.line_blend_order,
                                 options.reversed_continuation == SimpleDomain::ReversedContinuation::Faded);
}

// The lines of ReversedDistance::Straightened, as polygons, with the domain to the left:
// `borders`: from either end of the arc to both sides of it, the border of that end, as far
// as it bends (beyond the reach it is the perpendicular of the chord: `straight` tells
// whether it got there); `beyond`: the arc continued from either end, where q is 0, up to
// the line of the chord (the same); `around`: the closed line at the reach.
struct StraightenedLines {
  struct Trace {
    std::vector<Vec3> points;
    Vec3 on = Vec3::Zero();   // the direction it goes on in, without end
  };
  std::array<Trace, 4> borders;   // start left, start right, end left, end right
  std::array<Trace, 2> beyond;    // start, end
  std::vector<Vec3> around;
};

StraightenedLines straightenedLines(const Vec3& v0, const Vec3& p1, const Vec3& v1, const SimpleDomain::ParameterOptions& options) {
  const StraightenedArc<double> arc = straightened(v0, p1, v1, options);
  StraightenedLines lines;
  const Vec3 chord = v1 - v0;
  const double length = chord.norm(), reach = arc.reach();
  const Vec3 e1 = chord / length, e2 = left(e1);
  const int kSteps = 48;
  // A root of a function that rises through 0 between `low` and `high`.
  const auto root = [](const auto& function, double low, double high) {
    for (int i = 0; i < 60; ++i) {
      const double middle = (low + high) / 2;
      (function(middle) < 0 ? low : high) = middle;
    }
    return (low + high) / 2;
  };
  for (int k = 0; k < 2; ++k) {
    const Vec3& end = k == 0 ? v0 : v1;
    const double way = k == 0 ? -1.0 : 1.0;
    // The borders: at the height y over the chord the point along the chord at which `past`
    // of the end is 0 (it is within the chord's length of the end's perpendicular).
    for (int half = 0; half < 2; ++half) {
      StraightenedLines::Trace& trace = lines.borders[std::size_t(2 * k + half)];
      const double up = half == 0 ? 1.0 : -1.0;
      trace.on = up * e2;
      trace.points.push_back(end);
      for (int j = 1; j <= 4 * kSteps; ++j) {
        const Vec3 base = end + e2 * (up * reach * j / kSteps);
        const auto past = [&](double u) {
          const Vec3 x = base + e1 * (way * u);
          return arc.picture(x, arc.fade(x)).past[std::size_t(k)];
        };
        if (!(past(-length) < 0) || !(past(length) > 0)) { break; }
        const Vec3 x = base + e1 * (way * root(past, -length, length));
        trace.points.push_back(x);
        if (!(arc.fade(x) > 0)) { break; }
      }
    }
    // The arc continued: on the fibre sigma the point at which q is 0 with the lambda that
    // is the fade there.
    StraightenedLines::Trace& trace = lines.beyond[std::size_t(k)];
    trace.on = way * e1;
    trace.points.push_back(end);
    for (int j = 1; j <= 4 * kSteps; ++j) {
      const double sigma = (k == 0 ? 0.0 : 1.0) + way * (reach / length) * j / kSteps;
      const double lambda = root([&](double mu) { return mu - arc.fade(arc.onFibre(sigma, mu)); }, 0.0, 1.0);
      trace.points.push_back(arc.onFibre(sigma, lambda));
      if (!(lambda > 1e-12)) { break; }
    }
  }
  // The line at the reach: from the middle of the chord, the first place along every ray
  // at which the distance of the arc as it is (lambda = 1) is the reach.
  const Vec3 middle = (v0 + v1) / 2;
  const int kRays = 144;
  const double far = length + 4 * reach;
  for (int j = 0; j < kRays; ++j) {
    const double angle = 2 * 3.14159265358979323846 * j / kRays;
    const Vec3 ray = e1 * std::cos(angle) + e2 * std::sin(angle);
    const auto over = [&](double rho) { return arc.value(Vec3(middle + ray * rho), 1.0) - reach; };
    if (!(over(0.0) < 0) || !(over(far) > 0)) { continue; }
    // (The first crossing: by steps, then by halving.)
    double low = 0.0, high = far;
    for (int i = 1; i <= 64; ++i) {
      const double rho = far * i / 64;
      if (over(rho) > 0) {
        high = rho;
        break;
      }
      low = rho;
    }
    lines.around.push_back(middle + ray * root(over, low, high));
  }
  return lines;
}

}  // namespace

SimpleDomain::DistanceZone SimpleDomain::distanceZone(const Vec3& point, std::size_t loop, std::size_t side,
                                                      const ParameterOptions& options) const {
  if (loop != 0 || side >= sides.size()) { return Zone::Circle; }
  // As the distances take them: with the domain to the left (a perimeter that
  // runs the other way is looked at in the mirror).
  const double mirror = perimeter_inward < 0 ? -1.0 : 1.0;
  const auto mirrored = [mirror](const Vec3& q) { return Vec3(q[0], mirror * q[1], 0.0); };
  const Vec3 p = mirrored(point);
  const Vec3 v0 = mirrored(sides[side].points[0]), p1 = mirrored(sides[side].points[1]), v1 = mirrored(sides[side].points[2]);
  if (!sides[side].parabola) {
    const Vec3 t = v1 - v0;
    if (t.dot(p - v0) < 0) { return Zone::BeyondStart; }
    if (t.dot(p - v1) > 0) { return Zone::BeyondEnd; }
    return Zone::Beside;
  }
  const Vec3 t0 = p1 - v0, t1 = v1 - p1, chord = v1 - v0;
  const bool past_start = t0.dot(p - v0) < 0, past_end = t1.dot(p - v1) > 0;
  const Vec3 n0 = left(t0), n1 = left(t1);
  if (options.distance == Distance::Euclidean) { return past_start ? Zone::StartCap : past_end ? Zone::EndCap : Zone::Arc; }
  if (t0[0] * t1[1] - t0[1] * t1[0] >= 0) {
    // Reversed.
    if (options.reversed_distance == ReversedDistance::Straightened) {
      if (!(t0.norm() > 0) || !(t1.norm() > 0)) { return Zone::Arc; }
      const StraightenedArc<double> arc = straightened(v0, p1, v1, options);
      const int beyond = arc.picture(p, arc.fade(p)).beyond();
      return beyond == 0 ? Zone::StartCap : beyond == 1 ? Zone::EndCap : Zone::Arc;
    }
    if (t0.dot(chord) < 0 || t1.dot(chord) < 0) { return Zone::Uncapped; }
    if (past_start && past_end) { return Zone::Overlap; }
    if (past_start) { return n0.dot(p - v0) < 0 ? Zone::StartOuter : Zone::StartInner; }
    if (past_end) { return n1.dot(p - v1) < 0 ? Zone::EndOuter : Zone::EndInner; }
    return Zone::Arc;
  }
  // One that bulges into the domain: behind the chord first, then the caps.
  const Vec3 across = left(chord);
  if (across.dot(p1 - v0) * across.dot(p - v0) < 0 && n0.dot(p - v0) < 0 && n1.dot(p - v1) < 0) { return Zone::Behind; }
  if (past_start && n0.dot(p - v0) >= 0) { return Zone::StartCap; }
  if (past_end && n1.dot(p - v1) >= 0) { return Zone::EndCap; }
  return Zone::Arc;
}

std::vector<SimpleDomain::ZoneSeparator> SimpleDomain::zoneSeparators(std::size_t loop, std::size_t side,
                                                                      const ParameterOptions& options) const {
  std::vector<Separator> separators;
  if (loop != 0 || side >= sides.size()) { return separators; }
  const double mirror = perimeter_inward < 0 ? -1.0 : 1.0;
  const auto mirrored = [mirror](const Vec3& q) { return Vec3(q[0], mirror * q[1], 0.0); };
  // (Given in the mirror, stored as they are.)
  const auto add = [&](Separator::Kind kind, const Vec3& from, const Vec3& direction, bool within = false) {
    Separator s;
    s.kind = kind;
    s.from = mirrored(from);
    s.direction = mirrored(direction).normalized();
    s.within = within;
    separators.push_back(s);
  };
  const Vec3 v0 = mirrored(sides[side].points[0]), p1 = mirrored(sides[side].points[1]), v1 = mirrored(sides[side].points[2]);
  if (!sides[side].parabola) {
    const Vec3 t = v1 - v0;
    if (!(t.norm() > 0)) { return separators; }
    add(Separator::Kind::Line, v0, left(t));
    add(Separator::Kind::Line, v1, left(t));
    if (options.line_distance == LineDistance::Smooth) {
      add(Separator::Kind::Ray, v0, Vec3(-t), true);
      add(Separator::Kind::Ray, v1, t, true);
    }
    return separators;
  }
  const Vec3 t0 = p1 - v0, t1 = v1 - p1, chord = v1 - v0;
  if (!(t0.norm() > 0) || !(t1.norm() > 0)) { return separators; }
  const Vec3 n0 = left(t0), n1 = left(t1);
  if (options.distance == Distance::Euclidean) {
    add(Separator::Kind::Line, v0, n0);
    add(Separator::Kind::Line, v1, n1);
    return separators;
  }
  if (t0[0] * t1[1] - t0[1] * t1[0] >= 0 && options.reversed_distance == ReversedDistance::Straightened) {
    // Reversed, in the picture in which it is straight: the borders of the two ends; and,
    // within the sectors, the arc continued and the line at the reach.
    const auto segment = [&](const Vec3& from, const Vec3& to, bool within) {
      if (!((to - from).norm() > 0)) { return; }
      Separator s;
      s.kind = Separator::Kind::Segment;
      s.from = mirrored(from);
      s.to = mirrored(to);
      s.direction = (s.to - s.from).normalized();
      s.within = within;
      separators.push_back(s);
    };
    const StraightenedLines lines = straightenedLines(v0, p1, v1, options);
    const auto trace = [&](const StraightenedLines::Trace& line, bool within) {
      for (std::size_t i = 0; i + 1 < line.points.size(); ++i) { segment(line.points[i], line.points[i + 1], within); }
      add(Separator::Kind::Ray, line.points.back(), line.on, within);
    };
    for (const StraightenedLines::Trace& line : lines.borders) { trace(line, false); }
    for (const StraightenedLines::Trace& line : lines.beyond) { trace(line, true); }
    for (std::size_t i = 0; i < lines.around.size(); ++i) { segment(lines.around[i], lines.around[(i + 1) % lines.around.size()], true); }
    return separators;
  }
  if (t0[0] * t1[1] - t0[1] * t1[0] >= 0) {
    // Reversed: the normals at the two ends, both ways (the far half is where the outer
    // quarter ends); the tangents beyond the ends; and the two lines along the axis.
    if (!(t0.dot(chord) < 0 || t1.dot(chord) < 0)) {
      add(Separator::Kind::Line, v0, n0);
      add(Separator::Kind::Line, v1, n1);
      add(Separator::Kind::Ray, v0, Vec3(-t0));
      add(Separator::Kind::Ray, v1, t1);
    }
    const Vec3 axis = v0 - 2 * p1 + v1;
    if (axis.norm() > 0) {
      add(Separator::Kind::Line, v0, axis, true);
      add(Separator::Kind::Line, v1, axis, true);
    }
    return separators;
  }
  // One that bulges into the domain: the normals into the domain, the tangents beyond the
  // ends (between a cap and what is behind the chord), and the chord.
  add(Separator::Kind::Ray, v0, n0);
  add(Separator::Kind::Ray, v1, n1);
  add(Separator::Kind::Ray, v0, Vec3(-t0));
  add(Separator::Kind::Ray, v1, t1);
  Separator s;
  s.kind = Separator::Kind::Segment;
  s.from = mirrored(v0);
  s.to = mirrored(v1);
  s.direction = (s.to - s.from).normalized();
  separators.push_back(s);
  return separators;
}

}  // namespace libcdgbs
