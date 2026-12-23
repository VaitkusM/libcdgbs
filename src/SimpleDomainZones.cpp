// The sectors of the distances of the implicit local parameters, for
// inspection: SimpleDomain::distanceZone and zoneSeparators. See
// SimpleDomain.hpp.
//
// The conditions are those by which the distance functions choose their
// formulas (tomiParabolaDistance, smoothLineDistance, the distance of a
// reversed parabola); tests/simple_domain_test.cpp checks that the two agree.

#include "libcdgbs/SimpleDomain.hpp"

#include <cmath>

namespace libcdgbs {

namespace {

using Vec3 = SimpleDomain::Vec3;
using Zone = SimpleDomain::DistanceZone;
using Separator = SimpleDomain::ZoneSeparator;

Vec3 left(const Vec3& v) { return Vec3(-v[1], v[0], 0.0); }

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
