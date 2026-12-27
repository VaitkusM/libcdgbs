#include "libcdgbs/PolygonalDomain.hpp"

#include <cmath>

namespace libcdgbs {
namespace PolygonalDomain {

namespace {

const double kPi = 3.14159265358979323846;

double cross(const Vec2& a, const Vec2& b) { return a.x() * b.y() - a.y() * b.x(); }

// Twice the signed area of the triangle a, b, c: positive if c is to the
// left of the line from a to b.
double orient(const Vec2& a, const Vec2& b, const Vec2& c) { return cross(b - a, c - a); }

// Whether c, which is on the line through a and b, is within the segment.
bool within(const Vec2& a, const Vec2& b, const Vec2& c)
{
  return (c - a).dot(c - b) <= 0.0;
}

// Whether the closed segments ab and cd have a point in common.
bool segmentsMeet(const Vec2& a, const Vec2& b, const Vec2& c, const Vec2& d)
{
  const double d1 = orient(a, b, c), d2 = orient(a, b, d);
  const double d3 = orient(c, d, a), d4 = orient(c, d, b);
  if (((d1 > 0.0 && d2 < 0.0) || (d1 < 0.0 && d2 > 0.0)) && ((d3 > 0.0 && d4 < 0.0) || (d3 < 0.0 && d4 > 0.0))) {
    return true;
  }
  return (d1 == 0.0 && within(a, b, c)) || (d2 == 0.0 && within(a, b, d)) ||
         (d3 == 0.0 && within(c, d, a)) || (d4 == 0.0 && within(c, d, b));
}

} // namespace

std::vector<Vec2> regular(std::size_t sides, double perimeter)
{
  std::vector<Vec2> polygon;
  if (sides < 3 || !(perimeter > 0.0) || !std::isfinite(perimeter)) {
    return polygon;
  }
  const double step = 2.0 * kPi / double(sides);
  // (A chord of the angle `step` on the circle of this radius has the length perimeter / sides.)
  const double radius = perimeter / double(sides) / (2.0 * std::sin(0.5 * step));
  polygon.reserve(sides);
  for (std::size_t k = 0; k < sides; ++k) {
    polygon.emplace_back(radius * std::cos(step * double(k)), radius * std::sin(step * double(k)));
  }
  return polygon;
}

std::vector<Vec2> angular(const std::vector<double>& lengths, const std::vector<double>& interior_angles)
{
  const std::size_t n = lengths.size();
  if (n < 3 || interior_angles.size() != n) {
    return {};
  }
  double length_sum = 0.0, angle_sum = 0.0;
  for (std::size_t k = 0; k < n; ++k) {
    if (!(lengths[k] > 0.0) || !std::isfinite(lengths[k]) || !std::isfinite(interior_angles[k])) {
      return {};
    }
    length_sum += lengths[k];
    angle_sum += interior_angles[k];
  }
  if (!(angle_sum > 0.0)) {
    return {};
  }
  const double multiplier = double(n - 2) * kPi / angle_sum;

  // The open polygon: end[k] is where side k ends.
  std::vector<Vec2> end(n);
  double direction = 0.0;
  Vec2 at(0.0, 0.0);
  for (std::size_t k = 0; k < n; ++k) {
    at += lengths[k] * Vec2(std::cos(direction), std::sin(direction));
    end[k] = at;
    direction += kPi - interior_angles[k] * multiplier;
  }

  // Closed: the gap is taken up along the perimeter.
  const Vec2 gap = end.back();
  double before = 0.0;
  for (std::size_t k = 0; k < n; ++k) {
    before += lengths[k];
    end[k] -= gap * (before / length_sum);
  }

  // Corner k is where side k begins: the end of side k - 1 (the origin for side 0).
  std::vector<Vec2> polygon(n);
  polygon[0] = Vec2(0.0, 0.0);
  for (std::size_t k = 1; k < n; ++k) {
    polygon[k] = end[k - 1];
  }
  return polygon;
}

bool simple(const std::vector<Vec2>& polygon, std::string* why)
{
  const auto fail = [&](const char* text) {
    if (why) { *why = text; }
    return false;
  };
  const std::size_t n = polygon.size();
  if (n < 3) {
    return fail("the polygon has fewer than three corners");
  }
  double perimeter = 0.0, area = 0.0;
  for (std::size_t k = 0; k < n; ++k) {
    const Vec2& a = polygon[k];
    const Vec2& b = polygon[(k + 1) % n];
    if (!std::isfinite(a.x()) || !std::isfinite(a.y())) {
      return fail("the polygon has a corner that is not finite");
    }
    perimeter += (b - a).norm();
    area += 0.5 * cross(a, b);
  }
  for (std::size_t k = 0; k < n; ++k) {
    if (!((polygon[(k + 1) % n] - polygon[k]).norm() > 1e-9 * perimeter)) {
      return fail("the polygon has a side of no length");
    }
  }
  if (!(area > 0.0)) {
    return fail("the polygon does not enclose an area");
  }
  for (std::size_t i = 0; i < n; ++i) {
    const Vec2& a = polygon[i];
    const Vec2& b = polygon[(i + 1) % n];
    // Neighbours share a corner and must not share more: the next side may
    // not fold back onto this one.
    {
      const Vec2& c = polygon[(i + 2) % n];
      if (orient(a, b, c) == 0.0 && (c - b).dot(a - b) > 0.0) {
        return fail("two neighbouring sides of the polygon lie on each other");
      }
    }
    for (std::size_t j = i + 2; j < n; ++j) {
      if (i == 0 && j == n - 1) {
        continue;  // neighbours, across the end of the list
      }
      if (segmentsMeet(a, b, polygon[j], polygon[(j + 1) % n])) {
        return fail("the polygon intersects itself");
      }
    }
  }
  return true;
}

} // namespace PolygonalDomain
} // namespace libcdgbs
