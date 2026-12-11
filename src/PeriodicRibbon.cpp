// Closed (periodic) ribbons and their periodic s-coordinate.
//
// A hole loop without corners is given as ONE ribbon that is periodic in
// u: m control columns P_0 .. P_(m-1) and m + 1 knots t_0 <= ... < t_m, the
// last knot closing the period. (Knots may repeat, up to the degree; the
// input files have simple knots, the degree-elevated constrained ribbons of
// ConstrainedRibbon.hpp multiple ones.) Convention (fixed here; the .mgbs files do
// not state one): the basis function of column j is centred on knot t_j.
// With the normalized, periodically extended knots
//     tau_j = (t_(j mod m) - t_0) / (t_m - t_0) + floor(j / m),
// column j of a degree p ribbon has the knots tau_(j + p/2 - p) ..
// tau_(j + p/2 + 1) (integer division), i.e. tau_(j-2) .. tau_(j+2) for
// cubics.
//
// Internally the ribbon is the equivalent ordinary B-spline surface over
// u in [0, 1]: unclamped knots K_i = tau_(i - p), i = 0 .. m + 2p, and
// m + p columns Q_i = P_((i - p/2) mod m), the first/last p of them being
// wrapped copies. Its domain [K_p, K_(m+p)] is exactly [0, 1], so curve
// evaluation, boundary sampling and the tensor-product blends work on it
// unchanged, and the copies add up to the periodic basis.

#include "libcdgbs/SurfGBS.hpp"
#include "libcdgbs/MatrixUtil.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

using namespace libcdgbs;

namespace {

const double kPi = 3.14159265358979323846;

// Non-negative remainder of a (possibly negative) index.
size_t wrapIndex(long long i, size_t m) {
  const long long mm = static_cast<long long>(m);
  return static_cast<size_t>(((i % mm) + mm) % mm);
}

// tau_j of the header comment, for any integer j; `knots` are the m + 1
// input knots (any offset and scale).
double extendedKnot(const Geometry::DoubleVector& knots, long long j) {
  const size_t m = knots.size() - 1;
  const long long mm = static_cast<long long>(m);
  const size_t r = wrapIndex(j, m);
  const long long q = (j - static_cast<long long>(r)) / mm; // floor(j / m)
  return (knots[r] - knots[0]) / (knots[m] - knots[0]) + static_cast<double>(q);
}

// Value at u of the single B-spline basis function of degree p on the
// p + 2 knots `k` (Cox-de Boor triangle; half-open spans).
double oneBasisFunction(const std::vector<double>& k, size_t p, double u) {
  if (u < k.front() || u >= k.back()) { return 0.0; }
  std::vector<double> n(p + 1, 0.0);
  for (size_t j = 0; j <= p; ++j) {
    n[j] = (u >= k[j] && u < k[j + 1]) ? 1.0 : 0.0;
  }
  for (size_t d = 1; d <= p; ++d) {
    for (size_t j = 0; j + d <= p; ++j) {
      const double left = k[j + d] - k[j];
      const double right = k[j + d + 1] - k[j + 1];
      const double a = left > 0.0 ? (u - k[j]) / left * n[j] : 0.0;
      const double b = right > 0.0 ? (k[j + d + 1] - u) / right * n[j + 1] : 0.0;
      n[j] = a + b;
    }
  }
  return n[0];
}

double cross2(const Eigen::Vector2d& a, const Eigen::Vector2d& b) {
  return a.x() * b.y() - a.y() * b.x();
}

// A point strictly inside the simple polygon `poly` (either orientation),
// well away from its boundary. The lexicographically smallest vertex v is
// convex; with its neighbours a and b, either the triangle (a, v, b) is
// empty and its centroid is interior, or the vertex q inside it farthest
// from the line ab gives the interior diagonal vq. The point found is then
// pushed to the middle of the chord through it, so that it does not sit in
// the thin sliver next to v.
bool polygonInteriorPoint(const std::vector<Eigen::Vector2d>& poly, Eigen::Vector2d& inside) {
  const size_t n = poly.size();
  if (n < 3) { return false; }
  size_t iv = 0;
  for (size_t i = 1; i < n; ++i) {
    if (poly[i].x() < poly[iv].x() ||
        (poly[i].x() == poly[iv].x() && poly[i].y() < poly[iv].y())) {
      iv = i;
    }
  }
  const Eigen::Vector2d v = poly[iv];
  const Eigen::Vector2d a = poly[(iv + n - 1) % n];
  const Eigen::Vector2d b = poly[(iv + 1) % n];
  const double orient = cross2(a - v, b - v);
  if (orient == 0.0) { return false; } // degenerate polygon

  // The vertex strictly inside triangle (a, v, b) farthest from line ab.
  bool found = false;
  double best = 0.0;
  Eigen::Vector2d q(0.0, 0.0);
  for (size_t i = 0; i < n; ++i) {
    if (i == iv || i == (iv + n - 1) % n || i == (iv + 1) % n) { continue; }
    const Eigen::Vector2d& p = poly[i];
    // Same side as the triangle's interior for all three edges.
    const double d0 = cross2(v - a, p - a) * (-orient);
    const double d1 = cross2(b - v, p - v) * (-orient);
    const double d2 = cross2(a - b, p - b) * (-orient);
    if (d0 > 0.0 && d1 > 0.0 && d2 > 0.0 && (!found || d2 > best)) {
      found = true;
      best = d2;
      q = p;
    }
  }
  Eigen::Vector2d c0 = found ? Eigen::Vector2d(0.5 * (v + q)) : Eigen::Vector2d((a + v + b) / 3.0);
  const Eigen::Vector2d dir = (c0 - v).normalized();

  // Nearest boundary hit of the ray from c0 along dir.
  double hit = std::numeric_limits<double>::max();
  for (size_t i = 0; i < n; ++i) {
    const Eigen::Vector2d& p0 = poly[i];
    const Eigen::Vector2d e = poly[(i + 1) % n] - p0;
    const double den = cross2(dir, e);
    if (den == 0.0) { continue; }
    const double lambda = cross2(p0 - c0, e) / den;   // along the ray
    const double t = cross2(p0 - c0, dir) / den;      // along the edge
    if (lambda > 0.0 && t >= 0.0 && t <= 1.0) { hit = std::min(hit, lambda); }
  }
  inside = hit < std::numeric_limits<double>::max() ? Eigen::Vector2d(c0 + 0.5 * hit * dir) : c0;
  return true;
}

} // namespace

SurfGBS::Ribbon SurfGBS::makePeriodicRibbon(size_t degree, const Geometry::DoubleVector& knots,
                                            const Geometry::PointVector& cpts, size_t rows) {
  if (degree < 1 || rows < 1 || knots.size() < 2) {
    throw std::invalid_argument("makePeriodicRibbon: needs degree >= 1, rows >= 1, 2 knots");
  }
  const size_t m = knots.size() - 1;
  if (cpts.size() != m * rows) {
    throw std::invalid_argument("makePeriodicRibbon: expected (knots - 1) x rows control points");
  }
  // Knots may repeat (up to `degree` times: the ribbon is then less smooth
  // there, as the degree-elevated ribbons of ConstrainedRibbon.hpp are),
  // but the period must be positive and close with a new knot, so that t_0
  // is the first knot of its value in the periodic sequence.
  size_t run = 1;
  for (size_t j = 0; j < m; ++j) {
    if (!(knots[j] <= knots[j + 1])) {
      throw std::invalid_argument("makePeriodicRibbon: knots must not decrease");
    }
    run = (j > 0 && knots[j] == knots[j - 1]) ? run + 1 : 1;
    if (run > degree) {
      throw std::invalid_argument("makePeriodicRibbon: a knot is repeated more often than the degree");
    }
  }
  if (!(knots[m - 1] < knots[m])) {
    throw std::invalid_argument("makePeriodicRibbon: the last knot must be greater than the one before");
  }
  const long long p = static_cast<long long>(degree);

  Geometry::DoubleVector knots_u;
  knots_u.reserve(m + 2 * degree + 1);
  for (long long i = 0; i <= static_cast<long long>(m) + 2 * p; ++i) {
    knots_u.push_back(extendedKnot(knots, i - p));
  }
  Geometry::DoubleVector knots_v;
  knots_v.insert(knots_v.end(), rows, 0.0);
  knots_v.insert(knots_v.end(), rows, 1.0);

  Geometry::PointVector wrapped;
  wrapped.reserve((m + degree) * rows);
  for (long long i = 0; i < static_cast<long long>(m) + p; ++i) {
    const size_t j = wrapIndex(i - p / 2, m);
    for (size_t r = 0; r < rows; ++r) {
      wrapped.push_back(cpts[j * rows + r]);
    }
  }
  return Ribbon(degree, rows - 1, knots_u, knots_v, wrapped);
}

size_t SurfGBS::periodicRibbonColumns(const Ribbon& ribbon) {
  return ribbon.numControlPoints()[0] - ribbon.basisU().degree();
}

void SurfGBS::periodicRibbonData(const Ribbon& ribbon, Geometry::DoubleVector& knots,
                                 Geometry::PointVector& cpts) {
  const size_t p = ribbon.basisU().degree();
  const size_t m = periodicRibbonColumns(ribbon);
  const size_t rows = ribbon.numControlPoints()[1];
  const auto& knots_u = ribbon.basisU().knots();
  knots.clear();
  for (size_t j = 0; j <= m; ++j) {
    knots.push_back(knots_u[j + p]); // tau_j = K_(j + p)
  }
  cpts.clear();
  for (size_t j = 0; j < m; ++j) {
    for (size_t r = 0; r < rows; ++r) {
      cpts.push_back(ribbon.controlPoint(j + p / 2, r)); // P_j = Q_(j + p/2)
    }
  }
}

std::vector<double> SurfGBS::periodicBSplineBasis(size_t degree, const Geometry::DoubleVector& knots,
                                                  double u) {
  const size_t m = knots.size() - 1;
  const long long p = static_cast<long long>(degree);
  const double uw = u - std::floor(u); // in [0, 1)
  std::vector<double> values(m, 0.0);
  std::vector<double> local(degree + 2);
  for (size_t j = 0; j < m; ++j) {
    const long long first = static_cast<long long>(j) + p / 2 - p;
    for (size_t q = 0; q < degree + 2; ++q) {
      local[q] = extendedKnot(knots, first + static_cast<long long>(q));
    }
    // The support may be longer than one period (small m): add up every
    // integer translate of u that falls into it.
    const long long n_min = static_cast<long long>(std::ceil(local.front() - uw));
    const long long n_max = static_cast<long long>(std::floor(local.back() - uw));
    for (long long n = n_min; n <= n_max; ++n) {
      values[j] += oneBasisFunction(local, degree, uw + static_cast<double>(n));
    }
  }
  return values;
}

// The multi-valued harmonic s is split as s = w + sigma * phi, where phi is
// the polar angle (in turns) about a point c inside the hole and sigma = +-1
// makes phi wind with the loop's parameter. phi is harmonic and carries all
// the multi-valuedness: 1 per turn around this hole, 0 around any other
// (c lies outside them). What remains, w, is an ordinary single-valued
// function, so no cut through the mesh is needed. In discrete terms the
// edge differences of s are (w_j - w_i) + sigma * d_ij, with d_ij the angle
// subtended at c by the mesh edge (never reaching half a turn, as no edge
// passes through c); minimizing the Dirichlet energy of these differences
// gives the linear system below. This equals the classical formulation
// with a jump of 1 across a cut from the loop to the perimeter, for every
// such cut, and the result is defined mod 1 only.
bool SurfGBS::solve_periodic_s(const std::vector<VertexHandle>& loop_vertices,
                               const std::vector<double>& loop_params,
                               std::vector<double>& s) const {
  using namespace MatrixUtil;
  const Mesh& mesh = meshDomain;
  const size_t num_vert = mesh.n_vertices();
  const size_t num_loop = loop_vertices.size();
  if (num_loop < 3 || loop_params.size() != num_loop) {
    std::cerr << "Error: periodic s needs a closed loop of at least 3 vertices" << std::endl;
    return false;
  }

  const auto point2 = [&mesh](size_t idx) {
    const auto p = mesh.point(mesh.vertex_handle(static_cast<unsigned int>(idx)));
    return Eigen::Vector2d(p[0], p[1]);
  };
  std::vector<Eigen::Vector2d> polygon(num_loop);
  for (size_t k = 0; k < num_loop; ++k) {
    polygon[k] = point2(static_cast<size_t>(loop_vertices[k].idx()));
  }
  Eigen::Vector2d centre;
  if (!polygonInteriorPoint(polygon, centre)) {
    std::cerr << "Error: periodic s: degenerate hole polygon" << std::endl;
    return false;
  }
  // Signed angle, in turns, subtended at the centre from point a to b.
  const auto turn = [&centre](const Eigen::Vector2d& a, const Eigen::Vector2d& b) {
    const Eigen::Vector2d u = a - centre, v = b - centre;
    return std::atan2(cross2(u, v), u.dot(v)) / (2.0 * kPi);
  };

  // Winding of the loop (in parameter order) about the centre: +-1.
  double winding = 0.0;
  for (size_t k = 0; k < num_loop; ++k) {
    winding += turn(polygon[k], polygon[(k + 1) % num_loop]);
  }
  if (std::abs(std::abs(winding) - 1.0) > 1e-6) {
    std::cerr << "Error: periodic s: no interior point of the hole found (winding "
              << winding << ")" << std::endl;
    return false;
  }
  const double sigma = winding > 0.0 ? 1.0 : -1.0;

  SparseMatrix QQ(num_vert, num_vert), CC(num_loop, num_vert), KKT;
  buildMatrixVertexLaplace(mesh, QQ);
  addConstraint2Matrix(mesh, loop_vertices, CC);

  // Dirichlet data of w on the loop: the parameter, unwrapped from the
  // first vertex, minus the angle accumulated along the loop. Both gain
  // exactly 1 over the full loop, so the data is single-valued.
  DenseMatrix dd = DenseMatrix::Zero(num_loop, 1);
  double accumulated = 0.0, previous = 0.0;
  for (size_t k = 0; k < num_loop; ++k) {
    const double offset = loop_params[k] - loop_params[0];
    const double advance = offset - std::floor(offset); // in [0, 1)
    if (advance < previous) {
      std::cerr << "Error: periodic s: loop parameters must increase along the loop" << std::endl;
      return false;
    }
    previous = advance;
    const double unwrapped = loop_params[0] + advance;
    dd(k, 0) = unwrapped - accumulated;
    accumulated += sigma * turn(polygon[k], polygon[(k + 1) % num_loop]);
  }

  // Right-hand side: (Q w)_i = sigma * sum_j w_ij * d_ij, with the cotangent
  // weights w_ij = -Q_ij.
  DenseMatrix pp = DenseMatrix::Zero(num_vert, 1);
  for (int col = 0; col < QQ.outerSize(); ++col) {
    for (SparseMatrix::InnerIterator it(QQ, col); it; ++it) {
      if (it.row() == it.col()) { continue; }
      const size_t i = static_cast<size_t>(it.row()), j = static_cast<size_t>(it.col());
      pp(it.row(), 0) += sigma * (-it.value()) * turn(point2(i), point2(j));
    }
  }

  DenseMatrix rhs, x;
  buildMatrixKKTSystem(QQ, CC, KKT);
  KKT.makeCompressed();
  buildMatrixKKTRHS(pp, dd, rhs);
  if (!solveLinearSystem(KKT, rhs, x)) {
    return false;
  }

  // s = w + sigma * (angle from the first loop vertex), taken mod 1.
  const auto wrap01 = [](double value) {
    const double f = value - std::floor(value);
    return f < 1.0 ? f : 0.0; // floor can leave exactly 1.0 for tiny negatives
  };
  s.assign(num_vert, 0.0);
  for (size_t i = 0; i < num_vert; ++i) {
    s[i] = wrap01(x(static_cast<Eigen::Index>(i), 0) + sigma * turn(polygon[0], point2(i)));
  }
  // The loop itself carries the prescribed data exactly.
  for (size_t k = 0; k < num_loop; ++k) {
    s[static_cast<size_t>(loop_vertices[k].idx())] = wrap01(loop_params[k]);
  }
  return true;
}
