// The base patch of a GBS patch, and the refinement of its ribbons.
//
// The BASE of a side with L layers is the simplest ribbon that still has
// the corner structure of the blends: 2L control columns, of which the
// corner weights (get_mu / base_mu) give the first ones to the previous
// side (alpha) and the last ones to the next side (beta).
//  - Ribbon of degree p >= 2L - 1: the base is one Bezier span of degree
//    2L - 1 (cubic for two layers), by default the one with the ribbon's
//    position and first L - 1 derivatives at both ends, per layer
//    (base_least_squares: the least-squares approximation with the two end
//    points kept).
//  - Ribbon of degree p < 2L - 1 with at least 2L columns: the base keeps
//    the degree; interior knots are removed until 2L columns are left, each
//    time the one whose removal changes the ribbon least, and the control
//    points are the least-squares approximation with the end points kept.
//  - Fewer than 2L columns: no base; the side keeps the corner weights.
//    (With the displacement option load_ribbons degree-elevates such
//    ribbons first, until they have 2L columns.)
// Periodic loops have no corners and no base.
//
// The ribbon's own basis functions N_j contain the base functions B_b:
//     B_b = sum_j R_jb N_j,
// R being the matrix of the refinement from the base to the ribbon (degree
// elevation and knot insertion). Refining the base control points gives
// R C^base, which differs from the ribbon's control points C by the
// DISPLACEMENTS D = C - R C^base.
//
// Two uses, with mu^base the corner weights of the base columns at a point
// of the domain:
//  - base-refined weights (base_refined_mu): the ribbon's columns get the
//    weights R mu^base. Then sum_j (R mu^base)_j N_j = sum_b mu^base_b B_b:
//    every layer of the side adds what the same layer of its base would,
//    whatever the knots of the ribbon.
//  - Displacement GBS (displacement): the BLENDED control points
//    mu^base_b C^base_b are refined, which leaves the base patch as it is,
//    and the displacements are added with the weights R mu^base:
//        sum_jk N_j B_k [ (R (mu^base C^base))_jk + (R mu^base)_j D_jk ].
//    The ribbons are interpolated as before; the weights add up as for the
//    base-refined ones (the D are vectors). Written with the ribbon's own
//    control points this is the patch of the base-refined weights plus the
//    correction
//        sum_jk N_j B_k [ (R (mu^base C^base))_jk - (R mu^base)_j (R C^base)_jk ],
//    which is what compute_blend_functions stores per vertex.

#include "libcdgbs/SurfGBS.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <vector>

using namespace libcdgbs;

namespace {

// All basis functions of a clamped basis over [0, 1] at u.
std::vector<double> allBasisFunctions(const Geometry::BSBasis& basis, double u) {
  const size_t p = basis.degree();
  const size_t count = basis.knots().size() - p - 1;
  std::vector<double> values(count, 0.0);
  const size_t span = basis.findSpan(u);
  Geometry::DoubleVector nonzero;
  basis.basisFunctions(span, u, nonzero);
  for (size_t k = 0; k <= p && k < nonzero.size(); ++k) {
    values[span - p + k] = nonzero[k];
  }
  return values;
}

Geometry::BSBasis bezierBasis(size_t degree) {
  Geometry::DoubleVector knots(degree + 1, 0.0);
  knots.insert(knots.end(), degree + 1, 1.0);
  return Geometry::BSBasis(degree, knots);
}

// Greville abscissae: the collocation matrix of a basis at these points
// is nonsingular.
std::vector<double> greville(const Geometry::BSBasis& basis) {
  const size_t p = basis.degree();
  const auto& knots = basis.knots();
  const size_t count = knots.size() - p - 1;
  std::vector<double> points(count, 0.0);
  for (size_t j = 0; j < count; ++j) {
    double sum = 0.0;
    for (size_t k = 1; k <= p; ++k) {
      sum += knots[j + k];
    }
    points[j] = p > 0 ? sum / double(p) : 0.5 * (knots[j] + knots[j + 1]);
  }
  return points;
}

// The curves of the layers of a ribbon.
std::vector<Geometry::BSCurve> layerCurves(const SurfGBS::Ribbon& ribbon) {
  const auto ncp = ribbon.numControlPoints();
  std::vector<Geometry::BSCurve> curves;
  for (size_t row = 0; row < ncp[1]; ++row) {
    Geometry::PointVector cpts;
    for (size_t col = 0; col < ncp[0]; ++col) {
      cpts.push_back(ribbon.controlPoint(col, row));
    }
    curves.emplace_back(ribbon.basisU().degree(), ribbon.basisU().knots(), cpts);
  }
  return curves;
}

// Least-squares approximation of the layer curves in a basis, the two end
// points kept. Returns the largest deviation at the samples.
double fitLayers(const Geometry::BSBasis& basis, const std::vector<Geometry::BSCurve>& curves,
                 std::vector<Geometry::PointVector>& points) {
  const size_t count = basis.knots().size() - basis.degree() - 1;
  const size_t samples = std::max<size_t>(200, 20 * count);
  Eigen::MatrixXd a = Eigen::MatrixXd::Zero(Eigen::Index(samples), Eigen::Index(count));
  std::vector<double> at(samples);
  for (size_t q = 0; q < samples; ++q) {
    at[q] = double(q) / double(samples - 1);
    const std::vector<double> values = allBasisFunctions(basis, at[q]);
    for (size_t b = 0; b < count; ++b) {
      a(Eigen::Index(q), Eigen::Index(b)) = values[b];
    }
  }
  points.assign(curves.size(), Geometry::PointVector(count, Geometry::Point3D(0.0, 0.0, 0.0)));
  double worst = 0.0;
  for (size_t row = 0; row < curves.size(); ++row) {
    Eigen::MatrixXd target = Eigen::MatrixXd::Zero(Eigen::Index(samples), 3);
    for (size_t q = 0; q < samples; ++q) {
      const Geometry::Point3D p = curves[row].eval(at[q]);
      for (int c = 0; c < 3; ++c) {
        target(Eigen::Index(q), c) = p[c];
      }
    }
    Eigen::MatrixXd solution = Eigen::MatrixXd::Zero(Eigen::Index(count), 3);
    solution.row(0) = target.row(0);
    solution.row(Eigen::Index(count) - 1) = target.row(Eigen::Index(samples) - 1);
    if (count > 2) {
      const Eigen::Index inner = Eigen::Index(count) - 2;
      const Eigen::MatrixXd rhs = target - a.col(0) * solution.row(0) -
                                  a.col(Eigen::Index(count) - 1) * solution.row(Eigen::Index(count) - 1);
      solution.middleRows(1, inner) = a.middleCols(1, inner).colPivHouseholderQr().solve(rhs);
    }
    const Eigen::MatrixXd residual = a * solution - target;
    for (Eigen::Index q = 0; q < residual.rows(); ++q) {
      worst = std::max(worst, residual.row(q).norm());
    }
    for (size_t b = 0; b < count; ++b) {
      points[row][b] = Geometry::Point3D(solution(Eigen::Index(b), 0), solution(Eigen::Index(b), 1),
                                         solution(Eigen::Index(b), 2));
    }
  }
  return worst;
}

// The Bezier curve of degree 2 L - 1 with the position and the first L - 1
// derivatives of a curve at both ends. From the start: the q-th forward
// difference of the control points is c^(q)(0) (n - q)! / n!; from the end
// likewise with backward differences.
Geometry::PointVector endJetBezier(const Geometry::BSCurve& curve, size_t layers) {
  const size_t n = 2 * layers - 1;
  Geometry::PointVector cpts(n + 1, Geometry::Point3D(0.0, 0.0, 0.0));
  Geometry::VectorVector at_start, at_end;
  curve.eval(0.0, layers - 1, at_start);
  curve.eval(1.0, layers - 1, at_end);
  std::vector<Geometry::Point3D> forward(layers), backward(layers);
  double scale = 1.0; // (n - q)! / n!
  for (size_t q = 0; q < layers; ++q) {
    if (q > 0) {
      scale /= double(n - q + 1);
    }
    forward[q] = at_start[q] * scale;
    backward[q] = at_end[q] * scale;
  }
  for (size_t r = 0; r < layers; ++r) {
    double binomial = 1.0;
    for (size_t q = 0; q <= r; ++q) {
      if (q > 0) {
        binomial *= double(r - q + 1) / double(q);
      }
      cpts[r] += forward[q] * binomial;
      cpts[n - r] += backward[q] * (q % 2 == 0 ? binomial : -binomial);
    }
  }
  return cpts;
}

} // namespace

SurfGBS::Ribbon SurfGBS::elevate_ribbon_degree(const Ribbon& ribbon)
{
  // The same surface in the basis of one degree more in U: every distinct
  // knot once more, and the control points by interpolation at the Greville
  // abscissae of that basis, which is exact.
  const auto& old_basis = ribbon.basisU();
  const size_t p = old_basis.degree();
  Geometry::DoubleVector knots;
  const auto& old_knots = old_basis.knots();
  for (size_t k = 0; k < old_knots.size(); ++k) {
    knots.push_back(old_knots[k]);
    if (k + 1 == old_knots.size() || old_knots[k + 1] != old_knots[k]) {
      knots.push_back(old_knots[k]);
    }
  }
  const Geometry::BSBasis basis(p + 1, knots);
  const size_t cols = knots.size() - p - 2;
  const size_t rows = ribbon.numControlPoints()[1];
  const std::vector<double> at = greville(basis);
  Eigen::MatrixXd a = Eigen::MatrixXd::Zero(Eigen::Index(cols), Eigen::Index(cols));
  for (size_t q = 0; q < cols; ++q) {
    const std::vector<double> values = allBasisFunctions(basis, at[q]);
    for (size_t j = 0; j < cols; ++j) {
      a(Eigen::Index(q), Eigen::Index(j)) = values[j];
    }
  }
  const Eigen::FullPivLU<Eigen::MatrixXd> lu(a);
  const std::vector<Geometry::BSCurve> curves = layerCurves(ribbon);
  Geometry::PointVector cpts(cols * rows, Geometry::Point3D(0.0, 0.0, 0.0));
  for (size_t row = 0; row < rows; ++row) {
    Eigen::MatrixXd target(Eigen::Index(cols), 3);
    for (size_t q = 0; q < cols; ++q) {
      const Geometry::Point3D point = curves[row].eval(at[q]);
      for (int c = 0; c < 3; ++c) {
        target(Eigen::Index(q), c) = point[c];
      }
    }
    const Eigen::MatrixXd solution = lu.solve(target);
    for (size_t j = 0; j < cols; ++j) {
      cpts[j * rows + row] = Geometry::Point3D(solution(Eigen::Index(j), 0), solution(Eigen::Index(j), 1),
                                               solution(Eigen::Index(j), 2));
    }
  }
  return Ribbon(p + 1, ribbon.basisV().degree(), knots, ribbon.basisV().knots(), cpts);
}

bool SurfGBS::compute_side_bases()
{
  side_base.assign(num_loops, {});
  bool all = true;
  for (size_t loop = 0; loop < num_loops; ++loop) {
    side_base[loop].assign(num_sides[loop], SideBase());
    if (loop < periodic.size() && periodic[loop]) {
      continue; // no corners, no base
    }
    for (size_t side = 0; side < num_sides[loop]; ++side) {
      SideBase& base = side_base[loop][side];
      const Ribbon& ribbon = ribbons[loop][side];
      const auto& basis = ribbon.basisU();
      const size_t p = basis.degree();
      const auto ncp = ribbon.numControlPoints();
      const size_t cols = ncp[0], layers = ncp[1];
      if (layers == 0 || cols < 2 * layers || basis.low() != 0.0 || basis.high() != 1.0) {
        all = false;
        continue; // corner weights
      }
      const std::vector<Geometry::BSCurve> curves = layerCurves(ribbon);
      Geometry::BSBasis base_basis;
      if (p >= 2 * layers - 1) {
        // One Bezier span of degree 2 L - 1.
        base_basis = bezierBasis(2 * layers - 1);
        if (base_least_squares) {
          fitLayers(base_basis, curves, base.points);
        }
        else {
          for (const auto& curve : curves) {
            base.points.push_back(endJetBezier(curve, layers));
          }
        }
      }
      else {
        // The ribbon's degree; knots removed until 2 L columns are left,
        // each time the one whose removal changes the ribbon least.
        Geometry::DoubleVector knots = basis.knots();
        while (knots.size() - p - 1 > 2 * layers) {
          double best = std::numeric_limits<double>::max();
          size_t pick = 0;
          for (size_t k = p + 1; k + p + 1 < knots.size(); ++k) {
            if (k > p + 1 && knots[k] == knots[k - 1]) {
              continue; // the same knot again
            }
            Geometry::DoubleVector fewer = knots;
            fewer.erase(fewer.begin() + long(k));
            std::vector<Geometry::PointVector> points;
            const double error = fitLayers(Geometry::BSBasis(p, fewer), curves, points);
            if (error < best) {
              best = error;
              pick = k;
            }
          }
          knots.erase(knots.begin() + long(pick));
        }
        base_basis = Geometry::BSBasis(p, knots);
        fitLayers(base_basis, curves, base.points);
      }
      base.degree = base_basis.degree();
      base.knots = base_basis.knots();
      const size_t base_cols = base.knots.size() - base.degree - 1;

      // The refinement matrix: the base functions in the ribbon's basis, by
      // interpolation at the Greville abscissae of the ribbon (exact, the
      // ribbon's spline space contains the base's).
      const std::vector<double> at = greville(basis);
      Eigen::MatrixXd a = Eigen::MatrixXd::Zero(Eigen::Index(cols), Eigen::Index(cols));
      Eigen::MatrixXd b = Eigen::MatrixXd::Zero(Eigen::Index(cols), Eigen::Index(base_cols));
      for (size_t q = 0; q < cols; ++q) {
        const std::vector<double> own = allBasisFunctions(basis, at[q]);
        const std::vector<double> coarse = allBasisFunctions(base_basis, at[q]);
        for (size_t j = 0; j < cols; ++j) {
          a(Eigen::Index(q), Eigen::Index(j)) = own[j];
        }
        for (size_t j = 0; j < base_cols; ++j) {
          b(Eigen::Index(q), Eigen::Index(j)) = coarse[j];
        }
      }
      base.refine = Eigen::FullPivLU<Eigen::MatrixXd>(a).solve(b);
      // Checked between the interpolation points.
      double gap = 0.0;
      for (size_t q = 0; q <= 64; ++q) {
        const double u = double(q) / 64.0;
        const std::vector<double> own = allBasisFunctions(basis, u);
        const std::vector<double> coarse = allBasisFunctions(base_basis, u);
        for (size_t j = 0; j < base_cols; ++j) {
          double value = 0.0;
          for (size_t i = 0; i < cols; ++i) {
            value += base.refine(Eigen::Index(i), Eigen::Index(j)) * own[i];
          }
          gap = std::max(gap, std::abs(value - coarse[j]));
        }
      }
      if (!base.refine.allFinite() || gap > 1e-8) {
        std::cerr << "Warning: the base of side " << side << " of loop " << loop
                  << " does not refine to its ribbon; the side keeps the corner weights" << std::endl;
        base = SideBase();
        all = false;
        continue;
      }
      // The refined base control points.
      base.refined.assign(layers, Geometry::PointVector(cols, Geometry::Point3D(0.0, 0.0, 0.0)));
      for (size_t row = 0; row < layers; ++row) {
        for (size_t i = 0; i < cols; ++i) {
          for (size_t j = 0; j < base_cols; ++j) {
            base.refined[row][i] += base.points[row][j] * base.refine(Eigen::Index(i), Eigen::Index(j));
          }
        }
      }
      base.valid = true;
    }
  }
  return all;
}

double SurfGBS::base_mu(const Mesh::VertexHandle& vtx, size_t loop, size_t side, size_t col,
                        size_t cols) const
{
  // As get_mu, on the columns of the base.
  const auto eps = 1e-10;
  const auto side_m1 = prev(loop, side);
  const auto side_p1 = next(loop, side);
  const auto& hs = side_deformed[loop][side] ? h_coords_deformed : h_coords;
  const auto& hs_m1 = side_deformed[loop][side_m1] ? h_coords_deformed : h_coords;
  const auto& hs_p1 = side_deformed[loop][side_p1] ? h_coords_deformed : h_coords;
  const auto h = hs[vtx.idx()][loop][side];
  const auto hm1 = hs_m1[vtx.idx()][loop][side_m1];
  const auto hp1 = hs_p1[vtx.idx()][loop][side_p1];
  const auto p = num_rows[loop][side];
  const auto alpha = pow(hm1, p) / (pow(hm1, p) + pow(h, p));
  const auto beta = pow(hp1, p) / (pow(hp1, p) + pow(h, p));
  double mu = 1.0;
  if ((hm1 < eps && h < eps) || (h < eps && hp1 < eps)) {
    mu = 0.5;
  }
  else {
    if (col < num_rows[loop][side_m1]) {
      mu = alpha;
    }
    if (col + num_rows[loop][side_p1] >= cols) {
      mu = beta;
    }
  }
  return mu;
}
