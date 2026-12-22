// Constrained ribbons in SurfGBS: the scalar functions of the sides, the
// rebuilding of the ribbons from them, control vectors, and the initial
// placement. The model and the ribbon forms are in ConstrainedRibbon.hpp /
// src/ConstrainedRibbon.cpp; the life cycle is described in SurfGBS.hpp.

#include "libcdgbs/SurfGBS.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

using namespace libcdgbs;

namespace {

using Geometry::Point3D;
using Geometry::Vector3D;

void setError(std::string* error, const std::string& text) {
  if (error) { *error = text; }
}

std::string sideName(size_t loop, size_t side) {
  return "loop " + std::to_string(loop) + " side " + std::to_string(side);
}

bool sameBasis(const SurfGBS::Ribbon& a, const SurfGBS::Ribbon& b) {
  return a.basisU().degree() == b.basisU().degree() && a.basisU().knots() == b.basisU().knots() &&
         a.numControlPoints() == b.numControlPoints();
}

} // namespace

const SurfGBS::Ribbon& SurfGBS::direction_ribbon(size_t loop, size_t side) const
{
  if (loop < direction_ribbons.size() && side < direction_ribbons[loop].size()) {
    return direction_ribbons[loop][side];
  }
  return ribbons[loop][side];
}

bool SurfGBS::closed_side(size_t loop) const
{
  return loop < periodic_ribbon.size() && periodic_ribbon[loop];
}

RibbonScalars SurfGBS::side_scalars(size_t loop, size_t side) const
{
  if (loop < constraints.size() && side < constraints[loop].size() && !constraints[loop][side].empty()) {
    return constraints[loop][side];
  }
  return RibbonScalars::identity(direction_ribbon(loop, side), 3, closed_side(loop));
}

bool SurfGBS::set_constraint(size_t loop, size_t side, const RibbonScalars& scalars, std::string* error)
{
  if (loop >= num_loops || loop >= ribbons.size() || side >= ribbons[loop].size()) {
    setError(error, "no such side: " + sideName(loop, side));
    return false;
  }
  if (scalars.empty() && !scalars.check().empty()) {
    setError(error, sideName(loop, side) + ": " + scalars.check());
    return false;
  }
  if (!scalars.empty()) {
    std::string problem = scalars.check();
    const bool closed = closed_side(loop);
    if (problem.empty() && loop < periodic.size() && periodic[loop] && !closed) {
      problem = "a C1 loop of Bezier ribbons cannot be constrained (use a closed ribbon)";
    }
    if (problem.empty() && scalars.periodic != closed) {
      problem = closed ? "a closed ribbon needs periodic scalar functions"
                       : "periodic scalar functions need a closed ribbon";
    }
    if (problem.empty() && direction_ribbon(loop, side).numControlPoints()[1] != 2) {
      problem = "constrained ribbons need exactly two control rows";
    }
    if (!problem.empty()) {
      setError(error, sideName(loop, side) + ": " + problem);
      return false;
    }
  }
  if (constraints.size() != ribbons.size()) { constraints.resize(ribbons.size()); }
  for (size_t l = 0; l < ribbons.size(); ++l) {
    if (constraints[l].size() != ribbons[l].size()) { constraints[l].resize(ribbons[l].size()); }
  }
  constraints[loop][side] = scalars;
  return true;
}

bool SurfGBS::set_constraints(const std::vector<std::vector<RibbonScalars> >& scalars, std::string* error)
{
  bool matching = scalars.size() == ribbons.size();
  for (size_t loop = 0; matching && loop < ribbons.size(); ++loop) {
    matching = scalars[loop].size() == ribbons[loop].size();
  }
  if (!matching) {
    setError(error, "the given scalar functions do not match the sides (after merging)");
    return false;
  }
  const auto before = constraints;
  for (size_t loop = 0; loop < ribbons.size(); ++loop) {
    for (size_t side = 0; side < ribbons[loop].size(); ++side) {
      if (!set_constraint(loop, side, scalars[loop][side], error)) {
        constraints = before;
        return false;
      }
    }
  }
  return true;
}

bool SurfGBS::apply_constraints(std::string* error)
{
  if (direction_ribbons.empty()) {
    direction_ribbons = ribbons; // the sides as loaded
  }
  // (The direction blends are read by the loops and sides of `ribbons`: they must be the same.)
  bool same_shape = direction_ribbons.size() == ribbons.size();
  for (size_t loop = 0; same_shape && loop < ribbons.size(); ++loop) {
    same_shape = direction_ribbons[loop].size() == ribbons[loop].size();
  }
  if (!same_shape) {
    setError(error, "the ribbons are not the sides the constraints belong to (load_ribbons starts them afresh)");
    return false;
  }
  if (constraints.size() != ribbons.size()) { constraints.resize(ribbons.size()); }
  constraint_reports.assign(ribbons.size(), {});

  bool ok = true, same_structure = true;
  std::string problems;
  for (size_t loop = 0; loop < ribbons.size(); ++loop) {
    if (constraints[loop].size() != ribbons[loop].size()) { constraints[loop].resize(ribbons[loop].size()); }
    constraint_reports[loop].assign(ribbons[loop].size(), ConstrainedRibbonReport());
    for (size_t side = 0; side < ribbons[loop].size(); ++side) {
      const Ribbon& direction = direction_ribbons[loop][side];
      ConstrainedRibbonOptions options;
      options.form = constraint_form;
      options.cross_degree = deg_h[loop][side];
      options.periodic = closed_side(loop);
      options.ng1_tolerance = ng1_tolerance;
      options.ng1_max_refinements = ng1_max_refinements;
      options.ng1_keep_end_derivatives = ng1_keep_end_derivatives;
      Ribbon built = direction;
      std::string problem;
      if (!buildConstrainedRibbon(direction, constraints[loop][side], options, built,
                                  &constraint_reports[loop][side], &problem)) {
        built = direction;
        constraint_reports[loop][side] = ConstrainedRibbonReport();
        constraint_reports[loop][side].built = false;
        ok = false;
        problems += (problems.empty() ? "" : "; ") + sideName(loop, side) + ": " + problem;
      }
      same_structure = same_structure && sameBasis(built, ribbons[loop][side]);
      ribbons[loop][side] = built;
      num_cols[loop][side] = built.numControlPoints()[0];
    }
  }

  // The sampled boundary cross derivatives (the biharmonic surface and the
  // placement of the inner loops read them): points, tangents and normals
  // are those of the boundary curve and the tangent plane, which stay.
  for (size_t loop = 0; loop < ribbons.size() && loop < boundary_crossderivatives.size(); ++loop) {
    for (size_t side = 0; side < ribbons[loop].size() && side < boundary_crossderivatives[loop].size(); ++side) {
      if (loop >= domain_boundary_params.size() || side >= domain_boundary_params[loop].size()) { continue; }
      const auto& params = domain_boundary_params[loop][side];
      auto& cross = boundary_crossderivatives[loop][side];
      if (cross.size() != params.size()) { continue; }
      for (size_t i = 0; i < params.size(); ++i) {
        Geometry::VectorMatrix duv;
        ribbons[loop][side].eval(params[i], 0.0, 1, duv);
        cross[i] = Eigen::Vector3d(duv[0][1][0], duv[0][1][1], duv[0][1][2]);
      }
    }
  }

  // The blend functions depend on the degree and the knots of the ribbons
  // (and on the weights refined from the bases, which depend on the same),
  // not on the control points -- except for the correction term of the
  // Displacement GBS patch.
  bool keep = same_structure && !displacement && blend_functions.size() == meshDomain.n_vertices() &&
              !blend_functions.empty();
  if (keep && base_refined_mu) {
    // The control points of the bases follow the ribbons. The weights do
    // not, unless a base itself changes: that of a ribbon of low degree is
    // found by removing knots, and which ones depends on the control points.
    const auto before = side_base;
    compute_side_bases();
    keep = before.size() == side_base.size();
    for (size_t loop = 0; keep && loop < side_base.size(); ++loop) {
      keep = before[loop].size() == side_base[loop].size();
      for (size_t side = 0; keep && side < side_base[loop].size(); ++side) {
        const SideBase& a = before[loop][side];
        const SideBase& b = side_base[loop][side];
        keep = a.valid == b.valid && a.degree == b.degree && a.knots == b.knots;
      }
    }
  }
  if (!keep) {
    blend_functions.clear();
    side_base.clear();
    displacement_correction.clear();
  }
  if (!ok) { setError(error, problems); }
  return ok;
}

Geometry::Vector3D SurfGBS::control_vector(size_t loop, size_t side, double s, Geometry::Point3D* base) const
{
  Vector3D d(0.0, 0.0, 0.0), rs(0.0, 0.0, 0.0);
  if (loop >= ribbons.size() || side >= ribbons[loop].size() ||
      !directionFrame(direction_ribbon(loop, side), deg_h[loop][side], s, d, rs, base)) {
    return Vector3D(0.0, 0.0, 0.0);
  }
  double alpha = 1.0, beta = 0.0;
  if (loop < constraints.size() && side < constraints[loop].size()) {
    alpha = constraints[loop][side].alphaAt(s);
    beta = constraints[loop][side].betaAt(s);
  }
  return d * alpha + rs * beta;
}

bool SurfGBS::set_control_vector(size_t loop, size_t side, double s, const Geometry::Vector3D& vector,
                                 size_t pinned_ends, std::string* error)
{
  if (loop >= num_loops || loop >= ribbons.size() || side >= ribbons[loop].size()) {
    setError(error, "no such side: " + sideName(loop, side));
    return false;
  }
  RibbonScalars scalars = side_scalars(loop, side);
  ControlVector cv;
  cv.s = s;
  cv.vector = vector;
  std::string problem;
  if (!setControlVector(direction_ribbon(loop, side), scalars, deg_h[loop][side], cv, pinned_ends, &problem)) {
    setError(error, sideName(loop, side) + ": " + problem);
    return false;
  }
  return set_constraint(loop, side, scalars, error);
}

bool SurfGBS::compute_initial_placement(std::string* error)
{
  InitialPlacementOptions options;
  options.alpha_only = init_placement_alpha_only;
  options.pinned_ends = init_placement_pinned_ends;
  return compute_initial_placement(options, error);
}

void SurfGBS::find_init_placement_scales()
{
  compute_initial_placement();
}

bool SurfGBS::compute_initial_placement(const InitialPlacementOptions& options, std::string* error)
{
  init_placement_report.assign(num_loops, {});
  init_placement_scales.assign(num_loops, {});
  for (size_t loop = 0; loop < num_loops; ++loop) {
    init_placement_report[loop].assign(num_sides[loop], InitialPlacementSide());
    init_placement_scales[loop].assign(num_sides[loop], 1.0);
  }

  const size_t num_vert = meshDomain.n_vertices();
  bool ready = num_vert > 0 && s_coords.size() == num_vert && h_coords.size() == num_vert &&
               h_coords_deformed.size() == num_vert && domain_boundary_curves.size() == num_loops &&
               domain_boundary_params.size() == num_loops && boundary_points.size() == num_loops &&
               side_deformed.size() == num_loops;
  for (size_t loop = 0; ready && loop < num_loops; ++loop) {
    ready = domain_boundary_curves[loop].size() == num_sides[loop] &&
            domain_boundary_params[loop].size() == num_sides[loop] &&
            boundary_points[loop].size() == num_sides[loop];
  }
  if (!ready) {
    setError(error, "the initial placement needs the domain and the local parameters "
                    "(compute_local_parameters)");
    return false;
  }

  // The domain mesh as plain arrays.
  std::vector<Eigen::Vector2d> points(num_vert);
  for (const auto v : meshDomain.vertices()) {
    const auto p = meshDomain.point(v);
    points[size_t(v.idx())] = Eigen::Vector2d(p[0], p[1]);
  }
  std::vector<std::array<size_t, 3> > triangles;
  triangles.reserve(meshDomain.n_faces());
  for (const auto f : meshDomain.faces()) {
    std::array<size_t, 3> tri = {0, 0, 0};
    size_t k = 0;
    for (const auto v : meshDomain.fv_range(f)) {
      if (k < 3) { tri[k++] = size_t(v.idx()); }
    }
    triangles.push_back(tri);
  }

  bool all = true;
  std::string problems;
  const auto skip = [&](size_t loop, size_t side, const std::string& why) {
    init_placement_report[loop][side].note = why;
    problems += (problems.empty() ? "" : "; ") + sideName(loop, side) + ": " + why;
    all = false;
  };

  for (size_t loop = 0; loop < num_loops; ++loop) {
    // Which side of the boundary the domain is on (SurfGBS::loop_inward):
    // left of the direction of travel for a counter-clockwise perimeter and
    // for a clockwise hole.
    const double inward = inward_sign(loop);

    for (size_t side = 0; side < num_sides[loop]; ++side) {
      InitialPlacementSide& report = init_placement_report[loop][side];
      const bool closed = closed_side(loop);
      if (loop < periodic.size() && periodic[loop] && !closed) {
        skip(loop, side, "a C1 loop of Bezier ribbons cannot be constrained");
        continue;
      }
      const Ribbon& direction = direction_ribbon(loop, side);
      const size_t d = deg_h[loop][side];
      if (direction.numControlPoints()[1] != 2 || d < 2) {
        skip(loop, side, "needs two control rows and a cross-degree of at least 2");
        continue;
      }
      const auto& curve2 = domain_boundary_curves[loop][side];
      const auto& curve3 = boundary_points[loop][side];
      const auto& params = domain_boundary_params[loop][side];
      if (curve2.size() < 2 || curve2.size() != params.size() || curve3.size() != params.size()) {
        skip(loop, side, "the boundary samples are missing");
        continue;
      }

      RibbonScalars scalars = constraints.size() > loop && constraints[loop].size() > side &&
                                      !constraints[loop][side].empty()
                                  ? constraints[loop][side]
                                  : RibbonScalars::identity(direction, options.scalar_degree, closed);
      const double target = 1.0 / double(d);

      // The parameters the blends of the side use, at the mesh vertices.
      const auto& hs = side_deformed[loop][side] ? h_coords_deformed : h_coords;
      std::vector<double> S(num_vert), H(num_vert);
      for (size_t v = 0; v < num_vert; ++v) {
        S[v] = blend_s(v, loop, side);
        H[v] = blend_h(loop, side, hs[v][loop][side]);
      }

      bool placed = false;
      for (size_t round = 0; !placed; ++round) {
        // With the ends pinned the scalars may have nothing left to place.
        if (!closed && scalars.size() <= 2 * options.pinned_ends) {
          if (round < options.max_refinements && refineScalars(scalars)) { continue; }
          skip(loop, side, "the scalar functions have no free coefficient between the pinned ends "
                           "(add knots or raise the degree)");
          break;
        }
        // Sample parameters: uniform, the ends included on an open side.
        const size_t count = std::max<size_t>(std::max<size_t>(options.min_samples, 2),
                                              options.samples_per_coefficient * scalars.freedom());
        const double step = 1.0 / double(closed ? count : count - 1);

        // The boundary point of every sample, with the tangent of the
        // domain boundary there and the ratio of the 3D to the 2D length.
        struct Sample {
          double s = 0.0;
          Eigen::Vector2d base = Eigen::Vector2d::Zero(), tangent = Eigen::Vector2d::Zero();
          double lift = 1.0;
          bool usable = false;
          Eigen::Vector2d found = Eigen::Vector2d::Zero();
          double distance = std::numeric_limits<double>::max();
        };
        std::vector<Sample> samples(count);
        for (size_t k = 0; k < count; ++k) {
          Sample& sample = samples[k];
          sample.s = std::min(double(k) * step, 1.0);
          size_t j = size_t(std::upper_bound(params.begin(), params.end(), sample.s) - params.begin());
          j = std::min(std::max<size_t>(j, 1), params.size() - 1) - 1; // params[j] <= s <= params[j + 1]
          // Skip segments of zero length (repeated samples).
          while (j + 2 < params.size() && !(params[j + 1] > params[j])) { ++j; }
          const Eigen::Vector2d a(curve2[j][0], curve2[j][1]), b(curve2[j + 1][0], curve2[j + 1][1]);
          const double span = params[j + 1] - params[j];
          const double t = span > 0.0 ? std::min(std::max((sample.s - params[j]) / span, 0.0), 1.0) : 0.0;
          const double length2 = (b - a).norm(), length3 = (curve3[j + 1] - curve3[j]).norm();
          if (!(length2 > 0.0) || !(length3 > 0.0)) { continue; }
          sample.base = a + t * (b - a);
          sample.tangent = (b - a) / length2;
          sample.lift = length3 / length2;
          sample.usable = true;
        }

        // The domain point with the parameters (s, 1 / d): on every
        // triangle s and h are affine, so the point is found by solving a
        // 2 x 2 system; of several such points (the parameters need not be
        // one-to-one far from the side) the one nearest to the boundary
        // point is taken.
        const double tolerance = 1e-9;
        for (const auto& tri : triangles) {
          const double h0 = H[tri[0]], h1 = H[tri[1]], h2 = H[tri[2]];
          if (target < std::min({h0, h1, h2}) - tolerance || target > std::max({h0, h1, h2}) + tolerance) {
            continue;
          }
          double s0 = S[tri[0]], s1 = S[tri[1]], s2 = S[tri[2]];
          if (closed) {
            // s is periodic: unwrapped around the first vertex.
            s1 -= std::round(s1 - s0);
            s2 -= std::round(s2 - s0);
          }
          const double s_min = std::min({s0, s1, s2}), s_max = std::max({s0, s1, s2});
          const double det = (s1 - s0) * (h2 - h0) - (s2 - s0) * (h1 - h0);
          const double size = std::max(s_max - s_min, 1e-300) *
                              std::max(std::max({h0, h1, h2}) - std::min({h0, h1, h2}), 1e-300);
          if (!(std::abs(det) > 1e-12 * size)) { continue; }
          for (int turn = closed ? -1 : 0; turn <= (closed ? 1 : 0); ++turn) {
            // Samples with s + turn in [s_min, s_max].
            const double first = (s_min - tolerance - double(turn)) / step;
            const double last = (s_max + tolerance - double(turn)) / step;
            if (last < 0.0 || first > double(count - 1)) { continue; }
            const size_t k0 = size_t(std::max(std::ceil(first), 0.0));
            const size_t k1 = size_t(std::min(std::floor(last), double(count - 1)));
            for (size_t k = k0; k <= k1 && k < count; ++k) {
              Sample& sample = samples[k];
              if (!sample.usable) { continue; }
              const double ds = sample.s + double(turn) - s0, dh = target - h0;
              const double l1 = (ds * (h2 - h0) - (s2 - s0) * dh) / det;
              const double l2 = ((s1 - s0) * dh - ds * (h1 - h0)) / det;
              const double inside = 1e-7;
              if (l1 < -inside || l2 < -inside || l1 + l2 > 1.0 + inside) { continue; }
              const Eigen::Vector2d x = points[tri[0]] + l1 * (points[tri[1]] - points[tri[0]]) +
                                        l2 * (points[tri[2]] - points[tri[0]]);
              const double distance = (x - sample.base).norm();
              if (distance < sample.distance) {
                sample.distance = distance;
                sample.found = x;
              }
            }
          }
        }

        // Lifted to the tangent plane and expressed in (D, R_s).
        std::vector<ScalarValue> values;
        std::vector<size_t> value_index; // the sample of every value
        for (size_t k = 0; k < count; ++k) {
          const Sample& sample = samples[k];
          if (!sample.usable || sample.distance == std::numeric_limits<double>::max()) { continue; }
          Vector3D D, rs;
          if (!directionFrame(direction, d, sample.s, D, rs)) { continue; }
          const Vector3D first_difference = D / double(d);
          const double speed = rs.norm();
          if (!(speed > 0.0)) { continue; }
          const Vector3D T = rs / speed;
          Vector3D B = first_difference - T * (first_difference * T); // inward, in the tangent plane
          const double across = B.norm();
          if (!(across > 1e-9 * first_difference.norm())) { continue; }
          B = B / across;
          const Eigen::Vector2d offset = sample.found - sample.base;
          const Eigen::Vector2d normal = inward * Eigen::Vector2d(-sample.tangent.y(), sample.tangent.x());
          const double along = offset.dot(sample.tangent), into = offset.dot(normal);
          ScalarValue value;
          value.s = sample.s;
          if (options.alpha_only) {
            value.alpha = sample.lift * offset.norm() / first_difference.norm();
            value.beta = scalars.betaAt(sample.s);
            if (!(value.alpha > 0.0)) { continue; }
          }
          else {
            // The isoline point must lie inside, and not nearly along the
            // boundary (as it does next to a reflex corner).
            if (!(into > std::sin(options.min_angle * 3.14159265358979323846 / 180.0) * offset.norm())) {
              continue;
            }
            const Vector3D lifted = (T * along + B * into) * sample.lift;
            value.alpha = (lifted * B) / across;
            value.beta = double(d) * ((lifted - first_difference * value.alpha) * T) / speed;
          }
          if (std::isfinite(value.alpha) && std::isfinite(value.beta)) {
            values.push_back(value);
            value_index.push_back(k);
          }
        }
        report.samples = values.size();
        if (values.size() < std::max<size_t>(2, count / 4)) {
          skip(loop, side, "the h = 1 / cross-degree isoline was not found along the side");
          break;
        }
        // Samples without a usable isoline point take the values of the
        // nearest sample that has one. This happens next to a reflex corner
        // of the domain, where the isoline turns around the corner and
        // gives no direction into the domain; left to the fit, the scalars
        // would be extrapolated there.
        {
          std::vector<ScalarValue> filled;
          size_t next = 0;
          for (size_t k = 0; k < count; ++k) {
            while (next + 1 < value_index.size() && value_index[next + 1] <= k) { ++next; }
            size_t nearest = next;
            const auto gap = [&](size_t v) {
              const size_t apart = value_index[v] > k ? value_index[v] - k : k - value_index[v];
              return closed ? std::min(apart, count - apart) : apart;
            };
            if (next + 1 < value_index.size() && gap(next + 1) < gap(nearest)) { nearest = next + 1; }
            if (closed) { // around the seam
              if (gap(0) < gap(nearest)) { nearest = 0; }
              if (gap(value_index.size() - 1) < gap(nearest)) { nearest = value_index.size() - 1; }
            }
            ScalarValue value = values[nearest];
            value.s = samples[k].s;
            filled.push_back(value);
          }
          report.extended = count - values.size();
          values = filled;
        }

        // Where the boundary curve is only C0 (merged smooth corners) the
        // shear must vanish for the cross derivative to be continuous.
        std::vector<double> beta_zeros;
        if (!options.alpha_only) { beta_zeros = sharpKnots(direction, closed); }
        RibbonScalars fitted = scalars;
        double fit_error = 0.0;
        if (!fitScalars(fitted, values, true, !options.alpha_only, 1e-8, &fit_error, beta_zeros,
                        closed ? 0 : options.pinned_ends)) {
          skip(loop, side, beta_zeros.empty()
                               ? "the scalar functions could not be fitted"
                               : "the scalar functions could not be fitted (they need a knot of full "
                                 "multiplicity where the boundary curve is only C0)");
          break;
        }
        double mean = 0.0, lowest = std::numeric_limits<double>::max(), highest = 0.0;
        const size_t probes = 257;
        for (size_t i = 0; i < probes; ++i) {
          const double a = fitted.alphaAt(double(i) / double(closed ? probes : probes - 1));
          mean += a / double(probes);
          lowest = std::min(lowest, a);
          highest = std::max(highest, a);
        }
        if (fit_error > options.fit_tolerance * std::abs(mean) && round < options.max_refinements &&
            refineScalars(scalars)) {
          continue; // again, with every span of the scalars halved
        }
        if (!(lowest > 0.0)) {
          skip(loop, side, "the fitted scaling alpha is not positive everywhere");
          break;
        }
        std::string problem;
        if (!set_constraint(loop, side, fitted, &problem)) {
          skip(loop, side, problem);
          break;
        }
        report.placed = placed = true;
        report.fit_error = fit_error;
        report.mean_alpha = mean;
        report.min_alpha = lowest;
        report.max_alpha = highest;
        init_placement_scales[loop][side] = mean;
      }
    }
  }
  if (!all) { setError(error, problems); }
  return all;
}
