#include <numeric>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>

#include "libcdgbs/SurfGBS.hpp"
#include "libcdgbs/LoopFlattener.hpp"
#include "libcdgbs/PolygonalDomain.hpp"
#include "libcdgbs/TriangleWrapper.hpp"
#include "libcdgbs/GeomUtil.hpp"

using namespace libcdgbs;
using Vec3 = Eigen::Vector3d;
using Vec2 = Eigen::Vector2d;
using SubCurve3D = std::vector<Vec3>;
using Curve3D = std::vector<SubCurve3D>;
using Curves3D = std::vector<Curve3D>;

//calculate arclength of each ribbon boundary B-spline curve
double getLength(const Geometry::BSSurface& rib, double u_start = 0.0, double u_end = 1.0, size_t num_samples = 200) {
  double length = 0.0;
  for (size_t i = 0; i < num_samples; ++i) {
    double ua = (1.0 - (double(i) / double(num_samples))) * u_start + (double(i) / double(num_samples)) * u_end;
    double ub = (1.0 - (double(i + 1) / double(num_samples))) * u_start + (double(i + 1) / double(num_samples)) * u_end;;
    auto pa = rib.eval(ua, 0.0);
    auto pb = rib.eval(ub, 0.0);
    length += (pb - pa).norm();
  }
  return length;
}

double trapezoid(const std::function<double(double)> &f, double a, double b,
                 size_t n, double s = 0) {
  if (n == 1)
    return (f(a) + f(b)) / 2 * (b - a);
  size_t k = 1 << (n - 2);
  double h = (b - a) / k;
  double x = a + h / 2;
  double sum = 0;
  for (size_t i = 0; i < k; ++i)
    sum += f(x + h * i);
  return (s + h * sum) / 2;
}

double simpson(const std::function<double(double)> &f, double a, double b,
               size_t max_iterations, double tolerance) {
  double s = 0;
  double s_prev = -std::numeric_limits<double>::max(), st_prev = s_prev;
  for (size_t i = 1; i <= max_iterations; ++i) {
    double st = trapezoid(f, a, b, i, st_prev);
    s = (st * 4 - st_prev) / 3;
    if (i > 5 && // avoid exiting too early
        (std::abs(s - s_prev) < tolerance * std::abs(s_prev) ||
         (s == 0 && s_prev == 0)))
      break;
    s_prev = s;
    st_prev = st;
  }
  return s;
}

// Makes at most 2^(iterations-1)+1 evaluations (with 1 derivative),
// but exits early if already achieved the specified relative tolerance
double arclength(const Geometry::BSSurface &curve, double from, double to,
                 size_t iterations, double tolerance) {
  auto result =
    simpson([&](double u) {
      Geometry::VectorMatrix der;
      curve.eval(u, 0.0, 1, der);
      return der[1][0].norm();
    }, from, to, iterations, tolerance);
  return result;
}


SurfGBS::SurfGBS()
{

}

bool SurfGBS::load_ribbons(const std::vector<std::vector<Ribbon> >& ribbon_surfs, const InputParams& params,
  const std::vector<std::vector<size_t> >& cross_degrees, const Eigen::Vector3d* central_cp,
  const std::vector<bool>& periodic_loops)
{
  // (The number of samples of a side is its length over this: zero, or what is not a number,
  // has none.)
  if (!(params.target_length > 0.0) || !std::isfinite(params.target_length)) {
    std::cerr << "Error: the target edge length must be a positive number" << std::endl;
    return false;
  }
  // (The samples of the boundary are the boundary of the domain mesh: a target edge length
  // far below the size of the patch -- or a patch of an absurd size -- asks for more of them
  // than there is memory for. Refused before anything is changed.)
  constexpr double kMaxSideSamples = 100000;
  for (size_t loop = 0; loop < ribbon_surfs.size(); ++loop) {
    for (size_t side = 0; side < ribbon_surfs[loop].size(); ++side) {
      if (getLength(ribbon_surfs[loop][side]) / params.target_length > kMaxSideSamples) {
        std::cerr << "Error: the target edge length is too small for the boundary: side " << side << " of loop " << loop
                  << " would have more than " << size_t(kMaxSideSamples) << " samples" << std::endl;
        return false;
      }
    }
  }
  ribbons = ribbon_surfs;

  // What was computed for the ribbons there were before is theirs, not these ones'.
  blend_functions.clear();
  displacement_correction.clear();
  side_base.clear();
  simple_domain_given.reset();  // (curves given for the sides there were)

  // Constrained ribbons start afresh: the ribbons given are the direction
  // blends, without scalar functions (see RibbonConstraints.cpp).
  direction_ribbons.clear();
  constraints.clear();
  constraint_reports.clear();
  init_placement_report.clear();
  init_placement_scales.clear();
  init_placement_done = false;
  input_control_vector_mode = 0;
  input_control_vectors.clear();
  side_inputs.assign(ribbons.size(), {});
  for (size_t loop = 0; loop < ribbons.size(); ++loop) {
    for (size_t side = 0; side < ribbons[loop].size(); ++side) {
      side_inputs[loop].push_back({ side });
    }
  }

  // Closed-ribbon loops: only single-sided inner loops qualify, and the
  // ribbon must be in the wrapped form of makePeriodicRibbon (domain
  // [0, 1], closed there).
  bool ok = true;
  periodic_ribbon.assign(ribbons.size(), false);
  for (size_t loop = 0; loop < ribbons.size() && loop < periodic_loops.size(); ++loop) {
    if (!periodic_loops[loop]) { continue; }
    bool valid = loop > 0 && ribbons[loop].size() == 1;
    if (valid) {
      const auto& rib = ribbons[loop][0];
      const auto& knots = rib.basisU().knots();
      const size_t p = rib.basisU().degree();
      const size_t n = rib.numControlPoints()[0];
      valid = n > p && knots[p] == 0.0 && knots[n] == 1.0;
      if (valid) {
        const size_t rows = rib.numControlPoints()[1];
        double scale = 0.0, gap = 0.0;
        for (size_t r = 0; r < rows; ++r) {
          for (size_t c = 0; c < p; ++c) { // the wrapped copies must agree
            gap = std::max(gap, (rib.controlPoint(c, r) - rib.controlPoint(n - p + c, r)).norm());
          }
          for (size_t c = 0; c < n; ++c) {
            scale = std::max(scale, (rib.controlPoint(c, r) - rib.controlPoint(0, 0)).norm());
          }
        }
        valid = gap <= 1e-9 * std::max(scale, 1e-300);
      }
    }
    if (!valid) {
      std::cerr << "Error: loop " << loop << " is not a valid closed ribbon (a single-sided "
                << "inner loop built by makePeriodicRibbon is required)" << std::endl;
      ok = false;
      continue;
    }
    periodic_ribbon[loop] = true;
  }

  // Cross-degrees given with the input; used only if they match the
  // ribbons side by side.
  input_deg_h.clear();
  if (!cross_degrees.empty()) {
    bool matching = cross_degrees.size() == ribbons.size();
    for (size_t loop = 0; matching && loop < ribbons.size(); ++loop) {
      matching = cross_degrees[loop].size() == ribbons[loop].size();
    }
    if (matching) {
      input_deg_h = cross_degrees;
    }
    else {
      std::cerr << "Warning: the given cross-degrees do not match the ribbons; ignoring them" << std::endl;
    }
  }

  SurfGBS::cross_degree = params.cross_degree;

  // Central control point: as given, else the mean of the innermost
  // layer of the input ribbons (taken before any merging, so that it
  // does not depend on the merge options).
  if (central_cp) {
    central_control_point = *central_cp;
  }
  else {
    Eigen::Vector3d sum = Eigen::Vector3d::Zero();
    size_t count = 0;
    for (size_t loop = 0; loop < ribbons.size(); ++loop) {
      for (const auto& rib : ribbons[loop]) {
        const auto ncp = rib.numControlPoints();
        if (ncp[1] == 0) { continue; }
        // A closed ribbon repeats its first `degree` columns at the end
        // (makePeriodicRibbon); each distinct column counts once.
        const size_t cols = periodic_ribbon[loop] ? ncp[0] - rib.basisU().degree() : ncp[0];
        for (size_t col = 0; col < cols; ++col) {
          const auto cp = rib.controlPoint(col, ncp[1] - 1);
          sum += Eigen::Vector3d(cp[0], cp[1], cp[2]);
          ++count;
        }
      }
    }
    central_control_point = count > 0 ? Eigen::Vector3d(sum / double(count)) : Eigen::Vector3d(Eigen::Vector3d::Zero());
  }

  // A requested cross-degree that differs from that of the input: the
  // ribbons are rescaled so that the cross derivatives they define stay
  // the same. (Without a request, only ribbons merged into a side of
  // another cross-degree are rescaled; see merge_smooth_corners.)
  if (cross_degree > 0) {
    for (size_t loop = 0; loop < ribbons.size(); ++loop) {
      for (size_t side = 0; side < ribbons[loop].size(); ++side) {
        size_t given = 0;
        if (loop < input_deg_h.size() && side < input_deg_h[loop].size()) {
          given = input_deg_h[loop][side];
        }
        const size_t from = given > 0 ? given : default_cross_degree(ribbons[loop][side].numControlPoints()[1]);
        ribbons[loop][side] = rescale_ribbon(ribbons[loop][side], from, cross_degree);
      }
    }
  }

  SurfGBS::target_length = params.target_length;
  SurfGBS::deform_value = params.deform_value;
  SurfGBS::deform_centers = params.deform_centers;
  SurfGBS::restrict_params = params.restrict_params;
  SurfGBS::merge_continuity = std::clamp(params.merge_continuity, 0, 2);
  SurfGBS::global_inner_loop_scale = params.global_inner_loop_scale;
  SurfGBS::use_h_widths = params.use_h_widths;
  SurfGBS::arclength_sampling = params.arclength_sampling;
  SurfGBS::domain_type = params.domain_type;
  SurfGBS::simple_domain = params.simple_domain;
  SurfGBS::simple_domain_min_bulge = params.simple_domain_min_bulge;
  SurfGBS::simple_domain_min_reverse_bulge = params.simple_domain_min_reverse_bulge;
  SurfGBS::simple_domain_min_ellipse = params.simple_domain_min_ellipse;
  SurfGBS::implicit_parameters = params.implicit_parameters;
  SurfGBS::implicit_distance = params.implicit_distance;
  SurfGBS::implicit_line_distance = params.implicit_line_distance;
  SurfGBS::implicit_reversed_distance = params.implicit_reversed_distance;
  SurfGBS::implicit_reversed_reach = params.implicit_reversed_reach;
  SurfGBS::implicit_reversed_continuation = params.implicit_reversed_continuation;
  SurfGBS::implicit_reversed_cap = params.implicit_reversed_cap;
  SurfGBS::implicit_reversed_overlap = params.implicit_reversed_overlap;
  SurfGBS::implicit_reversed_seam = params.implicit_reversed_seam;
  SurfGBS::implicit_reversed_band = params.implicit_reversed_band;
  SurfGBS::implicit_reversed_delta_power = params.implicit_reversed_delta_power;
  SurfGBS::implicit_pullback = params.implicit_pullback;
  SurfGBS::implicit_far_sides = params.implicit_far_sides;
  SurfGBS::implicit_hole_distance = params.implicit_hole_distance;
  SurfGBS::implicit_hole_weight = params.implicit_hole_weight;
  SurfGBS::implicit_hole_partner = params.implicit_hole_partner;
  SurfGBS::implicit_side_parameter = params.implicit_side_parameter;
  SurfGBS::implicit_calibration = params.implicit_calibration;
  SurfGBS::implicit_calibration_ends = params.implicit_calibration_ends;
  SurfGBS::implicit_foot_softness = params.implicit_foot_softness;
  SurfGBS::implicit_arc_length = params.implicit_arc_length;
  SurfGBS::implicit_blend_power = params.implicit_blend_power;
  SurfGBS::implicit_shepard_power = params.implicit_shepard_power;
  SurfGBS::implicit_reparameterization = params.implicit_reparameterization;
  SurfGBS::implicit_deviation_threshold = params.implicit_deviation_threshold;
  SurfGBS::implicit_cut_fade = params.implicit_cut_fade;
  SurfGBS::implicit_angle_weighted_corners = params.implicit_angle_weighted_corners;
  SurfGBS::implicit_line_blend_order = params.implicit_line_blend_order;
  SurfGBS::implicit_parabola_blend_order = params.implicit_parabola_blend_order;
  SurfGBS::implicit_cut_fade_order = params.implicit_cut_fade_order;
  SurfGBS::simple_domain_fit = params.simple_domain_fit;
  SurfGBS::simple_domain_fit_iterations = params.simple_domain_fit_iterations;
  SurfGBS::simple_domain_arc_samples = params.simple_domain_arc_samples;
  SurfGBS::uniform_hole_sampling = params.uniform_hole_sampling;
  SurfGBS::merge_inner_c1 = params.merge_inner_c1;
  SurfGBS::merge_angle_tolerance = params.merge_angle_tolerance;
  SurfGBS::mesh_min_angle = params.mesh_min_angle;
  SurfGBS::mesh_area_factor = params.mesh_area_factor;
  SurfGBS::hole_fit = params.hole_fit;
  SurfGBS::ribbon_init_placement = params.ribbon_init_placement;
  SurfGBS::init_placement_alpha_only = params.init_placement_alpha_only;
  SurfGBS::init_placement_pinned_ends = params.init_placement_pinned_ends;
  SurfGBS::constraint_form = params.constraint_form;
  SurfGBS::ng1_tolerance = params.ng1_tolerance;
  SurfGBS::ng1_max_refinements = params.ng1_max_refinements;
  SurfGBS::ng1_keep_end_derivatives = params.ng1_keep_end_derivatives;
  SurfGBS::legacy_periodic_cut = params.legacy_periodic_cut;
  SurfGBS::base_refined_mu = params.base_refined_mu;
  SurfGBS::base_least_squares = params.base_least_squares;
  SurfGBS::displacement = params.displacement;

  // Displacement GBS starts from a base with twice as many control columns
  // as the ribbon has layers; a ribbon with fewer is degree-elevated.
  if (displacement) {
    for (size_t loop = 0; loop < ribbons.size(); ++loop) {
      if (periodic_ribbon[loop]) { continue; }
      for (auto& rib : ribbons[loop]) {
        const size_t layers = rib.numControlPoints()[1];
        for (size_t guard = 0; guard < 16 && rib.numControlPoints()[0] < 2 * layers; ++guard) {
          rib = elevate_ribbon_degree(rib);
        }
      }
    }
  }

  num_segments.clear();
  num_segments.resize(ribbons.size());
  for (size_t loop = 0; loop < ribbons.size(); ++loop) {
    num_segments[loop].resize(ribbons[loop].size(), 1);
  }
  init_data();

  if (params.merge_smooth_corners) {
    merge_smooth_corners();
  }

  // The ribbons that meet at a corner, made to agree there if asked for
  // (CornerCompatibility.hpp); in any case what there is to agree on. Not
  // the loops without corners: a closed ribbon, the holes of merge_inner_c1.
  corner_compatibility.assign(ribbons.size(), CornerCompatibilityReport());
  {
    CornerCompatibilityOptions corners;
    corners.derivatives = params.compatible_corner_derivatives;
    corners.twists = params.compatible_corner_twists;
    for (size_t loop = 0; loop < ribbons.size(); ++loop) {
      const bool closed = (loop < periodic_ribbon.size() && periodic_ribbon[loop]) || (loop < periodic.size() && periodic[loop]);
      if (closed || ribbons[loop].size() < 2 || loop >= deg_h.size() || deg_h[loop].size() != ribbons[loop].size()) { continue; }
      corner_compatibility[loop] = makeCornersCompatible(ribbons[loop], deg_h[loop], corners);
    }
  }

  // The drawbacks refer to the sides after merging; init_data() has
  // reset them to none.
  if (!params.drawback.empty()) {
    set_drawback(params.drawback); // warns about what it does not apply
  }

  check_cross_degrees();
  return ok;
}

size_t SurfGBS::default_cross_degree(size_t rows)
{
  return std::max<size_t>(2 * rows, 2) - 1;
}

size_t SurfGBS::input_cross_degree(size_t loop, size_t side) const
{
  if (loop < input_deg_h.size() && side < input_deg_h[loop].size() && input_deg_h[loop][side] > 0) {
    return input_deg_h[loop][side];
  }
  return default_cross_degree(num_rows[loop][side]);
}

double SurfGBS::input_ribbon_scale(size_t loop, size_t side) const
{
  return double(deg_h[loop][side]) / double(input_cross_degree(loop, side));
}

// The layers of a ribbon are the first control rows P_0, P_1, ... of a
// Bezier curve of the cross-degree n in h, whose k-th derivative at h = 0
// is n (n - 1) ... (n - k + 1) * D^k P_0 (D^k: k-th forward difference).
// The same derivatives with the degree m need the rows Q with
//   D^k Q_0 = D^k P_0 * [n (n - 1) ... (n - k + 1)] / [m (m - 1) ... (m - k + 1)],
// which is degree elevation (or its inverse) restricted to these rows.
// For two layers: Q_1 = P_0 + (n / m) (P_1 - P_0).
SurfGBS::Ribbon SurfGBS::rescale_ribbon(const Ribbon& ribbon, size_t from_degree, size_t to_degree)
{
  const auto ncp = ribbon.numControlPoints();
  const size_t cols = ncp[0], rows = ncp[1];
  if (from_degree == to_degree || from_degree == 0 || to_degree == 0 || rows < 2) {
    return ribbon;
  }
  // Scale of the k-th difference. A row k > to_degree is not used by the
  // blends (B_k^m = 0), its difference is left as it is; a row
  // k > from_degree was not used before, and the derivative it stands
  // for is zero.
  std::vector<double> factor(rows, 1.0);
  for (size_t k = 1; k < rows && k <= to_degree; ++k) {
    if (k > from_degree) {
      factor[k] = 0.0;
      continue;
    }
    double f = 1.0;
    for (size_t i = 0; i < k; ++i) {
      f *= double(from_degree - i) / double(to_degree - i);
    }
    factor[k] = f;
  }
  Ribbon result = ribbon;
  std::vector<Point3D> a(rows);
  for (size_t col = 0; col < cols; ++col) {
    for (size_t row = 0; row < rows; ++row) {
      a[row] = ribbon.controlPoint(col, row);
    }
    // Forward differences: a[k] = D^k P_0.
    for (size_t j = 1; j < rows; ++j) {
      for (size_t i = rows - 1; i >= j; --i) {
        a[i] = a[i] - a[i - 1];
      }
    }
    for (size_t k = 1; k < rows; ++k) {
      a[k] = a[k] * factor[k];
    }
    // Back from the differences to the rows.
    for (size_t j = rows - 1; j >= 1; --j) {
      for (size_t i = j; i < rows; ++i) {
        a[i] = a[i] + a[i - 1];
      }
    }
    for (size_t row = 1; row < rows; ++row) {
      result.controlPoint(col, row) = a[row];
    }
  }
  return result;
}

bool SurfGBS::set_drawback(const std::vector<std::vector<double> >& values)
{
  bool matching = values.size() == num_loops && num_sides.size() == num_loops;
  for (size_t loop = 0; matching && loop < num_loops; ++loop) {
    matching = values[loop].size() == num_sides[loop];
  }
  if (!matching) {
    std::cerr << "Warning: the given drawbacks do not match the sides (expected";
    for (size_t loop = 0; loop < num_sides.size(); ++loop) {
      std::cerr << (loop ? ", " : " ") << num_sides[loop];
    }
    std::cerr << " value(s) per loop, after merging); ignoring them" << std::endl;
    return false;
  }
  bool valid = true;
  drawback = values;
  for (size_t loop = 0; loop < num_loops; ++loop) {
    for (size_t side = 0; side < num_sides[loop]; ++side) {
      const double value = values[loop][side];
      if (!(value >= 0.0 && value <= 1.0)) { // also catches NaN
        std::cerr << "Warning: loop " << loop << " side " << side << ": drawback " << value
                  << " is outside [0, 1]; using no drawback" << std::endl;
        drawback[loop][side] = 0.0;
        valid = false;
      }
    }
  }
  return valid;
}

bool SurfGBS::set_uniform_drawback(double value)
{
  const bool valid = value >= 0.0 && value <= 1.0; // false for NaN
  if (!valid) {
    std::cerr << "Warning: drawback " << value << " is outside [0, 1]; using no drawback" << std::endl;
  }
  drawback.assign(num_sides.size(), std::vector<double>());
  for (size_t loop = 0; loop < num_sides.size(); ++loop) {
    drawback[loop].assign(num_sides[loop], valid ? value : 0.0);
  }
  return valid;
}

double SurfGBS::side_drawback(size_t loop, size_t side) const
{
  if (loop >= drawback.size() || side >= drawback[loop].size()) {
    return 0.0;
  }
  const double value = drawback[loop][side];
  // The member is public: anything but a valid drawback means none.
  return (value > 0.0 && value <= 1.0) ? value : 0.0;
}

bool SurfGBS::has_drawback() const
{
  for (size_t loop = 0; loop < num_sides.size(); ++loop) {
    for (size_t side = 0; side < num_sides[loop]; ++side) {
      if (side_drawback(loop, side) > 0.0) { return true; }
    }
  }
  return false;
}

// Warns (once per load) about sides whose cross-degree is too low for
// their number of layers: layer k is blended by the Bernstein polynomial
// B_k^d(h), which must vanish at h = 1 (k < d) for the other sides to be
// interpolated, and to first order (k < d - 1) for their tangent planes.
void SurfGBS::check_cross_degrees() const
{
  for (size_t loop = 0; loop < num_loops; ++loop) {
    for (size_t side = 0; side < num_sides[loop]; ++side) {
      const size_t d = deg_h[loop][side];
      const size_t rows = num_rows[loop][side];
      if (rows > d) {
        std::cerr << "Warning: loop " << loop << " side " << side << ": cross-degree " << d
                  << " is too low for " << rows << " layers; layers from " << d
                  << " on do not vanish on the other sides"
                  << (rows > d + 1 ? " or are ignored" : "") << std::endl;
      }
      else if (rows > 1 && rows + 1 > d) {
        std::cerr << "Warning: loop " << loop << " side " << side << ": cross-degree " << d
                  << " with " << rows << " layers gives only positional continuity on the other sides"
                  << std::endl;
      }
    }
  }
}

double SurfGBS::blend_h(size_t loop, size_t side, double h) const
{
  h = std::min(std::max(h, 0.0), 1.0);
  const double db = side_drawback(loop, side);
  if (db > 0.0) {
    h = std::min(h / db, 1.0);
  }
  return h;
}

double SurfGBS::cross_derivative_scale(size_t loop, size_t side) const
{
  // The blended ribbon is sum_k B_k^d(h / drawback) * layer_k, with the
  // cross derivative (d / drawback) * (layer_1 - layer_0) at h = 0. The
  // stored boundary cross derivatives are those of the ribbon surface of
  // degree n in V, i.e. n * (layer_1 - layer_0).
  const double deg_v = double(std::max<size_t>(ribbons[loop][side].basisV().degree(), 1));
  double scale = double(deg_h[loop][side]) / deg_v;
  const double db = side_drawback(loop, side);
  if (db > 0.0) {
    scale /= db;
  }
  return scale;
}

bool SurfGBS::writeLoops(const std::vector<std::vector<std::vector<Eigen::Vector3d> > > &loops,
  const std::string filename, bool edges) {
  size_t index = 1;
  std::ofstream f(filename);
  if(!f.is_open()) {
    return false;
  }
  for (const auto& loop : loops) {
    for (const auto& curve : loop) {
      size_t start = index;
      for (const auto& p : curve) {
        f << "v " << p[0] << ' ' << p[1] << ' ' << p[2] << std::endl;
        index++;
      }
      if(curve.size() > 1 && edges) {
        f << 'l';
        for (size_t i = start; i < index; ++i)
          f << ' ' << i;
        f << std::endl;
      }
    }
  }
  return true;
}

void SurfGBS::load_ribbons_and_evaluate(const std::vector<std::vector<Ribbon> >& ribbon_surfs, Mesh& mesh, const InputParams& params, SurfaceType surface_type)
{
  load_ribbons(ribbon_surfs, params);
  compute_domain_boundary();
  // writeLoops(domain_boundary_curves, "/tmp/boundary.obj");
  compute_domain_mesh();
  compute_local_parameters();
  compute_blend_functions();
  evaluate_mesh(mesh, true, surface_type);
}


void SurfGBS::init_data()
{
  num_sides.clear();
  num_rows.clear();
  num_cols.clear();
  side_res.clear();
  side_segment_res.clear();
  deg_h.clear();
  h_widths.clear();
  drawback.clear();
  deform_splines.clear();
  side_deformed.clear();
  side_s_deformed.clear();
  s_coords_deformed.clear();
  periodic.clear();

  num_loops = ribbons.size();
  num_sides.resize(num_loops);
  num_rows.resize(num_loops);
  num_cols.resize(num_loops);
  side_res.resize(num_loops);
  side_segment_res.resize(num_loops);
  deg_h.resize(num_loops);
  h_widths.resize(num_loops);
  drawback.resize(num_loops);
  deform_splines.resize(num_loops);
  side_deformed.resize(num_loops);
  periodic.resize(num_loops, false);
  for (size_t loop = 0; loop < num_loops; ++loop) {
    const size_t ns = ribbons[loop].size();
    num_sides[loop] = ns;
    deg_h[loop].resize(ns, 3);
    h_widths[loop].resize(ns, std::array<double, 2>({1.0, 1.0}));
    drawback[loop].resize(ns, 0.0); // none; see load_ribbons / set_drawback
    num_rows[loop].resize(ns);
    num_cols[loop].resize(ns);
    side_res[loop].resize(ns);
    side_segment_res[loop].resize(ns);
    for (size_t side = 0; side < ns; ++side) {
      //Nmber of B-spline control points in U and V directions
      num_rows[loop][side] = ribbons[loop][side].basisV().knots().size() - ribbons[loop][side].basisV().degree() - 1;
      num_cols[loop][side] = ribbons[loop][side].basisU().knots().size() - ribbons[loop][side].basisU().degree() - 1;
      // Cross-degree of the blends: as requested, else as given with the
      // input, else 2 * layers - 1.
      size_t input_degree = 0;
      if (loop < input_deg_h.size() && side < input_deg_h[loop].size()) {
        input_degree = input_deg_h[loop][side];
      }
      if (cross_degree > 0) {
        deg_h[loop][side] = cross_degree;
      }
      else if (input_degree > 0) {
        deg_h[loop][side] = input_degree;
      }
      else {
        deg_h[loop][side] = default_cross_degree(num_rows[loop][side]);
      }
      side_res[loop][side] = 100; // default resolution
      side_segment_res[loop][side].resize(num_segments[loop][side], 100); // default resolution per segment
    }
    if(merge_inner_c1 && loop > 0) {
      // (Blended with a C1 basis on the second and the third column of every ribbon: a ribbon
      // must have them.)
      bool enough = true;
      for (const auto& rib : ribbons[loop]) {
        enough = enough && rib.numControlPoints()[0] >= 3;
      }
      if (enough) {
        periodic[loop] = true;
      }
      else {
        std::cerr << "Warning: merge_inner_c1 needs ribbons of three columns or more; loop " << loop
                  << " keeps its corners" << std::endl;
      }
    }
    if(loop < periodic_ribbon.size() && periodic_ribbon[loop]) {
      periodic[loop] = true; // a closed ribbon is periodic by construction
    }
  }

  // Set number of samples based on target edge length
  for (size_t loop = 0; loop < num_loops; ++loop) {
    for (size_t side = 0; side < num_sides[loop]; ++side) {
      auto rib = ribbons[loop][side];
      if(num_segments[loop][side] == 1) {
        auto curve_length = getLength(rib);

        // (Bounded before it becomes a count; load_ribbons has refused a boundary with too many samples.)
        auto num_samples = std::min(std::max(1.0, curve_length / target_length), 1e9);
        side_res[loop][side] = std::max(static_cast<size_t>(num_samples), size_t(5));
        if (loop < periodic_ribbon.size() && periodic_ribbon[loop]) {
          // A closed ribbon is the whole loop: keep at least four samples
          // per knot span, however coarse the target length (the +1 is
          // the closing sample, which repeats the first).
          // (Spans, not columns: a knot repeated in a ribbon of raised
          // degree adds columns but no span.)
          size_t spans = 0;
          {
            const auto& knots = rib.basisU().knots();
            const size_t p = rib.basisU().degree();
            for (size_t k = p; k < p + periodicRibbonColumns(rib); ++k) {
              spans += knots[k + 1] > knots[k] ? 1 : 0;
            }
          }
          side_res[loop][side] = std::max(side_res[loop][side], 4 * spans + 1);
        }
        //side_res[loop][side] = 200; //forcing 200 for now
        side_segment_res[loop][side][0] = side_res[loop][side];
      }
      else {
        side_res[loop][side] = 0;
        for(size_t seg = 0; seg < num_segments[loop][side]; ++seg) {
          double u_start = double(seg) / (num_segments[loop][side]);
          double u_end = double(seg + 1) / (num_segments[loop][side]);
          auto curve_length = getLength(rib, u_start, u_end);

          // (Bounded before it becomes a count; load_ribbons has refused a boundary with too many samples.)
          auto num_samples = std::min(std::max(1.0, curve_length / target_length), 1e9);
          const size_t seg_res = std::max(static_cast<size_t>(num_samples), size_t(5));
          side_res[loop][side] += seg_res;
          side_segment_res[loop][side][seg]= seg_res;
          if(seg > 0) {
            side_res[loop][side] -= 1; //remove duplicate point at segment boundary
          }
        }
      }
    }
  }

  // uniform_hole_sampling: every side of an inner loop gets the same number
  // of sample intervals, and every ribbon merged into a side an equal share
  // of them, so that -- the samples being at uniform parameters, see
  // compute_domain_boundary -- sample k of the K of the loop is at the loop
  // parameter k / K. The number is the largest that any side asks for,
  // rounded up to a multiple of the numbers of ribbons merged into the sides.
  if (uniform_hole_sampling) {
    for (size_t loop = 1; loop < num_loops; ++loop) {
      size_t intervals = 1, common = 1;
      for (size_t side = 0; side < num_sides[loop]; ++side) {
        const size_t segments = std::max<size_t>(num_segments[loop][side], 1);
        size_t most = 1;
        for (size_t seg = 0; seg < side_segment_res[loop][side].size(); ++seg) {
          most = std::max(most, side_segment_res[loop][side][seg] - 1);
        }
        intervals = std::max(intervals, segments * most);
        common = std::lcm(common, segments);
      }
      intervals = ((intervals + common - 1) / common) * common;
      for (size_t side = 0; side < num_sides[loop]; ++side) {
        const size_t segments = std::max<size_t>(num_segments[loop][side], 1);
        for (size_t seg = 0; seg < side_segment_res[loop][side].size(); ++seg) {
          side_segment_res[loop][side][seg] = intervals / segments + 1;
        }
        side_res[loop][side] = intervals + 1;
      }
    }
  }

  // Initialize deformation splines (bi-quadratic B-splines with 3x3 control points)
  for (size_t loop = 0; loop < num_loops; ++loop) {
    for (size_t side = 0; side < num_sides[loop]; ++side) {
      const size_t deg_u = 2;
      const size_t deg_v = 2;
      const Geometry::DoubleVector knots {0.0, 0.0, 0.0, 1.0, 1.0, 1.0};

      // The identity: control point (a, b) of the lattice, a along s and
      // b along h, is (h, s) = (b / 2, a / 2). Component 0 is the deformed
      // h and component 1 the deformed s; the centre (1, 1) is set by
      // compute_deformed_parameters.
      Geometry::VectorVector cps;
      for (size_t a = 0; a < 3; ++a) {
        for (size_t b = 0; b < 3; ++b) {
          cps.push_back({ 0.5 * double(b), 0.5 * double(a), 0.0 });
        }
      }
      
      deform_splines[loop].push_back(Geometry::BSSurface(deg_u, deg_v, knots, knots, cps));
      side_deformed[loop].push_back(false);
    }
  }


}

bool SurfGBS::compute_domain_boundary()
{
  developed_boundary_curves.clear();
  developed_boundary_curves_normalized.clear();
  domain_boundary_curves.clear();
  developed_boundary_curves.resize(num_loops);
  developed_boundary_curves_normalized.resize(num_loops);
  domain_boundary_curves.resize(num_loops);
  domain_boundary_params.clear();
  domain_boundary_params.resize(num_loops);

  boundary_points.clear();
  boundary_normals.clear();
  boundary_tangents.clear();
  boundary_tangents_unnormalized.clear();
  boundary_crossderivatives.clear();

  boundary_points.resize(num_loops);
  boundary_normals.resize(num_loops);
  boundary_tangents.resize(num_loops);
  boundary_tangents_unnormalized.resize(num_loops);
  boundary_crossderivatives.resize(num_loops);

  //const size_t arclength_res = 200;

  //std::cout << "Arclength sampling: " << (arclength_sampling ? "enabled" : "disabled") << std::endl;

  for (size_t loop = 0; loop < num_loops; ++loop) {
    boundary_points[loop].resize(num_sides[loop]);
    boundary_normals[loop].resize(num_sides[loop]);
    boundary_tangents[loop].resize(num_sides[loop]);
    boundary_tangents_unnormalized[loop].resize(num_sides[loop]);
    boundary_crossderivatives[loop].resize(num_sides[loop]);
    domain_boundary_params[loop].resize(num_sides[loop]);
    for (size_t side = 0; side < num_sides[loop]; ++side) {
      const auto& rib = ribbons[loop][side];
      auto rib_rev = rib; rib_rev.reverseU();
      Geometry::PointVector cpts_fwd, cpts_rev;
      const auto nu = rib.numControlPoints()[0];
      for (size_t i = 0; i < nu; ++i) {
        cpts_fwd.push_back(rib.controlPoint(i, 0));
        cpts_rev.push_back(rib_rev.controlPoint(i, 0));
      }
      Geometry::BSCurve curve_fwd(rib.basisU().degree(), rib.basisU().knots(), cpts_fwd);
      Geometry::BSCurve curve_rev(rib_rev.basisU().degree(), rib_rev.basisU().knots(), cpts_rev);

      // Determine fixed orientation by lexicographic order of endpoints
      const auto p_start = rib.eval(0.0, 0.0);
      const auto p_end = rib.eval(1.0, 0.0);
      // A closed ribbon starts and ends at the same point, so the order
      // below would be decided by rounding; it is also never reversed,
      // because reversing unclamped knots does not preserve its domain.
      const bool closed_ribbon = loop < periodic_ribbon.size() && periodic_ribbon[loop];
      const bool reversed = !closed_ribbon &&
        (std::tie(p_start[0], p_start[1], p_start[2]) < std::tie(p_end[0], p_end[1], p_end[2])); 
      //(rib.eval(0.0, 0.0).normSqr() > rib.eval(1.0, 0.0).normSqr());

      const size_t res = side_res[loop][side];
      // Evenly by arc length, or at uniform parameters: the perimeter as
      // arclength_sampling says, the holes too unless uniform_hole_sampling
      // asks for uniform parameters there.
      const bool by_arc_length = arclength_sampling && !(uniform_hole_sampling && loop > 0);
      boundary_points[loop][side].reserve(res);
      boundary_normals[loop][side].reserve(res);
      boundary_tangents[loop][side].reserve(res);
      boundary_tangents_unnormalized[loop][side].reserve(res);
      boundary_crossderivatives[loop][side].reserve(res);
      domain_boundary_params[loop][side].reserve(res);

      const auto ns = num_segments[loop][side];
      if (ns > 1) {
        for (size_t i = 0; i < ns; ++i) {
          const double u_start = double(i) / double(ns);
          const double u_end = double(i + 1) / double(ns);
          const double u_start_rev = double(ns - 1 - i) / double(ns);
          const double u_end_rev = double(ns - 2 - i) / double(ns);
          const size_t seg_res = side_segment_res[loop][side][i];
          const double seg_len = curve_fwd.arcLength(u_start, u_end);
          const auto p_seg_start = rib.eval(u_start, 0.0);
          const auto p_seg_end = rib.eval(u_end, 0.0);
          // (Not a closed ribbon, as below: the reversed curve of unclamped
          // knots is the same curve only if they happen to be symmetric --
          // those of a C0-merged loop are, those of a C1-merged one not.)
          const bool seg_reversed = !closed_ribbon &&
            (std::tie(p_seg_start[0], p_seg_start[1], p_seg_start[2]) < std::tie(p_seg_end[0], p_seg_end[1], p_seg_end[2]));
          //bool seg_reversed = (rib.eval(u_start, 0.0).normSqr() > rib.eval(u_end, 0.0).normSqr());
          for(size_t j = 0; j < seg_res; ++j) {
            if(i > 0 && j == 0) {
              continue; //skip duplicate point at segment boundary
            }
            double uj = (double(j) / double(seg_res - 1));
            if(by_arc_length && j > 0 && j < seg_res - 1) { // Find point with arclength u * len by bisection
              double target_len = uj * seg_len;
              double low_u = 0.0;
              double high_u = 1.0;
              double mid_u = 0.5;
              const size_t max_iters = 20;
              for(size_t iter = 0; iter < max_iters; ++iter) {
                mid_u = (low_u + high_u) * 0.5;
                double mid_uj = (1.0 - mid_u) * u_start + mid_u * u_end;
                double mid_len = seg_reversed ? (seg_len - curve_rev.arcLength(1.0 - u_end, 1.0 - mid_uj)) :
                  curve_fwd.arcLength(u_start, mid_uj);
                if(mid_len < target_len) {
                  low_u = mid_u;
                }
                else {
                  high_u = mid_u;
                }
              }
              uj = (low_u + high_u) * 0.5;
            }
            double u = (1.0 - uj) * u_start + uj * u_end;            
            Geometry::VectorMatrix duv;
            auto pt = rib.eval(u, 0.0, 1, duv);

            boundary_points[loop][side].push_back({ pt[0], pt[1], pt[2] });
            auto du = duv[1][0];
            auto dv = duv[0][1];
            auto nn = (du ^ dv).normalized();
            auto tt = du.normalized();
            boundary_tangents[loop][side].push_back({ tt[0], tt[1], tt[2] });
            boundary_tangents_unnormalized[loop][side].push_back({ du[0], du[1], du[2] });
            boundary_normals[loop][side].push_back({ nn[0], nn[1], nn[2] });
            boundary_crossderivatives[loop][side].push_back({ dv[0], dv[1], dv[2] });
            domain_boundary_params[loop][side].push_back(u);
          }
        }
      }
      else {
        const double len = curve_fwd.arcLength(0.0, 1.0);
        // std::vector<double> params_forward;
        // std::vector<double> params_reverse;
        // std::vector<Vec3> points_forward;
        // std::vector<Vec3> points_reverse;
        //std::cout << "Ribbon Loop " << loop << " Side " << side << " Length difference:" << std::abs(len - len_rev) << std::endl;
        for (size_t i = 0; i < res; ++i) {
          double u = double(i) / double(res - 1);

          if(by_arc_length && i > 0 && i < res - 1) { // Find point with arclength u * len by bisection
            double target_len = u * len;
            double low_u = 0.0;
            double high_u = 1.0;
            double mid_u = 0.5;
            const size_t max_iters = 20;
            for(size_t iter = 0; iter < max_iters; ++iter) {
              mid_u = (low_u + high_u) * 0.5;
              double mid_len = reversed ? (len - curve_rev.arcLength(0.0, 1.0 - mid_u)) :
                curve_fwd.arcLength(0.0, mid_u);
              if(mid_len < target_len) {
                low_u = mid_u;
              }
              else {
                high_u = mid_u;
              }
            }
            u = (low_u + high_u) * 0.5;
          }
          // params_forward.push_back(u);
          // auto pt_fw = rib.eval(u, 0.0);
          // points_forward.push_back({ pt_fw[0], pt_fw[1], pt_fw[2] });

          // u = double(i) / double(res - 1);
          // if(arclength_sampling && i > 0 && i < res - 1) { // Find point with arclength u * len by bisection
          //   double target_len = u * len_rev;
          //   double low_u = 0.0;
          //   double high_u = 1.0;
          //   double mid_u = 0.5;
          //   const size_t max_iters = 20;
          //   for(size_t iter = 0; iter < max_iters; ++iter) {
          //     mid_u = (low_u + high_u) * 0.5;
          //     double mid_len = true ? (len - getLength(rib, 0.0, 1.0 - mid_u, arclength_res)) :
          //       getLength(rib_rev, 0.0, mid_u, arclength_res);
          //     if(mid_len < target_len) {
          //       low_u = mid_u;
          //     }
          //     else {
          //       high_u = mid_u;
          //     }
          //   }
          //   u = (low_u + high_u) * 0.5;
          // }
          // params_reverse.push_back(1.0 - u);
          // auto pt_rev = rib.eval(1.0 - u, 0.0);
          // points_reverse.push_back({ pt_rev[0], pt_rev[1], pt_rev[2] });

          Geometry::VectorMatrix duv;
          auto pt = rib.eval(u, 0.0, 1, duv);

          boundary_points[loop][side].push_back({ pt[0], pt[1], pt[2] });
          auto du = duv[1][0];
          auto dv = duv[0][1];
          auto nn = (du ^ dv).normalized();
          auto tt = du.normalized();
          boundary_tangents[loop][side].push_back({ tt[0], tt[1], tt[2] });
          boundary_tangents_unnormalized[loop][side].push_back({ du[0], du[1], du[2] });
          boundary_normals[loop][side].push_back({ nn[0], nn[1], nn[2] });
          boundary_crossderivatives[loop][side].push_back({ dv[0], dv[1], dv[2] });
          domain_boundary_params[loop][side].push_back(u);
        }
        // //reverse params_reverse for comparison
        // std::reverse(params_reverse.begin(), params_reverse.end());
        // std::reverse(points_reverse.begin(), points_reverse.end());
        // for(size_t i = 0; i < params_forward.size(); ++i) {
        //   std::cout << "Parameterization mismatch at Loop " << loop << " Side " << side << " Index " << i 
        //     << ": " << std::abs(params_forward[i] - params_reverse[i]) << std::endl;
        //   std::cout << "Position mismatch at Loop " << loop << " Side " << side << " Index " << i 
        //     << ": " << (points_forward[i] - points_reverse[i]).norm() << std::endl;
        // }
      }
    }

    if (debug_outputs) {
      writeLoops(boundary_points, "boundary_3D.obj");
    }

    // Flip vector ?
    auto va = GeomUtil::vectorArea(boundary_points[loop]);
    Eigen::Vector3d avg_n(0.0, 0.0, 0.0);
    size_t num_pts = 0;
    for (size_t side = 0; side < boundary_normals[loop].size(); ++side) {
      for (size_t ii = 0; ii < boundary_normals[loop][side].size(); ++ii) {
        avg_n += boundary_normals[loop][side][ii];
        num_pts++;
      }
    }
    avg_n /= num_pts;
    bool flip = loop > 0 && (va.dot(avg_n)) < 0;
    if(flip) {
      if (debug_outputs) std::cout << "Flipping loop " << loop << " with vector area " << va.transpose() << " and average normal " << avg_n.transpose() << std::endl;
    }

    developed_boundary_curves[loop] =
      LoopFlattener::developLoop(boundary_points[loop], boundary_normals[loop], flip);

    developed_boundary_curves_normalized[loop] =
      LoopFlattener::normalizeLoopAngles(boundary_points[loop], boundary_normals[loop], flip);

    domain_boundary_curves[loop] =
      LoopFlattener::closeLoop(developed_boundary_curves_normalized[loop]);

    if(loop > 0) {
      projectCurves2LSPlane(boundary_points[loop], domain_boundary_curves[loop]);
    }

    auto cog = GeomUtil::centroid(domain_boundary_curves[loop]);
    GeomUtil::shiftByVector(domain_boundary_curves[loop], -cog);
    // GeomUtil::shiftByVector(developed_boundary_curves_normalized[loop], -cog);
    // GeomUtil::shiftByVector(developed_boundary_curves[loop], -cog);

    auto aligned = domain_boundary_curves[loop];
    GeomUtil::alignCurveLoopPCA(domain_boundary_curves[loop], aligned, false);
    domain_boundary_curves[loop] = aligned;



  }

  if (debug_outputs) {
    writeLoops(domain_boundary_curves, "boundary_uv_0.obj");
  }

  if (num_loops > 1) { // Handling inner loops
    //Computing perimeter surface
    std::vector<std::vector<Ribbon> > perimeter_ribbons(1, ribbons.front());
    // The helper surface keeps the cross-degrees of the input and has no
    // drawback, whatever is requested for the surface itself: the inner
    // loops are positioned independently of the blend parameters. Its
    // ribbons are therefore scaled back to the cross-degrees of the input.
    for (size_t side = 0; side < perimeter_ribbons[0].size(); ++side) {
      perimeter_ribbons[0][side] =
        rescale_ribbon(perimeter_ribbons[0][side], deg_h[0][side], input_cross_degree(0, side));
    }
    scale_perimeter_ribbons(perimeter_ribbons);
    SurfGBS perimeter_gbs;
    std::vector<std::vector<size_t> > perimeter_deg_h;
    if (!input_deg_h.empty()) {
      perimeter_deg_h.push_back(input_deg_h.front());
    }
    // (This patch only carries the holes into the domain. It has the
    // automatic h-widths whatever the widths of the patch itself are --
    // those of restrict_params, or any set in h_widths afterwards -- so
    // that the same widths, however they came about, give the same domain.)
    // (Its sides are those of this patch, as they are: merged already where they were to be.
    // Merging them again here, by this patch's own rule or another, could leave it with fewer
    // sides than the tables it is given just below are for.)
    perimeter_gbs.load_ribbons(perimeter_ribbons, {target_length, false, 0.0, false, false, 1.0, true, arclength_sampling, false, false, 0, {}}, perimeter_deg_h);
    perimeter_gbs.num_segments[0] = num_segments[0];
    perimeter_gbs.side_segment_res[0] = side_segment_res[0];
    perimeter_gbs.compute_domain_boundary();
    perimeter_gbs.compute_domain_mesh();
    perimeter_gbs.compute_local_parameters();
    perimeter_gbs.compute_blend_functions();
    perimeter_gbs.evaluate_mesh(perimeter_gbs.meshSurface, true);

    if (debug_outputs) {
      writeOBJ(perimeter_gbs.meshSurface, "perimeter.obj");
    }

    //Projecting inner loops
    for (size_t loop = 1; loop < num_loops; ++loop) {
      auto curv_proj = domain_boundary_curves[loop];
      const auto& curv = boundary_points[loop];
      perimeter_gbs.projectCurves2Domain(curv, curv_proj);
      if (debug_outputs) {
        writeLoops({ curv_proj }, std::string("boundary_proj_") + std::to_string(loop) + ".obj");
      }
      auto cog = GeomUtil::centroid(curv_proj);
      GeomUtil::shiftByVector(curv_proj, -cog);
      GeomUtil::alignPointSets(domain_boundary_curves[loop], curv_proj);
      // Scaling down loop based on distance of centroid from perimeter
      // auto cog_perimeter = GeomUtil::centroid(domain_boundary_curves[0]);
      // auto cog_loop = GeomUtil::centroid(domain_boundary_curves[loop]);
      // double dist_cog = (cog_perimeter - cog_loop).norm();
      // // double scale = 1.0 - calc_inner_loop_scale(domain_boundary_curves[loop], 
      // //   boundary_normals[loop], boundary_tangents[loop]);
      // //scale = 1.0; //std::max(scale, 0.3);
      // double scale = calc_inner_loop_scale(loop);
      // std::cout << "Loop " << loop << " scale factor: " << scale << std::endl;
      // //scale = 1.0; //disable for now
      // // Scaling loop
      // for (auto& sub : domain_boundary_curves[loop]) {
      //   for (auto& p : sub) {
      //     p *= scale;
      //   }
      // }
      GeomUtil::shiftByVector(domain_boundary_curves[loop], cog);
    }
    if(global_inner_loop_scale <= 0.0) {
      position_inner_loops();
    }
    else if(global_inner_loop_scale < 1.0) {
      // Scaling down inner loops
      for(size_t loop = 1; loop < num_loops; ++loop) {
        const double scale = global_inner_loop_scale;
        if (debug_outputs) std::cout << "Scaling down loop " << loop << " by factor " << scale << std::endl;
        const auto cog = GeomUtil::centroid(domain_boundary_curves[loop]);
        for (auto& sub : domain_boundary_curves[loop]) {
          for (auto& p : sub) {
            p = cog + scale * (p - cog);
          }
        }
      }
    }
    else {
      //resolve_self_intersections();
    }

  }




  // A polygon takes the place of the developed perimeter here, before
  // anything is fitted to the domain or measured on it.
  domain_polygon.clear();
  domain_type_applied = CURVED;
  domain_type_problem.clear();
  if (domain_type != CURVED && !make_polygonal_domain()) {
    std::cerr << "Warning: the domain is not a polygon: " << domain_type_problem << std::endl;
  }

  // The simplified domain takes the place of the developed one here: the
  // holes are where they belong, and all that follows (the h-widths, the
  // mesh, the parameters, the templates) reads domain_boundary_curves.
  simple_domain_shape = SimpleDomain();
  simple_domain_applied = false;
  simple_domain_problem.clear();
  if ((simple_domain || implicit_parameters) && !simplify_domain()) {
    std::cerr << "Warning: the domain was not simplified: " << simple_domain_problem << std::endl;
  }

  if (debug_outputs) {
    writeLoops(domain_boundary_curves, "boundary_uv_1.obj");
    writeLoops(developed_boundary_curves, "boundary_developed.obj");
    writeLoops(developed_boundary_curves_normalized, "boundary_normalized.obj");
    writeLoops(boundary_points, "boundary_xyz.obj");
  }

  compute_auto_h_widths(30.0, 2.0);

  update_loop_inward();

  return true;
}

namespace {

// On which side of loop `loop` of `curves` the domain lies: see
// SurfGBS::loop_inward. The area the loop encloses, by the shoelace formula
// over all its samples (the joint of two sides counts twice, which adds
// nothing), is positive for a counter-clockwise loop.
double inwardSignOf(const std::vector<std::vector<std::vector<Eigen::Vector3d> > >& curves, size_t loop)
{
  if (loop >= curves.size()) {
    return 1.0;
  }
  std::vector<Eigen::Vector2d> polygon;
  for (const auto& curve : curves[loop]) {
    for (const auto& p : curve) { polygon.emplace_back(p[0], p[1]); }
  }
  double area = 0.0;
  for (size_t i = 0; i < polygon.size(); ++i) {
    const Eigen::Vector2d& a = polygon[i];
    const Eigen::Vector2d& b = polygon[(i + 1) % polygon.size()];
    area += 0.5 * (a.x() * b.y() - a.y() * b.x());
  }
  return (area > 0.0 ? 1.0 : -1.0) * (loop == 0 ? 1.0 : -1.0);
}

} // namespace

bool SurfGBS::make_polygonal_domain(std::string* why)
{
  const auto fail = [&](const std::string& text) {
    domain_type_problem = text;
    if (why) { *why = text; }
    return false;
  };
  domain_type_problem.clear();
  if (domain_type != POLYGONAL && domain_type != REGULAR) {
    return fail("no polygon is asked for");
  }
  if (num_loops != 1) {
    return fail("polygonal domains are for patches without holes");
  }
  if (domain_boundary_curves.size() != 1 || boundary_points.size() != 1 || boundary_tangents.size() != 1 ||
      boundary_normals.size() != 1) {
    return fail("the boundary has not been sampled");
  }
  const size_t n = domain_boundary_curves[0].size();
  if (n < 3) {
    return fail("a polygon needs a perimeter of three sides or more");
  }
  if (boundary_points[0].size() != n || boundary_tangents[0].size() != n || boundary_normals[0].size() != n) {
    return fail("the boundary has not been sampled");
  }

  // Where the samples of every side lie along it in 3D, as fractions of its length.
  std::vector<double> lengths(n, 0.0);
  std::vector<std::vector<double> > fractions(n);
  for (size_t side = 0; side < n; ++side) {
    const auto& points = boundary_points[0][side];
    if (points.size() < 2 || points.size() != domain_boundary_curves[0][side].size() ||
        boundary_tangents[0][side].size() != points.size() || boundary_normals[0][side].size() != points.size()) {
      return fail("the boundary has not been sampled");
    }
    fractions[side].assign(points.size(), 0.0);
    for (size_t i = 1; i < points.size(); ++i) {
      lengths[side] += (points[i] - points[i - 1]).norm();
      fractions[side][i] = lengths[side];
    }
    if (!(lengths[side] > 0.0) || !std::isfinite(lengths[side])) {
      return fail("side " + std::to_string(side) + " has no length");
    }
    for (double& f : fractions[side]) { f /= lengths[side]; }
    fractions[side].back() = 1.0;
  }

  // The developed perimeter runs counter-clockwise if the normals of the
  // ribbons are the ones its interior angles are measured about; if it
  // runs clockwise they are the opposite ones, and so are the angles.
  const bool clockwise = inwardSignOf(domain_boundary_curves, 0) < 0.0;

  std::vector<PolygonalDomain::Vec2> polygon;
  if (domain_type == REGULAR) {
    polygon = PolygonalDomain::regular(n, std::accumulate(lengths.begin(), lengths.end(), 0.0));
  }
  else {
    // The interior angle at the end of every side, as the developed
    // domain has it (LoopFlattener::normalizeLoopAngles), but between the
    // tangents of the boundary curves themselves: from the direction in
    // which the next side leaves the corner to the one back along this
    // side, about the normal there.
    std::vector<double> angles(n, 0.0);
    for (size_t side = 0; side < n; ++side) {
      const size_t next = (side + 1) % n;
      const Eigen::Vector3d normal = boundary_normals[0][side].back();
      const Eigen::Vector3d leaving =
        GeomUtil::projectToPlane(boundary_tangents[0][next].front(), normal);
      const Eigen::Vector3d back =
        GeomUtil::projectToPlane(-boundary_tangents[0][side].back(), normal);
      if (!(normal.norm() > 0.0) || !(leaving.norm() > 0.0) || !(back.norm() > 0.0) ||
          !std::isfinite(normal.norm()) || !std::isfinite(leaving.norm()) || !std::isfinite(back.norm())) {
        return fail("the corner after side " + std::to_string(side) + " has no angle");
      }
      const double angle = GeomUtil::getAngle(leaving.normalized(), back.normalized(), normal, false, false);
      angles[side] = clockwise ? 2.0 * M_PI - angle : angle;
    }
    polygon = PolygonalDomain::angular(lengths, angles);
  }
  std::string problem;
  if (polygon.size() != n) {
    return fail("the sides and corner angles of the boundary give no polygon");
  }
  if (!PolygonalDomain::simple(polygon, &problem)) {
    return fail(problem);
  }
  // (Built counter-clockwise: mirrored to run the way the developed perimeter does.)
  if (clockwise) {
    for (auto& corner : polygon) { corner.y() = -corner.y(); }
  }

  // Laid on the corners of the developed perimeter as nearly as a rigid
  // motion can (least squares: the means of the corners on each other, and
  // the rotation about them), so that the polygon is where the curved
  // domain would be.
  Eigen::Vector2d mean_p(0.0, 0.0), mean_q(0.0, 0.0);
  for (size_t side = 0; side < n; ++side) {
    mean_p += polygon[side];
    mean_q += domain_boundary_curves[0][side].front().head<2>();
  }
  mean_p /= double(n);
  mean_q /= double(n);
  double sine = 0.0, cosine = 0.0;
  for (size_t side = 0; side < n; ++side) {
    const Eigen::Vector2d p = polygon[side] - mean_p;
    const Eigen::Vector2d q = domain_boundary_curves[0][side].front().head<2>() - mean_q;
    sine += p.x() * q.y() - p.y() * q.x();
    cosine += p.dot(q);
  }
  const double turn = (sine == 0.0 && cosine == 0.0) ? 0.0 : std::atan2(sine, cosine);
  const double c = std::cos(turn), s = std::sin(turn);
  for (auto& corner : polygon) {
    const Eigen::Vector2d d = corner - mean_p;
    corner = mean_q + Eigen::Vector2d(c * d.x() - s * d.y(), s * d.x() + c * d.y());
  }

  // The samples along the straight sides.
  std::vector<std::vector<Eigen::Vector3d> > curves(n);
  for (size_t side = 0; side < n; ++side) {
    const PolygonalDomain::Vec2& a = polygon[side];
    const PolygonalDomain::Vec2& b = polygon[(side + 1) % n];
    curves[side].resize(fractions[side].size());
    for (size_t i = 0; i < fractions[side].size(); ++i) {
      const double f = fractions[side][i];
      // (The two ends exactly, so that neighbours share their corner.)
      const PolygonalDomain::Vec2 p = i == 0 ? a : i + 1 == fractions[side].size() ? b : PolygonalDomain::Vec2((1.0 - f) * a + f * b);
      curves[side][i] = Eigen::Vector3d(p.x(), p.y(), 0.0);
    }
  }
  domain_polygon.clear();
  for (size_t side = 0; side < n; ++side) {
    domain_polygon.push_back(curves[side].front());
  }

  domain_boundary_curves[0] = std::move(curves);
  domain_type_applied = domain_type;
  update_loop_inward();
  return true;
}

bool SurfGBS::simplify_domain(std::string* why)
{
  SimpleDomain::Options options;
  options.min_bulge = simple_domain_min_bulge;
  options.min_reverse_bulge = simple_domain_min_reverse_bulge;
  options.min_ellipse = simple_domain_min_ellipse;
  options.repair_zone_nodes = implicit_reversed_distance == SimpleDomain::ReversedDistance::Capped &&
                              implicit_reversed_overlap == SimpleDomain::ReversedOverlap::Quarters;
  options.fit = simple_domain_fit;
  options.fit_iterations = simple_domain_fit_iterations;
  options.arc_length_samples = simple_domain_arc_samples;
  simple_domain_problem.clear();
  simple_domain_applied =
    simple_domain_given
      ? simplifyDomain(domain_boundary_curves, *simple_domain_given, simple_domain_shape, options, &simple_domain_problem)
      : simplifyDomain(domain_boundary_curves, simple_domain_shape, options, &simple_domain_problem);
  if (why) { *why = simple_domain_problem; }
  if (simple_domain_applied) { update_loop_inward(); }
  return simple_domain_applied;
}

void SurfGBS::update_loop_inward()
{
  loop_inward.assign(domain_boundary_curves.size(), 1.0);
  for (size_t loop = 0; loop < loop_inward.size(); ++loop) {
    loop_inward[loop] = inwardSignOf(domain_boundary_curves, loop);
  }
}

double SurfGBS::inward_sign(size_t loop) const
{
  if (loop_inward.size() == domain_boundary_curves.size() && loop < loop_inward.size()) {
    return loop_inward[loop];
  }
  return inwardSignOf(domain_boundary_curves, loop);
}

bool SurfGBS::compute_domain_mesh()
{
  // The curves that are meshed are the domain from here on (a caller may
  // have put its own in place of the developed ones).
  update_loop_inward();

  auto triangle_wrapper = TriangleWrapper();
  meshDomain = triangle_wrapper.triangulate_loop(domain_boundary_curves, target_length, mesh_min_angle, mesh_area_factor);

  domain_boundary_vertices.clear();
  domain_boundary_vertices.resize(num_loops);
  size_t idx_vtx = 0;
  for (size_t loop_idx = 0; loop_idx < domain_boundary_curves.size(); ++loop_idx) {
    domain_boundary_vertices[loop_idx].resize(num_sides[loop_idx]);
    auto const& loop = domain_boundary_curves[loop_idx];
    size_t first_idx = idx_vtx;
    for (size_t si = 0; si < loop.size(); ++si) {
      auto sub = loop[si];
      for (size_t i = 0; i < sub.size(); ++i) {
        auto vtx = meshDomain.vertex_handle((si == loop.size() - 1 && i == sub.size() - 1) ? first_idx : idx_vtx);
        domain_boundary_vertices[loop_idx][si].push_back(vtx);
        if (i < sub.size() - 1) {
          ++idx_vtx;
        }
      }
    }
  }

  return true;
}

SimpleDomain::ParameterOptions SurfGBS::implicit_parameter_options() const
{
  SimpleDomain::ParameterOptions options;
  options.distance = implicit_distance;
  options.line_distance = implicit_line_distance;
  options.reversed_distance = implicit_reversed_distance;
  options.reversed_reach = implicit_reversed_reach;
  options.reversed_continuation = implicit_reversed_continuation;
  options.reversed_cap = implicit_reversed_cap;
  options.reversed_overlap = implicit_reversed_overlap;
  options.reversed_seam = implicit_reversed_seam;
  options.reversed_band = implicit_reversed_band;
  options.reversed_delta_power = implicit_reversed_delta_power;
  options.pullback = implicit_pullback;
  options.far_sides = implicit_far_sides;
  options.hole_distance = implicit_hole_distance;
  options.hole_weight = implicit_hole_weight;
  options.hole_partner = implicit_hole_partner;
  options.side_parameter = implicit_side_parameter;
  options.calibration = implicit_calibration;
  options.calibration_ends = implicit_calibration_ends;
  options.foot_softness = implicit_foot_softness;
  options.arc_length = implicit_arc_length;
  options.blend_power = implicit_blend_power;
  options.shepard_power = implicit_shepard_power;
  options.deviation_threshold = implicit_deviation_threshold;
  options.cut_fade = implicit_cut_fade;
  options.angle_weighted_corners = implicit_angle_weighted_corners;
  options.line_blend_order = implicit_line_blend_order;
  options.parabola_blend_order = implicit_parabola_blend_order;
  options.cut_fade_order = implicit_cut_fade_order;
  if (options.side_parameter == SimpleDomain::SideParameter::ConfocalBezier ||
      options.side_parameter == SimpleDomain::SideParameter::ConfocalShepard) {
    options.side_deviation = simple_domain_shape.sideDeviations(options);
  }
  if (options.side_parameter == SimpleDomain::SideParameter::Calibrated) {
    options.side_calibration = simple_domain_shape.sideCalibrations(options);
  }
  // The re-parameterization of s: the functions of the sides, fitted once. (For the parameter
  // of the boundary curves: what it is at the samples of the sides of the domain.)
  options.reparameterization = implicit_reparameterization;
  if (options.reparameterization != SimpleDomain::Reparameterization::None) {
    const size_t sides = simple_domain_shape.sides.size();
    if (options.reparameterization == SimpleDomain::Reparameterization::Ribbon && !domain_boundary_params.empty() &&
        domain_boundary_params[0].size() == sides) {
      options.ribbon_parameter.assign(sides, {});
      for (size_t side = 0; side < sides; ++side) {
        const auto& params = domain_boundary_params[0][side];
        if (params.size() < 2) { continue; }
        for (size_t i = 0; i < params.size(); ++i) {
          options.ribbon_parameter[side].push_back({simple_domain_shape.sampleParameter(side, i, params.size() - 1), params[i]});
        }
      }
    }
    options.side_spline = simple_domain_shape.sideSplines(options);
  }
  return options;
}

bool SurfGBS::compute_implicit_parameters(std::string* why)
{
  std::vector<std::vector<std::vector<double> > > s_new, h_new;
  if (!implicit_parameters_at_vertices(s_new, h_new, nullptr, why)) { return false; }
  s_coords = std::move(s_new);
  h_coords = std::move(h_new);
  return true;
}

bool SurfGBS::implicit_parameter_details(std::vector<SimpleDomain::ParameterDetails>& details,
                                         std::string* why) const
{
  std::vector<std::vector<std::vector<double> > > s_new, h_new;
  return implicit_parameters_at_vertices(s_new, h_new, &details, why);
}

bool SurfGBS::implicit_parameter_details_at(const std::vector<SimpleDomain::Vec3>& points,
                                            std::vector<SimpleDomain::ParameterDetails>& details,
                                            std::string* why) const
{
  details.clear();
  const auto fail = [&](const std::string& reason) {
    if (why) { *why = reason; }
    return false;
  };
  const SimpleDomain& shape = simple_domain_shape;
  if (!simple_domain_applied) {
    return fail(simple_domain_problem.empty() ? std::string("the domain is not simplified")
                                              : "the domain is not simplified (" + simple_domain_problem + ")");
  }
  if (num_loops == 0 || shape.sides.size() != num_sides[0] || shape.holes.size() + 1 != num_loops) {
    return fail("the simplified domain does not belong to this patch");
  }
  // (As implicit_parameters_at_vertices has them.)
  const SimpleDomain::ParameterOptions options = implicit_parameter_options();
  const std::vector<std::array<double, 2> > widths =
    h_widths_in_effect() ? h_widths[0] : std::vector<std::array<double, 2> >();
  const std::vector<size_t> hole_sides(num_sides.begin() + 1, num_sides.end());
  details.resize(points.size());
  std::vector<std::vector<double> > s, h;
  for (size_t k = 0; k < points.size(); ++k) {
    // (Whether the parameters could be formed does not matter here.)
    shape.computeParameters(points[k], widths, hole_sides, options, s, h, nullptr, &details[k]);
  }
  return true;
}

bool SurfGBS::implicit_parameters_at_vertices(std::vector<std::vector<std::vector<double> > >& s_new,
                                              std::vector<std::vector<std::vector<double> > >& h_new,
                                              std::vector<SimpleDomain::ParameterDetails>* details,
                                              std::string* why) const
{
  const auto fail = [&](const std::string& reason) {
    if (why) { *why = reason; }
    return false;
  };
  const SimpleDomain& shape = simple_domain_shape;
  if (!simple_domain_applied) {
    return fail(simple_domain_problem.empty() ? std::string("the domain is not simplified")
                                              : "the domain is not simplified (" + simple_domain_problem + ")");
  }
  if (num_loops == 0 || shape.sides.size() != num_sides[0] || shape.holes.size() + 1 != num_loops ||
      domain_boundary_vertices.size() != num_loops || domain_boundary_params.size() != num_loops) {
    return fail("the simplified domain does not belong to this patch");
  }
  if (num_sides[0] < 3) { return fail("the perimeter has fewer than three sides"); }
  if (periodic[0]) { return fail("the perimeter is a closed loop without corners"); }
  for (size_t loop = 1; loop < num_loops; ++loop) {
    if (!periodic[loop]) {
      return fail("hole " + std::to_string(loop) + " has corners (the implicit parameters take a hole as one closed loop)");
    }
  }

  // (With the deviations of the sides, which are found once for the domain.)
  const SimpleDomain::ParameterOptions options = implicit_parameter_options();
  const std::vector<std::array<double, 2> > widths =
    h_widths_in_effect() ? h_widths[0] : std::vector<std::array<double, 2> >();
  const std::vector<size_t> hole_sides(num_sides.begin() + 1, num_sides.end());

  // Where the boundary vertices are: their distance from their own side is
  // zero by definition, not by rounding.
  const size_t num_vert = meshDomain.n_vertices();
  std::vector<int> boundary_of(num_vert, -1);
  std::vector<SimpleDomain::On> boundary;
  // Per hole: the s of the loop at its boundary samples, as the harmonic
  // parameters have it (side si of N covers [si / N, (si + 1) / N), within
  // it the curve parameter), closed by 1; and the sample of each vertex.
  std::vector<std::vector<double> > hole_pars(num_loops);
  std::vector<int> hole_sample(num_vert, -1);
  for (size_t loop = 0; loop < num_loops; ++loop) {
    if (domain_boundary_vertices[loop].size() != num_sides[loop] ||
        domain_boundary_params[loop].size() != num_sides[loop]) {
      return fail("the domain is not meshed");
    }
    for (size_t side = 0; side < num_sides[loop]; ++side) {
      const auto& vertices = domain_boundary_vertices[loop][side];
      const auto& params = domain_boundary_params[loop][side];
      if (vertices.size() < 2 || params.size() != vertices.size()) { return fail("the domain is not meshed"); }
      const double u_min = double(side) / double(num_sides[loop]);
      const double u_max = double(side + 1) / double(num_sides[loop]);
      for (size_t i = 0; i + 1 < vertices.size(); ++i) {
        const size_t idx = vertices[i].idx();
        if (idx >= num_vert) { return fail("the domain is not meshed"); }
        SimpleDomain::On on;
        on.loop = loop;
        on.side = loop == 0 ? side : 0;
        // (The parameter of the side's curve at the sample: i / n, unless
        // the samples are placed by arc length.)
        on.u = loop == 0 ? shape.sampleParameter(side, i, vertices.size() - 1) : 0.0;
        boundary_of[idx] = int(boundary.size());
        boundary.push_back(on);
        if (loop > 0) {
          hole_sample[idx] = int(hole_pars[loop].size());
          hole_pars[loop].push_back(u_min + params[i] * (u_max - u_min));
        }
      }
    }
    if (loop > 0) {
      if (hole_pars[loop].size() != shape.holes[loop - 1].samples) {
        return fail("the simplified domain does not belong to this patch");
      }
      hole_pars[loop].push_back(1.0);
    }
  }

  s_new.assign(num_vert, {});
  h_new.assign(num_vert, {});
  if (details) { details->assign(num_vert, {}); }
  size_t undefined = 0;
  for (const auto v : meshDomain.vertices()) {
    const size_t idx = v.idx();
    const auto q = meshDomain.point(v);
    const Eigen::Vector3d p(q[0], q[1], 0);
    const SimpleDomain::On* on = boundary_of[idx] >= 0 ? &boundary[size_t(boundary_of[idx])] : nullptr;
    if (!shape.computeParameters(p, widths, hole_sides, options, s_new[idx], h_new[idx], on,
                                 details ? &(*details)[idx] : nullptr)) {
      ++undefined;
      continue;
    }
    // The s of a hole runs uniformly with the angle around its circle,
    // sample k of K at k / K; mapped piecewise linearly it is the loop's
    // own parameter at every sample. With uniform_hole_sampling that
    // parameter is k / K itself: the angle is the parameter everywhere, and
    // nothing is mapped.
    for (size_t loop = 1; loop < num_loops; ++loop) {
      const auto& pars = hole_pars[loop];
      const size_t K = pars.size() - 1;
      double value;
      if (on && on->loop == loop) {
        value = pars[size_t(hole_sample[idx])];
      } else if (uniform_hole_sampling) {
        value = s_new[idx][loop][0];
      } else {
        const double a = s_new[idx][loop][0] * double(K);
        const size_t k = std::min(size_t(a), K - 1);
        value = pars[k] + (a - double(k)) * (pars[k + 1] - pars[k]);
        if (!(value < 1.0)) { value = 0.0; }
      }
      for (double& s : s_new[idx][loop]) { s = value; }
    }
  }
  if (undefined > 0) {
    const char* name = implicit_distance == SimpleDomain::Distance::Euclidean ? "Euclidean"
                     : implicit_distance == SimpleDomain::Distance::Algebraic ? "algebraic" : "radial";
    return fail(std::string("with the ") + name + " distance they are not defined at " +
                std::to_string(undefined) + " of the " + std::to_string(num_vert) + " vertices of the domain mesh");
  }
  return true;
}

std::array<double, 2> SurfGBS::end_knot_spans(const Ribbon& ribbon)
{
  const size_t d = ribbon.basisU().degree();
  const size_t K = ribbon.numControlPoints()[0];
  const auto& U = ribbon.basisU().knots();
  std::array<double, 2> spans{1.0, 1.0};
  if (U.size() != K + d + 1 || K <= d) { return spans; }
  const double a = U[d], b = U[K];
  if (!(b > a)) { return spans; }
  // (Knots nearer to an end than this are the end: no span of no length.)
  const double tol = 1e-9 * (b - a);
  for (size_t i = d + 1; i <= K; ++i) {
    if (U[i] > a + tol) {
      spans[0] = std::min(1.0, (U[i] - a) / (b - a));
      break;
    }
  }
  for (size_t i = K; i-- > d; ) {
    if (U[i] < b - tol) {
      spans[1] = std::min(1.0, (b - U[i]) / (b - a));
      break;
    }
  }
  return spans;
}

void SurfGBS::set_knot_span_h_widths()
{
  h_widths.resize(num_loops);
  for (size_t loop = 0; loop < num_loops && loop < ribbons.size(); ++loop) {
    const size_t ns = ribbons[loop].size();
    h_widths[loop].assign(ns, std::array<double, 2>({1.0, 1.0}));
    // (A loop without corners has no neighbours to speak of.)
    if (ns == 0 || (loop < periodic.size() && periodic[loop])) { continue; }
    for (size_t side = 0; side < ns; ++side) {
      // The ribbons as loaded: a constrained side may have refined knots.
      h_widths[loop][side][0] = end_knot_spans(direction_ribbon(loop, prev(loop, side)))[1];
      h_widths[loop][side][1] = end_knot_spans(direction_ribbon(loop, next(loop, side)))[0];
    }
  }
}

bool SurfGBS::compute_local_parameters()
{
  // restrict_params: the h-widths are the knot spans, whatever they were.
  if (restrict_params) { set_knot_span_h_widths(); }
  implicit_parameters_applied = false;
  implicit_parameters_problem.clear();
  if (implicit_parameters) {
    implicit_parameters_applied = compute_implicit_parameters(&implicit_parameters_problem);
    if (!implicit_parameters_applied) {
      std::cerr << "Warning: no implicit parameters, the harmonic ones are used: "
                << implicit_parameters_problem << std::endl;
    }
  }
  if (!implicit_parameters_applied && !compute_harmonic_parameters()) {
    std::cerr << "Error computing harmonic parameters" << std::endl;
    return false;
  }
  if(!compute_deformed_parameters()) {
    std::cerr << "Error computing deformed parameters" << std::endl;
    return false;
  }

  // Initial placement of the ribbons, now that the parameters exist: the
  // scalar functions from the isolines, then the constrained ribbons. A
  // side that cannot be placed keeps its ribbon. Once per loaded patch:
  // computing the parameters again must not undo later edits of the
  // scalars (call compute_initial_placement to place again).
  if (ribbon_init_placement && !init_placement_done) {
    init_placement_done = true;
    std::string problem;
    if (!compute_initial_placement(&problem)) {
      std::cerr << "Warning: initial placement: " << problem << std::endl;
    }
    if (!apply_constraints(&problem)) {
      std::cerr << "Warning: constrained ribbons: " << problem << std::endl;
    }
  }

  return true;
}

bool SurfGBS::compute_blend_functions()
{
  // Base-refined weights and Displacement GBS: see BaseRefinement.cpp.
  const bool use_bases = base_refined_mu || displacement;
  if (use_bases) {
    compute_side_bases();
  }
  else {
    side_base.clear();
  }
  displacement_correction.clear();
  if (displacement) {
    displacement_correction.assign(meshDomain.n_vertices(), Geometry::Point3D(0.0, 0.0, 0.0));
  }

  blend_functions.clear();
  blend_functions.resize(meshDomain.n_vertices());
  for (const auto v : meshDomain.vertices()) {
    auto& Bf = blend_functions[v.idx()];
    Bf.resize(num_loops);
    for (size_t loop = 0; loop < num_loops; ++loop) {
      Bf[loop].resize(num_sides[loop]);
      // A closed ribbon in wrapped form takes the ordinary tensor-product
      // path with mu = 1 (it has no corners); the remaining periodic loops
      // are the C1 Bezier loops of merge_inner_c1.
      const bool closed_ribbon = loop < periodic_ribbon.size() && periodic_ribbon[loop];
      const bool is_periodic = periodic[loop] && !closed_ribbon;
      for (size_t side = 0; side < num_sides[loop]; ++side) {
        Bf[loop][side].resize(
          num_rows[loop][side],
          std::vector<double>(num_cols[loop][side], 0.0)
        );

        const auto deg_s = ribbons[loop][side].basisU().degree();
        const auto deg_h = SurfGBS::deg_h[loop][side];

        const auto &hs = side_deformed[loop][side] ? h_coords_deformed : h_coords;

        const auto s = std::min(std::max(blend_s(size_t(v.idx()), loop, side), 0.0), 1.0);
        // The blends are evaluated at h rescaled by the drawback of the
        // side, so that they reach zero at h = drawback.
        const auto h = blend_h(loop, side, hs[v.idx()][loop][side]);

        const auto& Bu = ribbons[loop][side].basisU();
        const auto& Bv = Geometry::BSBasis(deg_h, [deg_h]() {
          Geometry::DoubleVector knots(deg_h + 1, 0.0);
          knots.insert(knots.end(), deg_h + 1, 1.0);
          return knots;
          }());

        const size_t span_u = Bu.findSpan(s), span_v = Bv.findSpan(h);
        Geometry::DoubleVector Bh, Bs;
        Bu.basisFunctions(span_u, s, Bs);
        Bv.basisFunctions(span_v, h, Bh);
        // Layers beyond the cross-degree have no Bernstein polynomial.
        Bh.resize(std::max(Bh.size(), num_rows[loop][side]), 0.0);
        
        if(!is_periodic){
          // The weights of the base columns here, if the side is refined
          // from its base.
          const SideBase* base = nullptr;
          std::vector<double> base_weights;
          if (use_bases && !closed_ribbon && side_base[loop][side].valid) {
            base = &side_base[loop][side];
            const size_t base_cols = size_t(base->refine.cols());
            base_weights.resize(base_cols);
            for (size_t b = 0; b < base_cols; ++b) {
              base_weights[b] = base_mu(v, loop, side, b, base_cols);
            }
          }
          for (size_t row = 0; row < num_rows[loop][side]; ++row) {
            for (size_t col = 0; col <= deg_s; ++col) {
              const size_t ri = row;
              const size_t ci = col + span_u - deg_s;
              double mu = 1.0;
              if (base) {
                // Refined from the base: (R mu^base)_ci.
                mu = 0.0;
                for (size_t b = 0; b < base_weights.size(); ++b) {
                  mu += base->refine(Eigen::Index(ci), Eigen::Index(b)) * base_weights[b];
                }
                if (displacement) {
                  // (R (mu^base C^base))_ci - (R mu^base)_ci (R C^base)_ci.
                  Geometry::Point3D blended(0.0, 0.0, 0.0);
                  for (size_t b = 0; b < base_weights.size(); ++b) {
                    blended += base->points[ri][b] *
                               (base->refine(Eigen::Index(ci), Eigen::Index(b)) * base_weights[b]);
                  }
                  displacement_correction[v.idx()] +=
                    (blended - base->refined[ri][ci] * mu) * (Bs[col] * Bh[row]);
                }
              }
              else if (!closed_ribbon) {
                mu = get_mu(v, loop, side, ri, ci);
              }
              Bf[loop][side][ri][ci] =
                mu * Bs[col] * Bh[row];
            }
          }
        }
        else {
          auto BSp = periodicC1CubicBSplineBasis(s, num_sides[loop]);
          //Extracting only the relevant C1 periodic cubic basis functions for this side
          double B1 = BSp[side * 2];
          double B2 = BSp[side * 2 + 1];

          for (size_t row = 0; row < num_rows[loop][side]; ++row) {
            Bf[loop][side][row][1] = B1 * Bh[row];
            Bf[loop][side][row][2] = B2 * Bh[row];
          }
        }
      }
    }
  }

  return true;
}

bool SurfGBS::evaluate_mesh(Mesh& mesh, bool reset, SurfaceType surface_type)
{
  if(surface_type == BIHARMONIC) {
    return evaluate_mesh_biharmonic(mesh, reset);
  }
  else if (surface_type == GBS) {
    return evaluate_mesh_gbs(mesh, reset);
  }
  else {
    std::cerr << "Unknown surface type in evaluate_mesh" << std::endl;
    return false;
  }
}

bool SurfGBS::evaluate_mesh_gbs(Mesh& mesh, bool reset)
{
  if (reset) {
    mesh = Mesh(meshDomain);
  }
  // Vertices where every blend function is zero. This needs every side to
  // have a drawback: a side without one covers the whole domain.
  size_t uncovered = 0;
  for (const auto v : mesh.vertices()) {

    OpenMesh::Vec3d pt(0.0, 0.0, 0.0);
    double sum = 0.0;
    for (size_t loop = 0; loop < num_loops; ++loop) {
      for (size_t side = 0; side < num_sides[loop]; ++side) {
        for (size_t row = 0; row < num_rows[loop][side]; ++row) {
          for (size_t col = 0; col < num_cols[loop][side]; ++col) {
            const auto Bf = blend_functions[v.idx()][loop][side][row][col];
            const auto cp = OpenMesh::Vec3d(ribbons[loop][side].controlPoint(col, row).data());
            pt += Bf * cp;
            sum += Bf;
          }
        }
      }
    }
    if (displacement && displacement_correction.size() == mesh.n_vertices()) {
      // Displacement GBS: see BaseRefinement.cpp.
      const auto& correction = displacement_correction[v.idx()];
      pt += OpenMesh::Vec3d(correction[0], correction[1], correction[2]);
    }
    if (!(sum > 0.0)) {
      // The surface is not defined here; the vertex is left where it is.
      ++uncovered;
      continue;
    }
    mesh.point(mesh.vertex_handle(v.idx())) = pt / sum;
  }

  mesh.request_face_normals();
  mesh.update_face_normals();
  mesh.request_vertex_normals();
  mesh.update_vertex_normals();

  if (uncovered > 0) {
    std::cerr << "Error: every blend function is zero at " << uncovered
      << " vertices, which are left unevaluated; at least one side must be without drawback"
      << " (or the drawbacks large enough to cover the domain)" << std::endl;
    return false;
  }
  return true;
}


double SurfGBS::get_mu(const Mesh::VertexHandle& vtx, size_t loop, size_t side, size_t row, size_t col) const
{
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
    // (Written as a sum: a side with fewer columns than its neighbour has rows has no column
    // that is not one of the last, and the difference of the two unsigned numbers would wrap.)
    if (col + num_rows[loop][side_p1] >= num_cols[loop][side]) {
      mu = beta;
    }
  }

  return mu;

}

void SurfGBS::projectCurves2Domain(
  const std::vector<std::vector<Eigen::Vector3d>>& curves_xyz,
  std::vector<std::vector<Eigen::Vector3d>>& curves_uv
) const {
  if (meshDomain.n_faces() != meshSurface.n_faces() || meshDomain.n_faces() == 0) {
    return;
  }
  curves_uv.clear();
  curves_uv.resize(curves_xyz.size());
  for (size_t side = 0; side < curves_xyz.size(); ++side) {
    size_t num_pts = curves_xyz[side].size();
    curves_uv[side].resize(num_pts);
    for (size_t ii = 0; ii < num_pts; ++ii) {
      Eigen::Vector3d pt = curves_xyz[side][ii];
      auto closest_f = meshSurface.findClosestFace({ pt[0], pt[1], pt[2] });
      auto closest_uv = meshDomain.interpolateInFace(closest_f.face, closest_f.pt_bary);
      curves_uv[side][ii] = {closest_uv[0], closest_uv[1], 0.0}; // project2Triangle_uv(pt, closest_f);
    }
  }
}

Eigen::Vector3d SurfGBS::project2Triangle_uv(Eigen::Vector3d pt, Mesh::FaceHandle ff) const
{
  auto f = meshSurface.make_smart(ff);
  auto v1 = f.halfedge().to();
  auto v2 = f.halfedge().next().to();
  auto v3 = f.halfedge().next().next().to();
  auto p1_xyz = meshSurface.point(v1);
  auto p2_xyz = meshSurface.point(v2);
  auto p3_xyz = meshSurface.point(v3);
  auto p1_uv = meshDomain.point(v1);
  auto p2_uv = meshDomain.point(v2);
  auto p3_uv = meshDomain.point(v3);

  // Project point to the plane of the triangle
  auto pp = Mesh::Point(pt[0], pt[1], pt[2]) - (meshSurface.normal(ff) | (Mesh::Point(pt[0], pt[1], pt[2]) - p1_xyz)) * meshSurface.normal(ff);

  // Barycentric coordinates
  double u, v, w;
  Mesh::barycentricCoordinates(pp, p1_xyz, p2_xyz, p3_xyz, u, v, w);

  auto pt_uv = u * p1_uv + v * p2_uv + w * p3_uv;
  return { pt_uv[0], pt_uv[1], 0.0 };
}

void SurfGBS::findPCAPlane(
  const std::vector<std::vector<Eigen::Vector3d>>& curves_xyz,
  Eigen::Vector3d& origin,
  Eigen::Vector3d& normal,
  Eigen::Vector3d& axis_u,
  Eigen::Vector3d& axis_v)
{
  // Compute centroid
  origin = Eigen::Vector3d::Zero();
  size_t total_points = 0;
  for (const auto& curve : curves_xyz) {
    for (const auto& pt : curve) {
      origin += pt;
      total_points++;
    }
  }
  origin /= total_points;

  // Compute covariance matrix
  Eigen::Matrix3d cov = Eigen::Matrix3d::Zero();
  for (const auto& curve : curves_xyz) {
    for (const auto& pt : curve) {
      Eigen::Vector3d centered = pt - origin;
      cov += centered * centered.transpose();
    }
  }
  cov /= total_points;

  // Eigen decomposition
  Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> solver(cov);
  if (solver.info() != Eigen::Success) {
    std::cerr << "Error: Eigen decomposition failed!" << std::endl;
    return;
  }

  // The normal is the eigenvector corresponding to the smallest eigenvalue
  normal = solver.eigenvectors().col(0).normalized();
  axis_u = solver.eigenvectors().col(2).normalized(); // Largest eigenvalue
  axis_v = solver.eigenvectors().col(1).normalized(); // Second largest eigenvalue

  // Ensure right-handed coordinate system
  if ((axis_u.cross(axis_v)).dot(normal) < 0) {
    axis_v = -axis_v;
  }
}

void SurfGBS::projectCurves2LSPlane(
  const std::vector<std::vector<Eigen::Vector3d>>& curves_xyz,
  std::vector<std::vector<Eigen::Vector3d>>& curves_uv
) {
  
  curves_uv.clear();
  curves_uv.resize(curves_xyz.size());
  Eigen::Vector3d plane_origin, plane_normal, plane_axis_u, plane_axis_v;
  findPCAPlane(curves_xyz, plane_origin, plane_normal, plane_axis_u, plane_axis_v);
  // (Printed for every hole on every compute_domain_boundary, whatever debug_outputs said: the
  // function is static and cannot ask.)
  // std::cout << "PCA Plane origin: " << plane_origin.transpose() << ", normal: " << plane_normal.transpose() << std::endl;
  for (size_t side = 0; side < curves_xyz.size(); ++side) {
    size_t num_pts = curves_xyz[side].size();
    curves_uv[side].resize(num_pts);
    for (size_t ii = 0; ii < num_pts; ++ii) {
      Eigen::Vector3d pt = curves_xyz[side][ii];
      Eigen::Vector3d to_pt = pt - plane_origin;
      Eigen::Vector3d uv = to_pt - (plane_normal.dot(to_pt)) * plane_normal;
      double u = uv.dot(plane_axis_u);
      double v = uv.dot(plane_axis_v);
      curves_uv[side][ii] = {u, v, 0.0};
    }
  }
}


void SurfGBS::scale_perimeter_ribbons(std::vector<std::vector<Ribbon> >& perimeter_ribbons) const
{
  const double scale = 1.0;
  for (size_t loop = 0; loop < perimeter_ribbons.size(); ++loop) {
    for (size_t side = 0; side < perimeter_ribbons[loop].size(); ++side) {
      auto& rib = perimeter_ribbons[loop][side];
      if (rib.numControlPoints()[1] < 2) { continue; } // (a ribbon of one row has no second to scale)
      size_t nc = rib.numControlPoints()[0];
      for (size_t col = 0; col < nc; ++col){
        auto cp0 = rib.controlPoint(col, 0);
        auto cp1 = rib.controlPoint(col, 1);
        auto d = cp1 - cp0;
        rib.controlPoint(col, 1) = cp0 + d*scale;
      }
    }
  }
}

double SurfGBS::calc_inner_loop_scale(const std::vector<std::vector<Eigen::Vector3d>>& loop, const std::vector<std::vector<Eigen::Vector3d>>& normals, const std::vector<std::vector<Eigen::Vector3d>>& tangents) 
{
  double sk = 0.0;
  double reff = 0.0;
  double P = 0.0;
  size_t total_points = 0;
  // Computing the scale factor based on normals and tangents
  Eigen::Vector3d plane_origin, plane_normal, plane_axis_u, plane_axis_v;
  findPCAPlane(loop, plane_origin, plane_normal, plane_axis_u, plane_axis_v);
  for(size_t side = 0; side < loop.size(); ++side) {
    for(size_t i = 0; i < loop[side].size(); ++i) {
      const auto p = loop[side][i];
      const auto n = normals[side][i];
      const auto t = tangents[side][i];
      sk += std::abs(plane_normal.cross(t).dot(n)) / (1 + std::abs(plane_normal.dot(n)));
      total_points++;
    }
    for(size_t i = 0; i < loop[side].size() - 1; ++i) {
      const auto p = loop[side][i];
      const auto p1 = loop[side][i + 1];
      const auto c = (p + p1) * 0.5;
      const auto l = (p1 - p).norm();
      const auto r = (c - plane_origin).norm();
      reff += r * l;
      P += l;
    }
  }
  sk /= total_points;
  reff /= P;
  return sk / reff;
}

double SurfGBS::calc_inner_loop_scale(size_t loop) const
{
  size_t total_points = 0; 
  double sk = 0.0;
  std::vector<double> skv;
  const auto cog = GeomUtil::centroid(boundary_points[loop]);
  Eigen::Vector3d plane_origin, plane_normal, plane_axis_u, plane_axis_v;
  findPCAPlane(boundary_points[loop], plane_origin, plane_normal, plane_axis_u, plane_axis_v);

  for(size_t side = 0; side < ribbons[loop].size(); ++side) {
    const auto &rib = ribbons[loop][side];
    const auto &points = boundary_points[loop][side];
    const auto &normals = boundary_normals[loop][side];
    const auto &tangents = boundary_tangents[loop][side];
    const auto &crossderivatives = boundary_crossderivatives[loop][side];
    // Cross derivatives as of the input ribbons, so that the result does
    // not depend on the requested cross-degree.
    const double cd_scale = input_ribbon_scale(loop, side);
    for(size_t i = 0; i < points.size(); ++i) {
      const auto p = points[i];
      const auto n = normals[i];
      const auto t = tangents[i];
      const Eigen::Vector3d cd = crossderivatives[i] * cd_scale;
      const auto cp0 = p;
      const auto cp1 = (p + cd);
      size_t min_l = 0;
      size_t min_s = 0;
      size_t min_p = 0;
      double min_d = std::numeric_limits<double>::max();
      for (size_t l = 0; l < num_loops; ++l) {
        for (size_t s = 0; s < num_sides[l]; ++s) {
          if (l == loop) {
            continue;
          }
          for(size_t pi = 0; pi < boundary_points[l][s].size(); ++pi) {
            const auto pt = boundary_points[l][s][pi];
            const auto ni = boundary_normals[l][s][pi];
            const auto dv = (pt- cp0);
            const auto di = dv.norm();
            if(di < min_d /*&& dv.normalized().dot(n) > 0 */) {
              min_d = di;
              min_l = l;
              min_s = s;
              min_p = pi;
            }
          }
        }
      }
      const auto cp3 = boundary_points[min_l][min_s][min_p];
      const Eigen::Vector3d cdi = boundary_crossderivatives[min_l][min_s][min_p] * input_ribbon_scale(min_l, min_s);
      const auto cp2 = (cp3 + cdi);
      const Geometry::BSCurve spline(
        3, 
        { 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0 }, 
        { 
          {cp0[0], cp0[1], cp0[2]}, 
          {cp1[0], cp1[1], cp1[2]}, 
          {cp2[0], cp2[1], cp2[2]}, 
          {cp3[0], cp3[1], cp3[2]} 
        }
      ); // Constructing a cubic Hermite

      const double al = spline.arcLength(0.0, 1.0);
      // SubCurve3D spline_pts;
      // for(size_t ii = 0; ii < 100; ++ii) {
      //   auto pp = spline.eval(double(ii) / 99.0);
      //   spline_pts.push_back({pp[0], pp[1], pp[2]});
      // }
      //writeLoops( { {spline_pts} } , "closest_" + std::to_string(loop) + "_" + std::to_string(side) + "_" + std::to_string(i) + ".obj");
        //skv.push_back(min_d / al);

      const auto c2 = (cp3 - cp0).squaredNorm();
      const auto b2 = std::pow((cp3 - cp0).dot(plane_normal), 2);
      const auto a2 = c2 - b2;
      const auto a = std::sqrt(a2);
      const double delta = std::abs(al - a);
      const double R = (cog - cp0).norm();
      const double alpha = 1.0 - delta / R;
      sk += alpha;
      if (debug_outputs) std::cout << "Loop " << loop << " side " << side << " point " << i 
      << " closest to loop " << min_l << " side " << min_s << " point " << min_p 
        << " distance: " << min_d << " arc length: " << al << " delta: " << delta << 
        " R: " << R << " a: " << a <<  " ratio: " << alpha << std::endl;
      skv.push_back(alpha);
      //sk = std::min(min_d / al, sk);
      //sk += min_d / al;
      ++total_points;
    }
  }
  sk /= total_points;
  std::sort(skv.begin(), skv.end());
  // return sk;//std::max(0.5, sk);
  const auto s_min = skv.front();
  const auto s_median = skv[skv.size()/2];
  const auto s_max = skv.back();
  return std::max(s_min, 0.5) ; // returning median
}

void SurfGBS::resolve_self_intersections(size_t max_iter)
{
  // Compute outer loop bounding box
  Eigen::Vector3d bb_min = Eigen::Vector3d::Constant(std::numeric_limits<double>::max());
  Eigen::Vector3d bb_max = Eigen::Vector3d::Constant(std::numeric_limits<double>::lowest());
  for (const auto& side : domain_boundary_curves[0]) {
    for (const auto& pt : side) {
      bb_min = bb_min.cwiseMin(pt);
      bb_max = bb_max.cwiseMax(pt);
    }
  }
  double bb_diag = (bb_max - bb_min).norm();

  const double scales[4] = {0.8, 0.6, 0.5, 0.4};
  double scale = 1.0;
  auto domain_boundary_curves_copy = domain_boundary_curves;
  bool self_intersection = false;
  size_t num_iters = 0;
  do {
    self_intersection = false;
    for(size_t loop = 1; loop < num_loops; ++loop) { // Skip inner loops
      auto& pts = domain_boundary_curves[loop];
        
      //Checking all other loops and sides
        int intersection_idx = -1;
        int intersection_side = -1;
        for(size_t other_loop = 0; other_loop < num_loops; ++other_loop) {
          if (other_loop == loop) {
            continue;
          }
          const auto & other_pts = domain_boundary_curves[other_loop];
          for(size_t other_side = 0; other_side < num_sides[other_loop]; ++other_side) {
            for(size_t side = 0; side < num_sides[loop]; ++side){
              for(size_t i = 0; i < pts[side].size(); ++i) {
                for(size_t j = 0; j < other_pts[other_side].size(); ++j) {
                  if( (pts[side][i] - other_pts[other_side][j]).norm() < 0.1 * bb_diag /*16.0*target_length*/ ) {
                    intersection_idx = static_cast<int>(i);
                    intersection_side = static_cast<int>(side);
                  }
                }
              }
            }
          
        }

      }
      if (intersection_idx == -1) {
        continue;
      }
      else {
        if (debug_outputs) std::cout << "Found self-intersection in loop " << loop << " side " << intersection_side << " at index " << intersection_idx << std::endl;
        self_intersection = true;
      }
      // Eigen::Vector3d dir = (pts[intersection_side][intersection_idx] - GeomUtil::centroid(domain_boundary_curves[loop])).normalized();
      // // Move pts in the direction of loop cog
      // for (size_t si = 0; si < pts.size(); ++si) {
      //   for (size_t pi = 0; pi < pts[si].size(); ++pi) {
      //     pts[si][pi] += dir * 15.0 * target_length;
      //   }
      // }
      // std::cout << "Resolved self-intersection in loop " << loop << " side " << intersection_side << std::endl;
    }


    if (self_intersection) {
      //std::cout << "Warning: Could not resolve self-intersections after 10 iterations!" << std::endl;
      domain_boundary_curves = domain_boundary_curves_copy;
      // Scaling down inner loops
      for(size_t loop = 1; loop < num_loops; ++loop) {
        const double scale = scales[std::min(num_iters, size_t(3))];
        if (debug_outputs) std::cout << "Scaling down loop " << loop << " by factor " << scale << std::endl;
        const auto cog = GeomUtil::centroid(domain_boundary_curves[loop]);
        for (auto& sub : domain_boundary_curves[loop]) {
          for (auto& p : sub) {
            p = cog + (p - cog) * scale;
          }
        }
      }
    }
  } while (self_intersection && ++num_iters < max_iter);
}

void SurfGBS::position_inner_loops()
{
  if( num_loops <= 1) {
    return;
  }
  std::vector<SubCurve3D> loops_3D(num_loops);
  std::vector<SubCurve3D> crossderiv_3D(num_loops);
  std::vector<LoopFlattener::Loop2D> loops_2D(num_loops);

  std::vector<LoopFlattener::DistConstraint> constraints;

  // Collecting points for each loop
  for( size_t loop = 0; loop < num_loops; ++loop) {
    const auto& curve_loop_3D = boundary_points[loop];
    const auto& curve_crossderiv_3D = boundary_crossderivatives[loop];
    const auto& curve_loop_2D = domain_boundary_curves[loop];

    loops_2D[loop].fixed = (loop == 0); // Fixing outer loop
    for(size_t side = 0; side < num_sides[loop]; ++side) {
      const auto& curve_3D = curve_loop_3D[side];
      const auto& crossderiv = curve_crossderiv_3D[side];
      const auto& curve_2D = curve_loop_2D[side];
      // Cross derivatives as of the input ribbons, so that the positions
      // do not depend on the requested cross-degree.
      const double cd_scale = input_ribbon_scale(loop, side);
      for(size_t i = 0; i < curve_3D.size(); ++i) {
        loops_3D[loop].push_back(curve_3D[i]);
        crossderiv_3D[loop].push_back(crossderiv[i] * cd_scale);
        loops_2D[loop].ref.push_back({curve_2D[i].x(), curve_2D[i].y()});
      }
    }
  }

  std::map<std::array<size_t, 4>, bool> constraint_found;
  // Collecting distance constraints between loops
  for(size_t loop = 1; loop < num_loops; ++loop) {
    const auto& inner_loop_3D = loops_3D[loop];
    const auto& inner_crossderiv_3D = crossderiv_3D[loop];
    const auto& inner_loop_2D = loops_2D[loop];

    // Adding diameter constraints within the same loop
    const size_t num_inner_pts = inner_loop_2D.ref.size();
    const size_t diameter_stride = hole_fit.diameter_stride;
    for(size_t i = 0; diameter_stride > 0 && i < num_inner_pts; i = i + diameter_stride) {
      size_t j = (i + num_inner_pts / 2) % num_inner_pts;
      if(i == j) {
        continue;
      }
      if(constraint_found.find({loop, i, loop, j}) != constraint_found.end()) {
        continue;
      }
      const auto& pt_i = inner_loop_3D[i];
      const auto& pt_j = inner_loop_3D[j];
      const double arclen = (pt_i - pt_j).norm();
      double dist = arclen;
      LoopFlattener::DistConstraint constraint;
      constraint.loopA = loop;
      constraint.loopB = loop;
      constraint.idxA = i;
      constraint.idxB = j;
      constraint.targetDist = dist; 
      constraints.push_back(constraint);
      constraint_found[{loop, i, loop, j}] = true;
    }

    for(size_t other_loop = 0; other_loop < num_loops; ++other_loop) {
      if(other_loop == loop) {
        continue;
      }
      const auto& outer_loop_3D = loops_3D[other_loop];
      const auto& outer_crossderiv_3D = crossderiv_3D[other_loop];
      const auto& outer_loop_2D = loops_2D[other_loop];
      for(size_t i = 0; i < inner_loop_2D.ref.size(); ++i) {
        // Finding closest point on outer loop
        double min_dist = std::numeric_limits<double>::max();
        Eigen::Vector3d closest_pt;
        size_t j_closest = 0;
        const auto& pt_inner = inner_loop_3D[i];
        for(size_t j = 0; j < outer_loop_2D.ref.size(); ++j) {
          if(constraint_found.find({loop, i, other_loop, j}) != constraint_found.end()) {
            continue;
          }
          const auto& pt_outer = outer_loop_3D[j];
          // Compute distance from inner to outer loop by cubic Hermite spline arclength
          const Eigen::Vector3d cd_inner = inner_crossderiv_3D[i];
          const Eigen::Vector3d cd_outer = outer_crossderiv_3D[j];
          auto spline = Geometry::BSCurve(
            3, 
            { 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0 }, 
            { 
              {pt_inner[0], pt_inner[1], pt_inner[2]}, 
              { (pt_inner + cd_inner)[0], (pt_inner + cd_inner)[1], (pt_inner + cd_inner)[2]}, 
              { (pt_outer + cd_outer)[0], (pt_outer + cd_outer)[1], (pt_outer + cd_outer)[2]}, 
              {pt_outer[0], pt_outer[1], pt_outer[2]} 
            }
          ); // Constructing a cubic Hermite
          const double arclen = spline.arcLength(0.0, 1.0);
          // Using Euclidean distance for now

          double dist = arclen; //(pt_inner - pt_outer).norm();
          if(dist < min_dist) {
            min_dist = dist;
            closest_pt = pt_outer;
            j_closest = j;
          }
        }
        LoopFlattener::DistConstraint constraint;
        constraint.loopA = loop;
        constraint.loopB = other_loop;
        constraint.idxA = i;
        constraint.idxB = j_closest;
        constraint.targetDist = min_dist; // Keeping some margin
        constraints.push_back(constraint);
        constraint_found[{loop, i, other_loop, j_closest}] = true;
        // // Exporting spline for visualization
        // const auto& pt_outer = outer_loop_3D[j_closest];
        // const auto cd_inner = inner_crossderiv_3D[i];
        // const auto cd_outer = outer_crossderiv_3D[j_closest];
        // auto spline = Geometry::BSCurve(
        //   3, 
        //   { 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0 }, 
        //   { 
        //     {pt_inner[0], pt_inner[1], pt_inner[2]}, 
        //     { (pt_inner + cd_inner)[0], (pt_inner + cd_inner)[1], (pt_inner + cd_inner)[2]}, 
        //     { (pt_outer + cd_outer)[0], (pt_outer + cd_outer)[1], (pt_outer + cd_outer)[2]}, 
        //     {pt_outer[0], pt_outer[1], pt_outer[2]} 
        //   }
        // ); // Constructing a cubic Hermite
        // writeLoops( { { {pt_inner, pt_inner + cd_inner, pt_outer + cd_outer, pt_outer} } }, "constraint_loop" + std::to_string(loop) + "_pt" + std::to_string(i) + 
        //   "_to_loop" + std::to_string(other_loop) + "_pt" + std::to_string(j_closest) + ".obj");
      }
    }
  }

  // // Printing contstraints
  // std::cout << "Distance constraints between loops:" << std::endl;
  // for( const auto& constraint : constraints) {
  //   std::cout << "  Loop " << constraint.loopA << " point " << constraint.idxA 
  //     << " to Loop " << constraint.loopB << " point " << constraint.idxB 
  //     << " target distance: " << constraint.targetDist << std::endl;
  // }

  // (The defaults of the options are the values that stood here: 100
  // steps, damping 1E-3, tolerances 1E-9 and 1E-13, relative residuals.)
  LoopFlattener::solveHolePlacements(loops_2D, constraints, hole_fit);
  if (debug_outputs) {
    std::cout << "Positioned inner loops using " << constraints.size() << " distance constraints." << std::endl;
    std::cout << "New inner loop positions:" << std::endl;
    for( size_t loop = 0; loop < num_loops; ++loop) {
      if( loop == 0 ) {
        continue;
      }
      std::cout << "  Loop " << loop << ": t = (" << loops_2D[loop].tx << ", " << loops_2D[loop].ty << "); theta = " << loops_2D[loop].theta << "; s = " << LoopFlattener::sigmoid(loops_2D[loop].u) << std::endl;
    }
  }

  auto transformed_domain_boundary_curves = domain_boundary_curves;
  // Transforming domain boundary curves
  for( size_t loop = 1; loop < num_loops; ++loop) {
    auto& curve_loop_2D = transformed_domain_boundary_curves[loop];
    const auto& L = loops_2D[loop];
    const double scale = LoopFlattener::sigmoid(L.u);
    const double c = std::cos(L.theta), s = std::sin(L.theta);
    Eigen::Matrix2d R;
    R << c, -s,
         s,  c;
    const auto t = Eigen::Vector2d(L.tx, L.ty);
    for(size_t side = 0; side < num_sides[loop]; ++side) {
      auto& curve_2D = curve_loop_2D[side];
      for(size_t i = 0; i < curve_2D.size(); ++i) {
        const auto p = Eigen::Vector2d(curve_2D[i].x(), curve_2D[i].y());
        auto new_pt = scale*R*p + t;
        transformed_domain_boundary_curves[loop][side][i] = Eigen::Vector3d(new_pt[0], new_pt[1], 0.0);
      }
    }
  }
  //writeLoops(transformed_domain_boundary_curves, "transformed_domain_boundary_curves.obj");
  domain_boundary_curves = transformed_domain_boundary_curves;
}



namespace {

// A clamped ribbon whose boundary closes on itself (its last control column
// is its first again) as ONE closed ribbon in the wrapped form of
// SurfGBS::makePeriodicRibbon: the same surface for u in [0, 1], the seam a
// knot of multiplicity `degree` like the joints of merged ribbons. False if
// the ribbon is not of that kind (its ends apart, a v direction that is not
// one Bezier span) or if no closed ribbon reproduces it.
//
// `c1`: the seam is joined as the C1 merge joins two ribbons instead -- the
// seam column is dropped and the seam is a knot of multiplicity
// `degree - 1`, as the interior joints are taken to be. The closed ribbon
// is then the given one except on the two knot spans at the seam, where
// its boundary passes midway between the columns next to the seam instead
// of through the seam column.
bool closeRibbonC1(const SurfGBS::Ribbon& rib, SurfGBS::Ribbon& closed);

bool closeRibbon(const SurfGBS::Ribbon& rib, SurfGBS::Ribbon& closed, bool c1 = false) {
  if (c1) { return closeRibbonC1(rib, closed); }
  const size_t d = rib.basisU().degree();
  const size_t K = rib.numControlPoints()[0], rows = rib.numControlPoints()[1];
  const auto& U = rib.basisU().knots();
  if (d < 1 || rows < 1 || K < d + 2 || U.size() != K + d + 1) { return false; }
  if (rib.basisV().degree() + 1 != rows) { return false; }
  const double a = U[d], b = U[K];
  if (!(b > a) || U[0] != a || U[K + d] != b) { return false; }  // not clamped
  double scale = 0.0, gap = 0.0;
  for (size_t r = 0; r < rows; ++r) {
    gap = std::max(gap, (rib.controlPoint(0, r) - rib.controlPoint(K - 1, r)).norm());
    for (size_t c = 0; c < K; ++c) {
      scale = std::max(scale, (rib.controlPoint(c, r) - rib.controlPoint(0, 0)).norm());
    }
  }
  if (!(scale > 0) || !(gap <= 1e-9 * scale)) { return false; }
  // One period of knots: the seam `d` times, the interior knots as they
  // are, and the end of the period.
  const size_t m = K - 1;
  Geometry::DoubleVector knots(d, 0.0);
  for (size_t i = d + 1; i < K; ++i) { knots.push_back((U[i] - a) / (b - a)); }
  knots.push_back(1.0);
  if (knots.size() != m + 1) { return false; }
  // Which column is centred on the first knot is a matter of the wrapped
  // form's convention: the turn of the columns is found by comparing the
  // surfaces, which also proves the result.
  for (size_t shift = 0; shift < m; ++shift) {
    Geometry::PointVector cpts;
    for (size_t j = 0; j < m; ++j) {
      for (size_t r = 0; r < rows; ++r) { cpts.push_back(rib.controlPoint((j + shift) % m, r)); }
    }
    SurfGBS::Ribbon candidate;
    try {
      candidate = SurfGBS::makePeriodicRibbon(d, knots, cpts, rows);
    } catch (const std::exception&) {
      return false;
    }
    double off = 0.0;
    const size_t samples = 4 * m + 3;
    for (size_t k = 0; k <= samples && off <= 1e-8 * scale; ++k) {
      const double u = double(k) / double(samples);
      for (const double v : {0.0, 0.5, 1.0}) {
        off = std::max(off, (candidate.eval(u, v) - rib.eval(a + u * (b - a), v)).norm());
      }
    }
    if (off <= 1e-8 * scale) {
      closed = candidate;
      return true;
    }
  }
  return false;
}

// InputParams::merge_continuity = 2, for a side merged of Bezier ribbons in
// the C1 form (clamped; every joint a knot of multiplicity degree - 1):
// every joint knot is removed once more, so that the side is C2 there.
//
// Removing one copy of a knot u of multiplicity p - 1 replaces two control
// columns, P_f and P_f+1 (f = r - p, r the index of the last copy of u), by
// one. The removal is exact if the same column comes out from the left and
// from the right,
//
//     L = (P_f - (1 - a) P_f-1) / a,          a = (u - U_f) / (U_f+p+1 - U_f)
//     R = (P_f+1 - b P_f+2) / (1 - b),        b = (u - U_f+1) / (U_f+p+2 - U_f+1)
//
// (The NURBS Book, A5.8), and that is when the side is C2 at u already. The
// new column is their mean: the side as it is in that case, and otherwise
// the nearest thing by this measure. For two cubic ribbons a0 a1 a2 a3 = b0
// b1 b2 b3 joined at equal parameter speeds: L = 2 a2 - a1, R = 2 b1 - b2.
//
// Every joint takes its L and R from the columns of the C1 form, not from
// the result at the joint before it, so that the outcome does not depend
// on the order of the joints (a side read backwards gives the same side
// backwards); the two ways agree where the removal is exact.
//
// False, and the ribbon untouched, if there is nothing to do: a degree
// below 3 (a C2 joint of a quadratic is no joint: the C1 form stays), or no
// joint of that multiplicity.
bool raiseJointsToC2(SurfGBS::Ribbon& rib) {
  const size_t p = rib.basisU().degree();
  const size_t K = rib.numControlPoints()[0], rows = rib.numControlPoints()[1];
  const auto& U = rib.basisU().knots();
  if (p < 3 || U.size() != K + p + 1) { return false; }
  // The joints: f of each, in order.
  std::vector<size_t> first, knot;
  for (size_t i = p + 1; i < K;) {
    size_t r = i;
    while (r + 1 < K && U[r + 1] == U[i]) { ++r; }
    // (f >= 1 and f + 2 <= K - 1: an interior knot of this multiplicity has both neighbours.)
    if (r - i + 1 == p - 1 && r >= p + 1 && r + 2 <= K + p - 1 && r - p + 2 < K) {
      first.push_back(r - p);
      knot.push_back(r);
    }
    i = r + 1;
  }
  if (first.empty()) { return false; }
  Geometry::PointVector cpts;
  Geometry::DoubleVector knots;
  size_t next = 0;
  for (size_t c = 0; c < K; ++c) {
    if (next < first.size() && c == first[next]) {
      const size_t f = first[next];
      const double u = U[knot[next]];
      const double a = (u - U[f]) / (U[f + p + 1] - U[f]), b = (u - U[f + 1]) / (U[f + p + 2] - U[f + 1]);
      if (!(a > 0) || !(b < 1)) { return false; }
      for (size_t r = 0; r < rows; ++r) {
        const auto left = (rib.controlPoint(f, r) - rib.controlPoint(f - 1, r) * (1 - a)) / a;
        const auto right = (rib.controlPoint(f + 1, r) - rib.controlPoint(f + 2, r) * b) / (1 - b);
        cpts.push_back((left + right) / 2);
      }
      ++c;      // the column after it is the one that goes
      ++next;
      continue;
    }
    for (size_t r = 0; r < rows; ++r) { cpts.push_back(rib.controlPoint(c, r)); }
  }
  next = 0;
  for (size_t i = 0; i < U.size(); ++i) {
    if (next < knot.size() && i == knot[next]) {
      ++next;
      continue;
    }
    knots.push_back(U[i]);
  }
  rib = SurfGBS::Ribbon(p, rib.basisV().degree(), knots, rib.basisV().knots(), cpts);
  return true;
}

// The same for a closed ribbon (the wrapped form of
// SurfGBS::makePeriodicRibbon) whose joints, the seam among them, are knots
// of multiplicity degree - 1: the outcome of closeRibbonC1.
//
// In terms of the period -- knots t_0 .. t_m, continued by the period, and
// one column for every knot interval, the column A_a being the one whose
// basis function has the knots t_a .. t_a+p+1 (makePeriodicRibbon's column
// a + ceil(p / 2)) -- a joint with the last copy of its knot at t_r is the
// formula above with f = r - p, indices around the loop. Each joint takes
// one knot (t_r) and one column (A_f+1) out of the period. Counted from
// t_0 and A_0 in what is left, the column that was A_a then starts at the
// knot of its own number less S, the number of joints whose column to go
// lies before A_0 while their knot does not lie before t_0 (r <= p - 2:
// the seam).
bool raisePeriodicJointsToC2(SurfGBS::Ribbon& rib) {
  const size_t p = rib.basisU().degree();
  const size_t rows = rib.numControlPoints()[1];
  if (p < 3 || rib.numControlPoints()[0] <= p) { return false; }
  Geometry::DoubleVector t;
  Geometry::PointVector P;
  SurfGBS::periodicRibbonData(rib, t, P);
  const long long m = static_cast<long long>(t.size()) - 1, pp = static_cast<long long>(p);
  if (m < 4 || P.size() != size_t(m) * rows) { return false; }
  const double period = t[m] - t[0];
  const auto wrap = [m](long long i) { return ((i % m) + m) % m; };
  const auto knotAt = [&](long long i) { return t[wrap(i)] + period * double((i - wrap(i)) / m); };
  const long long turn = (pp + 1) / 2;  // ceil(p / 2)
  const auto column = [&](long long a, size_t r) { return P[size_t(wrap(a + turn)) * rows + r]; };
  // The joints: r of each.
  std::vector<long long> joints;
  for (long long i = 0; i < m;) {
    long long r = i;
    while (r + 1 < m && t[r + 1] == t[i]) { ++r; }
    if (r - i + 1 == pp - 1) { joints.push_back(r); }
    i = r + 1;
  }
  if (joints.empty() || m - static_cast<long long>(joints.size()) < pp) { return false; }
  // What becomes of column a (0 <= a < m): 0 kept, 1 + j the new column of joint j, -1 gone.
  std::vector<long long> fate(m, 0);
  std::vector<bool> gone(m, false);
  long long shift = 0;
  for (size_t j = 0; j < joints.size(); ++j) {
    const long long f = joints[j] - pp;
    if (fate[wrap(f)] != 0 || fate[wrap(f + 1)] != 0) { return false; }  // (joints too close: not of Bezier ribbons)
    fate[wrap(f)] = 1 + static_cast<long long>(j);
    fate[wrap(f + 1)] = -1;
    gone[joints[j]] = true;
    if (joints[j] <= pp - 2) { ++shift; }
  }
  std::vector<Geometry::Point3D> columns;  // in order, `rows` each
  for (long long a = 0; a < m; ++a) {
    if (fate[a] < 0) { continue; }
    if (fate[a] == 0) {
      for (size_t r = 0; r < rows; ++r) { columns.push_back(column(a, r)); }
      continue;
    }
    const long long rj = joints[size_t(fate[a] - 1)], f = rj - pp;
    const double u = knotAt(rj);
    const double alpha = (u - knotAt(f)) / (knotAt(f + pp + 1) - knotAt(f));
    const double beta = (u - knotAt(f + 1)) / (knotAt(f + pp + 2) - knotAt(f + 1));
    if (!(alpha > 0) || !(beta < 1)) { return false; }
    for (size_t r = 0; r < rows; ++r) {
      const auto left = (column(f, r) - column(f - 1, r) * (1 - alpha)) / alpha;
      const auto right = (column(f + 1, r) - column(f + 2, r) * beta) / (1 - beta);
      columns.push_back((left + right) / 2);
    }
  }
  Geometry::DoubleVector knots;
  for (long long i = 0; i < m; ++i) {
    if (!gone[i]) { knots.push_back(t[i]); }
  }
  knots.push_back(t[m]);
  const long long left_m = static_cast<long long>(knots.size()) - 1;
  if (static_cast<long long>(columns.size()) != left_m * static_cast<long long>(rows)) { return false; }
  // Column number n of what is left starts at the knot n - shift: it is
  // makePeriodicRibbon's column n - shift + ceil(p / 2).
  Geometry::PointVector cpts(columns.size());
  for (long long n = 0; n < left_m; ++n) {
    const long long j = (((n - shift + turn) % left_m) + left_m) % left_m;
    for (size_t r = 0; r < rows; ++r) { cpts[size_t(j) * rows + r] = columns[size_t(n) * rows + r]; }
  }
  try {
    rib = SurfGBS::makePeriodicRibbon(p, knots, cpts, rows);
  } catch (const std::exception&) {
    return false;
  }
  return true;
}

bool closeRibbonC1(const SurfGBS::Ribbon& rib, SurfGBS::Ribbon& closed) {
  const size_t d = rib.basisU().degree();
  const size_t K = rib.numControlPoints()[0], rows = rib.numControlPoints()[1];
  const auto& U = rib.basisU().knots();
  // (Degree 1 has no C1 joint; and there must be an interior joint, or the
  // one span would be joined to itself.)
  if (d < 2 || rows < 1 || K < d + 2 || U.size() != K + d + 1) { return false; }
  if (rib.basisV().degree() + 1 != rows) { return false; }
  const double a = U[d], b = U[K];
  if (!(b > a) || U[0] != a || U[K + d] != b) { return false; }  // not clamped
  double scale = 0.0, gap = 0.0;
  for (size_t r = 0; r < rows; ++r) {
    gap = std::max(gap, (rib.controlPoint(0, r) - rib.controlPoint(K - 1, r)).norm());
    for (size_t c = 0; c < K; ++c) {
      scale = std::max(scale, (rib.controlPoint(c, r) - rib.controlPoint(0, 0)).norm());
    }
  }
  if (!(scale > 0) || !(gap <= 1e-9 * scale)) { return false; }
  // One period of knots: the seam `d - 1` times, the interior knots as
  // they are, the end of the period; and the columns but the seam's.
  const size_t m = K - 2;
  Geometry::DoubleVector knots(d - 1, 0.0);
  for (size_t i = d + 1; i < K; ++i) { knots.push_back((U[i] - a) / (b - a)); }
  knots.push_back(1.0);
  if (knots.size() != m + 1 || m < d) { return false; }
  // The clamped basis function of column c (2 <= c <= K - 3) has the knots
  // U[c .. c + d + 1], which are those of the period from its (c - 2)-th
  // on; the wrapped form (makePeriodicRibbon) gives its column j the knots
  // from the (j - ceil(d / 2))-th on. So column c is the wrapped form's
  // column c - 2 + ceil(d / 2), and the others follow around the loop.
  const size_t turn = (d + 1) / 2;  // ceil(d / 2)
  Geometry::PointVector cpts(m * rows);
  for (size_t c = 1; c <= K - 2; ++c) {
    const size_t j = (c + m * 2 - 2 + turn) % m;
    for (size_t r = 0; r < rows; ++r) { cpts[j * rows + r] = rib.controlPoint(c, r); }
  }
  SurfGBS::Ribbon candidate;
  try {
    candidate = SurfGBS::makePeriodicRibbon(d, knots, cpts, rows);
  } catch (const std::exception&) {
    return false;
  }
  // Proof, where there is one to be had: away from the spans at the seam
  // the closed ribbon is the given one.
  const double first = (U[d + 1] - a) / (b - a), last = (U[K - 1] - a) / (b - a);
  if (last > first) {
    double off = 0.0;
    const size_t samples = 4 * m + 3;
    for (size_t k = 0; k <= samples; ++k) {
      const double u = first + (last - first) * double(k) / double(samples);
      for (const double v : {0.0, 0.5, 1.0}) {
        off = std::max(off, (candidate.eval(u, v) - rib.eval(a + u * (b - a), v)).norm());
      }
    }
    if (!(off <= 1e-8 * scale)) { return false; }
  }
  closed = candidate;
  return true;
}

} // namespace

void SurfGBS::merge_smooth_corners() {
  // (The C2 form is the C1 form with its joints raised at the end, below.)
  const bool c1_merge = merge_continuity >= 1;
  auto new_ribbons = ribbons;
  // Inner loops that become one closed ribbon here (see below).
  std::vector<size_t> closed_loops;
  for(size_t loop = 0; loop < num_loops; ++loop) {
    // Not the loops that are one closed ribbon already, nor the inner loops
    // of the legacy C1 mode (merge_inner_c1), which are taken as they are.
    if (loop > 0 && (merge_inner_c1 || (loop < periodic_ribbon.size() && periodic_ribbon[loop]))) { continue; }
    // A loop that keeps a corner is not left with too few sides for the
    // local parameters: not with ONE (a side that is its own neighbour),
    // and a hole not with two either (a side whose two neighbours are one
    // side; the harmonic parameters of such a hole cannot be solved for).
    // If the merging ends so, it is done again with the last ribbon, then
    // the last two, kept as sides of their own -- joined smoothly to their
    // neighbours, as all of them are without merging. (A perimeter of two
    // sides stays as it is.)
    const std::vector<size_t> given_degrees = loop < input_deg_h.size() ? input_deg_h[loop] : std::vector<size_t>();
    for (size_t hold = 0; hold < 3; ++hold) {
    bool closed_now = false;
    if (loop < input_deg_h.size()) { input_deg_h[loop] = given_degrees; }  // (the first pass has merged them)
    // The input cross-degree of a merged side is that of its first
    // ribbon (as for the V basis); kept in step with new_ribbons. A
    // ribbon joining a side of another cross-degree is rescaled to it
    // (rescale_ribbon). With a requested cross-degree load_ribbons has
    // already rescaled every ribbon to that.
    const bool have_degrees = loop < input_deg_h.size() && input_deg_h[loop].size() == ribbons[loop].size();
    const auto resolved_degree = [](size_t given, const Ribbon& rib) {
      return given > 0 ? given : default_cross_degree(rib.numControlPoints()[1]);
    };
    std::vector<size_t> new_degrees;
    if (have_degrees) { new_degrees.push_back(input_deg_h[loop].front()); }
    new_ribbons[loop].clear();
    new_ribbons[loop].push_back(ribbons[loop].front());
    std::vector<size_t> num_merged_sides(1, 1);
    // The input ribbons of every merged side, in order (side_inputs).
    std::vector<std::vector<size_t> > groups(1, std::vector<size_t>(1, 0));
    // What can be merged: single Bezier spans in u, of one degree and one
    // set of rows -- the merged knots and columns are written down for
    // these. Any other ribbon stays a side of its own.
    const auto bezier = [](const Ribbon& rib) {
      return rib.numControlPoints()[0] == rib.basisU().degree() + 1;
    };
    const auto alike = [](const Ribbon& a, const Ribbon& b) {
      return a.basisU().degree() == b.basisU().degree() && a.numControlPoints()[1] == b.numControlPoints()[1] &&
             a.basisV().degree() == b.basisV().degree();
    };
    // Per side so far: it is made of such spans.
    std::vector<bool> spans(1, bezier(ribbons[loop].front()));
    for(size_t side = 1; side < num_sides[loop]; ++side) {
      const auto side_m1 = prev(loop, side);
      // const auto side_p1 = next(loop, side);
      const auto rib1 = new_ribbons[loop].back();
      auto rib2 = ribbons[loop][side];
      // Check angle between sides
      Geometry::VectorMatrix duv1, duv2;
      rib1.eval(1.0, 0.0, 1.0, duv1);
      rib2.eval(0.0, 0.0, 1.0, duv2);
      const double angle = std::acos(std::clamp(duv1[1][0].normalized() * duv2[1][0].normalized(), -1.0, 1.0)) * 180.0 / M_PI;
      // std::cout << "Loop " << loop << " sides " << side_m1 << " and " << side << " angle: "
      //  << angle << std::endl;
      const size_t deg_u1 = rib1.basisU().degree();
      const size_t deg_u2 = rib2.basisU().degree();
      const size_t deg_v = rib1.basisV().degree();
      if (angle < merge_angle_tolerance && deg_u1 != deg_u2) {
        // (Such a ribbon stays a side of its own.)
        std::cerr << "Error: Cannot merge ribbons with different degrees!" << std::endl;
      }
      if (angle < merge_angle_tolerance && deg_u1 == deg_u2 && side + hold < num_sides[loop] &&
          spans.back() && bezier(rib2) && alike(rib1, rib2)) {
        // Create new ribbon
        if (debug_outputs) std::cout << "Merging ribbons at loop " << loop << " sides " << side_m1 << " and " << side << std::endl;
        if (cross_degree == 0 && have_degrees) {
          rib2 = rescale_ribbon(rib2, resolved_degree(input_deg_h[loop][side], rib2),
                                resolved_degree(new_degrees.back(), rib1));
        }
        size_t num_segments = num_merged_sides.back() + 1;
        // (Ribbons of degree 1 have no C1 joint to make: their joint point stays, as in a C0
        // merge. Dropped, a polyline of such ribbons would be merged to its chord.)
        const bool c1_joint = c1_merge && deg_u1 >= 2;
        Geometry::DoubleVector knots_u, knots_v; // ToDo: Merging non-uniform knotvectors
        knots_u.insert(knots_u.end(), deg_u1 + 1, 0.0);
        for (size_t i = 1; i < num_segments; ++i) {
          knots_u.insert(knots_u.end(), deg_u1 - (c1_joint ? 1 : 0), i / double(num_segments));
        }
        knots_u.insert(knots_u.end(), deg_u1 + 1, 1.0);
        knots_v = rib1.basisV().knots();
        Geometry::PointVector cpts;
        for(size_t c = 0; c < rib1.numControlPoints().at(0) - (c1_joint ? 1 : 0); ++c) {
          for(size_t r = 0; r < rib1.numControlPoints().at(1); ++r) {
            cpts.push_back(rib1.controlPoint(c, r));
          }
        }
        for (size_t c = 1; c < rib2.numControlPoints().at(0); ++c) {
          for (size_t r = 0; r < rib2.numControlPoints().at(1); ++r) {
            cpts.push_back(rib2.controlPoint(c, r));
          }
        }
        Geometry::BSSurface new_rib(deg_u1, deg_v, knots_u, knots_v, cpts);
        new_ribbons[loop].back() = new_rib;
        ++num_merged_sides.back();
        groups.back().push_back(side);
      }
      else {
        new_ribbons[loop].push_back(ribbons[loop][side]);
        num_merged_sides.push_back(1);
        groups.push_back(std::vector<size_t>(1, side));
        spans.push_back(bezier(ribbons[loop][side]));
        if (have_degrees) { new_degrees.push_back(input_deg_h[loop][side]); }
      }
    }

    // In step with new_ribbons also if the block below bails out.
    if (have_degrees) { input_deg_h[loop] = new_degrees; }
    num_segments[loop] = num_merged_sides;
    if (loop < side_inputs.size()) { side_inputs[loop] = groups; }

    {// Merge last and first ribbons if needed
      size_t side = 0;
      const auto side_m1 = prev(loop, side);
      const auto rib1 = new_ribbons[loop].back();
      auto rib2 = new_ribbons[loop].front();
      // Check angle between sides
      Geometry::VectorMatrix duv1, duv2;
      rib1.eval(1.0, 0.0, 1.0, duv1);
      rib2.eval(0.0, 0.0, 1.0, duv2);
      const double angle = std::acos(std::clamp(duv1[1][0].normalized() * duv2[1][0].normalized(), -1.0, 1.0)) * 180.0 / M_PI;
      // std::cout << "Loop " << loop << " sides " << side_m1 << " and " << side << " angle: "
      //  << angle << std::endl;
      if (new_ribbons[loop].size() == 1) {
        // One ribbon is left, all around the loop: it is not merged with
        // itself. If it closes smoothly and the loop is a hole, it becomes
        // ONE closed ribbon, periodic in s, with no corner at all (the
        // perimeter cannot be one: it keeps its corner).
        Ribbon closed;
        if (loop > 0 && angle < merge_angle_tolerance && closeRibbon(rib1, closed, c1_merge && rib1.basisU().degree() >= 2)) {
          if (debug_outputs) std::cout << "Closing the ribbon of loop " << loop << std::endl;
          new_ribbons[loop].front() = closed;
          closed_loops.push_back(loop);
          closed_now = true;
        }
      }
      else if (angle < merge_angle_tolerance && hold == 0 && spans.front() && spans.back() && alike(rib1, rib2)) {
        // Create new ribbon
        const size_t deg_u1 = rib1.basisU().degree();
        const size_t deg_u2 = rib2.basisU().degree();
        const size_t deg_v = rib1.basisV().degree();
        if (deg_u1 != deg_u2) {
          std::cerr << "Error: Cannot merge ribbons with different degrees!" << std::endl;
          break;
        }
        else {
          if (debug_outputs) std::cout << "Merging ribbons at loop " << loop << " sides " << side_m1 << " and " << side << std::endl;
        }
        if (cross_degree == 0 && have_degrees) {
          // The merged side takes the cross-degree of its first ribbon,
          // which is the first of rib1.
          rib2 = rescale_ribbon(rib2, resolved_degree(new_degrees.front(), rib2),
                                resolved_degree(new_degrees.back(), rib1));
        }
        size_t num_segments = num_merged_sides.back() + num_merged_sides.front();
        const bool c1_joint = c1_merge && deg_u1 >= 2;  // (as above)
        Geometry::DoubleVector knots_u, knots_v; // ToDo: Merging non-uniform knotvectors
        knots_u.insert(knots_u.end(), deg_u1 + 1, 0.0);
        for (size_t i = 1; i < num_segments; ++i) {
          knots_u.insert(knots_u.end(), deg_u1 - (c1_joint ? 1 : 0), i / double(num_segments));
        }
        knots_u.insert(knots_u.end(), deg_u1 + 1, 1.0);
        knots_v = rib1.basisV().knots();
        Geometry::PointVector cpts;
        for (size_t c = 0; c < rib1.numControlPoints().at(0) - (c1_joint ? 1 : 0); ++c) {
          for (size_t r = 0; r < rib1.numControlPoints().at(1); ++r) {
            cpts.push_back(rib1.controlPoint(c, r));
          }
        }
        for (size_t c = 1; c < rib2.numControlPoints().at(0); ++c) {
          for (size_t r = 0; r < rib2.numControlPoints().at(1); ++r) {
            cpts.push_back(rib2.controlPoint(c, r));
          }
        }
        Geometry::BSSurface new_rib(deg_u1, deg_v, knots_u, knots_v, cpts);
        new_ribbons[loop].front() = new_rib;
        new_ribbons[loop].pop_back();
        num_merged_sides.front() += num_merged_sides.back();
        num_merged_sides.pop_back();
        groups.back().insert(groups.back().end(), groups.front().begin(), groups.front().end());
        groups.front() = groups.back();
        groups.pop_back();
        if (have_degrees) {
          new_degrees.front() = new_degrees.back();
          new_degrees.pop_back();
        }
      }
    }
    num_segments[loop] = num_merged_sides;
    if (have_degrees) { input_deg_h[loop] = new_degrees; }
    if (loop < side_inputs.size()) { side_inputs[loop] = groups; }
    const size_t left = new_ribbons[loop].size();
    // (Two sides of a perimeter: fine if the merging itself left them, each
    // with a corner at either end; not as what is left of one side.)
    const bool too_few = !closed_now && left < num_sides[loop] && (left == 1 || ((loop > 0 || hold > 0) && left == 2));
    if (!too_few) { break; }
    } // hold
  }
  if (merge_continuity >= 2) {
    // The joints of the merged sides, C1 so far, become C2: of the clamped
    // sides that were merged of several ribbons, and of the holes that
    // became one closed ribbon here (seam and all).
    for (size_t loop = 0; loop < new_ribbons.size(); ++loop) {
      const bool closed = std::find(closed_loops.begin(), closed_loops.end(), loop) != closed_loops.end();
      for (size_t side = 0; side < new_ribbons[loop].size(); ++side) {
        if (closed) {
          raisePeriodicJointsToC2(new_ribbons[loop][side]);
        } else if (loop < num_segments.size() && side < num_segments[loop].size() && num_segments[loop][side] > 1) {
          raiseJointsToC2(new_ribbons[loop][side]);
        }
      }
    }
  }
  ribbons = new_ribbons;
  if (periodic_ribbon.size() < ribbons.size()) { periodic_ribbon.resize(ribbons.size(), false); }
  for (size_t loop : closed_loops) { periodic_ribbon[loop] = true; }
  init_data();
}

void SurfGBS::compute_auto_h_widths(double turning_angle, double length_ratio)
{
  auto turning_angle_rad = turning_angle * M_PI / 180.0;
  for (size_t loop = 0; loop < num_loops; ++loop) {
    size_t num_sides = ribbons[loop].size();
    if (num_sides == 1 || loop >= 1) { continue; }
    for (size_t side = 0; side < num_sides; ++side) {
      size_t side_m1 = prev(loop, side);
      size_t side_p1 = next(loop, side);
      const auto& s = domain_boundary_curves[loop][side];
      auto s_m1 = domain_boundary_curves[loop][side_m1];
      //Reverse s_m1 to have same orientation
      s_m1 = SubCurve3D(s_m1.rbegin(), s_m1.rend());
      const auto& s_p1 = domain_boundary_curves[loop][side_p1];
      std::vector<double> lengths_m1, lengths_p1, lengths_i;
      GeomUtil::getEdgeLengths(s_m1, lengths_m1, false);
      GeomUtil::getEdgeLengths(s_p1, lengths_p1, false);
      GeomUtil::getEdgeLengths(s, lengths_i, false);
      double len_m1 = std::accumulate(lengths_m1.begin(), lengths_m1.end(), 0.0); // Summing up edge lengths
      double len_p1 = std::accumulate(lengths_p1.begin(), lengths_p1.end(), 0.0); // Summing up edge lengths
      double len_i = std::accumulate(lengths_i.begin(), lengths_i.end(), 0.0);
      // compute cumulative lenghts
      std::vector<double> cum_lengths_m1(1, 0.0);
      cum_lengths_m1.reserve(lengths_m1.size() + 1);
      std::vector<double> cum_lengths_p1(1, 0.0);
      cum_lengths_p1.reserve(lengths_p1.size() + 1);
      std::vector<double> cum_lengths_i(1, 0.0);
      cum_lengths_i.reserve(lengths_i.size() + 1);
      for (const auto& l : lengths_m1) { cum_lengths_m1.push_back(cum_lengths_m1.back() + l); }
      for (const auto& l : lengths_p1) { cum_lengths_p1.push_back(cum_lengths_p1.back() + l); }
      for (const auto& l : lengths_i) { cum_lengths_i.push_back(cum_lengths_i.back() + l); }

      // The width of the window that ends at sample jj of the neighbour
      // (counted from the shared corner), as a fraction of the
      // neighbour's curve PARAMETER: compute_harmonic_parameters compares
      // the widths against domain_boundary_params, which differ from arc
      // length fractions, considerably so on merged sides. Falls back to
      // the arc length fraction if the parameters are not available.
      const auto stop_width = [&](size_t nb, bool prev_side, size_t jj,
                                  double arc_fraction) {
        if (loop >= domain_boundary_params.size() ||
            nb >= domain_boundary_params[loop].size()) {
          return arc_fraction;
        }
        const auto& params = domain_boundary_params[loop][nb];
        const size_t n = domain_boundary_curves[loop][nb].size();
        if (params.size() != n || jj >= n) { return arc_fraction; }
        if (!prev_side) {
          // Kept samples satisfy t <= width: the stop sample is included.
          return std::min(1.0, params[jj]);
        }
        // The previous side runs towards the corner; kept samples satisfy
        // t > 1 - width. Rounding in 1 - (1 - t) must not decide whether
        // the stop sample is kept, so the width is nudged to include it,
        // as on the next side.
        const double t = params[n - 1 - jj];
        double w = 1.0 - t;
        while (w < 1.0 && 1.0 - w >= t) { w = std::nextafter(w, 2.0); }
        return std::min(1.0, w);
      };

      // Now compute h_widths based on length ratio and turning angle.
      // Merged (multi-segment) neighbours are measured like any other.
      // (With restrict_params these widths are replaced by the knot
      // spans of the neighbours: set_knot_span_h_widths.)
      for(size_t ii = 0; ii < h_widths[loop][side].size(); ++ii) {
        h_widths[loop][side][ii] = 1.0; // Reset to max
        
        if(ii == 0) {
          // side - 1
          double max_ratio = 0.0;
          for (size_t jj = 1; jj < cum_lengths_m1.size(); ++jj) {
            double l_m1 = cum_lengths_m1[jj];
            
            double ratio = l_m1 / len_i;
            max_ratio = std::max(ratio, max_ratio);
            if (ratio >= length_ratio) {
              h_widths[loop][side][ii] = std::min(h_widths[loop][side][ii], stop_width(side_m1, true, jj, l_m1 / len_m1));
              break;
            }
          }

          double max_angle = 0.0;
          auto t_0 = (s_m1[1] - s_m1[0]).normalized();
          for(size_t jj = 1; jj < s_m1.size(); ++jj) {
            auto t_i = (s_m1[jj] - s_m1[0]).normalized();
            double angle = std::abs(GeomUtil::getAngle(t_0, t_i));
            max_angle = std::max(angle, max_angle);
            if (angle >= turning_angle_rad) {
              h_widths[loop][side][ii] = std::min(h_widths[loop][side][ii], stop_width(side_m1, true, jj, cum_lengths_m1[jj] / len_m1));
              break;
            }
          }
        }
        else if (ii == 1) {
          // side + 1
          double max_ratio = 0.0;
          for (size_t jj = 1; jj < cum_lengths_p1.size(); ++jj) {
            double l_p1 = cum_lengths_p1[jj];
            double ratio = l_p1 / len_i;
            max_ratio = std::max(ratio, max_ratio);
            if (ratio >= length_ratio) {
              h_widths[loop][side][ii] = std::min(h_widths[loop][side][ii], stop_width(side_p1, false, jj, cum_lengths_p1[jj] / len_p1));
              break;
            }
          }

          double max_angle = 0.0;
          auto t_0 = (s_p1[1] - s_p1[0]).normalized();
          for(size_t jj = 1; jj < s_p1.size(); ++jj) {
            auto t_i = (s_p1[jj] - s_p1[0]).normalized();
            double angle = std::abs(GeomUtil::getAngle(t_0, t_i));
            max_angle = std::max(angle, max_angle);
            if (angle >= turning_angle_rad) {
              h_widths[loop][side][ii] = std::min(h_widths[loop][side][ii], stop_width(side_p1, false, jj, cum_lengths_p1[jj] / len_p1));
              break;
            }
          }
        }
      }
    }
  }

  // Report the found widths (library diagnostic convention: gated by
  // debug_outputs). Only sides with a genuine window are listed.
  if (debug_outputs) {
    std::cout << "auto h-widths (turning " << turning_angle
              << " deg, ratio " << length_ratio << ", use_h_widths "
              << (use_h_widths ? "on" : "off") << "):" << std::endl;
    size_t windowed = 0;
    for (size_t loop = 0; loop < num_loops; ++loop) {
      for (size_t side = 0; side < h_widths[loop].size(); ++side) {
        const auto& hw = h_widths[loop][side];
        if (hw[0] < 1.0 || hw[1] < 1.0) {
          ++windowed;
          std::cout << "  loop " << loop << " side " << side
                    << ": prev " << hw[0] << ", next " << hw[1]
                    << std::endl;
        }
      }
    }
    if (windowed == 0) {
      std::cout << "  all sides at full width" << std::endl;
    }
    else {
      std::cout << "  " << windowed << " side(s) windowed" << std::endl;
    }
  }
}

inline size_t circular_index(size_t i, int offset, size_t n) {
  return (i + n + (offset % static_cast<int>(n))) % n;
}

size_t SurfGBS::prev(size_t loop, size_t side) const {
  return circular_index(side, -1, num_sides[loop]);
}

size_t SurfGBS::next(size_t loop, size_t side) const {
  return circular_index(side, +1, num_sides[loop]);
}
