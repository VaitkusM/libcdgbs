#include "libcdgbs/SurfGBS.hpp"
#include "ReadUtil.hpp"
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <array>
#include <iterator>
#include <limits>

using namespace libcdgbs;

// The ribbons of an .ngbs file are direction blends (ConstrainedRibbon.hpp):
// every ribbon comes with its scalar functions alpha and beta, which give
// the cross derivative alpha D + beta R_s, D being that of the stored
// ribbon. Scalars other than alpha = 1, beta = 0 become the constraints of
// the sides and are applied in the form InputParams::constraint_form. The
// "control vector mode" and the list of control vectors are kept
// (input_control_vector_mode, input_control_vectors) but not interpreted.
// Nothing is changed unless the whole file can be read (ReadUtil.hpp).
bool SurfGBS::readNGBS(const std::string& filename, const InputParams& params)
{
  read_util::Input in(filename, "ngbs");
  if (!in.opened()) { return false; }

  // The first line is a comment (starting with #).
  if (!in.skipLine("the comment line")) { return false; }

  // Settings that are not used, except for the control vector mode.
  int dom_type = 0, autohs = 0, mu = 0, cvmode = 0;
  double dom_res = 0.0, bd_res = 0.0, ahsa = 0.0, ahsr = 0.0;
  if (!in.integer(dom_type, "the domain type") || !in.number(dom_res, "the domain resolution") ||
      !in.number(bd_res, "the boundary resolution") || !in.integer(autohs, "the h-split flag") ||
      !in.number(ahsa, "the h-split angle") || !in.number(ahsr, "the h-split ratio") ||
      !in.integer(mu, "the mu type") || !in.integer(cvmode, "the control vector mode")) {
    return false;
  }

  size_t loop_count = 0;
  if (!in.count(loop_count, 1, "the number of loops")) { return false; }
  std::vector<std::vector<Ribbon> > file_ribbons(loop_count);
  std::vector<std::vector<size_t> > cross_degrees(loop_count); // h-degree of each side
  std::vector<std::vector<RibbonScalars> > file_scalars(loop_count); // per input ribbon
  std::vector<std::vector<std::vector<ControlVector> > > file_cvs(loop_count);
  for (size_t loop = 0; loop < loop_count; ++loop) {
    size_t side_count = 0;
    if (!in.count(side_count, 1, "the number of sides of a loop")) { return false; }
    for (size_t side = 0; side < side_count; ++side) {
      size_t degU = 0, layers = 0;
      long long degH = 0;
      if (!in.count(degU, 1, "the s-degree of a side") ||
          !in.integer(degH, -read_util::max_cross_degree, read_util::max_cross_degree, "the h-degree of a side") ||
          !in.count(layers, 1, "the number of layers of a side")) {
        return false;
      }
      // Bezier cross-degree of the blend functions of this side (0: not given)
      cross_degrees[loop].push_back(degH > 0 ? size_t(degH) : 0);
      const size_t degV = layers - 1; // vertical degree

      // the knot vector in U: the next line
      Geometry::DoubleVector knotsU;
      size_t columns = 0;
      if (!in.line(knotsU, "the knot vector of a side") || !read_util::sideKnots(in, knotsU, degU, columns)) {
        return false;
      }

      // h-splits (not used)
      double hsl = 0.0, hsr = 0.0;
      if (!in.number(hsl, "an h-split") || !in.number(hsr, "an h-split")) { return false; }

      // the layers, each with as many control points as the knots define
      Geometry::PointVector ctrl;
      if (!in.grid(ctrl, layers, columns)) { return false; }

      // construct & store the B-spline surface
      file_ribbons[loop].emplace_back(degU, degV, knotsU, read_util::bezierKnots(degV), ctrl);

      // Ribbon CPs (not used)
      int rcp_n = 0, rcp_deg = 0;
      double rcp_w = 0.0;
      if (!in.integer(rcp_n, "the number of ribbon control points") || !in.number(rcp_w, "the ribbon control point weight") ||
          !in.integer(rcp_deg, "the ribbon control point degree")) {
        return false;
      }
      for (int i = 0; i < rcp_n; ++i) {
        Geometry::Point3D unused;
        if (!in.point(unused, "a ribbon control point")) { return false; }
      }

      // alpha-beta splines
      int alpha_deg = 0;
      if (!in.integer(alpha_deg, "the degree of the alpha/beta functions")) { return false; }
      // the knot vector of alpha and beta: the next line
      Geometry::DoubleVector alpha_knots;
      if (!in.line(alpha_knots, "the knot vector of the alpha/beta functions")) { return false; }
      if (alpha_deg < 0 || alpha_knots.size() < static_cast<size_t>(alpha_deg) + 2) {
        std::ostringstream text;
        text << "the alpha/beta functions of loop " << loop << " side " << side << " cannot be read: degree "
             << alpha_deg << " with " << alpha_knots.size() << " knots";
        return in.failLine(text.str());
      }
      const size_t alpha_ncp = alpha_knots.size() - alpha_deg - 1;
      std::vector<double> alpha_cps(alpha_ncp), beta_cps(alpha_ncp);
      for (size_t i = 0; i < alpha_ncp; ++i) {
        double zero = 0.0;
        if (!in.number(alpha_cps[i], "an alpha coefficient") || !in.number(beta_cps[i], "a beta coefficient") ||
            !in.number(zero, "the third number of an alpha/beta coefficient")) {
          return false;
        }
      }
      RibbonScalars scalars;
      scalars.degree = static_cast<size_t>(alpha_deg);
      scalars.knots = alpha_knots;
      scalars.alpha = alpha_cps;
      scalars.beta = beta_cps;
      file_scalars[loop].push_back(scalars);

      // Control Vectors
      int cv_n = 0;
      if (!in.integer(cv_n, "the number of control vectors")) { return false; }
      file_cvs[loop].emplace_back();
      for (int i = 0; i < cv_n; ++i) {
        double u = 0.0;
        Geometry::Point3D v;
        if (!in.number(u, "the parameter of a control vector") || !in.point(v, "a control vector")) { return false; }
        ControlVector cv;
        cv.s = u;
        cv.vector = Geometry::Vector3D(v[0], v[1], v[2]);
        file_cvs[loop].back().push_back(cv);
      }
    }
  }

  // (The interior control points that may follow are not read.)

  if (!load_ribbons(file_ribbons, params, cross_degrees)) { return false; }
  input_control_vector_mode = cvmode;
  input_control_vectors = file_cvs;

  // The scalars of the sides: those of the single input ribbon, or, where
  // smooth corners were merged, those of the pieces joined.
  bool constrained = false;
  for (size_t loop = 0; loop < num_loops && loop < side_inputs.size(); ++loop) {
    for (size_t side = 0; side < num_sides[loop] && side < side_inputs[loop].size(); ++side) {
      std::vector<RibbonScalars> pieces;
      bool identity = true;
      for (size_t input : side_inputs[loop][side]) {
        if (input < file_scalars[loop].size()) {
          pieces.push_back(file_scalars[loop][input]);
          identity = identity && pieces.back().isIdentity();
        }
      }
      if (identity || pieces.empty()) { continue; } // the stored ribbon as it is
      RibbonScalars scalars = pieces.front();
      std::string problem;
      if (pieces.size() > 1 && closed_side(loop)) {
        // (The joined functions would have to be periodic: not done.)
        problem = "the alpha/beta functions of ribbons merged into a closed side are not joined";
      }
      else if (pieces.size() > 1 && !joinScalars(pieces, scalars)) {
        problem = "the alpha/beta functions of its merged ribbons cannot be joined "
                  "(functions of one degree are needed)";
      }
      if (problem.empty() && set_constraint(loop, side, scalars, &problem)) {
        constrained = true;
      }
      else {
        std::cerr << "Warning: " << problem << "; the side keeps its stored ribbon" << std::endl;
      }
    }
  }
  if (constrained) {
    std::string problem;
    if (!apply_constraints(&problem)) {
      std::cerr << "Warning: constrained ribbons: " << problem << std::endl;
    }
  }

  return true;
}