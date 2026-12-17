#include "libcdgbs/SurfGBS.hpp"
#include <fstream>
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
bool SurfGBS::readNGBS(const std::string& filename, const InputParams& params)
{
  std::ifstream in(filename);
  if (!in) {
    std::cerr << "Cannot open file\n";
    return false;
  }

  // Read in first line starting with #
  std::string line;
  std::getline(in, line);

  int dom_type;
  double dom_res, bd_res;
  in >> dom_type >> dom_res >> bd_res;

  int autohs;
  double ahsa, ahsr;
  in >> autohs >> ahsa >> ahsr;

  int mu, cvmode;
  in >> mu >> cvmode;

  in >> num_loops;
  ribbons.resize(num_loops);
  num_sides.resize(num_loops);
  num_rows.resize(num_loops);
  num_cols.resize(num_loops);
  std::vector<std::vector<size_t>> cross_degrees(num_loops); // h-degree of each side
  std::vector<std::vector<RibbonScalars>> file_scalars(num_loops); // per input ribbon
  std::vector<std::vector<std::vector<ControlVector>>> file_cvs(num_loops);
  for (size_t loop = 0; loop < num_loops; ++loop) {
    in >> num_sides[loop];
    num_rows[loop].resize(num_sides[loop]);
    num_cols[loop].resize(num_sides[loop]);
    for (size_t side = 0; side < num_sides[loop]; ++side) {
      int degH, degS, nLayers;
      in >> degS >> degH >> nLayers;
      // Bezier cross-degree of the blend functions of this side
      cross_degrees[loop].push_back(degH > 0 ? size_t(degH) : 0);
      int degV = nLayers - 1;   // vertical degree
      int degU = degS;          // horizontal degree

      // read full knot‐vector line for U
      in.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
      std::string knotLine;
      std::getline(in, knotLine);
      std::istringstream ksi(knotLine);
      Geometry::DoubleVector knotsU{
          std::istream_iterator<double>(ksi),
          std::istream_iterator<double>()
      };

      // read h-splits
      double hsl, hsr;
      in >> hsl >> hsr;

      // build a uniform, clamped knot‐vector in V
      Geometry::DoubleVector knotsV;
      knotsV.insert(knotsV.end(), degV + 1, 0.0);
      knotsV.insert(knotsV.end(), degV + 1, 1.0);

      // compute control‐point counts
      num_cols[loop][side] = knotsU.size() - degU - 1;
      num_rows[loop][side] = nLayers;

      // read the (nCtrlV × nCtrlU) grid of 3D points
      Geometry::PointVector ctrl;
      ctrl.resize(num_cols[loop][side] * num_rows[loop][side]);
      for (size_t i = 0; i < num_rows[loop][side]; ++i) {
        for (size_t j = 0; j < num_cols[loop][side]; ++j) {
          double x, y, z;
          in >> x >> y >> z;
          ctrl[j * num_rows[loop][side] + i] = { x, y, z };
        }
      }

      // construct & store the B‑spline surface
      ribbons[loop].emplace_back(degU, degV, knotsU, knotsV, ctrl);

      // Ribbon CPs
      int rcp_n, rcp_deg;
      double rcp_w;
      in >> rcp_n >> rcp_w >> rcp_deg;
      if(rcp_n > 0) {
        std::vector<Eigen::Vector3d> rcp(rcp_n);
        for (size_t i = 0; i < rcp_n; ++i) {
          double x, y, z;
          in >> x >> y >> z;
          rcp[i] = { x, y, z };
        }
      }

      // alpha-beta splines
      int alpha_deg, beta_deg;
      in >> alpha_deg; beta_deg = alpha_deg;
      // read full knot‐vector line for alpha
      in.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
      knotLine.clear();
      std::getline(in, knotLine);
      ksi = std::istringstream(knotLine);
      Geometry::DoubleVector alpha_knots{
          std::istream_iterator<double>(ksi),
          std::istream_iterator<double>()
      };

      if (!in || alpha_deg < 0 || alpha_knots.size() < static_cast<size_t>(alpha_deg) + 2) {
        std::cerr << "Error: the alpha/beta functions of loop " << loop << " side " << side
                  << " cannot be read\n";
        return false;
      }
      auto alpha_ncp = alpha_knots.size() - alpha_deg - 1;
      std::vector<double> alpha_cps(alpha_ncp), beta_cps(alpha_ncp);
      for (size_t i = 0; i < alpha_ncp; ++i) {
        double alpha, beta, zero;
        in >> alpha >> beta >> zero;
        alpha_cps[i] = alpha;
        beta_cps[i] = beta;
      }
      RibbonScalars scalars;
      scalars.degree = static_cast<size_t>(alpha_deg);
      scalars.knots = alpha_knots;
      scalars.alpha = alpha_cps;
      scalars.beta = beta_cps;
      file_scalars[loop].push_back(scalars);

      // Control Vectors
      int cv_n = 0;
      in >> cv_n;
      file_cvs[loop].emplace_back();
      for (int i = 0; i < cv_n; ++i) {
        double u, x, y, z;
        in >> u >> x >> y >> z;
        ControlVector cv;
        cv.s = u;
        cv.vector = Geometry::Vector3D(x, y, z);
        file_cvs[loop].back().push_back(cv);
      }
      if (!in) {
        std::cerr << "Error: unexpected end of loop " << loop << " side " << side << "\n";
        return false;
      }
    }
  }

  load_ribbons(ribbons, params, cross_degrees);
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