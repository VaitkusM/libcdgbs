#include "libcdgbs/SurfGBS.hpp"
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <array>
#include <algorithm>
#include <iterator>
#include <limits>
#include <stdexcept>

using namespace libcdgbs;

bool SurfGBS::readMGBS(const std::string& filename, const InputParams& params)
{
  std::ifstream in(filename);
  if (!in) {
    std::cerr << "Cannot open file\n";
    return false;
  }

  std::vector<std::vector<Ribbon> > ribbons;
  size_t num_loops;
  std::vector<size_t> num_sides;
  std::vector<std::vector<size_t>> num_rows;
  std::vector<std::vector<size_t>> num_cols;
  std::vector<std::vector<size_t>> cross_degrees; // h-degree of each side

  ribbons.clear();
  num_sides.clear();
  num_rows.clear();
  num_cols.clear();

  in >> num_loops;                          // <# of loops>
  ribbons.resize(num_loops);
  std::vector<bool> periodic_loops(num_loops, false); // closed-ribbon loops
  num_sides.resize(num_loops);
  num_rows.resize(num_loops);
  num_cols.resize(num_loops);
  cross_degrees.resize(num_loops);
  for (size_t loop = 0; loop < num_loops; ++loop) {
    in >> num_sides[loop];                // <# of ribbons in loop li>
    num_rows[loop].resize(num_sides[loop]);
    num_cols[loop].resize(num_sides[loop]);
    for (size_t side = 0; side < num_sides[loop]; ++side) {
      int degH, degS, nLayers, zero;
      in >> degH >> degS >> nLayers >> zero;
      // degH is the Bezier cross-degree of the blend functions (used
      // unless InputParams::cross_degree overrides it); the ribbon
      // surface itself has the V degree of its layers.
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

      // A closed (periodic) ribbon is recognized by its knot line: K
      // increasing knots without the degU + 1 equal leading knots of a
      // clamped ribbon. It carries K points per layer, the last one
      // repeating the first, i.e. K - 1 distinct control columns on a
      // period of K - 1 knot spans (convention: SurfGBS::makePeriodicRibbon).
      bool clamped = knotsU.size() > static_cast<size_t>(degU);
      for (int k = 1; clamped && k <= degU; ++k) {
        clamped = (knotsU[k] == knotsU[0]);
      }
      if (!clamped) {
        const size_t count = knotsU.size(); // points per layer in the file
        if (loop == 0 || num_sides[loop] != 1 || count < 4 || nLayers < 1) {
          std::cerr << "Error: unclamped knots are only valid for a closed ribbon, which must "
                    << "be the single side of an inner loop (>= 3 control columns)\n";
          return false;
        }
        Geometry::PointVector file_points(count * nLayers);
        for (int i = 0; i < nLayers; ++i) {
          for (size_t j = 0; j < count; ++j) {
            double x, y, z;
            if (!(in >> x >> y >> z)) {
              std::cerr << "Error: unexpected end of a closed ribbon's control points\n";
              return false;
            }
            file_points[j * nLayers + i] = {x, y, z};
          }
        }
        // The repeated last column must close the ribbon.
        double scale = 0.0, gap = 0.0;
        for (int i = 0; i < nLayers; ++i) {
          gap = std::max(gap, (file_points[(count - 1) * nLayers + i] - file_points[i]).norm());
          for (size_t j = 0; j < count; ++j) {
            scale = std::max(scale, (file_points[j * nLayers + i] - file_points[0]).norm());
          }
        }
        if (gap > 1e-6 * scale) {
          std::cerr << "Error: a closed ribbon's last control column must repeat the first\n";
          return false;
        }
        file_points.resize((count - 1) * nLayers); // drop the repeated column
        try {
          ribbons[loop].push_back(makePeriodicRibbon(degU, knotsU, file_points, nLayers));
        }
        catch (const std::invalid_argument& e) {
          std::cerr << "Error: " << e.what() << "\n";
          return false;
        }
        num_cols[loop][side] = ribbons[loop].back().numControlPoints()[0];
        num_rows[loop][side] = nLayers;
        periodic_loops[loop] = true;
        continue;
      }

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
          ctrl[j*num_rows[loop][side] + i] = {x, y, z};
        }
      }

      // construct & store the B‑spline surface
      ribbons[loop].emplace_back(degU, degV, knotsU, knotsV, ctrl);
    }
  }

  int sideRes, meshRes;
  // read the last two ints
  if (!(in >> sideRes >> meshRes)) {
    std::cerr << "Missing side/mesh resolution\n";
    return false;
  }

  return load_ribbons(ribbons, params, cross_degrees, nullptr, periodic_loops);
}