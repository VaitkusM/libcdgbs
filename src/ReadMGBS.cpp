#include "libcdgbs/SurfGBS.hpp"
#include "ReadUtil.hpp"
#include <string>
#include <vector>
#include <array>
#include <algorithm>
#include <iterator>
#include <limits>
#include <stdexcept>

using namespace libcdgbs;

// See doc/format_specs/mgbs_format.txt. Nothing is changed unless the whole
// file can be read (ReadUtil.hpp).
bool SurfGBS::readMGBS(const std::string& filename, const InputParams& params)
{
  read_util::Input in(filename, "mgbs");
  if (!in.opened()) { return false; }

  size_t loop_count = 0;
  if (!in.count(loop_count, 1, "the number of loops")) { return false; }   // <# of loops>
  std::vector<std::vector<Ribbon> > file_ribbons(loop_count);
  std::vector<bool> periodic_loops(loop_count, false); // closed-ribbon loops
  std::vector<std::vector<size_t> > cross_degrees(loop_count); // h-degree of each side
  for (size_t loop = 0; loop < loop_count; ++loop) {
    size_t side_count = 0;
    if (!in.count(side_count, 1, "the number of sides of a loop")) { return false; }
    for (size_t side = 0; side < side_count; ++side) {
      // degH is the Bezier cross-degree of the blend functions (used
      // unless InputParams::cross_degree overrides it; 0: not given); the
      // ribbon surface itself has the V degree of its layers.
      long long degH = 0;
      size_t degU = 0, layers = 0;
      int zero = 0;
      if (!in.integer(degH, -read_util::max_cross_degree, read_util::max_cross_degree, "the h-degree of a side") ||
          !in.count(degU, 1, "the s-degree of a side") ||
          !in.count(layers, 1, "the number of layers of a side") ||
          !in.integer(zero, "the fourth number of a side header")) {
        return false;
      }
      cross_degrees[loop].push_back(degH > 0 ? size_t(degH) : 0);
      const size_t degV = layers - 1; // vertical degree
      const int nLayers = static_cast<int>(layers);

      // the knot vector in U: the next line
      Geometry::DoubleVector knotsU;
      if (!in.line(knotsU, "the knot vector of a side")) { return false; }

      // A closed (periodic) ribbon is recognized by its knot line: K
      // increasing knots without the degU + 1 equal leading knots of a
      // clamped ribbon. It carries K points per layer, the last one
      // repeating the first, i.e. K - 1 distinct control columns on a
      // period of K - 1 knot spans (convention: SurfGBS::makePeriodicRibbon).
      bool clamped = knotsU.size() > degU;
      for (size_t k = 1; clamped && k <= degU; ++k) {
        clamped = (knotsU[k] == knotsU[0]);
      }
      if (!clamped) {
        const size_t count = knotsU.size(); // points per layer in the file
        if (loop == 0 || side_count != 1 || count < 4) {
          return in.failLine("unclamped knots are only valid for a closed ribbon, which must "
                             "be the single side of an inner loop (>= 3 control columns)");
        }
        Geometry::PointVector file_points;
        if (!in.grid(file_points, layers, count)) { return false; }
        // The repeated last column must close the ribbon.
        double scale = 0.0, gap = 0.0;
        for (int i = 0; i < nLayers; ++i) {
          gap = std::max(gap, (file_points[(count - 1) * nLayers + i] - file_points[i]).norm());
          for (size_t j = 0; j < count; ++j) {
            scale = std::max(scale, (file_points[j * nLayers + i] - file_points[0]).norm());
          }
        }
        if (gap > 1e-6 * scale) {
          return in.fail("a closed ribbon's last control column must repeat the first");
        }
        file_points.resize((count - 1) * nLayers); // drop the repeated column
        try {
          file_ribbons[loop].push_back(makePeriodicRibbon(degU, knotsU, file_points, nLayers));
        }
        catch (const std::invalid_argument& e) {
          return in.fail(e.what());
        }
        periodic_loops[loop] = true;
        continue;
      }

      // the layers, each with as many control points as the knots define
      size_t columns = 0;
      Geometry::PointVector ctrl;
      if (!read_util::sideKnots(in, knotsU, degU, columns) || !in.grid(ctrl, layers, columns)) { return false; }

      // construct & store the B-spline surface
      file_ribbons[loop].emplace_back(degU, degV, knotsU, read_util::bezierKnots(degV), ctrl);
    }
  }

  // The two resolutions that end the file (not used, but required).
  int sideRes = 0, meshRes = 0;
  if (!in.integer(sideRes, "the side resolution") || !in.integer(meshRes, "the mesh resolution")) {
    return false;
  }

  return load_ribbons(file_ribbons, params, cross_degrees, nullptr, periodic_loops);
}
