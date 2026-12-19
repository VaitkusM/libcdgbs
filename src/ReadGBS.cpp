#include "libcdgbs/SurfGBS.hpp"
#include "ReadUtil.hpp"
#include <algorithm>
#include <string>
#include <vector>

using namespace libcdgbs;

// See doc/format_specs/gbs_format.txt. Nothing is changed unless the whole
// file can be read (ReadUtil.hpp).
bool SurfGBS::readGBS(const std::string& filename, const InputParams& params)
{
  read_util::Input in(filename, "gbs");
  if (!in.opened()) { return false; }

  // Settings that are not used.
  int cw_type = 0, dom_type = 0;
  double par_dil = 0.0, dom_tol = 0.0;
  if (!in.integer(cw_type, "the central weight type") || !in.integer(dom_type, "the domain type") ||
      !in.number(par_dil, "the parameter dilation") || !in.number(dom_tol, "the domain tolerance")) {
    return false;
  }

  size_t side_count = 0;
  if (!in.count(side_count, 1, "the number of sides")) { return false; }   // <# of ribbons>

  Geometry::Point3D ccp;
  if (!in.point(ccp, "the central control point")) { return false; }       // <ccp_x> <ccp_y> <ccp_z>

  // The trailer (after all sides; see gbs_format.txt) can flag the
  // LAST layer of a side as a "Ribbon CP" row that is NOT part of the
  // blend surface, so the sides must be buffered before the ribbons
  // are constructed:
  //   #
  //   <RibCP weight> x n
  //   <RibCP flag (0/1)> x n
  //   <curve res> <mesh res> <harmonic levels>   (ignored)
  struct RawSide {
    size_t degU = 3;
    size_t degH = 0; // Bezier cross-degree of the blend functions (0: not given)
    size_t layers = 1;
    size_t columns = 0;
    Geometry::DoubleVector knotsU;
    Geometry::PointVector pts; // pts[column * layers + layer]
  };
  std::vector<RawSide> raw(side_count);

  for (size_t side = 0; side < side_count; ++side) {
    RawSide& r = raw[side];
    // Spec order (gbs_format.txt): s-degree, h-degree, layer count.
    // The s-degree is the U (along-boundary) degree; the vertical
    // degree of the ribbon surface follows the layer count, and the
    // h-degree is the cross-degree of the blend functions.
    long long degH = 0;
    if (!in.count(r.degU, 1, "the s-degree of a side") ||
        !in.integer(degH, -read_util::max_cross_degree, read_util::max_cross_degree, "the h-degree of a side") ||
        !in.count(r.layers, 1, "the number of layers of a side")) {
      return false;
    }
    r.degH = degH > 0 ? size_t(degH) : 0;

    // the knot vector in U: the next line
    if (!in.line(r.knotsU, "the knot vector of a side") || !read_util::sideKnots(in, r.knotsU, r.degU, r.columns)) {
      return false;
    }

    // the layers, each with as many control points as the knots define
    if (!in.grid(r.pts, r.layers, r.columns)) { return false; }
  }

  // Optional trailer: '#', RibCP weights, RibCP flags. A flagged
  // side's last layer is dropped (Ribbon CPs ignored for now). A trailer
  // that is not complete is ignored as a whole.
  std::vector<int> ribbon_cp(side_count, 0);
  {
    std::istream& rest = in.stream();
    std::string marker;
    if (rest >> marker && marker == "#") {
      std::vector<double> ribcp_weights(side_count, 1.0);
      bool ok = true;
      for (size_t i = 0; ok && i < side_count; ++i)
        ok = bool(rest >> ribcp_weights[i]);
      for (size_t i = 0; ok && i < side_count; ++i)
        ok = bool(rest >> ribbon_cp[i]);
      if (!ok)
        std::fill(ribbon_cp.begin(), ribbon_cp.end(), 0);
    }
  }

  std::vector<std::vector<Ribbon> > file_ribbons(1);
  std::vector<std::vector<size_t> > cross_degrees(1);
  for (size_t side = 0; side < side_count; ++side) {
    const RawSide& r = raw[side];
    cross_degrees[0].push_back(r.degH);
    const size_t rows = std::max<size_t>(1, r.layers - (ribbon_cp[side] ? 1 : 0));
    const size_t degV = rows - 1;

    Geometry::PointVector ctrl(r.columns * rows);
    for (size_t i = 0; i < rows; ++i)
      for (size_t j = 0; j < r.columns; ++j) {
        ctrl[j * rows + i] = r.pts[j * r.layers + i];
      }

    file_ribbons[0].emplace_back(r.degU, degV, r.knotsU, read_util::bezierKnots(degV), ctrl);
  }

  const Eigen::Vector3d central_cp(ccp[0], ccp[1], ccp[2]);
  return load_ribbons(file_ribbons, params, cross_degrees, &central_cp);
}
