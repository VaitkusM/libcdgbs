#include "libcdgbs/SurfGBS.hpp"
#include "ReadUtil.hpp"
#include <string>
#include <vector>

using namespace libcdgbs;

// See doc/format_specs/cgb_format.txt. Nothing is changed unless the whole
// file can be read (ReadUtil.hpp).
bool SurfGBS::readCGB(const std::string& filename, const InputParams& params)
{
  read_util::Input in(filename, "cgb");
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

  std::vector<std::vector<Ribbon> > file_ribbons(1);
  // A generalized Bezier ribbon is blended with its own degree in both
  // directions: the cross-degree of a side is its degree.
  std::vector<std::vector<size_t> > cross_degrees(1);
  for (size_t side = 0; side < side_count; ++side) {
    size_t degU = 0, layers = 0;
    if (!in.count(degU, 1, "the degree of a side") || !in.count(layers, 1, "the number of layers of a side")) {
      return false;
    }
    const size_t degV = layers - 1; // vertical degree

    // the layers, each with degU + 1 control points
    Geometry::PointVector ctrl;
    if (!in.grid(ctrl, layers, degU + 1)) { return false; }

    // construct & store the B-spline surface
    file_ribbons[0].emplace_back(degU, degV, read_util::bezierKnots(degU), read_util::bezierKnots(degV), ctrl);
    cross_degrees[0].push_back(degU);
  }

  // (The multipliers that follow the sides are not used, and not read.)

  const Eigen::Vector3d central_cp(ccp[0], ccp[1], ccp[2]);
  return load_ribbons(file_ribbons, params, cross_degrees, &central_cp);
}
