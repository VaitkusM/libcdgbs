#include "libcdgbs/SurfGBS.hpp"
#include "ReadUtil.hpp"
#include <string>
#include <vector>

using namespace libcdgbs;

// See doc/format_specs/gbp_format.txt. Nothing is changed unless the whole
// file can be read (ReadUtil.hpp).
bool SurfGBS::readGBP(const std::string& filename, const InputParams& params)
{
  read_util::Input in(filename, "gbp");
  if (!in.opened()) { return false; }

  size_t side_count = 0, du = 0;
  if (!in.count(side_count, 1, "the number of sides") || !in.count(du, 1, "the degree")) { return false; }

  Geometry::Point3D ccp;
  if (!in.point(ccp, "the central control point")) { return false; }   // <ccp_x> <ccp_y> <ccp_z>

  const size_t nl = (du + 1) / 2;
  const size_t dv = nl - 1;
  const size_t nc = du + 1;
  // The control net has side_count * (1 + du / 2) * nl points.
  if (!in.holds(side_count, 1 + du / 2) || !in.holds(side_count * (1 + du / 2), nl)) {
    return in.fail("a patch of this degree and number of sides has more control points than the file can hold");
  }
  const size_t ncp = side_count * (1 + du / 2) * nl;

  std::vector<Geometry::Point3D> cps(ncp);
  for (size_t i = 0; i < ncp; ++i) {
    if (!in.point(cps[i], "a control point")) { return false; }
  }

  // The net is stored layer by layer, side by side; on layer l a side has
  // the columns l .. du - 1 - l. The columns of a side beyond its middle
  // belong to the corner it shares with the next side.
  std::vector<std::vector<std::vector<Geometry::Point3D> > > corners(side_count);
  for (size_t side = 0; side < side_count; ++side) {
    corners[side].resize(nc - nl);
    for (size_t column = 0; column < nc - nl; ++column) {
      corners[side][column].resize(nl);
    }
  }

  size_t idx = 0;
  for (size_t layer = 0; layer < nl; ++layer) {
    for (size_t side = 0; side < side_count; ++side) {
      const size_t side_p1 = (side + 1) % side_count;
      for (size_t column = layer; column + 1 + layer < nc; ++column) {
        if (column < nc - nl) {
          corners[side][column][layer] = cps[idx++];
        }
        else {
          corners[side_p1][layer][nc - 1 - column] = cps[idx++];
        }
      }
    }
  }

  std::vector<std::vector<Ribbon> > file_ribbons(1);
  for (size_t side = 0; side < side_count; ++side) {
    const size_t side_p1 = (side + 1) % side_count;
    Geometry::PointVector ctrl(nc * nl);
    for (size_t layer = 0; layer < nl; ++layer) {
      for (size_t column = 0; column < nc; ++column) {
        if (column < nc - nl) {
          ctrl[column * nl + layer] = corners[side][column][layer];
        }
        else {
          ctrl[column * nl + layer] = corners[side_p1][layer][nc - 1 - column];
        }
      }
    }
    // construct & store the B-spline surface
    file_ribbons[0].emplace_back(du, dv, read_util::bezierKnots(du), read_util::bezierKnots(dv), ctrl);
  }

  // The patch degree is the degree of the blends in both directions.
  const std::vector<std::vector<size_t> > cross_degrees(1, std::vector<size_t>(side_count, du));
  const Eigen::Vector3d central_cp(ccp[0], ccp[1], ccp[2]);
  return load_ribbons(file_ribbons, params, cross_degrees, &central_cp);
}
