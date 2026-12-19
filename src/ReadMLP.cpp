#include "libcdgbs/SurfGBS.hpp"
#include "ReadUtil.hpp"
#include <string>
#include <vector>

using namespace libcdgbs;

// See doc/format_specs/mlp_format.txt. Nothing is changed unless the whole
// file can be read (ReadUtil.hpp).
bool SurfGBS::readMLP(const std::string& filename, const InputParams& params)
{
  read_util::Input in(filename, "mlp");
  if (!in.opened()) { return false; }

  size_t loop_count = 0;
  if (!in.count(loop_count, 1, "the number of loops")) { return false; }   // <# of loops>
  std::vector<std::vector<Ribbon> > file_ribbons(loop_count);
  for (size_t loop = 0; loop < loop_count; ++loop) {
    size_t side_count = 0;
    if (!in.count(side_count, 1, "the number of sides of a loop")) { return false; }
    for (size_t side = 0; side < side_count; ++side) {
      // A Bezier ribbon with its degree + 1 control columns ...
      size_t columns = 0;
      if (!in.count(columns, 2, "the number of control points of a side")) { return false; }
      const size_t rows = 2; // ... and two layers: the format has no more
      if (!in.holds(rows, columns)) {
        return in.fail("the side has more control points than the file can hold");
      }
      const size_t degV = rows - 1;    // vertical degree
      const size_t degU = columns - 1; // horizontal degree

      // Per column: two numbers that are not used, the boundary point
      // and the point of the second layer.
      Geometry::PointVector ctrl(columns * rows);
      for (size_t i = 0; i < columns; ++i) {
        double unused = 0.0;
        if (!in.number(unused, "a control point record") || !in.number(unused, "a control point record") ||
            !in.point(ctrl[i * rows], "a control point") || !in.point(ctrl[i * rows + 1], "a control point")) {
          return false;
        }
      }

      // construct & store the B-spline surface
      file_ribbons[loop].emplace_back(degU, degV, read_util::bezierKnots(degU), read_util::bezierKnots(degV), ctrl);
    }
  }

  return load_ribbons(file_ribbons, params);
}
