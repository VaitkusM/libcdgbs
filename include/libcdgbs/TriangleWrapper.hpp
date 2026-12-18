#pragma once
#include <vector>
#include <Eigen/Core>
#include <libcdgbs/Mesh.hpp>

namespace libcdgbs {

  class TriangleWrapper {
  public:
    /// loops: each loop is a sequence of sub‑curves (each a polyline)
    ///
    /// The boundary points are kept as they are (no points are added on
    /// the loops); inside, no triangle has an angle below `min_angle`
    /// degrees (0: no bound; above 33: 33) nor an area above `area_factor`
    /// times that of the equilateral triangle of edge `L_target`
    /// (`area_factor` must be above 0, else 1 is used).
    Mesh triangulate_loop(
      std::vector<std::vector<std::vector<Eigen::Vector3d>>> const& loops,
      double L_target,
      double min_angle = 25.0,
      double area_factor = 1.0
    );

  };

} // namespace libcdgbs
