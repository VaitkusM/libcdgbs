#pragma once

#include <Eigen/Core>
#include <cstddef>
#include <vector>

namespace libcdgbs {
  class LoopFlattener {
  public:
    using Vec3 = Eigen::Vector3d;
    using Vec2 = Eigen::Vector2d;

    using SubCurve3D = std::vector<Vec3>;
    using Curve3D = std::vector<SubCurve3D>;
    using Curves3D = std::vector<Curve3D>;
    using DoubleVector = std::vector<double>;

    struct Loop2D {
      // Reference (local) 2D polyline points.
      // For the fixed outer perimeter: these are already in world 2D coordinates.
      std::vector<Eigen::Vector2d> ref;

      bool fixed = false; // outer perimeter: fixed=true

      // Similarity transform parameters for holes:
      // x = s * R(theta) * p + t, with s = sigmoid(u) = 1 / (1 + exp(-u)): between 0 and 1
      double tx = 0.0, ty = 0.0;
      double theta = 0.0; // radians
      double u = 0.0;   // the scale before the sigmoid (0: a scale of 1/2)
    };

    struct DistConstraint {
      int loopA, idxA;
      int loopB, idxB;
      double targetDist;
    };

    // Main method: takes input curves (each composed of sub-curves) and associated normals
    // Returns flattened curves into the XY plane (z = 0)
    static Curve3D developLoop(const Curve3D& curve_loop, const Curve3D& normals, bool flipped = false);
    static Curve3D normalizeLoopAngles(const Curve3D& curve_loop, const Curve3D& normals, bool flipped = false);
    static Curve3D closeLoop(const Curve3D& curve_loop);
    static void getGeodesicCurvatures(
      const SubCurve3D& curve_pts,
      const SubCurve3D& normals,
      DoubleVector& curvatures,
      bool                loop = false,
      bool                integrated = false,
      bool                flipped = false
    );
    static double getGeodesicCurvature(
      const SubCurve3D& curve_pts,
      const SubCurve3D& normals,
      size_t idx,
      DoubleVector& curvatures,
      bool                loop = false,
      bool                integrated = false,
      bool                flipped = false
    );
    static double integrateCurvature(
      const DoubleVector& lengths,
      const DoubleVector& curvatures,
      SubCurve3D& curve_2d,
      double starting_angle = 0.0,
      Vec3 starting_pos = Vec3(0.0, 0.0, 0.0)
    );


    /// How the placement of the holes is fitted (solveHolePlacements, and
    /// the distances SurfGBS::position_inner_loops gives it). The defaults
    /// are the values that were fixed before these were options.
    struct PlacementOptions {
      /// Most damped Gauss-Newton steps.
      int max_iterations = 100;
      /// The damping the solve starts with (it adapts as steps are taken
      /// or refused); above 0.
      double damping = 1e-3;
      /// Done when a step is shorter than this (in the units of the
      /// unknowns: the domain's for the shifts).
      double step_tolerance = 1e-9;
      /// Done when a step lowers the cost by less than this fraction of it
      /// (of 1, for a cost below 1).
      double cost_tolerance = 1e-13;
      /// Residuals relative to the target distances (every distance counts
      /// alike) instead of absolute (long distances count more).
      bool relative = true;
      /// Let the holes turn as well as shift and shrink. Off: the angle a
      /// hole has from its projection is kept.
      bool rotate = false;
      /// SurfGBS::position_inner_loops: the size of a hole is held by the
      /// distances between every `diameter_stride`-th of its samples and
      /// the sample half way around it. 0: no such distances.
      size_t diameter_stride = 5;
    };

    static double sigmoid(double u);
    static Eigen::Vector2d transformPoint(const Loop2D& L, int k);
    static bool solveHolePlacements(std::vector<Loop2D>& loops,
                         const std::vector<DistConstraint>& constraints,
                         int maxIters = 100,
                         double lambda0 = 1e-3,
                         double tolStep = 1e-9,
                         double tolCostRel = 1e-12,
                         bool relative = true);
    static bool solveHolePlacements(std::vector<Loop2D>& loops,
                         const std::vector<DistConstraint>& constraints,
                         const PlacementOptions& options);

  };
}