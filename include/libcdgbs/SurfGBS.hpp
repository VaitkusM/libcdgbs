#pragma once
#include <geometry.hh>
#include "Mesh.hpp"
#include <Eigen/Eigen>

namespace libcdgbs {
  class SurfGBS {
  public:
    using Ribbon = Geometry::BSSurface;
    using Point2D = Geometry::Point2D;
    using Point3D = Geometry::Point3D;
    using VertexHandle = Mesh::VertexHandle;

    enum DomainType {
      CURVED,
      POLYGONAL,
      REGULAR
    } domain_type;

    typedef enum {
      GBS,
      BIHARMONIC
    } SurfaceType;

    class InputParams {
    public:
        double target_length;
        bool merge_smooth_corners;
        double deform_value;
        bool restrict_params;
        bool c1_merge;
        double global_inner_loop_scale;
        bool use_h_widths;
        bool arclength_sampling;
        bool merge_inner_c1;
        bool ribbon_init_placement;
        // Bezier degree of the blend functions in the cross (h) direction.
        // 0: use the cross-degree of the input -- the h-degree given for
        // the side (by the file, or to load_ribbons), else 2 * layers - 1.
        // If it differs from the cross-degree of the input, load_ribbons
        // rescales the ribbons so that the cross derivatives they define
        // on the boundary stay the same (see SurfGBS::rescale_ribbon).
        size_t cross_degree;
        // Extent of the blend functions of each side in the cross (h)
        // direction, as [loop][side]: the blends of a side are evaluated
        // at h / drawback, so they reach zero at h = drawback. Valid
        // values are in (0, 1]; 0: no drawback for that side. The sides
        // are those AFTER the merging of smooth corners (SurfGBS::num_sides
        // once the ribbons are loaded); a list of any other shape is
        // ignored with a warning. Empty: no drawback anywhere. The
        // blends must still cover the domain, which is certain if at
        // least one side has no drawback: evaluate_mesh_gbs fails where
        // every blend is zero.
        std::vector<std::vector<double> > drawback;

        InputParams() : target_length(3.0),
            merge_smooth_corners(true),
            deform_value(0.0),
            restrict_params(true),
            c1_merge(false),
          global_inner_loop_scale(1.0),
          use_h_widths(true),
          arclength_sampling(true),
          merge_inner_c1(false),
          ribbon_init_placement(false),
          cross_degree(0),
          drawback(){
        };

        InputParams(double target_length_,
            bool merge_smooth_corners_,
            double deform_value_,
            bool restrict_params_,
            bool c1_merge_,
            double global_inner_loop_scale_,
            bool use_h_widths_,
            bool arclength_sampling_,
            bool merge_inner_c1_,
            bool ribbon_init_placement_,
            size_t cross_degree_ = 0,
            const std::vector<std::vector<double> >& drawback_ = {}
        ) : target_length(target_length_),
            merge_smooth_corners(merge_smooth_corners_),
            deform_value(deform_value_),
            restrict_params(restrict_params_),
            c1_merge(c1_merge_),
          global_inner_loop_scale(global_inner_loop_scale_),
          use_h_widths(use_h_widths_),
          arclength_sampling(arclength_sampling_),
          merge_inner_c1(merge_inner_c1_),
          ribbon_init_placement(ribbon_init_placement_),
          cross_degree(cross_degree_),
          drawback(drawback_){
        };
    };

    std::vector<std::vector<Ribbon> > ribbons;
    std::vector<std::vector<size_t> > num_segments;
    std::vector<bool> periodic;

    Mesh meshDomain;
    Mesh meshSurface;

    std::vector<std::vector<std::vector<Eigen::Vector3d> > > boundary_points;
    std::vector<std::vector<std::vector<Eigen::Vector3d> > > boundary_normals;
    std::vector<std::vector<std::vector<Eigen::Vector3d> > > boundary_tangents;
    std::vector<std::vector<std::vector<Eigen::Vector3d> > > boundary_tangents_unnormalized;
    std::vector<std::vector<std::vector<Eigen::Vector3d> > > boundary_crossderivatives;

    std::vector<std::vector<std::vector<Eigen::Vector3d> > > developed_boundary_curves;
    std::vector<std::vector<std::vector<Eigen::Vector3d> > > developed_boundary_curves_normalized;
    std::vector<std::vector<std::vector<Eigen::Vector3d> > > domain_boundary_curves;
    std::vector<std::vector<std::vector<VertexHandle> > > domain_boundary_vertices;
    std::vector<std::vector<std::vector<double> > > domain_boundary_params;


    size_t num_loops;
    std::vector<size_t> num_sides;
    std::vector<std::vector<size_t>> num_rows;
    std::vector<std::vector<size_t>> num_cols;
    // Effective Bezier cross-degree of the blend functions of each side,
    // resolved in init_data() from cross_degree and input_deg_h.
    std::vector<std::vector<size_t>> deg_h;
    // Cross-degree given with the input for each side (0: not given).
    // Empty if the input carried none. For a merged side: that of its
    // first ribbon.
    std::vector<std::vector<size_t>> input_deg_h;

    double target_length = 3.0;
    std::vector<std::vector<size_t> > side_res;
    std::vector<std::vector<std::vector<size_t> > > side_segment_res; // indices of corners to be merged

    std::vector<std::vector<std::array<double, 2> > > h_widths;

    std::vector<std::vector<std::vector<double> > > s_coords;
    std::vector<std::vector<std::vector<double> > > h_coords;
    std::vector<std::vector<std::vector<double> > > h_coords_deformed;
    std::vector<std::vector<std::vector<std::vector<std::vector<double> > > > > blend_functions;

    bool restrict_params = true;

    std::vector<std::vector<Ribbon> > deform_splines;
    std::vector<std::vector<bool > > side_deformed;
    double deform_value = 0.0;

    double global_inner_loop_scale = 1.0;

    std::vector<std::vector<double> > init_placement_scales;

    bool use_h_widths = true;

    bool arclength_sampling = true;

    bool merge_inner_c1 = false;

    bool ribbon_init_placement = false;

    // Requested cross-degree of the blend functions (0: as in the input).
    // Set by load_ribbons, which rescales the ribbons to it; changing it
    // afterwards does not rescale them.
    size_t cross_degree = 0;

    // Drawback of the blend functions of each side in the h direction,
    // as [loop][side], in (0, 1] (0: none). See InputParams::drawback.
    // Sized by init_data(); set by load_ribbons, set_drawback or
    // set_uniform_drawback (before compute_blend_functions).
    std::vector<std::vector<double> > drawback;

    // Central control point, set by load_ribbons: the point given with
    // the input, else the mean of the innermost-layer control points of
    // the input ribbons. Not used by the evaluation at present (the
    // surface is always the blend-normalized sum).
    Eigen::Vector3d central_control_point = Eigen::Vector3d::Zero();

    bool debug_outputs = false;

    SurfGBS();

    // cross_degrees: optional h-degree of each side (same shape as
    // ribbon_surfs; 0: not given). central_cp: optional central control
    // point (nullptr: computed from the ribbons).
    void load_ribbons(const std::vector<std::vector<Ribbon> >& ribbon_surfs, const InputParams& params,
      const std::vector<std::vector<size_t> >& cross_degrees = {},
      const Eigen::Vector3d* central_cp = nullptr);
    void load_ribbons_and_evaluate(const std::vector<std::vector<Ribbon> >& ribbon_surfs, Mesh& mesh, const InputParams& params, SurfaceType surface_type = GBS);

    void init_data();

    bool readMGBS(const std::string& filename, const InputParams& params = InputParams());
    bool readMLP(const std::string& filename, const InputParams& params = InputParams());
    bool readCGB(const std::string& filename, const InputParams& params = InputParams());
    bool readGBS(const std::string& filename, const InputParams& params = InputParams());
    bool readGBP(const std::string& filename, const InputParams& params = InputParams());
    bool readNGBS(const std::string& filename, const InputParams& params = InputParams());

    bool writeOBJ(const Mesh& mesh, const std::string& filename);
    bool writeMGBS(const std::string& filename) const;
    static bool writeLoops(const std::vector<std::vector<std::vector<Eigen::Vector3d> > >& loops, const std::string filename = "/tmp/boundary.obj", bool edges = true);

    bool compute_domain_boundary();
    bool compute_domain_mesh();
    bool compute_local_parameters();
    bool compute_blend_functions();
    bool evaluate_mesh(Mesh& mesh, bool reset = true, SurfaceType surface_type = GBS);
    bool evaluate_mesh_gbs(Mesh& mesh, bool reset = true);
    bool evaluate_mesh_biharmonic(Mesh& mesh, bool reset = true);

    bool compute_harmonic_parameters();
    bool compute_deformed_parameters();

    static std::vector<double> periodicC1CubicBSplineBasis(double u, size_t N);

    void projectCurves2Domain(
      const std::vector<std::vector<Eigen::Vector3d>>& curves_xyz, 
      std::vector<std::vector<Eigen::Vector3d>>& curves_uv
    ) const;
    Eigen::Vector3d project2Triangle_uv(Eigen::Vector3d pt, Mesh::FaceHandle ff) const;

    static void findPCAPlane(
      const std::vector<std::vector<Eigen::Vector3d>>& curves_xyz,
      Eigen::Vector3d& origin, 
      Eigen::Vector3d& normal, 
      Eigen::Vector3d& axis_u, 
      Eigen::Vector3d& axis_v 
    );
    static void projectCurves2LSPlane(
      const std::vector<std::vector<Eigen::Vector3d>>& curves_xyz,
      std::vector<std::vector<Eigen::Vector3d>>& curves_uv
    );
    void scale_perimeter_ribbons(std::vector<std::vector<Ribbon> >& perimeter_ribbons) const;
    static double calc_inner_loop_scale(const std::vector<std::vector<Eigen::Vector3d>>& loop, const std::vector<std::vector<Eigen::Vector3d>>& normals, const std::vector<std::vector<Eigen::Vector3d>>& tangents);
    double calc_inner_loop_scale(size_t loop) const;
    void resolve_self_intersections(size_t max_iter = 4);
    void position_inner_loops();

    void find_init_placement_scales();

    void merge_smooth_corners();
    bool c1_merge = false;

    void compute_auto_h_widths(double turning_angle = 30.0, double length_ratio = 2.0);

    size_t prev(size_t loop, size_t side) const;
    size_t next(size_t loop, size_t side) const;


    // Point3D evaluate(const Point2D& uv) const;
    // Point3D evaluate(const Mesh::VertexHandle& vtx) const;

    // double get_s_coord(const Point2D& uv, size_t loop, size_t side) const;
    // double get_s_coord(const Mesh::VertexHandle& vtx, size_t loop, size_t side) const;

    // double get_h_coord(const Point2D& uv, size_t loop, size_t side) const;
    // double get_h_coord(const Mesh::VertexHandle& vtx, size_t loop, size_t side) const;

    //double get_mu(const Point2D& uv, size_t loop, size_t side) const;
    // Sets the drawback of every side ([loop][side], the sides as they
    // are now, i.e. after merging). Returns false, leaving the drawbacks
    // as they were, if the shape does not match the sides. Values outside
    // [0, 1] are replaced by 0 (no drawback) with a warning, and also make
    // the result false.
    bool set_drawback(const std::vector<std::vector<double> >& values);
    // Sets the same drawback for every side; false (and no drawback) if
    // the value is outside [0, 1].
    bool set_uniform_drawback(double value);
    // The drawback of a side (0: none).
    double side_drawback(size_t loop, size_t side) const;
    // Whether any side has a drawback.
    bool has_drawback() const;
    // The h value the blend functions of a side are evaluated at: h
    // clamped to [0, 1], rescaled by the side's drawback (if any).
    double blend_h(size_t loop, size_t side, double h) const;
    // Scale of the boundary cross derivatives (boundary_crossderivatives)
    // that gives the cross derivative of the side's ribbon blend at h = 0.
    double cross_derivative_scale(size_t loop, size_t side) const;
    // The cross-degree used when none is given: 2 * layers - 1.
    static size_t default_cross_degree(size_t rows);
    // The cross-degree of the input for a side: as given, else the default.
    size_t input_cross_degree(size_t loop, size_t side) const;
    // deg_h / input_cross_degree: turns a first cross difference of the
    // (rescaled) ribbon of a side back into that of the input ribbon.
    double input_ribbon_scale(size_t loop, size_t side) const;
    // The ribbon with its layers recomputed for another cross-degree, so
    // that every cross derivative they define at h = 0 (up to the order
    // layers - 1) is unchanged; the boundary row stays as it is. For two
    // layers: row 1 becomes row 0 + (from / to) * (row 1 - row 0).
    static Ribbon rescale_ribbon(const Ribbon& ribbon, size_t from_degree, size_t to_degree);
    void check_cross_degrees() const;

    double get_mu(const VertexHandle& vtx, size_t loop, size_t side, size_t row, size_t col) const;
  };
}