#pragma once
#include <geometry.hh>
#include "Mesh.hpp"
#include <Eigen/Eigen>

namespace libcdgbs {
  struct TemplateDomain;   // MedialTemplate.hpp
  struct TemplateBoundary; // MedialTemplate.hpp
  struct TemplateExteriorPart; // MedialTemplate.hpp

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
        /// Use the former traced-cut solve for the periodic s of C1 Bezier
        /// hole loops (see compute_harmonic_parameters); off by default and
        /// kept only for comparison with earlier results.
        bool legacy_periodic_cut;
        /// Weights of the control columns refined from those of the base
        /// patch (the default) instead of the corner weights applied to the
        /// ribbon's own columns: the blend sum then does not depend on the
        /// knots of the ribbons. See src/BaseRefinement.cpp.
        bool base_refined_mu;
        /// The base of a side by least-squares approximation (end points
        /// kept) instead of by its end derivatives.
        bool base_least_squares;
        /// Displacement GBS: the base patch with its control points refined
        /// in blended form, plus the displacements of the ribbons from their
        /// refined bases. Uses the base-refined weights; ribbons with fewer
        /// control columns than twice their layers are degree-elevated by
        /// load_ribbons. See src/BaseRefinement.cpp.
        bool displacement;
        /// Free-form deformation of the local parameters, per side: the
        /// centre (x, y) of the bi-quadratic map of the unit square whose
        /// other eight control points are those of the identity,
        ///     s -> s + 4 (x - 1/2) s (1 - s) h (1 - h)
        ///     h -> h + 4 (y - 1/2) s (1 - s) h (1 - h),
        /// [loop][side], x and y in [0, 1]; (1/2, 1/2) is the identity. The
        /// map keeps the four edges of the square, so the boundary curve and
        /// the tangent plane along it stay; x slides the parameter lines
        /// along the side, y changes how fast h leaves the boundary. The
        /// blends, the biharmonic surface and the template all use the
        /// deformed parameters. A given centre replaces the default one of
        /// the side, which is (1/2, deform_value) on a side with more
        /// control columns than its degree plus one and the identity
        /// elsewhere. Empty: the defaults. Centres that do not match the
        /// sides (after merging) are ignored with a warning; periodic sides
        /// are never deformed (s (1 - s) has no meaning on them). See
        /// compute_deformed_parameters.
        std::vector<std::vector<std::array<double, 2> > > deform_centers;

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
          drawback(),
          legacy_periodic_cut(false),
          base_refined_mu(true),
          base_least_squares(false),
          displacement(false){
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
          drawback(drawback_),
          legacy_periodic_cut(false),
          base_refined_mu(true),
          base_least_squares(false),
          displacement(false){
        };
    };

    std::vector<std::vector<Ribbon> > ribbons;
    std::vector<std::vector<size_t> > num_segments;
    /// Per loop: the loop has no corners and shares one (s, h) pair. Set
    /// for the loops of periodic_ribbon, and for every inner loop under
    /// merge_inner_c1 (N cubic Bezier ribbons treated as one C1 loop).
    std::vector<bool> periodic;
    /// Per loop: the loop is ONE closed ribbon, periodic in s, stored in the
    /// wrapped form of makePeriodicRibbon. Input of load_ribbons (empty =
    /// none); only inner loops (index > 0) with a single side qualify.
    std::vector<bool> periodic_ribbon;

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
    /// As h_coords_deformed, for s: differs from s_coords only on sides
    /// whose deformation centre has x != 1/2.
    std::vector<std::vector<std::vector<double> > > s_coords_deformed;
    std::vector<std::vector<std::vector<std::vector<std::vector<double> > > > > blend_functions;

    bool restrict_params = true;

    std::vector<std::vector<Ribbon> > deform_splines;
    std::vector<std::vector<bool > > side_deformed;
    /// Sides whose deformation also moves s (centre x != 1/2); filled by
    /// compute_deformed_parameters.
    std::vector<std::vector<bool > > side_s_deformed;
    double deform_value = 0.0;
    /// See InputParams::deform_centers; may be changed until
    /// compute_deformed_parameters runs (compute_local_parameters calls it).
    std::vector<std::vector<std::array<double, 2> > > deform_centers;
    /// The deformation with centre @p center at (s, h), in closed form:
    /// {s', h'}. What compute_deformed_parameters applies through the
    /// side's deformation spline.
    static std::array<double, 2> deform_parameters(const std::array<double, 2>& center, double s, double h);
    /// The s that the blends of a side use at a vertex of the domain mesh:
    /// the deformed one on a deformed side.
    double blend_s(size_t vertex, size_t loop, size_t side) const;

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

    bool legacy_periodic_cut = false; ///< see InputParams::legacy_periodic_cut

    // ---- Base patch and refinement: see src/BaseRefinement.cpp ----

    bool base_refined_mu = true;     ///< see InputParams::base_refined_mu
    bool base_least_squares = false; ///< see InputParams::base_least_squares
    bool displacement = false;       ///< see InputParams::displacement

    /// The base of a side and its refinement to the ribbon.
    struct SideBase {
      bool valid = false;              ///< false: the side keeps the corner weights
      size_t degree = 0;               ///< degree of the base along the side
      Geometry::DoubleVector knots;    ///< its knots (clamped, over [0, 1])
      Eigen::MatrixXd refine;          ///< R: ribbon columns x base columns
      std::vector<Geometry::PointVector> points;  ///< base control points, [layer][base column]
      std::vector<Geometry::PointVector> refined; ///< R * points, [layer][column]
    };
    /// [loop][side]; filled by compute_side_bases.
    std::vector<std::vector<SideBase> > side_base;
    /// Per vertex of the domain mesh: what the Displacement GBS patch adds
    /// to the sum of the ribbon control points times their blend functions
    /// (before normalization). Empty unless `displacement` is set.
    std::vector<Geometry::Point3D> displacement_correction;

    /// Computes the bases of all sides (side_base) from the ribbons as they
    /// are; called by compute_blend_functions when an option needs them.
    /// Returns whether every non-periodic side has one.
    bool compute_side_bases();
    /// The corner weight of column `col` of a base with `cols` columns.
    double base_mu(const Mesh::VertexHandle& vtx, size_t loop, size_t side, size_t col, size_t cols) const;
    /// The same ribbon with the degree in U raised by one.
    static Ribbon elevate_ribbon_degree(const Ribbon& ribbon);

    bool debug_outputs = false;

    SurfGBS();

    // cross_degrees: optional h-degree of each side (same shape as
    // ribbon_surfs; 0: not given). central_cp: optional central control
    // point (nullptr: computed from the ribbons). periodic_loops: optional
    // flag per loop marking the inner loops given as ONE closed ribbon
    // built by makePeriodicRibbon. Returns false if a marked loop is the
    // perimeter, has more than one side, or is not in that form (such a
    // loop is then treated as an ordinary one, which is not meaningful).
    bool load_ribbons(const std::vector<std::vector<Ribbon> >& ribbon_surfs, const InputParams& params,
      const std::vector<std::vector<size_t> >& cross_degrees = {},
      const Eigen::Vector3d* central_cp = nullptr,
      const std::vector<bool>& periodic_loops = {});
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

    // ---- Closed (periodic) ribbons: see src/PeriodicRibbon.cpp ----

    /// Builds a closed ribbon, periodic in u, from m control columns and
    /// m + 1 strictly increasing knots t_0 < ... < t_m (period t_m - t_0;
    /// any offset and scale). @p cpts holds the columns one after the
    /// other, @p rows points each (row 0 = the boundary curve); the v
    /// direction is a single Bezier span of degree rows - 1.
    /// CONVENTION: the basis function of column j is centred on knot t_j;
    /// for the cubic case its support is [t_(j-2), t_(j+2)], indices
    /// cyclic. The result is an ordinary B-spline surface over u in [0, 1]
    /// with unclamped knots and `degree` wrapped copies of the columns, so
    /// evaluation, sampling and the tensor-product blends need no special
    /// treatment. Throws std::invalid_argument on inconsistent input.
    static Ribbon makePeriodicRibbon(size_t degree, const Geometry::DoubleVector& knots,
                                     const Geometry::PointVector& cpts, size_t rows);
    /// The inverse of makePeriodicRibbon: the number of distinct columns m,
    /// the knots normalized to t_0 = 0, t_m = 1, and the m distinct columns.
    static size_t periodicRibbonColumns(const Ribbon& ribbon);
    static void periodicRibbonData(const Ribbon& ribbon, Geometry::DoubleVector& knots,
                                   Geometry::PointVector& cpts);
    /// Periodic B-spline basis of degree @p degree on the m + 1 knots of
    /// makePeriodicRibbon, evaluated at the normalized parameter u (any
    /// real; taken mod 1): m values that sum to 1, value j belonging to
    /// column j. A direct evaluation, independent of the wrapped form.
    static std::vector<double> periodicBSplineBasis(size_t degree, const Geometry::DoubleVector& knots,
                                                    double u);

    /// The periodic s-coordinate of a closed loop: harmonic over the domain
    /// mesh, equal to @p loop_params on @p loop_vertices (the loop's
    /// boundary vertices in order, parameters increasing within one period
    /// of length 1 from the first vertex), natural on every other boundary,
    /// gaining exactly 1 per turn around this loop and 0 around any other
    /// hole. @p s receives the values mod 1, in [0, 1), per mesh vertex.
    bool solve_periodic_s(const std::vector<VertexHandle>& loop_vertices,
                          const std::vector<double>& loop_params,
                          std::vector<double>& s) const;

    // ---- Medial-axis templates: see MedialTemplate.hpp ----

    /// Fills the input of the medial-template code from the domain mesh,
    /// the domain boundary curves and the (s, h) parameters; h is the one
    /// the GBS blends of the side use, i.e. the deformed h on a deformed
    /// side (see compute_deformed_parameters), without the drawback. To be
    /// called after compute_local_parameters. The sides of all loops are numbered one
    /// after the other (TemplateDomain::loops); a periodic loop (a closed
    /// ribbon or a C1 loop of Bezier ribbons) is one side. @p surface, if
    /// given, is the evaluated surface over the domain mesh (same
    /// vertices) and gives the lifted positions; otherwise they are the
    /// domain points with z = 0. Returns false (and an empty domain) if
    /// the data is missing or inconsistent.
    bool template_domain(TemplateDomain& domain, const Mesh* surface = nullptr) const;
    /// The boundary data of the ribbons for the control points of a
    /// template patch, with the sides numbered as in template_domain: the
    /// boundary curve of a side at its parameter s, and the cross derivative
    /// of the GBS blend of its ribbon with respect to the h that the blend
    /// is evaluated at (cross_derivative_scale times the ribbon's own). For
    /// a C1 loop of Bezier ribbons both are those of the periodic spline
    /// the loop is blended as.
    /// template_domain gives the same h (the deformed one on deformed
    /// sides), so a template patch fitted to this data has the cross
    /// derivatives of the GBS surface. (The drawback of a side is not part
    /// of the template domain's h.)
    /// The functions refer to this object, which must outlive them and keep
    /// its ribbons.
    TemplateBoundary template_boundary() const;
    /// The GBS patch before its normalization, at the vertices of the
    /// domain mesh: the sum of the ribbon control points times their blend
    /// functions, and the sum of the blend functions; to be called after
    /// compute_blend_functions. This is the exterior part of the Hybrid GBS
    /// patch (evaluateHybridPatch) when the ribbons were loaded with
    /// InputParams::cross_degree equal to the depth of the template.
    /// Returns false if the blend functions are missing.
    bool gbs_exterior_part(TemplateExteriorPart& exterior) const;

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