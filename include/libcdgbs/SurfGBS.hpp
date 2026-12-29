#pragma once
#include <geometry.hh>
#include "Mesh.hpp"
#include "ConstrainedRibbon.hpp"
#include "CornerCompatibility.hpp"
#include "SimpleDomain.hpp"
#include "LoopFlattener.hpp"
#include <Eigen/Eigen>
#include <optional>
#include <string>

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

    /// The shape of the domain that compute_domain_boundary makes.
    enum DomainType {
      /// The boundary developed into the plane: the sides keep their
      /// geodesic curvature (as far as the loop closes).
      CURVED,
      /// A polygon with one straight side per side of the perimeter, the
      /// lengths of the sides and the corner angles following the boundary
      /// (PolygonalDomain::angular, after transfinite's DomainAngular; it
      /// need not be convex).
      POLYGONAL,
      /// A regular polygon with one side per side of the perimeter and the
      /// perimeter's length (PolygonalDomain::regular, after transfinite's
      /// DomainRegular).
      REGULAR
    };
    /// The shape asked for. From InputParams::domain_type; may be changed
    /// until compute_domain_boundary runs. A polygon needs a perimeter of
    /// three sides or more and, for now, a patch without holes; POLYGONAL
    /// also that its polygon does not intersect itself. Otherwise the
    /// curved domain is made, and domain_type_problem says why (with a
    /// warning on std::cerr).
    DomainType domain_type = CURVED;
    /// The shape that compute_domain_boundary made.
    DomainType domain_type_applied = CURVED;
    /// Why domain_type_applied is CURVED although a polygon was asked for.
    std::string domain_type_problem;
    /// The corners of the polygon if domain_type_applied is not CURVED
    /// (corner k is where side k of the perimeter begins; z = 0); empty
    /// otherwise.
    std::vector<Eigen::Vector3d> domain_polygon;

    typedef enum {
      GBS,
      BIHARMONIC
    } SurfaceType;

    class InputParams {
    public:
        double target_length;
        bool merge_smooth_corners;
        double deform_value;
        /// The h-widths from the knots: h of a side rises along each of
        /// its two neighbours within the neighbour's knot span at the
        /// shared corner -- the first span of non-zero length from there --
        /// and is 1 beyond. This REPLACES the h-widths otherwise in effect
        /// (the automatic ones, any set by hand, or none with use_h_widths
        /// off), on every loop with corners; a neighbour of one span, a
        /// Bezier ribbon, gives the full width. For a side merged of
        /// several ribbons the span is the ribbon at the corner. Off by
        /// default. See SurfGBS::set_knot_span_h_widths.
        bool restrict_params;
        /// How merged ribbons are joined (merge_smooth_corners), along the
        /// side: 0, 1 or 2 for C0, C1 (the default) or C2. Other values
        /// count as the nearer of these.
        ///   0: every control column is kept; the joint is a knot of
        ///      multiplicity degree, and a kink within the tolerance stays.
        ///   1: the control column at the joint is dropped; the joint is a
        ///      knot of multiplicity degree - 1.
        ///   2: as 1, and then the joint knot is removed once more
        ///      (multiplicity degree - 2): the two columns next to the joint
        ///      become one, the mean of what the removal gives from the
        ///      left and from the right. The merged side is the given
        ///      ribbons where they were C2 with equal parameter speeds, and
        ///      near them otherwise. For ribbons of degree 2 along the side
        ///      (and 1) this is the C1 form: a C2 joint would not be a joint.
        /// The seam of a hole that becomes one closed ribbon is joined the
        /// same way.
        int merge_continuity;
        double global_inner_loop_scale;
        bool use_h_widths;
        bool arclength_sampling;
        bool merge_inner_c1;
        /// Initial placement of the ribbons (see compute_initial_placement):
        /// the input ribbons are taken as direction blends, and once the
        /// local parameters exist (compute_local_parameters) the scalar
        /// functions of every side are set from the h = 1 / cross-degree
        /// isolines of the domain and the constrained ribbons are built.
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
        /// [loop][side], x in [0, 1] and y in [-1/4, 1] (values beyond are
        /// clamped); (1/2, 1/2) is the identity. At y = 0 h leaves the
        /// middle of the side at half its speed, at y = -1/4 at a quarter
        /// (the map stays one-to-one for these centres). The
        /// map keeps the four edges of the square, so the boundary curve and
        /// the tangent plane along it stay; x slides the parameter lines
        /// along the side, y changes how fast h leaves the boundary. The
        /// blends, the biharmonic surface and the template all use the
        /// deformed parameters. A given centre replaces the default one of
        /// the side, which is (1/2, deform_value) on a side with more
        /// control columns than its degree plus one and the identity
        /// elsewhere. Empty: the defaults. Centres that do not match the
        /// sides (after merging) are ignored with a warning. A side of a
        /// periodic loop is deformed in h alone, the same for every s (the
        /// map in the middle of a side: see deform_periodic); the x of its
        /// centre is not used. See compute_deformed_parameters.
        std::vector<std::vector<std::array<double, 2> > > deform_centers;
        /// Initial placement: set only the scaling alpha, as in the paper,
        /// and leave the shearing beta as it is. Default: both.
        bool init_placement_alpha_only = false;
        /// Initial placement by the flag: InitialPlacementOptions::pinned_ends.
        size_t init_placement_pinned_ends = 0;
        /// Form of the constrained ribbons (apply_constraints): the exact,
        /// degree-elevated product (G1), or the approximation that keeps
        /// the degree of the input (NG1). By default the NG1 form keeps the
        /// knots of the input as well (ng1_max_refinements = 0), and
        /// constraint_reports tells whether the tangent planes agree within
        /// ng1_tolerance degrees; with ng1_max_refinements > 0 the knots are
        /// refined up to that many times to meet the tolerance.
        ConstrainedRibbonOptions::Form constraint_form = ConstrainedRibbonOptions::Form::ExactG1;
        double ng1_tolerance = 0.1;
        size_t ng1_max_refinements = 0;
        /// NG1 form: keep the end derivatives of the second control row
        /// too (ConstrainedRibbonOptions::ng1_keep_end_derivatives).
        bool ng1_keep_end_derivatives = false;
        /// The simplified domain (SimpleDomain.hpp): compute_domain_boundary
        /// replaces the developed boundary by straight lines and parabolas
        /// on the perimeter and circles or ellipses for the holes. See
        /// SurfGBS::simple_domain.
        bool simple_domain = false;
        /// See SimpleDomain::Options::min_bulge.
        double simple_domain_min_bulge = 0.1;
        /// See SimpleDomain::Options::min_reverse_bulge.
        double simple_domain_min_reverse_bulge = 0.01;
        /// See SimpleDomain::Options::min_ellipse: how far the best ellipse
        /// of a hole must be from its circle for the hole to become an
        /// ellipse.
        double simple_domain_min_ellipse = 0.05;
        /// See SimpleDomain::Options::fit, fit_iterations and
        /// arc_length_samples: the parabolas of the simplified domain
        /// fitted to the shape of the sides, and the samples of the
        /// parabolic sides at equal arc lengths.
        SimpleDomain::Options::Fit simple_domain_fit = SimpleDomain::Options::Fit::Parameter;
        size_t simple_domain_fit_iterations = 200;
        bool simple_domain_arc_samples = false;
        /// The inner loops (holes) are sampled at uniform parameters, whatever
        /// arclength_sampling says for the perimeter, and with the same
        /// number of samples on every side of a hole (and on every ribbon
        /// merged into a side): sample k of the K of a hole is then at the
        /// loop parameter k / K. With the implicit parameters the s of a
        /// hole is then the angle around its circle itself, in turns from
        /// the start of the loop, at every point of the domain; without
        /// this option that angle is mapped to the loop parameter
        /// piecewise linearly between the samples, which leaves the
        /// derivative of s with a jump on the ray through every sample.
        /// The samples of such a hole are not evenly spaced in arc length
        /// where its parameter is not.
        bool uniform_hole_sampling = false;
        /// The ribbons that meet at a corner are made to agree there
        /// when they are loaded (after the merging of smooth corners), by
        /// changing control points of their second rows, so that the two
        /// ribbons have the control points of one net at the corner; see
        /// CornerCompatibility.hpp. Off by default: the ribbons are taken
        /// as they are given.
        ///  - compatible_corner_derivatives: the end point of the second
        ///    row of each of the two ribbons is put on the control point
        ///    next to the corner of the other's boundary curve (for equal
        ///    degrees; in proportion otherwise): the cross derivative of
        ///    each side is the derivative of the other's curve over its end
        ///    knot span.
        ///  - compatible_corner_twists: the twist points of the two ribbons
        ///    (next to those end points in the second rows) become one
        ///    point, each ribbon giving way by half of the difference: the
        ///    mixed derivatives along the one side and across the other are
        ///    the same vector.
        /// The twists only mean one surface where the derivatives agree.
        /// SurfGBS::corner_compatibility tells what was found and done.
        bool compatible_corner_twists = false;
        bool compatible_corner_derivatives = false;
        /// The implicit (side-based) local parameters of the simplified
        /// domain in place of the harmonic ones; implies simple_domain. See
        /// SurfGBS::implicit_parameters.
        bool implicit_parameters = false;
        /// How the distance from a parabolic side is measured: see
        /// SimpleDomain::Distance.
        SimpleDomain::Distance implicit_distance = SimpleDomain::Distance::Radial;
        /// With implicit_parameters: the distance from a straight side
        /// (SimpleDomain::LineDistance). Smooth, the default, is twice
        /// continuously differentiable; Segment is the Euclidean distance
        /// from the segment, which leaves the curvature of the patch with a
        /// jump along the perpendiculars through the ends of the side.
        SimpleDomain::LineDistance implicit_line_distance = SimpleDomain::LineDistance::Smooth;
        /// See SimpleDomain::ReversedDistance,
        /// SimpleDomain::ParameterOptions::reversed_reach and
        /// SimpleDomain::ReversedContinuation. With Straightened the three
        /// options below these are not read (nor is the simplified domain
        /// repaired for zone nodes).
        SimpleDomain::ReversedDistance implicit_reversed_distance = SimpleDomain::ReversedDistance::Capped;
        double implicit_reversed_reach = 0.75;
        SimpleDomain::ReversedContinuation implicit_reversed_continuation = SimpleDomain::ReversedContinuation::Tangent;
        /// See SimpleDomain::ReversedCap.
        SimpleDomain::ReversedCap implicit_reversed_cap = SimpleDomain::ReversedCap::Blend;
        /// See SimpleDomain::ReversedOverlap. With Quarters the simplified
        /// domain is repaired for zone nodes as well
        /// (SimpleDomain::Options::repair_zone_nodes), whatever the local
        /// parameters are.
        SimpleDomain::ReversedOverlap implicit_reversed_overlap = SimpleDomain::ReversedOverlap::Normals;
        /// See SimpleDomain::ReversedSeam, and
        /// SimpleDomain::ParameterOptions::reversed_band (degrees) and
        /// reversed_delta_power.
        SimpleDomain::ReversedSeam implicit_reversed_seam = SimpleDomain::ReversedSeam::Band;
        double implicit_reversed_band = 6.0;
        int implicit_reversed_delta_power = 4;
        /// See SimpleDomain::ParameterOptions::pullback (not the drawback
        /// of the blends).
        double implicit_pullback = 2.0;
        /// With implicit_parameters: which sides the pullback takes as far:
        /// see SimpleDomain::FarSides.
        SimpleDomain::FarSides implicit_far_sides = SimpleDomain::FarSides::Pullback;
        /// With implicit_parameters: the distance from a hole, what a hole
        /// counts for in h, and its partner: see SimpleDomain::HoleDistance,
        /// HoleWeight and ParameterOptions::hole_partner.
        SimpleDomain::HoleDistance implicit_hole_distance = SimpleDomain::HoleDistance::Radial;
        SimpleDomain::HoleWeight implicit_hole_weight = SimpleDomain::HoleWeight::Partner;
        double implicit_hole_partner = 1.0;
        /// What s of a side of the perimeter is: see
        /// SimpleDomain::SideParameter.
        SimpleDomain::SideParameter implicit_side_parameter = SimpleDomain::SideParameter::Blended;
        /// With implicit_side_parameter Calibrated: the factor from its
        /// spline or from the formula, and with the formula how it goes on
        /// beyond the ends of a side: see SimpleDomain::Calibration and
        /// SimpleDomain::CalibrationEnds.
        SimpleDomain::Calibration implicit_calibration = SimpleDomain::Calibration::Spline;
        SimpleDomain::CalibrationEnds implicit_calibration_ends = SimpleDomain::CalibrationEnds::Quadratic;
        /// See SimpleDomain::ParameterOptions::foot_softness.
        double implicit_foot_softness = 0.5;
        /// See SimpleDomain::ParameterOptions::arc_length and blend_power
        /// (with implicit_side_parameter Foot or Confocal).
        bool implicit_arc_length = false;
        double implicit_blend_power = 1.0;
        /// See SimpleDomain::ParameterOptions::shepard_power (with
        /// implicit_side_parameter ConfocalShepard).
        double implicit_shepard_power = 2.0;
        /// See SimpleDomain::ParameterOptions::reparameterization: the
        /// implicit s of every side of the perimeter re-parameterized by a
        /// spline of one variable, so that on the side itself it is the
        /// parameter of the side's curve, its arc length, or (Ribbon) the
        /// parameter of the boundary curve at the samples of the side.
        SimpleDomain::Reparameterization implicit_reparameterization = SimpleDomain::Reparameterization::None;
        /// See SimpleDomain::ParameterOptions::deviation_threshold (with
        /// implicit_side_parameter ConfocalBezier or ConfocalShepard).
        double implicit_deviation_threshold = 0.2;
        /// See SimpleDomain::ParameterOptions::cut_fade: the h-widths of
        /// the implicit parameters taken up gradually between 1 and
        /// 1 - implicit_cut_fade, so that h does not jump when a width
        /// drops below 1. 0: off.
        double implicit_cut_fade = 0.0;
        /// See SimpleDomain::ParameterOptions::angle_weighted_corners: the
        /// corners of the perimeter counted, in the implicit h, by the
        /// angle under which the point sees their two sides. Off by default.
        bool implicit_angle_weighted_corners = false;
        /// With implicit_parameters: the smoothness orders of the three
        /// blends (SimpleDomain::ParameterOptions::line_blend_order,
        /// parabola_blend_order, cut_fade_order), 1 to 6: of the end of a
        /// straight side with LineDistance::Smooth, of the end of a
        /// parabola with the algebraic or the radial distance, and of the
        /// take-up of the h-widths with implicit_cut_fade. A blend of
        /// order k is k times continuously differentiable where it starts
        /// and ends.
        int implicit_line_blend_order = 2;
        int implicit_parabola_blend_order = 2;
        int implicit_cut_fade_order = 1;
        // ---- The domain (compute_domain_boundary, compute_domain_mesh) ----
        // Its other parameters are above: target_length (the edge length
        // of the boundary samples and of the mesh), arclength_sampling
        // (the samples of a side evenly by arc length, or by its
        // parameter), global_inner_loop_scale (the holes as they project
        // onto the patch of the perimeter at 1; shrunk about their
        // centroids by the factor below 1; placed by the fit of hole_fit at
        // 0 or below) and simple_domain / simple_domain_min_bulge.

        /// Smallest angle of the triangles of the domain mesh, in degrees
        /// (Triangle's quality bound). 0: no bound. Values above 33 are
        /// taken as 33: beyond that the refinement may not end, the more
        /// so as the boundary samples are kept as they are.
        double mesh_min_angle = 25.0;
        /// Largest area of a triangle of the domain mesh, as a multiple of
        /// the area of the equilateral triangle whose edge is
        /// target_length. Above 1 the interior is coarser than the
        /// boundary, below finer. Must be above 0 (else 1 is used).
        double mesh_area_factor = 1.0;
        /// The fit that places the holes when global_inner_loop_scale <= 0
        /// (position_inner_loops): see LoopFlattener::PlacementOptions.
        LoopFlattener::PlacementOptions hole_fit;
        /// merge_smooth_corners: the corner between two ribbons is smooth
        /// if their boundary curves turn by less than this angle there, in
        /// degrees (the default 5: the ribbons of a loop meant to be smooth
        /// are often written with tangents a degree or two apart; 0 or
        /// below: nothing is merged). What becomes of the kink depends on
        /// merge_continuity: from 1 on the control column at the joint is
        /// dropped and the merged side is smooth there; with 0 the control
        /// points are kept and the merged side has the kink in it.
        double merge_angle_tolerance = 5.0;
        /// The shape of the domain: see SurfGBS::DomainType and
        /// SurfGBS::domain_type.
        DomainType domain_type = CURVED;

        InputParams() : target_length(3.0),
            merge_smooth_corners(true),
            deform_value(0.0),
            restrict_params(false),
            merge_continuity(1),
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
            int merge_continuity_,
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
            merge_continuity(merge_continuity_),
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
    /// Also set by merge_smooth_corners for an inner loop whose ribbons all
    /// join smoothly: they are merged into one closed ribbon.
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
    /// On which side of each loop the domain lies, as a sign: +1 where it is
    /// to the LEFT of the loop's direction of travel in the domain (a
    /// counter-clockwise perimeter, a clockwise hole), -1 where it is to
    /// the right. The left normal (-t_y, t_x) of a boundary tangent t times
    /// this sign points INTO the domain. Loops are not required to run one
    /// way or the other -- holes come in both directions -- so whatever
    /// needs an inward normal asks here (inward_sign) instead of assuming.
    /// One entry per loop, from domain_boundary_curves: set by
    /// compute_domain_boundary, and again by compute_domain_mesh for the
    /// curves that are meshed (they may have been replaced in between).
    std::vector<double> loop_inward;
    std::vector<std::vector<std::vector<VertexHandle> > > domain_boundary_vertices;
    std::vector<std::vector<std::vector<double> > > domain_boundary_params;

    /// Simplified domain: compute_domain_boundary ends by replacing
    /// domain_boundary_curves with their approximation by straight lines,
    /// parabolas and circles (simplify_domain), once the holes are in place
    /// and before the automatic h-widths are computed. The samples keep
    /// their number and order, so everything indexed by them (boundary
    /// points in 3D, domain_boundary_params) stays as it is. If the
    /// simplified loops would not bound a valid domain, the developed ones
    /// are kept and simple_domain_problem tells why (with a warning on
    /// std::cerr). The helper surface that positions the holes always uses
    /// the developed perimeter. From InputParams::simple_domain; may be
    /// changed until compute_domain_boundary runs.
    bool simple_domain = false;
    /// SimpleDomain::Options::min_bulge of the simplified domain.
    double simple_domain_min_bulge = 0.1;
    /// SimpleDomain::Options::min_reverse_bulge of the simplified domain.
    double simple_domain_min_reverse_bulge = 0.01;
    /// SimpleDomain::Options::min_ellipse of the simplified domain.
    double simple_domain_min_ellipse = 0.05;
    /// The curves of the simplified domain, if domain_boundary_curves are
    /// the samples of one (simple_domain_applied); empty otherwise.
    SimpleDomain simple_domain_shape;
    bool simple_domain_applied = false;
    /// Why the domain was not simplified although that was asked for.
    std::string simple_domain_problem;
    /// Replaces domain_boundary_curves by their simplified domain now,
    /// whatever simple_domain says, and sets simple_domain_shape,
    /// simple_domain_applied, simple_domain_problem and loop_inward. For
    /// use between compute_domain_boundary and compute_domain_mesh; the
    /// automatic h-widths depend on the curves and are not recomputed here
    /// (compute_auto_h_widths). False, with the curves unchanged and the
    /// reason in @p why, if the result would not be a valid domain.
    bool simplify_domain(std::string* why = nullptr);
    /// If set, the simplified domain has these lines, parabolas and circles
    /// instead of fitted ones (see SimpleDomainGiven: curves set by hand).
    /// To be set after load_ribbons, which clears it -- the curves belong to
    /// the sides that were loaded --, and before the domain is simplified
    /// (compute_domain_boundary with simple_domain or implicit_parameters,
    /// or simplify_domain). If they cannot be used, the domain is not
    /// simplified and simple_domain_problem says why.
    std::optional<SimpleDomainGiven> simple_domain_given;

    /// Implicit local parameters: compute_local_parameters sets s and h of
    /// every side at every vertex of the domain mesh in closed form from
    /// the distances of the vertex to the lines, parabolas and circles of
    /// the simplified domain (SimpleDomain::computeParameters), instead of
    /// solving for the harmonic ones. With this set,
    /// compute_domain_boundary simplifies the domain whatever simple_domain
    /// says. The h-widths of the perimeter are used as they are
    /// (use_h_widths, or those of restrict_params), the deformation of
    /// the parameters follows as for the harmonic ones. The boundary
    /// vertices get h = 0 on their side exactly. On the perimeter s is not
    /// the curve parameter of the boundary samples (as it is for the
    /// harmonic parameters), so a boundary vertex of the surface mesh is on
    /// the boundary curve, but not at the sample of its index; on a hole s
    /// is mapped so that it is. If the parameters cannot be computed --
    /// the domain was not simplified, the perimeter has fewer than three
    /// sides, a hole has corners (its loop is not periodic), or a value is
    /// not finite somewhere -- the harmonic parameters are used and
    /// implicit_parameters_problem tells why (with a warning on std::cerr).
    bool implicit_parameters = false;
    SimpleDomain::Distance implicit_distance = SimpleDomain::Distance::Radial;
    SimpleDomain::LineDistance implicit_line_distance = SimpleDomain::LineDistance::Smooth;
    SimpleDomain::ReversedDistance implicit_reversed_distance = SimpleDomain::ReversedDistance::Capped;
    double implicit_reversed_reach = 0.75;
    SimpleDomain::ReversedContinuation implicit_reversed_continuation = SimpleDomain::ReversedContinuation::Tangent;
    SimpleDomain::ReversedCap implicit_reversed_cap = SimpleDomain::ReversedCap::Blend;
    SimpleDomain::ReversedOverlap implicit_reversed_overlap = SimpleDomain::ReversedOverlap::Normals;
    SimpleDomain::ReversedSeam implicit_reversed_seam = SimpleDomain::ReversedSeam::Band;
    double implicit_reversed_band = 6.0;
    int implicit_reversed_delta_power = 4;
    double implicit_pullback = 2.0;
    SimpleDomain::FarSides implicit_far_sides = SimpleDomain::FarSides::Pullback;
    SimpleDomain::HoleDistance implicit_hole_distance = SimpleDomain::HoleDistance::Radial;
    SimpleDomain::HoleWeight implicit_hole_weight = SimpleDomain::HoleWeight::Partner;
    double implicit_hole_partner = 1.0;
    SimpleDomain::SideParameter implicit_side_parameter = SimpleDomain::SideParameter::Blended;
    SimpleDomain::Calibration implicit_calibration = SimpleDomain::Calibration::Spline;
    SimpleDomain::CalibrationEnds implicit_calibration_ends = SimpleDomain::CalibrationEnds::Quadratic;
    double implicit_foot_softness = 0.5;
    bool implicit_arc_length = false;
    double implicit_blend_power = 1.0;
    double implicit_shepard_power = 2.0;
    SimpleDomain::Reparameterization implicit_reparameterization = SimpleDomain::Reparameterization::None;
    double implicit_deviation_threshold = 0.2;
    double implicit_cut_fade = 0.0;
    bool implicit_angle_weighted_corners = false;
    int implicit_line_blend_order = 2;
    int implicit_parabola_blend_order = 2;
    int implicit_cut_fade_order = 1;
    /// See InputParams, of the same names.
    SimpleDomain::Options::Fit simple_domain_fit = SimpleDomain::Options::Fit::Parameter;
    size_t simple_domain_fit_iterations = 200;
    bool simple_domain_arc_samples = false;
    /// InputParams::uniform_hole_sampling.
    bool uniform_hole_sampling = false;
    /// What InputParams::compatible_corner_twists and
    /// compatible_corner_derivatives found and did when the ribbons were
    /// loaded, per loop (a loop without corners has no entries). Without
    /// either option: the gaps as they are, nothing changed.
    std::vector<CornerCompatibilityReport> corner_compatibility;
    /// The parameters in s_coords and h_coords are the implicit ones.
    bool implicit_parameters_applied = false;
    std::string implicit_parameters_problem;
    /// Sets s_coords and h_coords to the implicit parameters now (see
    /// implicit_parameters), from simple_domain_shape and the domain mesh.
    /// False, with both unchanged and the reason in @p why, if they cannot
    /// be computed. compute_local_parameters calls this.
    bool compute_implicit_parameters(std::string* why = nullptr);
    /// The options the implicit parameters are computed with, as the
    /// settings above say; with SideParameter::ConfocalBezier or
    /// ConfocalShepard the deviations of the sides of simple_domain_shape
    /// are part of them (SimpleDomain::ParameterOptions::side_deviation:
    /// they say which sides take the confocal form), and with a
    /// re-parameterization the functions fitted for the sides
    /// (side_spline, and with Ribbon the table ribbon_parameter). Both are
    /// worked out anew at every call.
    SimpleDomain::ParameterOptions implicit_parameter_options() const;
    /// What the implicit parameters are formed from at every vertex of the
    /// domain mesh (details[vertex]: the distances from the curves of the
    /// simplified domain and the weights, see
    /// SimpleDomain::ParameterDetails), computed again as
    /// compute_implicit_parameters computes them, with the options and
    /// h-widths that are set now. For inspection; the parameters do not
    /// change. False, with the reason in @p why, where
    /// compute_implicit_parameters would fail.
    bool implicit_parameter_details(std::vector<SimpleDomain::ParameterDetails>& details,
                                    std::string* why = nullptr) const;
    /// The same at points of the plane of the domain, in the domain or out
    /// of it (details[k] for points[k]): the distances are functions of the
    /// whole plane, and how they go on beyond the domain tells much about
    /// them. A point is not taken as one of the boundary: its distances are
    /// as the formulas give them. Beyond the domain the weights and views
    /// are the formulas continued, and mean nothing more; where the
    /// library could not form the parameters of a point its details are
    /// as far as it came (ParameterDetails::distance is set whenever the
    /// arguments fit the domain). False, with the reason in @p why, if the
    /// domain is not simplified or does not belong to the patch.
    bool implicit_parameter_details_at(const std::vector<SimpleDomain::Vec3>& points,
                                       std::vector<SimpleDomain::ParameterDetails>& details,
                                       std::string* why = nullptr) const;


    size_t num_loops = 0;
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

    bool restrict_params = false;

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
    /// The deformation of a side of a periodic loop, in h alone:
    ///     h' = h + (y - 1/2) h (1 - h),
    /// which is deform_parameters with the centre (1/2, y) in the middle
    /// of a side (s = 1/2), taken for every s.
    static double deform_periodic(double y, double h);
    /// The s that the blends of a side use at a vertex of the domain mesh:
    /// the deformed one on a deformed side.
    double blend_s(size_t vertex, size_t loop, size_t side) const;

    double global_inner_loop_scale = 1.0;

    /// Mean alpha of every side after compute_initial_placement (1 before).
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

    // ---- Constrained ribbons: see ConstrainedRibbon.hpp, src/RibbonConstraints.cpp ----
    //
    // The ribbons of the sides, as loaded, are DIRECTION BLENDS: each fixes
    // the tangent plane along its side. A side can be given scalar
    // functions alpha and beta (its constraint); apply_constraints then
    // replaces its ribbon by the one with the cross derivative
    // alpha D + beta R_s, which keeps that tangent plane. Without
    // constraints nothing changes: `ribbons` are the input ribbons.
    //
    //   load_ribbons / read*            the sides and their direction blends
    //   set_constraint(s), set_control_vector, compute_initial_placement
    //                                   change the scalars only
    //   apply_constraints               rebuilds `ribbons` from them
    //   compute_blend_functions, evaluate_mesh
    //
    // apply_constraints may be called at any time after loading. The domain
    // and the local parameters are not recomputed by it: they are those of
    // the ribbons in effect when compute_domain_boundary ran. (For a patch
    // without holes the domain depends on the tangent planes only, so it is
    // the same for any constraints.)

    /// See InputParams; may be changed before apply_constraints.
    ConstrainedRibbonOptions::Form constraint_form = ConstrainedRibbonOptions::Form::ExactG1;
    double ng1_tolerance = 0.1;
    size_t ng1_max_refinements = 0;
    bool ng1_keep_end_derivatives = false;
    bool init_placement_alpha_only = false;
    size_t init_placement_pinned_ends = 0;
    /// compute_local_parameters has run the initial placement asked for by
    /// ribbon_init_placement (it does so once per load_ribbons).
    bool init_placement_done = false;

    /// The direction blends, [loop][side]: the ribbons as loaded (after
    /// merging and rescaling to the cross-degree). Empty until the first
    /// apply_constraints; `ribbons` are then the constrained ones.
    std::vector<std::vector<Ribbon> > direction_ribbons;
    /// The scalar functions of every side, [loop][side]; empty scalars (and
    /// an empty table) mean alpha = 1, beta = 0. Change them through
    /// set_constraint, or directly and consistently (RibbonScalars::check).
    std::vector<std::vector<RibbonScalars> > constraints;
    /// What apply_constraints did, [loop][side].
    std::vector<std::vector<ConstrainedRibbonReport> > constraint_reports;
    /// The input ribbons that make up every side, in order, [loop][side]:
    /// more than one where smooth corners were merged.
    std::vector<std::vector<std::vector<size_t> > > side_inputs;
    /// Data of .ngbs files that is kept but not interpreted: the "control
    /// vector mode", and the control vectors listed with every input
    /// ribbon, [loop][input ribbon].
    int input_control_vector_mode = 0;
    std::vector<std::vector<std::vector<ControlVector> > > input_control_vectors;

    /// The direction blend of a side: its ribbon as loaded.
    const Ribbon& direction_ribbon(size_t loop, size_t side) const;
    /// Whether the side is a closed ribbon (periodic scalars).
    bool closed_side(size_t loop) const;
    /// The scalars of a side as they are in effect: those set, else the
    /// identity in the default basis (RibbonScalars::identity, cubic).
    RibbonScalars side_scalars(size_t loop, size_t side) const;
    /// Sets the scalars of a side (empty: back to the identity). False,
    /// with the side unchanged, if they are invalid or do not fit the side:
    /// periodic scalars belong to closed ribbons and only to them; the
    /// ribbon needs two control rows; a C1 loop of Bezier ribbons
    /// (merge_inner_c1) cannot be constrained.
    bool set_constraint(size_t loop, size_t side, const RibbonScalars& scalars, std::string* error = nullptr);
    /// The same for every side ([loop][side], as the sides are after
    /// merging); nothing is changed unless all of them are accepted.
    bool set_constraints(const std::vector<std::vector<RibbonScalars> >& scalars, std::string* error = nullptr);
    /// Rebuilds `ribbons` from the direction blends and the scalars, in the
    /// form constraint_form (sides with the identity get their input ribbon
    /// back, to the last bit), and brings the data that depends on the
    /// control points up to date: num_cols and the sampled boundary cross
    /// derivatives. The blend functions are kept if no ribbon changed its
    /// degree or knots (and the patch is not a Displacement GBS), otherwise
    /// they are cleared: call compute_blend_functions if blend_functions is
    /// empty (calling it always is correct too), then evaluate. A side
    /// whose ribbon cannot be built keeps its direction blend; the result
    /// is then false and @p error names the side.
    bool apply_constraints(std::string* error = nullptr);
    /// The control vector of a side at s: the cross derivative
    /// alpha D + beta R_s with respect to the h of the blends (before any
    /// drawback), from the scalars as they are set, whether applied or not.
    /// @p base (optional) receives the boundary point. For display, draw
    /// base + vector / deg_h[loop][side]: the point of the second control
    /// row.
    Geometry::Vector3D control_vector(size_t loop, size_t side, double s, Geometry::Point3D* base = nullptr) const;
    /// Changes the scalars of the side so that its control vector at s
    /// becomes @p vector (its component in the tangent plane), by the local
    /// edit of setScalarValues. @p pinned_ends: how many coefficients of
    /// the scalars at each end of the side are left alone (1: the cross
    /// derivatives at the corners stay; 2: the twists as well; see PINNED
    /// ENDS in ConstrainedRibbon.hpp). Call apply_constraints afterwards.
    bool set_control_vector(size_t loop, size_t side, double s, const Geometry::Vector3D& vector,
                            size_t pinned_ends = 1, std::string* error = nullptr);

    /// Options of the initial placement.
    struct InitialPlacementOptions {
      /// Set only alpha (the paper's rule), not beta.
      bool alpha_only = false;
      /// Degree of the scalars of sides that have none yet.
      size_t scalar_degree = 3;
      /// Samples per side: at least min_samples, and samples_per_coefficient
      /// for every coefficient of the scalars.
      size_t min_samples = 33;
      size_t samples_per_coefficient = 8;
      /// How often the knots of the scalars may be refined: while the
      /// fitted scalars deviate from a sample by more than fit_tolerance
      /// times the mean alpha, every knot span of the scalars is halved and
      /// the fit repeated. 0, the default: never, so that the scalars keep
      /// the knots they have (those of the ribbon, for a side without
      /// scalars) and InitialPlacementSide::fit_error tells how well they
      /// fit. Refinement helps most on a side that ends in a reflex corner
      /// of the domain, where the samples change abruptly. Refined scalars
      /// carry more control vectors, and in the exact (G1) form their knots
      /// become knots of the ribbon.
      double fit_tolerance = 0.05;
      size_t max_refinements = 0;
      /// How many coefficients of the scalars at each end of an open side
      /// the placement leaves as they are (PINNED ENDS in
      /// ConstrainedRibbon.hpp): 0, the default, none -- the cross
      /// derivatives at the corners are placed like the rest; 1 keeps
      /// them; 2 keeps the twists at the corners as well. A side whose
      /// scalars then have no free coefficient (cubic scalars without
      /// interior knots, with 2) is not placed, unless max_refinements
      /// lets it gain knots.
      size_t pinned_ends = 0;
      /// Smallest angle, in degrees, that the vector to the isoline point
      /// may make with the boundary (not used with alpha_only). Samples
      /// below it -- next to a reflex corner, or in a very sharp one --
      /// take the values of the nearest sample that meets it.
      double min_angle = 15.0;
    };
    /// What the initial placement found for a side.
    struct InitialPlacementSide {
      bool placed = false;        ///< the scalars of the side were set
      size_t samples = 0;         ///< isoline points found
      size_t extended = 0;        ///< samples that took the values of a neighbour (reflex corners)
      double fit_error = 0.0;     ///< largest deviation of the scalars from a sample
      double mean_alpha = 1.0, min_alpha = 1.0, max_alpha = 1.0;
      std::string note;           ///< why the side was left alone, if it was
    };
    /// [loop][side]; filled by compute_initial_placement.
    std::vector<std::vector<InitialPlacementSide> > init_placement_report;

    /// Initial placement after Section 4.1 of the paper. With d the
    /// cross-degree of a side, the second control row of its ribbon stands
    /// for the h = 1 / d isoline of the patch. For sampled parameters s the
    /// domain point with the blend parameters (s, 1 / d) of the side is
    /// located in the domain mesh, and the vector to it from the boundary
    /// point (s, 0) is lifted to the tangent plane of the direction blend:
    /// its component along the boundary goes to the unit tangent, its
    /// inward normal component to the inward direction of the plane, and
    /// its length is scaled by the ratio of the 3D to the 2D boundary
    /// length there (the domain being a development of the boundary).
    ///  - default: the lifted vector IS the first cross difference, so
    ///    alpha and beta are its components in the basis (D, R_s). At a
    ///    corner it runs along the adjacent side, as far as that side's
    ///    parameterization says.
    ///  - alpha_only: alpha = length of the lifted vector / length of the
    ///    first cross difference of the direction blend (the paper's
    ///    l_i / |D(s_i)|); beta is left as it is.
    /// The samples are approximated by the scalars of the side (those set,
    /// else the default basis), which become its constraint; alpha must
    /// come out positive. Two special places: next to a reflex corner of
    /// the domain the isoline turns around the corner, and the samples
    /// there take the values of the nearest sample whose vector still
    /// points into the domain (InitialPlacementOptions::min_angle); and where the
    /// boundary curve of a merged side is only C0, beta is made to vanish
    /// (sharpKnots), since the derivative R_s jumps there. To be called after compute_local_parameters (it
    /// uses the parameters the blends use: deformed, with the drawback),
    /// and to be followed by apply_constraints. Sides that cannot be placed
    /// (see the report) keep their scalars and make the result false.
    /// init_placement_scales receives the mean alpha of every side.
    bool compute_initial_placement(const InitialPlacementOptions& options, std::string* error = nullptr);
    bool compute_initial_placement(std::string* error = nullptr);

    bool debug_outputs = false;

    SurfGBS();

    // cross_degrees: optional h-degree of each side (same shape as
    // ribbon_surfs; 0: not given). central_cp: optional central control
    // point (nullptr: computed from the ribbons). periodic_loops: optional
    // flag per loop marking the inner loops given as ONE closed ribbon
    // built by makePeriodicRibbon. Returns false if a marked loop is the
    // perimeter, has more than one side, or is not in that form (such a
    // loop is then treated as an ordinary one, which is not meaningful);
    // and, with nothing changed, if target_length is not a positive number
    // or a ribbon is more than 100000 times as long as it.
    bool load_ribbons(const std::vector<std::vector<Ribbon> >& ribbon_surfs, const InputParams& params,
      const std::vector<std::vector<size_t> >& cross_degrees = {},
      const Eigen::Vector3d* central_cp = nullptr,
      const std::vector<bool>& periodic_loops = {});
    void load_ribbons_and_evaluate(const std::vector<std::vector<Ribbon> >& ribbon_surfs, Mesh& mesh, const InputParams& params, SurfaceType surface_type = GBS);

    void init_data();

    /// The readers (doc/file-formats.md). Each parses the whole file first:
    /// for a file that cannot be opened, is truncated, has something else
    /// where a number is expected, or gives counts, degrees or knots that
    /// cannot be, it reports the problem on std::cerr, returns false and
    /// leaves the object as it was. Otherwise the ribbons are passed to
    /// load_ribbons, whose result is returned.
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
    /// Replaces the perimeter in domain_boundary_curves, as
    /// compute_domain_boundary has developed it, by the polygon of
    /// domain_type (POLYGONAL or REGULAR), and sets domain_polygon and
    /// domain_type_applied. Every side keeps its samples: they are placed
    /// along the straight side at the fractions of the side's length in 3D
    /// at which they lie on the boundary. The polygon runs the way the
    /// developed perimeter does and is laid on its corners as nearly as a
    /// rigid motion can (least squares), so that it is where the curved
    /// domain would be. Called by compute_domain_boundary;
    /// false, with the curves unchanged and the reason in @p why and in
    /// domain_type_problem, if there is no such polygon.
    bool make_polygonal_domain(std::string* why = nullptr);
    bool compute_domain_mesh();
    /// Sets loop_inward from domain_boundary_curves as they are now: the
    /// sign of the area a loop encloses there, counted the other way round
    /// for the inner loops (loop 0 is the perimeter).
    void update_loop_inward();
    /// loop_inward[loop] -- or, if that was not set for the loops there are
    /// (domain_boundary_curves filled without compute_domain_boundary or
    /// compute_domain_mesh), the same sign computed from the curves now.
    /// +1 for a loop that does not exist.
    double inward_sign(size_t loop) const;
    bool compute_local_parameters();
    bool compute_blend_functions();
    bool evaluate_mesh(Mesh& mesh, bool reset = true, SurfaceType surface_type = GBS);
    bool evaluate_mesh_gbs(Mesh& mesh, bool reset = true);
    /// The biharmonic surface on the domain mesh (doc/blending.md). False,
    /// with a message on std::cerr, if its linear system cannot be solved;
    /// the mesh is then not given a surface.
    bool evaluate_mesh_biharmonic(Mesh& mesh, bool reset = true);

    bool compute_harmonic_parameters();
    /// compute_implicit_parameters and implicit_parameter_details: the
    /// parameters of every vertex of the domain mesh, and optionally what
    /// they were formed from, without changing anything.
    bool implicit_parameters_at_vertices(std::vector<std::vector<std::vector<double> > >& s,
                                         std::vector<std::vector<std::vector<double> > >& h,
                                         std::vector<SimpleDomain::ParameterDetails>* details,
                                         std::string* why) const;
    bool compute_deformed_parameters();

    static std::vector<double> periodicC1CubicBSplineBasis(double u, size_t N);

    // ---- Closed (periodic) ribbons: see src/PeriodicRibbon.cpp ----

    /// Builds a closed ribbon, periodic in u, from m control columns and
    /// m + 1 knots t_0 <= ... <= t_(m-1) < t_m (period t_m - t_0; any
    /// offset and scale; a knot may repeat up to `degree` times). @p cpts holds the columns one after the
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

    /// Runs compute_initial_placement with the default options; kept for
    /// its name. The scales are the mean alpha of every side.
    void find_init_placement_scales();

    /// See InputParams, of the same names.
    double mesh_min_angle = 25.0;
    double mesh_area_factor = 1.0;
    LoopFlattener::PlacementOptions hole_fit;

    void merge_smooth_corners();
    /// InputParams::merge_continuity.
    int merge_continuity = 1;
    /// See InputParams::merge_angle_tolerance (degrees).
    double merge_angle_tolerance = 5.0;

    void compute_auto_h_widths(double turning_angle = 30.0, double length_ratio = 2.0);

    /// The first and the last knot span of non-zero length of a ribbon
    /// along its side, as fractions of its parameter range ({1, 1} for a
    /// ribbon of one span).
    static std::array<double, 2> end_knot_spans(const Ribbon& ribbon);
    /// Sets h_widths from the knots of the neighbours (restrict_params):
    /// towards the previous side its last knot span, towards the next its
    /// first. Loops without corners are left at full width.
    /// compute_local_parameters calls this if restrict_params is set, so
    /// that these widths replace whatever h_widths held.
    void set_knot_span_h_widths();
    /// Whether compute_local_parameters reads h_widths: with use_h_widths
    /// or restrict_params (else every width counts as 1).
    bool h_widths_in_effect() const { return use_h_widths || restrict_params; }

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