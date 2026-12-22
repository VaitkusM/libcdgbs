#pragma once

/// @file ConstrainedRibbon.hpp
/// Constrained ribbons after Salvi, Vaitkus and Varady, "Constrained
/// modeling of multi-sided patches", Computers & Graphics 114 (2023).
///
/// THE MODEL. A ribbon has two control rows: row 0 is the boundary curve
/// C(s), row 1 gives the cross derivative. An input ribbon is read as a
/// DIRECTION BLEND: with d the cross-degree of the side (the Bezier degree
/// of its blend functions in h), its cross derivative
///
///     D(s) = d (Q1(s) - Q0(s))                (Q0 = C, Q1: the two rows)
///
/// only fixes the tangent plane along the boundary, which is spanned by
/// D(s) and the derivative R_s(s) = C'(s). The ribbon that is actually
/// blended has the cross derivative (Eq. 2 of the paper)
///
///     R_h(s) = alpha(s) D(s) + beta(s) R_s(s),
///
/// i.e. the second row P1(s) = C(s) + R_h(s) / d. The scalar functions
/// alpha (scaling) and beta (shearing) are B-splines, here RibbonScalars.
/// Whatever their values, R_h stays in the tangent plane of the direction
/// blend, so the patch keeps its G1 connection to whatever defined D.
/// alpha = 1, beta = 0 is the input ribbon itself. alpha and beta do not
/// depend on the cross-degree (both sides of Eq. 2 are derivatives).
///
/// TWO FORMS of the constrained ribbon (Section 4.1 of the paper):
///  - ExactG1: the product is represented exactly. With scalars of degree a
///    on a ribbon of degree p the result has degree p + a (6 for cubics),
///    over the knots of both with raised multiplicities; the boundary curve
///    is degree-elevated, not changed. Algebraic G1.
///  - ApproxNG1: degree and knots of the input ribbon are kept. Row 0 is the
///    input's, row 1 is the least-squares approximation of the exact one
///    (end points kept; on request the end derivatives as well,
///    ng1_keep_end_derivatives). The tangent plane then deviates by a small angle,
///    which is measured and reported. On request (ng1_max_refinements > 0;
///    not by default, so that the input's representation is preserved) the
///    knot vector is refined (every span halved) and the fit repeated while
///    the angle exceeds the tolerance. Numerical G1.
///
/// CONTROL VECTORS (Section 3.3). The control vector at parameter s is the
/// cross derivative R_h(s); drawn from C(s) it is usually scaled by 1 / d,
/// so that it ends on the second control row. Prescribing it fixes
/// alpha(s) and beta(s), its components in the basis (D(s), R_s(s)); a
/// component out of the tangent plane cannot be represented and is dropped.
/// setScalarValues changes the scalars locally, by moving the one or two
/// coefficients whose Greville abscissae surround s (Piegl and Tiller,
/// Section 11.2); interpolateScalarValues meets several values at once
/// with the smallest change of the coefficients. More freedom comes from
/// elevateScalarDegree and insertScalarKnot, which keep the functions.
/// The edits and the initial placement can be told to leave the corners of
/// the patch alone: the end values of the scalars (the cross derivatives at
/// the corners), or the end values and end derivatives (the twists too);
/// see PINNED ENDS below.
///
/// CLOSED RIBBONS (periodic in s, SurfGBS::makePeriodicRibbon) are handled
/// in their wrapped form, and so are their scalars: an ordinary B-spline
/// over [0, 1] with unclamped knots, whose first `degree` coefficients are
/// repeated at the end.
///
/// The initial values of alpha and beta from the parameterization of the
/// domain (Section 4.1) need the domain: SurfGBS::compute_initial_placement.

#include <geometry.hh>

#include <cstddef>
#include <string>
#include <vector>

namespace libcdgbs {

/// The scalar functions alpha and beta of one side: two B-splines of the
/// same degree over the same knots, on [0, 1].
struct RibbonScalars {
    using Ribbon = Geometry::BSSurface;

    size_t degree = 3;
    /// Clamped over [0, 1]; for a closed ribbon the wrapped periodic form
    /// (knots[degree] = 0, knots[size()] = 1, see the file comment).
    Geometry::DoubleVector knots;
    /// knots.size() - degree - 1 coefficients each.
    std::vector<double> alpha, beta;
    /// Closed side: the coefficients repeat with the period
    /// size() - degree. Edits keep the copies equal.
    bool periodic = false;

    /// No scalars given: stands for alpha = 1, beta = 0.
    bool empty() const { return alpha.empty(); }
    size_t size() const { return alpha.size(); }
    /// Number of independent coefficients per function.
    size_t freedom() const { return periodic && size() > degree ? size() - degree : size(); }
    /// alpha = 1 and beta = 0 exactly (also if empty).
    bool isIdentity() const;
    /// alpha is one number and beta is 0: every coefficient of alpha has
    /// exactly the same value (given in @p factor) and every one of beta is
    /// exactly 0, whatever the degree and the knots. The identity is the
    /// case factor = 1; empty scalars count as it. Such scalars only scale
    /// the cross derivative, and the ribbon keeps its representation
    /// (buildConstrainedRibbon).
    bool isConstantScale(double* factor = nullptr) const;
    double alphaAt(double s) const;
    double betaAt(double s) const;
    /// Greville abscissae of the coefficients (where a single coefficient
    /// controls the value most directly; natural places for control vectors).
    std::vector<double> greville() const;
    /// Empty string if the data is consistent, else what is wrong.
    std::string check() const;

    /// alpha = 1, beta = 0 in the basis the paper suggests for @p direction:
    /// degree @p degree over the breakpoints of the ribbon's knots in s
    /// (simple knots; knots of full multiplicity at the sharpKnots of the
    /// ribbon), i.e. Bezier scalars for a Bezier ribbon. @p periodic:
    /// the ribbon is closed (wrapped form), and so are the scalars.
    static RibbonScalars identity(const Ribbon& direction, size_t degree = 3, bool periodic = false);
    /// The constant functions alpha = @p a, beta = @p b in that basis. With
    /// @p degree 0 the basis is the single constant over [0, 1], whatever
    /// the knots of the ribbon are (functions of degree 0 with several
    /// coefficients would be discontinuous).
    static RibbonScalars constant(const Ribbon& direction, double a, double b, size_t degree = 3,
                                  bool periodic = false);
};

/// The same functions with the degree raised by @p times (new degrees of
/// freedom, Section 3.4 of the paper). False if the scalars are invalid.
bool elevateScalarDegree(RibbonScalars& scalars, size_t times = 1);
/// The same functions with a (simple) knot added at @p s in (0, 1); a knot
/// already there gains a multiplicity, up to the degree. False if @p s is
/// outside (0, 1), the knot is already full, or the scalars are invalid
/// or of degree 0 (a constant has no knot to add: raise its degree first).
bool insertScalarKnot(RibbonScalars& scalars, double s);
/// The same functions with every knot span halved (false as above).
/// (All three: a function that is one number keeps exactly that value in
/// every coefficient, so the identity stays the identity and a constant
/// scale a constant scale.)
bool refineScalars(RibbonScalars& scalars);

/// The scalars of a side merged from several ribbons at smooth corners
/// (SurfGBS::merge_smooth_corners): piece k covers [k / n, (k + 1) / n] of
/// the merged side. The pieces must have the same degree (they may have
/// interior knots, unlike the ribbons that can be merged); their beta is divided by n,
/// because the derivative R_s of the merged side is n times that of the
/// piece. The joints are C0: where two pieces disagree at a joint, the
/// value of the earlier one is kept (as for the control points of the
/// merged ribbon). False (and @p merged untouched) if the pieces do not fit.
bool joinScalars(const std::vector<RibbonScalars>& pieces, RibbonScalars& merged);
/// The inverse: the scalars of a merged side as those of its @p count
/// pieces, piece k being the part over [k / count, (k + 1) / count] in its
/// own parameter, with beta multiplied by count. Exact; the joints need not
/// be knots of the merged scalars (a knot within 1e-10 of a joint counts as
/// lying on it). False (@p pieces untouched) for periodic, invalid or
/// empty scalars, for no pieces, and for scalars of degree 0 asked for as
/// more than one piece.
bool splitScalars(const RibbonScalars& merged, size_t count, std::vector<RibbonScalars>& pieces);

/// A control vector: the cross derivative R_h prescribed at parameter s.
struct ControlVector {
    double s = 0.5;
    Geometry::Vector3D vector;
};

/// What to prescribe with a scalar edit: the values of alpha and beta at s.
struct ScalarValue {
    double s = 0.5, alpha = 1.0, beta = 0.0;
};

/// Least-squares approximation of sampled values by the scalars, in the
/// basis they have (Section 4.1 of the paper: the sampled scaling is
/// approximated by a function of a given degree and knot vector). Only the
/// functions asked for are replaced. @p smoothing weighs the second
/// differences of the coefficients against the mean squared error; a small
/// value only settles coefficients that the samples leave undetermined.
/// @p max_error (optional) receives the largest deviation from a sample.
/// @p beta_zeros: parameters where beta must be exactly 0; the scalars need
/// a coefficient that is their value there (a knot of full multiplicity, as
/// RibbonScalars::identity gives at the sharp knots of a ribbon).
/// @p pinned_ends: the coefficients at each end of an open side that keep
/// the values they have (see PINNED ENDS below); with every coefficient
/// pinned the functions stay as they are.
/// False (scalars untouched) with fewer than two samples or invalid input.
bool fitScalars(RibbonScalars& scalars, const std::vector<ScalarValue>& samples, bool fit_alpha = true,
                bool fit_beta = true, double smoothing = 1e-8, double* max_error = nullptr,
                const std::vector<double>& beta_zeros = {}, size_t pinned_ends = 0);

/// The parameters inside a ribbon where its boundary curve is only C0: the
/// knots of full multiplicity, which is what the merging of ribbons at
/// smooth corners leaves. The derivative R_s is not continuous there (the
/// pieces have their own speeds), so the shear beta R_s is continuous only
/// if beta vanishes: the exact form of a constrained ribbon needs
/// beta = 0 at these parameters.
std::vector<double> sharpKnots(const RibbonScalars::Ribbon& direction, bool periodic = false);

/// The parts of Eq. 2 at @p s: the direction D, the derivative R_s of the
/// boundary curve, and the boundary point. @p cross_degree is d. False if
/// the ribbon does not have exactly two control rows.
bool directionFrame(const RibbonScalars::Ribbon& direction, size_t cross_degree, double s,
                    Geometry::Vector3D& d, Geometry::Vector3D& rs, Geometry::Point3D* point = nullptr);

/// The control vector at @p s: R_h(s) = alpha(s) D(s) + beta(s) R_s(s).
/// Empty scalars: D(s).
Geometry::Vector3D controlVector(const RibbonScalars::Ribbon& direction, const RibbonScalars& scalars,
                                 size_t cross_degree, double s);

/// The components of @p vector in the basis (D(s), R_s(s)): its orthogonal
/// projection onto the tangent plane, so that alpha D + beta R_s is the
/// nearest vector that keeps G1. @p off_plane (optional) receives the
/// length of the dropped normal component. False where D and R_s are
/// parallel (or one of them vanishes).
bool decomposeControlVector(const RibbonScalars::Ribbon& direction, size_t cross_degree, double s,
                            const Geometry::Vector3D& vector, double& alpha, double& beta,
                            double* off_plane = nullptr);

/// PINNED ENDS. The functions below that change scalars take @p pinned_ends:
/// how many coefficients at each end of an open side they must leave as
/// they are.
///   0  none;
///   1  the end coefficients, i.e. the values alpha, beta at the corners:
///      the cross derivatives at the corners of the patch stay (the corner
///      control points of the ribbon's second row);
///   2  the two coefficients at each end, i.e. the end values and the end
///      derivatives of alpha and beta: the twists at the corners stay as
///      well (the 2 x 2 corner control points of the ribbon).
/// Cubic scalars without interior knots have four coefficients: with 2
/// nothing is left to change, and more freedom has to be added first
/// (insertScalarKnot, elevateScalarDegree, refineScalars). Closed sides
/// have no ends; the count is ignored for them. (The count converts from
/// the former flag: false is 0, true is 1.)

/// Makes alpha(s) and beta(s) take the given values by moving the one or
/// two coefficients whose Greville abscissae surround s, in proportion to
/// their distance from s (a single one if s is a Greville abscissa),
/// pinned coefficients excepted. False (scalars untouched) if no
/// coefficient is free there -- also so close to a pinned end that the
/// coefficient would have to move more than a hundred times as far as the
/// value -- or s is outside [0, 1].
bool setScalarValues(RibbonScalars& scalars, const ScalarValue& value, size_t pinned_ends = 1,
                     std::string* error = nullptr);

/// Makes the scalars take all the given values at once, with the smallest
/// (least-squares) change of the coefficients that are not pinned. False
/// (scalars untouched) if the values cannot all be met: add freedom with
/// elevateScalarDegree or insertScalarKnot.
bool interpolateScalarValues(RibbonScalars& scalars, const std::vector<ScalarValue>& values,
                             size_t pinned_ends = 1, std::string* error = nullptr);

/// setScalarValues for a control vector: the vector is decomposed at its
/// parameter and the scalars are made to take these components. Empty
/// scalars are first set to RibbonScalars::identity (of an open side).
bool setControlVector(const RibbonScalars::Ribbon& direction, RibbonScalars& scalars, size_t cross_degree,
                      const ControlVector& cv, size_t pinned_ends = 1, std::string* error = nullptr);
/// interpolateScalarValues for several control vectors.
bool setControlVectors(const RibbonScalars::Ribbon& direction, RibbonScalars& scalars, size_t cross_degree,
                       const std::vector<ControlVector>& cvs, size_t pinned_ends = 1,
                       std::string* error = nullptr);

struct ConstrainedRibbonOptions {
    enum class Form {
        ExactG1,  ///< the exact product: degree raised, algebraic G1
        ApproxNG1 ///< degree kept, least-squares approximation, numerical G1
    };
    Form form = Form::ExactG1;
    /// d: the cross-degree of the side's blend functions.
    size_t cross_degree = 3;
    /// The ribbon is closed (wrapped form); the scalars must be periodic.
    bool periodic = false;
    /// ApproxNG1: largest allowed angle, in degrees, between the tangent
    /// planes of the approximate and the exact ribbon.
    double ng1_tolerance = 0.1;
    /// ApproxNG1: how often the knot vector may be refined (every span
    /// halved) to meet the tolerance. 0, the default, keeps the knots of
    /// the input: the result has the representation of the input, and the
    /// report tells whether the tolerance is met.
    size_t ng1_max_refinements = 0;
    /// ApproxNG1, open ribbons: the second row keeps not only the end
    /// points of the exact one but its end derivatives as well (the control
    /// points next to the end ones are set from them). This preserves the
    /// twists at the corners of a patch -- the derivative of the cross
    /// derivative along the side -- which transfinite schemes and
    /// compatible corner control points rely on. It needs four control
    /// columns in the basis that is fitted (a ribbon with fewer gets them
    /// only once its knots are refined), and it takes freedom from the fit:
    /// where the exact row varies faster near an end than the basis can
    /// follow, the tangent plane deviates more than without. So the knots
    /// should be allowed to refine (ng1_max_refinements); if the tolerance
    /// is still missed in the last round and the fit without the end
    /// derivatives deviates less, that fit is the result
    /// (ConstrainedRibbonReport::end_derivatives_kept).
    bool ng1_keep_end_derivatives = false;
};

/// What buildConstrainedRibbon did.
struct ConstrainedRibbonReport {
    /// The ribbon represents alpha D + beta R_s exactly (ExactG1, or the
    /// scalars are the identity or a constant scale).
    bool exact = true;
    /// Angle between the tangent planes of the result and of the direction
    /// blend along the boundary, in degrees (0 if exact).
    double max_angle = 0.0, mean_angle = 0.0;
    /// ApproxNG1: number of refinements of the knot vector.
    size_t refinements = 0;
    /// ApproxNG1 with ng1_keep_end_derivatives: the result has the end
    /// derivatives of the exact second row.
    bool end_derivatives_kept = false;
    /// ApproxNG1: the tolerance was met.
    bool within_tolerance = true;
    /// SurfGBS::apply_constraints: false if the ribbon could not be built
    /// and the side is blended with its direction blend instead.
    bool built = true;
    /// Largest distance of the second control row, as a curve, from the
    /// exact one.
    double row_error = 0.0;
};

/// The ribbon with the cross derivative alpha D + beta R_s, in the form
/// asked for. The identity (or empty scalars) returns @p direction itself.
/// A constant scale (RibbonScalars::isConstantScale: one number alpha,
/// beta = 0) returns @p direction with its second control row moved to
/// row0 + alpha (row1 - row0): the product alpha D needs no other degree
/// or knots than the ribbon has, so in either form the result is exact and
/// has the representation of the input, also for a ribbon of several
/// spans or a closed one. (It is the shear, beta R_s, and a varying alpha
/// that need the higher degree and the fuller knots of the exact form.)
/// False, with @p result untouched, if the input is inconsistent: not two
/// control rows, a parameter range other than [0, 1], invalid scalars, or
/// (ExactG1) a cross derivative that is not continuous -- beta must vanish,
/// or jump with R_s, at a knot where the boundary curve is only C0.
bool buildConstrainedRibbon(const RibbonScalars::Ribbon& direction, const RibbonScalars& scalars,
                            const ConstrainedRibbonOptions& options, RibbonScalars::Ribbon& result,
                            ConstrainedRibbonReport* report = nullptr, std::string* error = nullptr);

} // namespace libcdgbs
