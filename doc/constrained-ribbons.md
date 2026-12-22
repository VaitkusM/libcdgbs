# Constrained ribbons

`libcdgbs/ConstrainedRibbon.hpp` and the matching functions of `SurfGBS`
implement the constrained modeling of Salvi, Vaitkus and Várady (2023; see
the references in the README): the cross-derivatives of a side are scaled
and sheared without changing the tangent planes along the boundary.

Fields named here belong to `SurfGBS::InputParams` unless stated otherwise;
options are those of `libcdgbs_test`.

## Direction blends

A ribbon with two control rows is read as a *direction blend*. With `d`
the cross-degree of the side, its cross-derivative
`D(s) = d (row1 - row0)` only fixes the tangent plane along the boundary,
which it spans together with the derivative `R_s(s)` of the boundary curve.
The ribbon that is blended has the cross-derivative

    R_h(s) = alpha(s) D(s) + beta(s) R_s(s)

with two scalar B-spline functions per side (`RibbonScalars`): `alpha`
scales the cross-derivative and `beta` shears it. Whatever their values, the
tangent plane stays, so the patch keeps its G1 connection to the surface
that `D` came from.

- A *constant scale* — `alpha` one number, `beta = 0`
  (`RibbonScalars::isConstantScale`: every coefficient of `alpha` exactly
  the same, every one of `beta` exactly 0) — is a ribbon multiplier: the
  ribbon keeps its degree, its knots and its boundary control points, and
  its second row
  becomes `row0 + alpha (row1 - row0)`. This holds in both forms below, for
  scalars of any degree and for ribbons with several spans, merged sides
  and closed ribbons.
- `alpha = 1`, `beta = 0` is the input ribbon. A patch without constraints
  uses it unchanged.
- The scalars do not depend on the cross-degree.
- By default they are cubic. Their knots are the breakpoints of the
  ribbon: simple knots where the boundary curve is smooth, knots of full
  multiplicity where it is only C0 (a corner merged in the C0 form). They
  are Bézier functions for a Bézier ribbon and periodic for a closed
  ribbon.
- `elevateScalarDegree`, `insertScalarKnot` and `refineScalars` add freedom
  without changing the functions.

## The two forms of a constrained ribbon

`constraint_form` selects how the constrained ribbon is represented
(`--g1`, the default, or `--ng1`).

**Exact (G1).** The product is represented exactly. Scalars of degree `a`
on a ribbon of degree `p` give a ribbon of degree `p + a` (6 for cubics)
over the knots of both, with multiplicities raised: a simple knot of a cubic
ribbon becomes five-fold. The boundary curve is degree-elevated, not
changed. (A constant scale is the exception: it needs neither, see above.
It is the shear `beta R_s` and a varying `alpha` that do.)

**Approximate (NG1).** The degree, the knots and the boundary row of the
input are kept, and the second row is the least-squares approximation of
the exact one, with its end points kept. The angle between the tangent
planes of the result and of the direction blend is measured along the side
and reported, together with whether it is within the tolerance
(`ConstrainedRibbonReport`).

| Field | Option | Default | Meaning |
|---|---|---|---|
| `ng1_tolerance` | `--ng1-tolerance <deg>` | 0.1 | Largest accepted angle between the tangent planes |
| `ng1_max_refinements` | `--ng1-refinements <n>` | 0 | While the tolerance is exceeded, every knot span is halved and the fit repeated, at most this many times. With 0 the result has the representation of the input |
| `ng1_keep_end_derivatives` | – | off | On an open ribbon with at least four control columns, the second row also keeps the end derivatives of the exact one (the twists at the corners of the patch), through its control points next to the end ones. If the tolerance is still missed after the last refinement and the fit without them deviates less, that fit is used instead (`ConstrainedRibbonReport::end_derivatives_kept` tells). With `ng1_max_refinements` at its default of 0 this happens whenever the tolerance is missed |

## Control vectors

The control vector of a side at parameter `s` is the cross-derivative
`R_h(s)`. Drawn from the boundary point and divided by `d`, it ends on the
second control row.

Prescribing a control vector fixes `alpha(s)` and `beta(s)`, its components
in the basis `(D(s), R_s(s))`. A component out of the tangent plane is
dropped, so an edit cannot break G1. The scalars follow

- by moving the one or two coefficients whose Greville abscissae surround
  `s` (`setControlVector`, after Piegl and Tiller, Section 11.2), or
- for two or more vectors at once, by the smallest (least-squares) change
  of the coefficients that are not pinned (`setControlVectors`; it fails if
  the values cannot all be met).

## Pinned ends

The edits and the initial placement can leave the corners of the patch
alone. `pinned_ends` is the number of coefficients of `alpha` and `beta`
kept at each end of an open side:

| Value | Kept |
|---|---|
| 0 | Nothing (the default of the initial placement) |
| 1 | The end values, i.e. the cross-derivatives at the corners (the default of the edits) |
| 2 | The end derivatives as well, i.e. the twists, so that the 2 × 2 corner control points of the ribbon stay. In the approximate form, use it together with `ng1_keep_end_derivatives` and `ng1_max_refinements` above 0, and check `end_derivatives_kept` |

It is an argument of `setScalarValues`, `interpolateScalarValues`,
`setControlVector`, `setControlVectors`, `SurfGBS::set_control_vector` and
`fitScalars`, and a field of the initial placement
(`InitialPlacementOptions::pinned_ends`, `init_placement_pinned_ends`,
`--placement-pins <n>`).

Cubic scalars without interior knots have only four coefficients. With
`pinned_ends = 2` they have no freedom left: an edit is refused and the
placement skips the side, until knots are added or the degree is raised.

## Initial placement

`ribbon_init_placement` (`--init-placement`) sets the scalars of every side
from the domain, following Section 4.1 of the paper.

With cross-degree `d`, the second control row of a ribbon stands for the
`h = 1/d` isoline of the patch. For sampled values of `s`, the point of the
domain with the side's blend parameters `(s, 1/d)` is located in the domain
mesh. The vector to it from the boundary point is lifted into the tangent
plane: its tangential component goes to the tangent, its inward component
to the inward direction of the plane, and it is scaled by the local ratio of
the 3D to the 2D length of the boundary at the sample.

- **By default** the lifted vector becomes the first cross difference,
  which sets both `alpha` and `beta`. At a corner the sampled vector then runs
  along the adjacent side of the domain, as the parameterization
  prescribes; the fitted scalars follow it as closely as the fit allows.
- **With `init_placement_alpha_only`** (`--placement alpha`), the rule of
  the paper: `alpha` is the length of the lifted vector divided by that of
  the direction blend's, and `beta` is left as it is.

The sampled values are approximated by the scalars of the side, which by
default keep their knots (those of the ribbon, for a side without scalars).
The largest deviation from a sample is reported
(`InitialPlacementSide::fit_error`). With
`InitialPlacementOptions::max_refinements` above its default of 0, the knot
spans of the scalars are halved while the fit is poor (more than 5% of the
mean `alpha` off a sample), at most that many times. This helps most on a
side that ends in a reflex corner of the domain.

Two special cases:

- Next to a reflex corner of the domain the isoline turns around the
  corner. In the default variant, a sample whose vector makes less than
  `InitialPlacementOptions::min_angle` (15 degrees) with the boundary takes
  the values of the nearest sample that meets it
  (`InitialPlacementSide::extended` counts them). With the alpha-only rule
  the angle is not tested; only samples without an isoline point are filled
  in this way.
- Where the boundary curve of a side merged from several ribbons is only
  C0, `beta` is made to vanish in the default variant, because `R_s` jumps
  there (`sharpKnots`). The scalars of the side need a knot of full
  multiplicity there, as the default ones have; otherwise the side is not
  placed.

A side is not placed either if its ribbon does not have exactly two control
rows or its cross-degree is below 2, if it belongs to a C1 loop of Bézier
ribbons, if too few isoline points are found, or if the fitted `alpha` is
not positive everywhere. Such a side keeps its scalars, and
`InitialPlacementSide::note` gives the reason.

The flag places the ribbons once per `load_ribbons`: computing the
parameters again does not undo later edits.
`SurfGBS::compute_initial_placement` runs the placement on request, with
its options; it is called after `compute_local_parameters` and followed by
`apply_constraints`. `init_placement_report` describes the result per side.

## Using the API

```cpp
libcdgbs::SurfGBS surf;
params.ribbon_init_placement = true;          // or call compute_initial_placement
surf.load_ribbons(ribbons, params);           // the ribbons are the direction blends
surf.compute_domain_boundary();
surf.compute_domain_mesh();
surf.compute_local_parameters();              // places the ribbons, if asked to

// Editing: a control vector on side 2 of loop 0 at s = 0.5.
Geometry::Point3D base;
Geometry::Vector3D cv = surf.control_vector(0, 2, 0.5, &base);
surf.set_control_vector(0, 2, 0.5, cv * 1.3);
surf.apply_constraints();                     // rebuilds the ribbons
surf.compute_blend_functions();
surf.evaluate_mesh(mesh);
```

- `set_constraint` and `set_constraints` set the scalars of a side
  directly. `constraints`, `direction_ribbons` and `constraint_reports`
  hold the state; `side_scalars` gives the scalars in effect.
- `apply_constraints` rebuilds the ribbons. It does not recompute the
  domain or the local parameters.
- A caller that keeps scalars per input ribbon maps them to the sides after
  merging (`side_inputs`) with `joinScalars`, and back with `splitScalars`.

Conditions and limits:

- `alpha` should stay positive. A negative value turns the ribbon to the
  other side of the boundary.
- On a side merged in the C0 form, `beta` must vanish at the joints for the
  exact form to exist.
- A side whose constrained ribbon cannot be built keeps its input ribbon,
  and `apply_constraints` reports it.
- Closed ribbons are supported in both forms. The exact form of a closed
  ribbon has multiple knots, which `makePeriodicRibbon` and the `.mgbs`
  files accept.
- A C1 loop of Bézier ribbons (`merge_inner_c1`) and ribbons with more than
  two rows cannot be constrained.

## Files and the driver

The ribbons of `.ngbs` files are direction blends. The reader applies the
`alpha` and `beta` splines stored with them. Where smooth corners were
merged, the functions of the pieces are joined; this needs functions of one
degree, and is not done for ribbons merged into a closed side. A side whose
functions cannot be joined keeps its stored ribbon, with a warning.

In the driver:

- `--alpha <x>` and `--beta <x>` set constant scalars on every side
  (`--alpha` alone is a constant scale: the ribbons keep their
  representation);
- `--cv <loop>,<side>,<s>,<alpha>,<beta>` edits a control vector by its
  components, and `--cv <loop>,<side>,<s>,<x>,<y>,<z>` by the vector
  itself. The option may be repeated;
- for every constrained side the ranges of `alpha` and `beta`, the degree
  and number of control columns of the resulting ribbon and, in the
  approximate form, the deviation of the tangent plane are printed;
- `--alpha` must be positive. With `--init-placement` the placement
  replaces the constants of `--alpha` and `--beta` (with `--placement
  alpha` that of `--alpha` only: `beta` stays as given). Several `--cv` edits
  are applied one after the other, so a later edit on the same side can
  change the value set by an earlier one; an edit at `s = 0` or `1` is
  refused.

```sh
./libcdgbs_test ../examples/VShape_hole.mgbs --init-placement
./libcdgbs_test ../examples/VShape_hole.mgbs --init-placement --ng1 --placement alpha
./libcdgbs_test ../examples/Pocket.cgb --alpha 0.7 --cv 0,2,0.5,1.2,0
```

## Tests

`tests/constrained_ribbon_test.cpp`.
