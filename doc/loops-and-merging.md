# Loops, sides and the merging of smooth corners

How the ribbons of the input become the sides of a patch, and how a hole
can be given. Fields named here belong to `SurfGBS::InputParams`; options
are those of `libcdgbs_test`.

## Loops and sides

The input is a list of loops, each a list of ribbons in order. Loop 0 is
the perimeter; every further loop bounds a hole. After loading,
`SurfGBS::num_loops` and `num_sides[loop]` give the sides of the patch,
which are those *after* merging; `side_inputs[loop][side]` lists the input
ribbons each side was made of, and `num_segments[loop][side]` their number.

## Merging of smooth corners

With `merge_smooth_corners` (`--merge`, the default; `--nomerge` keeps every
ribbon a side), consecutive ribbons that join smoothly become one side.

### When two ribbons are merged

Two consecutive ribbons are merged if all of these hold:

- Their boundary curves turn by less than `merge_angle_tolerance` at the
  joint (`--merge-angle <degrees>`, default 5). A tolerance of 0 merges
  nothing.
- Both are single Bézier spans along the side, of the same degree, with the
  same number of layers.

A ribbon that does not qualify stays a side of its own.

A loop that keeps a corner must keep enough sides for its local parameters,
so merging does not go below these numbers:

- A hole is not reduced to fewer than three sides.
- The perimeter is not reduced to one side. Two sides with a corner at
  either end are kept as they are.

Where merging would leave fewer, it is done again with the last ribbon of
the loop kept as a side of its own, and if that is still too few, with the
last two; the last ribbon is then not merged with the first either. The
loop ends with at least three sides (a hole can end with four). A loop
that is given with fewer sides than these numbers is left as it is.

A hole on which no corner is left becomes **one closed ribbon**, periodic
in its side parameter (see below). The four ribbons of each hole of
`examples/threeloops.mlp` are an example.

### How two ribbons are joined

`merge_continuity` selects the form: 1 (`--c1merge`, the default), 0
(`--c0merge`) or 2 (`--c2merge`).

- **C1.** The control column at the joint is dropped and the joint becomes
  a knot of multiplicity degree − 1. (Ribbons of degree 1 along the side
  have no such joint: they are merged in the C0 form whatever is asked
  for.) The merged ribbon is C1 along the
  side, and so is the seam of a hole that becomes one closed ribbon. The
  side passes midway between the two columns next to the joint, in every
  layer. It therefore equals the given ribbons only where they were C1 with
  equal parameter speeds. Otherwise it is close to them: a kink within the
  tolerance is smoothed away, and a joint whose two control handles differ
  moves by half their difference. The cross-derivatives at the joint change
  in the same way.
- **C0.** Every column is kept and the joint becomes a knot of full
  multiplicity. The merged ribbon is exactly the given ribbons, including
  any kink, provided they share their control column at the joint in every
  layer (this is not checked; the column of the earlier ribbon is used). It is only C0 in its side parameter at the joint, and so is
  everything blended along it, across the isoline of the joint.

- **C2.** The C1 form, and then every joint knot is removed once more, so
  that it has the multiplicity degree − 2 and the merged ribbon is C2
  along the side; the seam of a hole that becomes one closed ribbon
  likewise (a closed ribbon that would be left with fewer control columns
  than its degree — one of two cubic pieces — keeps the C1 form).
  Removing the knot replaces the two control columns next to the
  joint by one. Knot removal gives that column once from the columns on
  the left of the joint and once from those on the right,

      L = (P_f − (1 − a) P_f−1) / a          a = (u − U_f) / (U_f+p+1 − U_f)
      R = (P_f+1 − b P_f+2) / (1 − b)        b = (u − U_f+1) / (U_f+p+2 − U_f+1)

  (`u` the joint, `p` the degree, `U` the knots and `P` the columns of the
  C1 form, `P_f` and `P_f+1` the two columns that go; The NURBS Book,
  algorithm A5.8), and the two agree exactly when the ribbon is C2 at the
  joint already. The new column is their mean, in every layer. For two
  cubic ribbons `a0 a1 a2 a3 = b0 b1 b2 b3` joined at equal parameter
  speeds, `L = 2 a2 − a1` and `R = 2 b1 − b2`.

  So the merged ribbon equals the given ribbons where they were C2 with
  equal parameter speeds, and is near them otherwise. It moves away from
  them further than the C1 form does, on the two pieces at a joint, since
  the second derivatives are evened out as well as the first. Every joint
  takes `L` and `R` from the columns of the C1 form, not from the result
  at the joint before, so the outcome does not depend on the order of the
  joints. Ribbons of degree 2 along the side get the C1 form: a
  C2 joint of a quadratic is no joint at all (and those of degree 1 the C0
  form, as above). A merged cubic side of `n`
  pieces has `n + 3` control columns (C1: `2n + 2`, C0: `3n + 1`).

In all forms the pieces of a merged side cover equal parts of its
parameter range: piece `k` of `n` covers `[k / n, (k + 1) / n]`.

### Cross-degree of a merged side

A merged side takes the cross-degree of its first ribbon. A ribbon of
another cross-degree is rescaled to it, so that the cross-derivatives it
defines on the boundary stay the same (see
[blending.md](blending.md#cross-degree)).

## Corners: making the ribbons agree

Where two sides meet at a corner the patch is made of both their ribbons,
and it has well-defined derivatives there only as far as the two ribbons
agree. They agree if their control points at the corner are those of *one
control net*, as the two outer rows of a tensor-product patch are on its
two sides. Let side A end at the corner and side B start there, and `Q0`,
`Q1` be the first two control rows of a ribbon. For cubic sides with
cross-degree 3:

    Q1_B[0] = Q0_A[last − 1]      Q1_A[last] = Q0_B[1]      (derivatives)
    Q1_B[1] = Q1_A[last − 1]                                 (twists)

- **Derivatives.** The point next to the corner on each boundary curve is
  the end of the other ribbon's second row.
- **Twists.** The two twist points — next to those ends in the second rows —
  are one point.

In general, with `C` the boundary curve of a ribbon, `T = d (Q1 − Q0)` its
cross derivative (`d` the cross-degree of the side), `u` the parameter of
the *end knot span* of B from the corner and `v` that of A back from it:

    T_B = dC_A/dv       T_A = dC_B/du         (derivatives)
    dT_B/du = dT_A/dv                         (twists)

For other degrees the points do not coincide but correspond in proportion:
the end of B's second row is at `p_A / d_B` of the way from the corner to
the next control point of A's curve (`p_A` the degree of A).

**Sides of several spans.** Near its end a side is the Bézier piece over its
last knot span, and that piece is what the other ribbon continues: the
conditions use the control points and the parameter of the end span, not of
the side as a whole. The cross derivative of B is then the derivative of
A's curve in the parameter of the whole side times the length of A's last
span: B reaches as far along A as that span is long. These are the widths
that `restrict_params` gives the local parameters (the h-widths equal to
the end knot spans, see [local-parameters.md](local-parameters.md)); for a
Bézier ribbon it is the whole side. The conditions are *not* kept by
inserting a knot into a side: a shorter end span asks for a shorter ribbon
on the neighbour.

Where the derivatives fail, the first derivatives of the patch at the
corner depend on the direction from which the corner is approached; where
only the twists fail, its curvature does.

Two options of `InputParams` change the ribbons as they are loaded, after
the merging, so that the conditions hold. Both are off by default, and both
change control points of the second rows only; the boundary curves stay.

| Field | Option | What is changed |
|---|---|---|
| `compatible_corner_derivatives` | `--compatible-derivatives` | The end point of the second row of each of the two ribbons is put where the other's boundary curve has it: on that curve's control point next to the corner for equal degrees |
| `compatible_corner_twists` | `--compatible-twists` | The twist points of the two ribbons move so that both twists become the mean of the two: each ribbon gives way by half of the difference. For equal degrees and compatible derivatives they become one point, the middle of the two |

- The derivatives change how far a ribbon reaches: a ribbon whose second
  row is nearer to its boundary than the neighbour's control point (or
  farther) is lengthened (shortened) at its end. A ribbon that is to stay
  short there cannot share its control points with its neighbour.
- The twists alone, where the derivatives are left as they are: a cross
  derivative `r` times as long as the conditions ask (`r` the *rate* of
  the ribbon at the corner, reported) has its twist divided by `r` before
  the two are compared and averaged. Ribbons that are compatible apart from
  their lengths — scaled by a multiplier, say — are then not changed.
- With both options the derivatives are set first, then the twists, which
  are derivatives of the cross derivatives.
- The tangent plane at a corner is that of the two boundary curves. The
  options change the tangent planes along the sides near the corner: they
  change the input, not what is blended from it (the scalar functions of
  [constrained-ribbons.md](constrained-ribbons.md) keep the tangent planes
  and cannot make twists agree).
- A joint where the boundary turns by less than 5 degrees is not a corner
  and is left (two sides in line that were not merged). A loop without
  corners — a closed ribbon, or a C1 loop of Bézier ribbons — has none,
  and a corner at which the boundary turns back on itself is left as well.
- For the twists both ribbons need four control columns, so that the twist
  point of one end is not that of the other, or an end point; with fewer
  the twists are reported and left.
- The conditions are those of the ribbons. Whether the *patch* is smooth
  at a corner also depends on its local parameters running at the same
  rates there as the ribbons were made for, which the h-widths and the
  kind of side parameter decide; compatible ribbons are necessary for
  that, not sufficient.
- `SurfGBS::corner_compatibility` has, per loop and corner, how far the
  derivatives and the twists are from agreeing, relative to their sizes,
  the two rates, and how far control points were moved; without the
  options it only reports. `makeCornersCompatible`
  (`CornerCompatibility.hpp`) does the same for a loop of ribbons that is
  not in a `SurfGBS`.

As given, the examples differ:

| Example | Derivatives off by | Twists off by | Rates |
|---|---|---|---|
| `Pocket.cgb`, `Pocket6.gbp` | 0 | 0 | 1 |
| `DoubleVB.gbs` (sides of two and three spans) | 0.0001 % | 0.0002 % | 1 |
| `patch-1.mgbs` | 0 | 17 % | 1 |
| `threeloops.mlp` (perimeter; quartic sides, cross-degree 3) | 47 % | 0 | 0.36 to 0.75 |
| `pd-pocket.mgbs` | 43 % | 63 % | 0.79 to 1.04 |
| `VShape.ngbs`, `VShape_hole.mgbs` | 67 to 81 % | 90 to 96 % | 1.9 to 9.6 |

(`threeloops.mlp`: at two corners the ends of the second rows are on the
neighbours' control points, which for quartic curves and cross-degree 3 is
the rate 3/4.)

## Hole loops

A hole can be given in three ways:

- **With corners.** Its sides are ordinary ribbons. With merging on, sides
  that join smoothly are merged as described above.
- **As one closed ribbon**, periodic in its side parameter: a general
  (non-uniform) periodic B-spline. This is what merging produces for a hole
  without corners. It can also be given directly:
  - in an `.mgbs` file, where such a side is recognized by its unclamped
    knot line (see [format_specs/mgbs_format.txt](format_specs/mgbs_format.txt));
  - in code, by building the ribbon with `SurfGBS::makePeriodicRibbon` and
    marking its loop in the `periodic_loops` argument of `load_ribbons`.
- **As a C1 loop of cubic Bézier ribbons** (`merge_inner_c1`,
  `--mergeinnerc1`). The sides stay separate but share one distance
  parameter and one periodic side parameter. This is the earlier form of a
  hole without corners; with it, the hole loops are not merged.

`SurfGBS::periodic[loop]` is set for a loop of either of the last two
kinds, and `periodic_ribbon[loop]` for a loop that is one closed ribbon.
`merge_inner_c1` treats every hole that is not a closed ribbon as such a C1
loop without checking it: only the two inner control columns of each ribbon
are used, so the ribbons must be cubic and join C1 for the patch to
interpolate the given loop. (A hole with a ribbon of fewer than three
control columns has no such columns: it keeps its corners, with a warning.)

### Closed ribbons in code

```cpp
// degree, the m + 1 knots of one period, m control columns of `rows` points each
SurfGBS::Ribbon closed = SurfGBS::makePeriodicRibbon(degree, knots, control_points, rows);

std::vector<std::vector<SurfGBS::Ribbon>> ribbons = {perimeter, {closed}};
surf.load_ribbons(ribbons, params, {}, nullptr, {false, true});
```

A knot of the period may be repeated, at most `degree` times.
`periodicRibbonColumns` and `periodicRibbonData` give the number of distinct
columns and the knots (normalized to the period [0, 1]) and control points
of a closed ribbon back.
`load_ribbons` returns `false` if a loop marked as closed is the perimeter,
has more than one side, or is not in this form.

### The periodic side parameter

The side parameter of a loop without corners is harmonic, equals the
ribbon parameter on its loop, and increases by exactly 1 around its own
hole and by 0 around any other hole. It is defined modulo 1 only. It is
computed without a cut through the domain (`SurfGBS::solve_periodic_s`), so
it does not depend on where the parameter of the loop starts.

`legacy_periodic_cut` (`--legacycut`) selects the former solve for the C1
Bézier loops, which traced a cut along the gradient of the distance
parameter. It is kept for comparison with earlier results only: the jump
across its cut has a fixed sign, so it is wrong for one of the two
directions in which a loop can run.

## Tests

`tests/corner_compatibility_test.cpp` covers the corners.

`tests/periodic_test.cpp` covers closed ribbons, merging on holes in the
C0 and C1 forms, and the angle tolerance; `tests/c2_merge_test.cpp` the C2
form.
