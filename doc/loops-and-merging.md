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
  a knot of multiplicity degree − 1. (For ribbons of degree 1 along the
  side this removes the joint altogether; use the C0 form for them.) The merged ribbon is C1 along the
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
  likewise. Removing the knot replaces the two control columns next to the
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
  joints. Ribbons of degree 2 along the side (and 1) get the C1 form: a
  C2 joint of a quadratic is no joint at all. A merged cubic side of `n`
  pieces has `n + 3` control columns (C1: `2n + 2`, C0: `3n + 1`).

In all forms the pieces of a merged side cover equal parts of its
parameter range: piece `k` of `n` covers `[k / n, (k + 1) / n]`.

### Cross-degree of a merged side

A merged side takes the cross-degree of its first ribbon. A ribbon of
another cross-degree is rescaled to it, so that the cross-derivatives it
defines on the boundary stay the same (see
[blending.md](blending.md#cross-degree)).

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
interpolate the given loop.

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

`tests/periodic_test.cpp` covers closed ribbons, merging on holes in both
forms, and the angle tolerance.
