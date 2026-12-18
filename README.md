# libcdgbs

**libcdgbs** is a cross-platform C++ library implementing [Curved Domain Generalized B-Spline (CD-GBS) patches](https://doi.org/10.1016/j.cagd.2021.102019). It is built using CMake and supports external libraries including:

- [Eigen](https://gitlab.com/libeigen/eigen.git)
- [Triangle](https://github.com/libigl/triangle)
- [OpenMesh](https://www.graphics.rwth-aachen.de:9000/OpenMesh/OpenMesh)
- [libgeom](https://github.com/salvipeter/libgeom)

## ✨ Features

- Usable via libgeom-based API & file import.
- Export into OpenMesh format.

## 🧰 Requirements

- C++17 or newer
- CMake 3.15+
- GCC / Clang / MSVC
- Git (for cloning submodules)

## 🧱 Build Instructions

### 1. Clone the repository with submodules

```bash
git clone --recurse-submodules https://github.com/YOUR_USERNAME/libcdgbs.git
cd libcdgbs
```

If you forgot `--recurse-submodules`, run:

```bash
git submodule update --init --recursive
```

### 2. Build with CMake

#### On Linux/macOS:

```bash
mkdir build
cd build
cmake ..
cmake --build .
```

#### On Windows (MinGW):

```bash
mkdir build
cd build
cmake .. -G "MinGW Makefiles"
cmake --build .
```

### 3. Run the test

```bash
./libcdgbs_test [example] [options]
```

The input format follows the file extension (`.mgbs`, `.gbs`, `.cgb`,
`.ngbs`, `.gbp`, `.mlp`); a name without one is tried with each of these in
turn. Options may be given in any order; `./libcdgbs_test --help` lists
them. The effective parameters are printed at startup. For example:

```bash
./libcdgbs_test Pocket.cgb --target-length 4 --restrict --c0merge
```

`--cross-degree <n>` sets the Bézier degree of the blend functions in the
cross (h) direction. The default 0 uses the cross-degree of the input: the
h-degree stored in the file (`.mgbs`, `.gbs`, `.ngbs`), the ribbon degree
for `.cgb` and `.gbp`, and otherwise (`.mlp`, ribbons passed to the API
without degrees) `2 * layers - 1`. A side with `l` layers needs a
cross-degree of at least `l + 1` to keep tangent-plane continuity on the
other sides; lower values are used as given, with a warning.

If the cross-degree differs from that of the input, the ribbons are
rescaled so that the cross derivatives they define on the boundary stay
the same: with two layers the inner row moves to
`P0 + (d_input / d) * (P1 - P0)`, and deeper layers follow the same rule
for the higher derivatives (Bézier degree elevation or its inverse,
restricted to the given rows). The same is done, also without
`--cross-degree`, for a ribbon merged into a side of another cross-degree
(the side takes that of its first ribbon). The written `.mgbs` holds the
rescaled ribbons together with the cross-degree in use.

`--drawback <x>` limits the extent of the blend functions in the cross
direction: they are evaluated at `h / x`, so they reach zero at `h = x`
(`0 < x <= 1`; the default 0 means no drawback). The drawback is a
per-side parameter: a single value applies to every side, and a list
gives one value per side, with commas between the sides and `/` or `;`
between the loops (quote the latter in a shell), e.g.
`--drawback 0.5,0,0.3,0/0.2,0.2`. The sides are those after the merging of
smooth corners, in order; a list that does not match them is an error. A
side with 0 keeps its full extent. The surface is always the
blend-normalized sum, so the blends must still cover the domain: at least
one side should be without drawback (or the drawbacks large enough).
Where every blend is zero the surface is undefined; the evaluation reports
this as an error and leaves those vertices unevaluated.

Both are also fields of `SurfGBS::InputParams`: `cross_degree`, and
`drawback` as a `[loop][side]` list over the sides after merging (empty:
none; the library ignores a list of the wrong shape with a warning).
`SurfGBS::set_drawback` and `SurfGBS::set_uniform_drawback` set the
drawbacks after `load_ribbons`, when the sides are known. The biharmonic
evaluation follows both parameters in its boundary cross-derivatives.

The automatic h-widths are fractions of the neighbouring side's curve
parameter and are also computed for merged (multi-segment) neighbours.

`--restrict` (`InputParams::restrict_params`, off by default) takes the
h-widths from the knots instead: the width of a side towards a neighbour
is the neighbour's knot span at the shared corner, its first span of
non-zero length from there, as a fraction of its parameter range. That is
the ribbon at the corner of a side merged of several ribbons, the first or
last span of any other B-spline side, and the whole of a Bézier side.
These widths replace the automatic ones (and any set in `h_widths`), also
with `--nohwidths`, on the perimeter and on holes with corners, for the
harmonic and the implicit parameters alike. (Before, the option only
capped the window on a merged neighbour at its adjacent ribbon, and was on
by default.) The regression tests for this and for the cross-degree and
drawback parameters run with `ctest` in the build directory.

### Corner weights, base patch and Displacement GBS

The blend of a control column is weighted so that a ribbon does not
contribute on its two neighbouring sides. The *corner weights*
(`--cornermu`, `InputParams::base_refined_mu = false`) go to the ribbon's
own columns: the first ones (as many as the previous side has layers) get
α, the last ones β, the rest 1. On a side with several spans the middle
columns then carry the full weight and the blend sum of the patch rises
well above 1.

By default (`--basemu`, `InputParams::base_refined_mu`) the weights are
taken from the **base patch** instead. The base of a side with L layers has 2L control
columns: one Bézier span of degree 2L−1 (cubic for two layers) with the
ribbon's end points and end derivatives (`--lsqbase`: by least squares), or,
for a ribbon of lower degree, the ribbon with knots removed until 2L
columns are left. The corner weights are given to the columns of the base
and refined to the ribbon's columns by the matrix of degree elevation and
knot insertion. Every layer of a side then adds what its base would, so the
blend sum no longer depends on the knots of the ribbons. A ribbon with
fewer than 2L columns keeps the corner weights.

`--displacement` (`InputParams::displacement`) evaluates the
**Displacement GBS** patch: the base patch, whose weighted control points
are refined (which leaves it unchanged), plus the displacements of the
ribbons' control points from their refined bases, with the refined weights.
It interpolates the ribbons like the GBS patch and has the weights of the
base-refined option. Ribbons with fewer than 2L columns are degree-elevated
first. Details: `src/BaseRefinement.cpp`; `ctest` runs
`tests/base_refinement_test.cpp`.

Neither option changes a patch of Bézier ribbons of degree 2L−1. The
base-refined weights are the default (they were opt-in at first; results
for ribbons with more columns than 2L differ from earlier versions unless
`--cornermu` is given); the Displacement GBS patch is off by default.

### Deformation of the local parameters

After the parameters (s, h) of a side are solved, they can be deformed by a
bi-quadratic map of the unit square whose control points are those of the
identity except the centre (x, y):

    s -> s + 4 (x - 1/2) s (1 - s) h (1 - h)
    h -> h + 4 (y - 1/2) s (1 - s) h (1 - h)

The map keeps the four edges of the square, so the patch keeps its boundary
curves and the tangent planes along them; y changes how fast h leaves the
boundary, x slides the parameter lines along the side (the cross-derivative
of the ribbon then gains a component along the boundary). The blends, the
biharmonic surface and the template all use the deformed parameters.

By default a side with more control columns than its degree plus one has
the centre (1/2, `deform_value`) (`--deform`, default 0) and the other
sides are not deformed. `InputParams::deform_centers` gives a centre per
side instead ([loop][side], x in [0, 1], y in [-1/4, 1]); (1/2, 1/2) is the
identity, and at y = -1/4 `h` leaves the middle of the side at a quarter of
its speed.
A side of a periodic loop (a closed loop without corners) is deformed in
`h` alone, the same for every `s`:

    h -> h + (y - 1/2) h (1 - h)

-- the map above as it is in the middle of a side; its factor `s (1 - s)`
would vanish at the seam of the periodic `s`, which is arbitrary. The `x`
of such a centre is not used. The rule for the default is the same: a
closed ribbon with more control columns than its degree plus one is
deformed with `deform_value`. `ctest` runs `tests/deformation_test.cpp`.

### Constrained ribbons

`libcdgbs/ConstrainedRibbon.hpp` and the matching functions of `SurfGBS`
implement the constrained modeling of Salvi, Vaitkus and Várady (2023, see
the references).

**Direction blends.** A ribbon with two control rows is read as a
*direction blend*: with `d` the cross-degree of the side, its cross
derivative `D(s) = d (row1 - row0)` only fixes the tangent plane along the
boundary, which it spans together with the derivative `R_s(s)` of the
boundary curve. The ribbon that is blended has the cross derivative

    R_h(s) = alpha(s) D(s) + beta(s) R_s(s)

with two scalar B-spline functions per side (`RibbonScalars`): `alpha`
scales the cross derivative and `beta` shears it. Whatever their values,
the tangent plane stays, so the patch keeps its G1 connection to the
surface that `D` came from. `alpha = 1, beta = 0` is the input ribbon, and
that is what a patch without constraints uses, unchanged. The scalars do
not depend on the cross-degree. By default they are cubic over the
breakpoints of the ribbon (Bézier functions for a Bézier ribbon), periodic
for a closed ribbon; `elevateScalarDegree` and `insertScalarKnot` add
freedom without changing the functions.

**Two forms** of the constrained ribbon (`InputParams::constraint_form`,
`--g1` / `--ng1`):

- *Exact (G1, default).* The product is represented exactly: scalars of
  degree `a` on a ribbon of degree `p` give a ribbon of degree `p + a`
  (6 for cubics) over the knots of both, with multiplicities raised (a
  simple knot of a cubic ribbon becomes five-fold). The boundary curve is
  degree-elevated, not changed.
- *Approximate (NG1).* Degree, knots and the boundary row of the input are
  kept, and the second row is the least-squares approximation of the exact
  one, with its end points kept. The angle between the tangent planes of
  the result and of the direction blend is measured along the side and
  reported with whether it is within `ng1_tolerance` (0.1°)
  (`ConstrainedRibbonReport`). By default nothing else is done, so the
  result has the representation of the input. With `ng1_max_refinements`
  above its default of 0, every knot span is halved and the fit repeated
  while the tolerance is exceeded, at most that many times. With
  `ng1_keep_end_derivatives` the second row keeps the end derivatives of
  the exact one as well (the twists at the corners of the patch), by its
  control points next to the end ones.

**Control vectors.** The control vector of a side at parameter `s` is the
cross derivative `R_h(s)`; drawn from the boundary point and divided by `d`
it ends on the second control row. Prescribing it fixes `alpha(s)` and
`beta(s)`, its components in the basis `(D(s), R_s(s))`; a component out of
the tangent plane is dropped, so an edit can never break G1. The scalars
follow by moving the one or two coefficients whose Greville abscissae
surround `s` (`setControlVector`, after Piegl and Tiller, Section 11.2), or,
for several vectors at once, by the smallest change of all coefficients
(`setControlVectors`). The values at the corners of a side are pinned by
default.

**Pinned ends.** The edits and the initial placement can leave the corners
of the patch alone. `pinned_ends` (an argument of `setScalarValues`,
`interpolateScalarValues`, `setControlVector(s)`, `set_control_vector` and
`fitScalars`; `InitialPlacementOptions::pinned_ends`,
`InputParams::init_placement_pinned_ends`, `--placement-pins`) is the
number of coefficients of `alpha` and `beta` kept at each end of an open
side: 1 keeps the end values, i.e. the cross derivatives at the corners
(the default of the edits); 2 keeps the end derivatives as well, i.e. the
twists, so that the 2 x 2 corner control points of the ribbon stay (in the
approximate form together with `ng1_keep_end_derivatives`); 0 keeps
nothing (the default of the placement). Cubic scalars without interior
knots have only four coefficients: with 2 they have no freedom left, an
edit is refused and the placement skips the side, until knots are added
or the degree is raised.

**Initial placement** (`InputParams::ribbon_init_placement`,
`--init-placement`; Section 4.1 of the paper). With cross-degree `d`, the
second control row of a ribbon stands for the `h = 1/d` isoline of the
patch. For sampled `s`, the point of the domain with the side's blend
parameters `(s, 1/d)` is located in the domain mesh, and the vector to it
from the boundary point is lifted into the tangent plane (tangential
component to the tangent, inward component to the inward direction of the
plane, scaled by the ratio of the 3D to the 2D boundary length). By default
this vector becomes the first cross difference, which sets both `alpha` and
`beta`; at a corner it then runs along the adjacent side, as the
parameterization says. `init_placement_alpha_only` (`--placement alpha`) is
the rule of the paper: `alpha` is the length of the lifted vector divided
by that of the direction blend's, and `beta` stays. The sampled values are
approximated by the scalars of the side, which by default keep their knots
(those of the ribbon, for a side without scalars); the largest deviation
from a sample is reported (`InitialPlacementSide::fit_error`). With
`InitialPlacementOptions::max_refinements` above its default of 0, the knot
spans of the scalars are halved while the fit is poor (more than 5% of the
mean `alpha` off a sample), at most that many times; this helps most on a
side that ends in a reflex corner of the domain. Two special places:
next to a reflex corner of the domain the isoline turns around the corner,
and the samples there take the values of the nearest sample whose vector
still points into the domain; and where the boundary curve of a side merged
from several ribbons is only C0, `beta` is made to vanish, because `R_s`
jumps there (`sharpKnots`). The flag places the ribbons once per
`load_ribbons`: computing the parameters again does not undo later edits.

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

`set_constraint` sets the scalars of a side directly; `constraints`,
`direction_ribbons` and `constraint_reports` hold the state. The domain and
the local parameters are not recomputed by `apply_constraints`. `alpha`
should stay positive (a negative value turns the ribbon to the other side
of the boundary), and on a merged side `beta` must vanish at the joints for
the exact form to exist; a side whose ribbon cannot be built keeps its
input ribbon, and `apply_constraints` reports it. A caller that keeps
scalars per input ribbon maps them to the sides after merging
(`side_inputs`) with `joinScalars`, and back with `splitScalars`. Closed
ribbons are supported in both forms (the exact form has multiple knots,
which `makePeriodicRibbon` and the `.mgbs` files accept); a C1 loop of
Bézier ribbons (`--mergeinnerc1`) and ribbons with more than two rows
cannot be constrained. The ribbons of `.ngbs` files are direction blends:
the reader applies the `alpha`/`beta` splines stored with them (where smooth
corners were merged, the functions of the pieces are joined).

In the driver, `--alpha <x>` and `--beta <x>` set constant scalars on every
side and `--cv <loop>,<side>,<s>,<alpha>,<beta>` (or
`<loop>,<side>,<s>,<x>,<y>,<z>` for the vector itself) edits a control
vector; the scalars and the resulting ribbons are printed. `ctest` runs
`tests/constrained_ribbon_test.cpp`.

```sh
./libcdgbs_test VShape_hole.mgbs --init-placement
./libcdgbs_test VShape_hole.mgbs --init-placement --ng1 --placement alpha
./libcdgbs_test Pocket.cgb --alpha 0.7 --cv 0,2,0.5,1.2,0
```

### Hole loops

Smooth corners are merged on a hole as on the perimeter
(`merge_smooth_corners`, the default; `--nomerge` keeps every ribbon a
side): ribbons that join smoothly become one side, and a hole on which no
corner is left becomes **one closed ribbon**, periodic in its side
parameter (`periodic_ribbon`) -- the four ribbons of each hole of
`examples/threeloops.mlp`, for one. A hole that keeps a corner keeps at
least three sides, the last ribbons staying sides of their own if need be:
the local parameters of a hole cannot be solved for with one or two sides.

Two ribbons join smoothly if their boundary curves turn by less than
`merge_angle_tolerance` at the joint (`--merge-angle <degrees>`, 5 by
default; 0 merges nothing).

How they are joined is `c1_merge` (`--c1merge`, the default, or
`--c0merge`):

- **C1**: the control column at the joint is dropped and the joint is a knot
  of multiplicity degree - 1, so that the merged ribbon is C1 along the
  side -- at the seam of a hole that becomes one closed ribbon as well. The
  side passes midway between the columns next to the joint: it is the
  ribbons as given only where they were C1 with equal parameter speeds.
  Otherwise it is near them: a kink within the tolerance is smoothed away,
  and a joint whose two control handles differ moves by half their
  difference, in every row (so also the cross-derivative there changes).
- **C0**: every column is kept and the joint is a knot of full
  multiplicity. The merged ribbon is exactly the ribbons as given, kink and
  all; it is only C0 in its side parameter at the joint, and so is what is
  blended along it, across the isoline of the joint.
(Likewise a perimeter is not left with one side.)

An inner loop can be given in three ways:

- **With corners**: its sides are ordinary ribbons.
- **As a C1 loop of cubic Bézier ribbons** (`--mergeinnerc1`): the sides
  share one distance parameter and one periodic side parameter.
- **As one closed ribbon**, periodic in its side parameter: a general
  (non-uniform) periodic B-spline. In `.mgbs` files such a side is
  recognized by its unclamped knot line (`doc/format_specs/mgbs_format.txt`);
  in code, build it with `SurfGBS::makePeriodicRibbon` and mark its loop in
  the `periodic_loops` argument of `load_ribbons`.

The periodic side parameter of the last two is harmonic, equals the ribbon
parameter on its loop, and increases by exactly 1 around its own hole and
by 0 around any other hole; it is meaningful mod 1 only. It is computed
without a cut through the domain (`SurfGBS::solve_periodic_s`), so it does
not depend on where the loop's parameter starts. `ctest` runs the
regression test (`tests/periodic_test.cpp`).

The former solve, which traced a cut along the gradient of the distance
parameter, is still available for the C1 Bézier loops as `--legacycut`
(`InputParams::legacy_periodic_cut`), for comparison with earlier results
only: its jump across the cut has a fixed sign, so it is wrong for one of
the two directions of a loop (including `examples/threeloops.mlp`).

### Parameters of the domain

The domain is made in three steps, each with its parameters in
`SurfGBS::InputParams` (and options of `libcdgbs_test`); the defaults are
what the library did before they could be set.

| Step | Parameter | Option | Default |
|---|---|---|---|
| Sampling the loops | `target_length`: the edge length | `--target-length` | 3 |
| | `arclength_sampling`: the samples of a side evenly by arc length, or by its parameter | `--arclength`, `--noarclength` | on |
| Placing the holes | `global_inner_loop_scale`: 1 as they project onto the patch of the perimeter; below 1 shrunk about their centroids by that factor; 0 placed by a fit | `--inner-scale` | 1 |
| The fit (`hole_fit`, a `LoopFlattener::PlacementOptions`) | `max_iterations` | `--fit-iterations` | 100 |
| | `damping` the solve starts with | `--fit-damping` | 0.001 |
| | `step_tolerance`, `cost_tolerance`: done when a step is shorter, or lowers the cost by a smaller fraction | `--fit-step-tolerance`, `--fit-cost-tolerance` | 1e-9, 1e-13 |
| | `relative`: residuals relative to the distances, or absolute | `--fit-relative`, `--fit-absolute` | relative |
| | `rotate`: the holes may turn as well as shift and shrink | `--fit-rotate`, `--fit-no-rotate` | off |
| | `diameter_stride`: the size of a hole is held by the distances across it from every n-th of its samples (0: none) | `--fit-diameter-stride` | 5 |
| Meshing | `mesh_min_angle`: smallest angle of the triangles, in degrees (0: no bound; at most 33) | `--mesh-angle` | 25 |
| | `mesh_area_factor`: largest area of a triangle, as a multiple of the equilateral triangle of the target length | `--mesh-area` | 1 |

The fit places every hole by a shift and a scale (and a turn, if allowed)
that bring the distances in the domain between samples of the hole and of
the other loops, and across the hole, near those measured in space; it
starts from the hole at half its size.

The samples of the loops are kept as they are in the mesh, so that the two
bounds of the mesh hold inside the domain but not for every triangle at a
loop. (An area too small to be written with six decimals is now passed to
Triangle with the decimals it needs; such a domain could not be meshed
before.)

The simplified domain has one more, `simple_domain_min_bulge`
(`--min-bulge`): see below.

### Simplified domain

By default the domain of a patch is curved: its boundary loops are the
developed boundary curves. With `--simple-domain`
(`InputParams::simple_domain`) they are approximated by straight lines and
conic sections before the domain is meshed:

- A side of the perimeter becomes the **straight line** between its end
  points or, if it curves *into* the domain far enough, a **parabolic arc**
  between them: a quadratic Bézier curve whose middle control point is
  fitted to the samples of the side by least squares (centripetal
  parameters). The arc is used if that control point lies at least 0.1 chord
  lengths from the chord, on the domain's side of it
  (`InputParams::simple_domain_min_bulge`); a side that curves away from the
  domain is always straightened.
- A hole becomes a **circle**: the centre is the mean of the samples of the
  loop, the radius their mean distance from it.

The boundary samples keep their number and order, so the correspondence
with the boundary in 3D stays. The corners of the perimeter stay in place
and the samples between them are placed at uniform parameters of the line
or parabola; the samples of a hole are spread uniformly over its circle,
from the direction of the first one, in the direction the loop runs.
Everything after that — the automatic h-widths, the mesh, the local
parameters, the templates — is computed on the simplified domain.

Two options are for sides that turn far, a U (both off by default):

- `--fit-by-distance` (`simple_domain_fit = SimpleDomain::Options::Fit::Distance`)
  fits the parabola to the *shape* of the side. The fit above takes every
  sample at a parameter given in advance; the parameter of a parabola runs
  very unevenly along a U, slow around the apex and fast along the legs,
  so that this drags the curve away from the samples. Here every sample
  gets the parameter of its nearest point of the arc instead, the control
  point is fitted with those, and again until it stays
  (`simple_domain_fit_iterations`, 200). Which sides are parabolas is
  decided as before.
- `--arc-samples` (`simple_domain_arc_samples`) places the samples of a
  parabolic side at equal arc lengths along it, as the samples of the
  boundary are in 3D, instead of at uniform parameters.

Straightening can make the loops cross (a chord that cuts through a hole,
a circle wider than the gap it sits in). A result that is not a valid
domain is refused: the developed domain is kept,
`SurfGBS::simple_domain_applied` stays false and
`SurfGBS::simple_domain_problem` tells why (of the examples:
`Palack_V3.mgbs`). The fitted curves are in `SurfGBS::simple_domain_shape`.
The functions work on any loops of polylines (`SimpleDomain.hpp`:
`simplifyDomain`, `isValidDomain`). `ctest` runs the regression test
(`tests/simple_domain_test.cpp`).

The construction is P. Salvi's (`SimpleDomain::init` in the `side-params`
branch of [his fork](https://github.com/salvipeter/libcdgbs)), with two
differences: the circles run in the direction of the loop they replace
(there always clockwise, which reverses the counter-clockwise holes this
library produces against their boundary in 3D), and invalid results are
refused. The side-based local parameters of that branch are the next
section.

### Implicit local parameters

On the simplified domain the local parameters can be computed in closed
form, point by point, from the distances `d` of the point to the sides,
instead of solving for the harmonic ones on the mesh: `--implicit euc|alg|rad`
(`InputParams::implicit_parameters`, which implies the simplified domain;
`implicit_distance`). With `w[j] = 1 / (d[j-1] d[j])` for side `j` of the
perimeter and `w[k] = 1 / d[k]^2` for hole `k`:

- side `i` of the perimeter: `s = d[i-1] / (d[i-1] + d[i+1])`,
  `h = 1 - (w[i] + w[i+1]) / sum(w)`;
- a hole: `s` is the angle around its circle from the loop's start, in
  turns, in the direction of the loop, and `h = sqrt(1 - w[k] / sum(w))`.

The distance from a straight side is the Euclidean distance from the
segment, from a hole the distance from its circle. For a parabolic side
there are three choices (`SimpleDomain::Distance`):

- **Euclidean** (`euc`): the distance from the nearest point of the arc.
- **Algebraic** (`alg`): the implicit equation of the
  parabola, scaled to about 1 at unit distance from the arc, beside the
  arc; beyond an end of the arc it is blended into the distance from the
  end point, and behind the arc a distance from the chord is used.
- **Radial** (`rad`, the default of `implicit_distance`): as algebraic, with the implicit equation replaced by
  a distance along the line towards the centre of the arc's osculating
  circle.

**The foot parameter as s.** The `s` above -- the *blended* `s` -- is 0 on
the previous side and 1 on the next, as the blends need, but on the side
itself it is not the parameter of the side's curve, and its isolines meet
the side at an angle. With `--foot-s`
(`InputParams::implicit_side_parameter = SimpleDomain::SideParameter::Foot`)
it is mixed with the parameter `t` of the *foot point*, the point of the
side that the point's distance is measured to:

    s = (1 - lambda) blended + lambda foot,
    lambda = d[i-1] d[i+1] / (d[i-1] d[i+1] + d[i]^2)

so that `s` is the foot parameter on the side (and its isolines leave the
side at right angles) and the blended `s` on the two neighbours. The foot
point of a straight side is the orthogonal projection on its line; of a
parabola, with the radial distance the point the radial distance is
measured to, otherwise the nearest point of the parabola. Line and
parabola are taken beyond their ends and `t` is brought into [0, 1]
softly, `foot = (sqrt(t^2 + e^2) - sqrt((t-1)^2 + e^2) + 1) / 2` with
`e = softness * d[i] / chord` (`--foot-softness <x>`,
`implicit_foot_softness`, default 0.5): on the side this is `t` clamped,
away from it the bend that clamping leaves along the end normals of the
side is rounded. (0 clamps everywhere.) The patch interpolates its
boundary as before; its interior differs from that of the blended `s`
and is, on the examples, not fairer -- the option is there for study.

**The confocal parameter, and the arc length.** Three more options change
the parameter that is mixed in, for sides that turn far:

- `--confocal-s` (`SideParameter::Confocal`) takes, for a parabolic side,
  the parameter of the point where the side is met by the parabola through
  the point that has the same focus and axis and opens the other way.
  These confocal parabolas cross the side at right angles, as the normals
  that the foot point follows do, and next to the side the two parameters
  agree; but this one is a single expression with no root to choose. In
  the frame of the side's parabola (focus `F`, axis `a`, `u` across it),
  with `X = (p - F) . u`, `Y = (p - F) . a`, `r = |p - F|`:

      t = (tau0 X / sqrt(r - Y) - X0) / (c . u)

  where `X0` and `tau0 = sqrt(r - Y)` belong to the first end of the side
  and `c = 2 (P1 - P0)`. It is smooth except on the axis beyond the focus,
  inside the hollow of the arc. A straight side has the projection on its
  line, as with the foot point.
- `--arc-s` (`implicit_arc_length`) converts the parameter along a
  parabola, after the soft clamp, into arc length: the length of the arc
  up to it as a fraction of the length of the side, in closed form (a
  square root and an inverse hyperbolic sine). `s` then runs evenly along
  the side, as the parameter of a boundary curve usually does.
- `--blend-power <k>` (`implicit_blend_power`, default 1) is an exponent
  in the weight: `lambda = P^k / (P^k + d[i]^(2k))`, `P = d[i-1] d[i+1]`.

On a panel with a U-shaped side (stretch ratio of the triangles of the
patch, radial distance): 99th percentile 13.4 and maximum 76 with the
blended `s`; 4.8 and 8.1 with `--fit-by-distance --arc-samples
--confocal-s --arc-s`; 2.3 and 2.6 with the harmonic parameters. The fit
and the arc length are both needed for that: the fit by distance with the
blended `s` is worse than the blended `s` alone.

**h-widths.** If a width of side `i` is below 1, its `h` is computed on a
perimeter in which that neighbour is cut in two at the width, so that only
the near piece is its neighbour (`use_h_widths`, or the widths of
`restrict_params`). **Pullback** (`--pullback <x>`, `InputParams::implicit_pullback`,
default 2; 0 switches it off) acts on such sides only: the distances of the sides that are
neither the side nor one of its neighbours are divided by
`1 + pullback * d[i] / L`, `L` being the mean length of the two (near
pieces of the) neighbours, which makes `h` reach 1 sooner. It is unrelated
to the *drawback* of the blend functions (`--drawback`), which scales `h`
inside the blends.

At a width of exactly 1 the neighbour is whole; just below, it is cut, the
piece cut off counts as a side of its own however short it is, and the
pullback sets in at its full value: `h` jumps as a width drops below 1.
`--cut-fade <x>` (`InputParams::implicit_cut_fade`, default 0: off) takes
both up gradually over the widths from 1 down to `1 - x`. With
`mu = smoothstep((1 - width) / x)`, the sum of the weights is the mean of
the sum with the piece cut off (weight `mu`) and the sum without it
(`1 - mu`), and the pullback is multiplied by the larger `mu` of the two
widths of the side. These are the same kind of terms as without, so `h`
is as smooth in the point as before, and continuous in the widths; from a
width of `1 - x` down the parameters are as with `--cut-fade 0`.

What to expect:

- A boundary vertex has `h = 0` for its own side exactly, and the limits of
  the formulas for the other sides (its distance is taken as zero, not as
  what rounding leaves of it).
- On the perimeter `s` is not the curve parameter of the boundary samples,
  as it is for the harmonic parameters: a boundary vertex of the surface
  mesh lies on the boundary curve, but not at the sample of its index. On a
  hole the angle is mapped so that it does.
- A hole is taken as one closed loop: all its sides share one pair, as for
  the periodic loops of the harmonic parameters. A hole with corners (a loop
  that is not periodic), a perimeter of
  fewer than three sides, a domain that could not be simplified or a value
  that is not finite make the library use the harmonic parameters instead;
  `SurfGBS::implicit_parameters_applied` and `implicit_parameters_problem`
  tell.
- The deformation of the parameters is applied afterwards, as for the
  harmonic ones.

The functions are P. Salvi's (`SimpleDomain::computeParameters` and what
it calls, same branch), unchanged: at the interior vertices of the domain
meshes of the examples the values are identical to his, bit for bit, for
all three distances, with these exceptions:

- the `s` of a hole increases in the direction of the loop (see above);
- the pullback there scales the distances numbered 3 to (count - 3) of a
  list that also holds the holes, which is the set described above only
  when both neighbours are cut and there are no holes; here it is always
  that set;
- points on the boundary, where the formulas divide by zero, get their
  limits.

`SimpleDomain::computeParameters` evaluates the parameters at any point;
`ctest` runs the regression test (`tests/simple_domain_test.cpp`).

**What the parameters are formed from.** For inspection,
`computeParameters` also gives the distances and weights it used
(`SimpleDomain::ParameterDetails`), and
`SurfGBS::implicit_parameter_details` gives them for every vertex of the
domain mesh: the plain distance of every side and hole, and per side its
*view* — the curves its `h` is formed from, in the order of the formula
(the side, then the other pieces of the perimeter in its direction with
the neighbours cut at its h-widths, then the holes), each with its
distance (shortened by the pullback where that acts) and its weight as a
share of the sum, so that `h = 1 - (weight of entry 0 + weight of entry
1)`, and for a hole `h = sqrt(1 - weight of the hole)`. On the boundary,
where weights are infinite, the shares are their limits.

### Medial-axis templates

`libcdgbs/MedialTemplate.hpp` builds the quad template of a domain from
its medial axis, the first step towards an interior control structure. It
is work in progress: the template, the blending functions, the control
points, the (approximating) template patch and the interpolating Hybrid
GBS patch are there as library functions.

The parametric medial axis is the set of domain points where the two
smallest distance parameters `h` of the sides are equal. It is extracted
exactly from the domain mesh (on each triangle the parameters are affine,
so the cells are found by clipping) and gives the depth-2 template: one
quad per domain corner and two quads per interior edge of the axis, with
transversal edges along curves of constant side parameter `s`.
`MedialTemplateOptions::euclidean` uses the distances to the sides in the
domain instead. For a four-sided domain depth `d` has the topology of a
Bézier control net of degree `d`. Higher depths are produced in one of two
ways (`MedialTemplateOptions::refinement`):

- `Dual` (default): repeated dual refinement, the topological counterpart
  of degree elevation, with new vertices at face centroids.
- `Lattice`: subdivision of the depth-2 quads as in Section 4.2 of the 2025
  paper (Vaitkus et al., see the references): the edges are divided by arc
  length and the interior
  vertices come from the Coons patch of each curved quad, so the template
  follows curved boundaries and holes. `MedialTemplateOptions::type` selects
  the structure at odd depths: `Bezier` (that of the dual refinement) or
  `BSpline`, in which the foot edges between two side quads remain columns
  of the template, so that a periodic hole has the same columns at every
  depth. Known limitation: at a reflex corner the Coons patch folds, and
  from about depth 5 the result is refused there.
- `DualOnLattice`: the template of `Dual`, with its vertices, edges and
  faces in the same order, at the vertex positions and edge paths of the
  Bezier-type `Lattice` (`adoptTemplateGeometry`). For code that refers to
  template vertices by their index in the dual refinement. Where the
  lattice cannot be used, the positions of `Dual` stay and the reason goes
  to `options.log` (on a domain with holes this is an error instead).

```cpp
libcdgbs::TemplateDomain domain;
surf.template_domain(domain, &mesh);        // after compute_local_parameters
libcdgbs::MedialTemplateOptions options;
options.depth = 4;
options.refinement = libcdgbs::MedialTemplateOptions::Refinement::Lattice;
std::string error;
auto tpl = libcdgbs::buildMedialTemplate(domain, options, &error);
```

Domains with holes are supported for the parametric template: the medial
axis then has one cycle around every hole. A hole with corners is treated
like the perimeter. A periodic hole (one closed ribbon, or a C1 loop of
Bézier ribbons) is one side without corners: its side quads form a closed
ring, separated by the feet of the skeleton vertices around it. Depths
above 2 need the `Lattice` refinement there (the dual refinement is not
aware of the holes and is refused), the Euclidean variant is refused, and
so is a hole that is too small for the domain mesh to resolve its
surroundings.

`templateLayers` finds the control-net structure of a template: along
every side the vertices form `depth / 2 + 1` rows with the same columns in
each row. Rows 0 and 1 of a side are its exterior vertices (boundary curve
and cross-derivative), the vertices beyond them are interior.
`templateBlendFunctions` gives the blending functions at the vertices of
the domain mesh, for templates of depth 4 or more: the exterior functions
per side, row and column, and one interior function per interior vertex,
which share out the weight deficiency of the exterior ones (Eq. 6 of the
2024 paper, Eq. 10 of the 2025 paper). The `Bezier` type uses Bernstein
polynomials along the sides; the `BSpline` type cubic B-splines whose
knots are the side parameters of the template's columns, periodic on a
periodic side, with the paper's reparameterization of the distance
parameter (on the interior rows).

The control points and the patch follow Section 6 of the 2025 paper, for
both types:

- `fitTemplateExterior` sets the exterior control points by least-squares
  approximation of the boundary curves and cross derivatives, given as a
  `TemplateBoundary` (`SurfGBS::template_boundary` gives those of the
  ribbons). Bézier boundaries are reproduced by the Bézier type.
- `placeTemplateInterior` sets the interior control points by smoothing the
  control net (a power of a Laplacian with mean-value weights, the exterior
  fixed).
- `fitTemplateInteriorToGuide` moves them so that the patch approximates a
  guide surface given at the vertices of the domain mesh.
- `elevateTemplateControlPoints` sets all control points of a Bézier-type
  template by the progressive depth elevation of the 2024 paper (Section
  6.1): the degree elevation rule of Bézier surfaces applied per side from
  depth to depth, starting from the ribbons.
- `evaluateTemplatePatch` evaluates the patch at those vertices.

```cpp
auto layers = libcdgbs::templateLayers(*tpl, domain, &error);
libcdgbs::TemplateBlendOptions blend_options;       // Bezier or BSpline
auto blends = libcdgbs::templateBlendFunctions(*tpl, *layers, domain, blend_options, &error);
libcdgbs::TemplateControlPoints cps;
libcdgbs::fitTemplateExterior(*layers, *blends, surf.template_boundary(), cps, nullptr, &error);
libcdgbs::placeTemplateInterior(*tpl, *layers, *blends, domain, {}, cps, &error);
Geometry::PointVector points = libcdgbs::evaluateTemplatePatch(*layers, *blends, cps);
```

The template patch only approximates the ribbons. The **Hybrid GBS** patch
(Section 7.1 of the 2025 paper) interpolates them: it keeps the exterior of
the GBS patch (the input ribbons with their blends, at a cross-degree equal
to the depth of the template) and uses the template's interior functions
and control points in place of the normalization:

```cpp
params.cross_degree = depth;                 // before load_ribbons / read*
// ... domain, parameters, compute_blend_functions(), template, blends, cps ...
libcdgbs::TemplateExteriorPart exterior;
surf.gbs_exterior_part(exterior);
Geometry::PointVector points = libcdgbs::evaluateHybridPatch(*blends, cps.interior, exterior);
```

`fitHybridInteriorToGuide` is the guide-surface fit for it. Load the
ribbons with `base_refined_mu` (or `displacement`) for it: the blend sum of
the exterior is then that of the template's exterior functions, as the
paper assumes. With the default corner weights it exceeds 1 on sides with
several spans, where the interior control points would enter with a
negative weight.

All of this in one call, on a `SurfGBS` whose domain, parameters and blend
functions are computed (`libcdgbs/TemplatePatch.hpp`):

```cpp
libcdgbs::TemplatePatchOptions options;      // depth, type, kind, interior placement
options.depth = 4;
options.kind = libcdgbs::TemplatePatchOptions::Kind::Hybrid;
libcdgbs::Mesh mesh;
libcdgbs::TemplatePatch patch;               // template, blends, control points
std::string error;
libcdgbs::evaluateTemplatePatchMesh(surf, options, mesh, &patch, &error);
```

The type is chosen automatically unless set: Bézier if the domain has no
holes and every ribbon is a single Bézier span, B-spline otherwise.

The test driver does the same with `--template <depth>` (4 to 10), and
writes `<name>_template.obj` (the template drawn on the patch),
`<name>_template_net.obj` (its control net) and `<name>_template_surf.obj`
(the patch):

```sh
./libcdgbs_test VShape_hole.mgbs --template 4                       # template patch
./libcdgbs_test VShape_hole.mgbs --template 5 --hybrid              # Hybrid GBS
./libcdgbs_test Palack_V3.mgbs --template 4 --hybrid --template-interior gbs
```

`--subdivision` writes the Catmull-Clark subdivision of the template's
control net instead (depth 5 or more):

```sh
./libcdgbs_test VShape_hole.mgbs --template 6 --subdivision
```

The control net then has one point per template vertex. In the interior
the standard Catmull-Clark rules apply; every side is the uniform cubic
B-spline of its boundary row (between corners with the corners
interpolated and natural ends, closed around a periodic hole), fitted to
the boundary curve, and the second row is placed
along the cross derivative of the ribbon, so the surface approximates the
ribbons in position and tangent plane. `fitSubdivisionNet` and
`subdivideTemplateNet` (`src/TemplateSubdivision.cpp`) are the two steps.

The weights µ of the template's own blending functions follow
`TemplateBlendOptions::mu`: `Corner` (α on the first two columns of a side,
β on the last two, 1 between), `BaseRefined` (the weights [α, α, β, β] of
the side's cubic Bézier base refined to its columns, by knot insertion for
the B-spline type and by degree elevation for the Bézier type), or
`Default`, the rule of the papers (corner for the Bézier type,
base-refined for the B-spline type). `interior_mu` (default on) says
whether the interior rows carry µ as well. In the driver `--cornermu` and
`--basemu` select the rule for the template too, and `--no-interior-mu`
turns the interior weights off.

`--hybrid` sets the cross-degree to the depth and turns `--basemu` on
(unless `--cornermu` is given);
`--template-type auto|bezier|bspline` and
`--template-interior smooth|elevate|gbs|biharmonic` select the type and how
the interior control points are set.

The code reads only a `TemplateDomain` (points, triangles, boundary
polylines, the per-side `s` and `h` at the vertices, and the table of
loops), so it can be used without `SurfGBS`. `ctest` runs the regression
test (`tests/medial_template_test.cpp`).

---

## 🧩 Project Structure

```
libcdgbs/
├── include/           # Public headers
├── src/               # Source files
├── tests/             # Test executables
├── external/          # Submodules: Triangle, Eigen, OpenMesh, libgeom
├── examples/          # Test example files
├── docs/              # Documentation
├── CMakeLists.txt     # Main build config
└── README.md
```

---

## 📝 To-Do

- [ ] Patch types:
  - [x] Generalized Bézier (GB)
  - [x] Generalized B-spline (GBS)
  - [x] Displacement GBS
  - [ ] Corner GBS
  - [x] Hybrid GBS
- [ ] Multi-loop
  - [x] Bézier
  - [x] Clamped B-spline
  - [ ] Periodic B-spline
- [x] Support filetypes:
  - [x] MGBS
  - [x] NGBS
  - [x] CGB
  - [x] GBS
  - [x] MLP
  - [x] GBP
- [ ] Interior control point
- [ ] Ribbon control points
- [x] MAT-based interior control
- [x] Control vectors (constrained ribbons, G1 and NG1, initial placement)
- [ ] Domain types:
  - [x] Curved
  - [ ] Polygonal
  - [ ] Regular
- [ ] mu types
  - [x] Corner
  - [x] Base-refined (degree elevation and knot insertion)
  - [ ] Middle-1

---

## 📜 License

MIT License. See [LICENSE](LICENSE) for full details.

## 📚 References

```bibtex
@article{vaitkus2021multisided,
  author = {M{\'a}rton Vaitkus and Tam{\'a}s V{\'a}rady and P{\'e}ter Salvi and {\'A}goston Sipos},
  title = {Multi-sided B-spline surfaces over curved, multi-connected domains},
  journal = {Computer Aided Geometric Design},
  volume = {89},
  pages = {102019},
  year = {2021},
  publisher = {Elsevier},
  doi = {10.1016/j.cagd.2021.102019},
  url = {https://doi.org/10.1016/j.cagd.2021.102019}
}

@article{salvi2023constrained,
  author = {P{\'e}ter Salvi and M{\'a}rton Vaitkus and Tam{\'a}s V{\'a}rady},
  title = {Constrained modeling of multi-sided patches},
  journal = {Computers \& Graphics},
  volume = {114},
  pages = {86--95},
  year = {2023},
  doi = {10.1016/j.cag.2023.05.020},
  url = {https://doi.org/10.1016/j.cag.2023.05.020}
}

@article{vaitkus2024interior,
  author = {M{\'a}rton Vaitkus and P{\'e}ter Salvi and Tam{\'a}s V{\'a}rady},
  title = {Interior control structure for Generalized B{\'e}zier patches over curved domains},
  journal = {Computers \& Graphics},
  year = {2024}
}

@article{vaitkus2025general,
  author = {M{\'a}rton Vaitkus and P{\'e}ter Salvi and Tam{\'a}s V{\'a}rady},
  title = {A general framework for adding interior control to ribbon-based multi-sided surfaces},
  journal = {Computers \& Graphics},
  volume = {131},
  pages = {104322},
  year = {2025},
  doi = {10.1016/j.cag.2025.104322},
  url = {https://doi.org/10.1016/j.cag.2025.104322}
}

@misc{libcdgbs,
  title = {libcdgbs: Cross-platform C++ library for Curved Domain Generalized B-Spline (CD-GBS) patches},
  howpublished = {\\url{https://github.com/VaitkusM/libcdgbs}},
  author={M{\'a}rton Vaitkus},
  year = {2025}
}
```
