# The domain

The domain of a patch is a planar region bounded by one loop per boundary
loop of the patch. `SurfGBS::compute_domain_boundary` builds the loops and
`compute_domain_mesh` triangulates the region. Fields named here belong to
`SurfGBS::InputParams`; options are those of `libcdgbs_test`.

## Steps

1. **Sampling.** Every side is sampled along its boundary curve
   (`boundary_points`, with the tangents, normals and cross-derivatives at
   the samples).
2. **Flattening.** The perimeter is developed into the plane
   (`LoopFlattener`) from the lengths of its segments and its turning
   angles measured in the tangent planes of the ribbons (its geodesic
   curvature). So that the loop can close, all its interior angles are
   scaled by one common factor to the angle sum of a closed polygon, and
   the gap that remains is spread over the loop in proportion to arc
   length. A hole is projected onto the least-squares plane of its samples.
   Every loop is then centred at its centroid and turned to its principal
   axes.
3. **Placement of the holes.** The holes are positioned inside the
   perimeter.
4. **Polygon** (optional, `domain_type`). The perimeter is replaced by a
   polygon with one straight side per side.
5. **Simplification** (optional). The loops are replaced by straight lines,
   parabolas, circles and ellipses.
6. **Meshing.** The region is triangulated with the samples of the loops as
   its boundary vertices.

The result of steps 1 to 5 is `domain_boundary_curves[loop][side]`, a
polyline per side whose points correspond one to one to the samples in 3D.
`domain_boundary_params[loop][side]` holds the curve parameters of the
samples; after meshing, `domain_boundary_vertices[loop][side]` are the mesh
vertices of these points.

## Sampling

| Field | Option | Default | Meaning |
|---|---|---|---|
| `target_length` | `--target-length <x>` | 3 | Approximate distance between neighbouring samples, in model units: a side of length L gets max(5, floor(L / `target_length`)) samples. It is also the edge length the mesh aims at |
| `arclength_sampling` | `--arclength` \| `--noarclength` | on | Samples evenly spaced by arc length; off: evenly spaced in the curve parameter |
| `uniform_hole_sampling` | `--uniform-holes` \| `--no-uniform-holes` | off | The holes are sampled at uniform parameters whatever `arclength_sampling` is, and all sides of a hole get the same number of samples, see below |

A side gets at least five samples; ribbons that would get more than
100000 are refused when they are loaded (the samples are the boundary of
the mesh). A side merged from several ribbons is
sampled ribbon by ribbon (at least five samples each), so that every joint
is a sample. A closed ribbon that was given as one side gets at least four
samples for every knot span it has (4 × spans + 1 in all, the last
repeating the first), spread over the whole loop.

**Uniform sampling of the holes** (`uniform_hole_sampling`). With it, a hole
is sampled evenly in its curve parameter, and every side of the hole gets
the same number of sample intervals: the largest that any of its sides
asks for by the rule above, rounded up so that the ribbons merged into a
side share them equally. Sample `k` of the `K` of a hole is then at the
loop parameter `k / K` (the loop parameter of a hole with `N` sides is
`(side + t) / N`). The perimeter is sampled as before. The samples of such
a hole are not evenly spaced in arc length where its parameter is not; the
mesh has shorter and longer edges along it accordingly. The option is
meant for the implicit local parameters, where it makes the `s` of a hole a
smooth function of the point
([local-parameters.md](local-parameters.md#properties)); it applies to the
harmonic parameters as well.

## Placement of the holes

A helper patch is built from the perimeter alone, and every hole is
projected onto it. The projection gives the position (the centroid) and
the orientation of the hole in the domain; its shape remains that of
step 2.
`global_inner_loop_scale` (`--inner-scale <x>`, default 1) selects what
happens next:

| Value | Placement |
|---|---|
| 1 (or above) | The holes stay where they were projected, at full size |
| between 0 and 1 | Every hole is shrunk about its centroid by this factor |
| 0 (or below) | Every hole is placed by a fit |

The helper patch always uses the developed perimeter, the automatic
h-widths and the default mesh parameters, whatever is set for the patch
itself: neither `use_h_widths`, `restrict_params` nor widths written to
`h_widths` change where the holes are placed. (Up to December 2026 the
helper patch capped its windows at the adjacent ribbon of a merged
perimeter side; hole patches with merged perimeter sides were placed
slightly differently then, and that placement is no longer available.)

### The fit

The fit shifts and scales every hole so that distances in the domain come
close to distances measured in space:

- from every sample of the hole to the nearest sample of each other loop,
  measured in space along a cubic curve that leaves both boundaries in the
  direction of their cross-derivatives;
- across the hole, from every n-th of its samples to the sample half way
  around the loop.

It is a damped Gauss–Newton iteration. It starts from every hole scaled
by one half about the origin of the domain (the centroid of the
perimeter): at half its size and half as far from the origin. The scale
of a hole stays between 0 and 1. Its parameters are
the fields of `hole_fit`, a `LoopFlattener::PlacementOptions`:

| Field | Option | Default | Meaning |
|---|---|---|---|
| `max_iterations` | `--fit-iterations <n>` | 100 | Most steps. With 0 the holes stay at the starting configuration |
| `damping` | `--fit-damping <x>` | 0.001 | Damping of the first step; it adapts as steps are accepted or refused |
| `step_tolerance` | `--fit-step-tolerance <x>` | 1e-9 | The fit ends when a step is shorter |
| `cost_tolerance` | `--fit-cost-tolerance <x>` | 1e-13 | The fit ends when a step lowers the cost by less than this times max(1, cost) |
| `relative` | `--fit-relative` \| `--fit-absolute` | relative | Residuals divided by the target distance (every distance counts alike), or absolute (long distances count more) |
| `rotate` | `--fit-rotate` \| `--fit-no-rotate` | off | Allow the holes to turn as well |
| `diameter_stride` | `--fit-diameter-stride <n>` | 5 | The n of the distances across a hole; 0: none |

## Meshing

The domain is triangulated by [Triangle](https://github.com/libigl/triangle)
(`TriangleWrapper::triangulate_loop`). The samples of the loops are the
boundary vertices of the mesh; no vertices are added on the loops.

| Field | Option | Default | Meaning |
|---|---|---|---|
| `mesh_min_angle` | `--mesh-angle <deg>` | 25 | Smallest angle of a triangle. 0: no bound. Values above 33 count as 33, beyond which the refinement may not terminate |
| `mesh_area_factor` | `--mesh-area <x>` | 1 | Largest area of a triangle, as a multiple of the area of the equilateral triangle with edge `target_length`. Above 1 the interior of the mesh is coarser than its boundary, below 1 finer |

Because the boundary samples are fixed, the two bounds hold away from the
loops; at a loop and within about one `target_length` of it, triangles may
break them.

## Polygonal domains

`domain_type` (`--domain-type`) selects the shape of the domain:

- `CURVED` (the default): the developed perimeter of step 2.
- `POLYGONAL`: a polygon with one straight side per side of the perimeter,
  after the angular domain of the transfinite library (`DomainAngular`).
  The length of a side is the length of its boundary curve (of its
  samples). The interior angle at a corner is the angle between the
  tangents of the two boundary curves that meet there, measured in the
  tangent plane of the ribbon about its normal, so an angle can be above
  180 degrees. The angles are scaled by one common factor so that they add
  up to (n − 2) · 180 degrees; the sides are then laid one after the other,
  and the gap left between the end of the last and the start of the first
  is closed by moving every corner back by the gap times the fraction of
  the perimeter that lies before it. Unlike `DomainAngular`, the polygon
  keeps the size of the boundary and is kept when it is not convex.
- `REGULAR`: a regular polygon with one side per side of the perimeter and
  the perimeter's length (`DomainRegular`, but for the size).

The developed perimeter of step 2 is the same construction as `POLYGONAL`
applied to every sample of the boundary instead of the corners only.

Every side keeps its samples: they are placed along the straight side at
the fractions of the side's length in 3D at which they lie on the boundary
curve, so with `arclength_sampling` they are evenly spaced. The polygon runs
the way the developed perimeter does and is laid on its corners as nearly as
a rigid motion can (least squares). Everything after this step — the
automatic h-widths, the simplified domain, the mesh, the harmonic and the
implicit local parameters, the templates — works on the polygon as on any
domain; its simplified domain is the polygon itself.

A polygon needs a perimeter of three sides or more and, for now, a patch
without holes; the polygon of `POLYGONAL` must also not intersect itself.
Otherwise the curved domain is made, with a warning:
`SurfGBS::domain_type_applied` tells which shape the domain has,
`domain_type_problem` why it is not the one asked for, and `domain_polygon`
has the corners of the polygon. The two constructions on their own are in
`PolygonalDomain.hpp` (`regular`, `angular`, and `simple`, the test for
self-intersection).

## The simplified domain

With `simple_domain` (`--simple-domain`), and whenever the implicit local
parameters are requested (`implicit_parameters`, `--implicit`), the loops
are approximated by straight lines and conic sections before the domain is
meshed:

- A side of the perimeter becomes the **straight line** between its end
  points or, if it curves far enough, a **parabolic arc** between them: a
  quadratic Bézier curve whose middle control point is fitted to the samples
  of the side. A side that curves out of the domain becomes a **reversed
  parabola**, one that has the domain in its hollow; it is a straight line
  only if it is very nearly straight.
- A hole becomes a **circle**: its centre is the mean of the samples of the
  loop, its radius their mean distance from the centre. Or an **ellipse**,
  if the ellipse that fits the samples best is far enough from that circle:
  see [Elliptic holes](#elliptic-holes).

| Field | Option | Default | Meaning |
|---|---|---|---|
| `simple_domain_min_bulge` | `--min-bulge <x>` | 0.1 | A side becomes a parabola if the fitted middle control point lies at least this far from the chord, on the domain's side of it, as a fraction of the chord length. (The arc itself departs half as far from the chord.) The value must not be negative (the simplification is then refused) |
| `simple_domain_min_reverse_bulge` | `--min-reverse-bulge <x>` | 0.01 | The same for a side that curves out of the domain: it becomes a reversed parabola if the control point lies at least this far from the chord, on the side away from the domain. Infinity: such sides are always straightened. Not negative |
| `simple_domain_min_ellipse` | `--min-ellipse <x>` | 0.05 | A hole becomes an ellipse if the major axis of its best ellipse differs from the diameter of its circle by more than this fraction. 0: every hole; infinity: none. Not negative |
| `simple_domain_fit` | `--fit-by-parameter` \| `--fit-by-distance` | by parameter | How the middle control point is fitted, see below |
| `simple_domain_fit_iterations` | – | 200 | Most rounds of the fit by distance |
| `simple_domain_arc_samples` | `--no-arc-samples` \| `--arc-samples` | off | Samples of a parabolic side at equal arc lengths along it instead of at uniform parameters of the parabola |

The samples keep their number and order, so sample `i` of a side still
belongs to sample `i` of the boundary in 3D. The corners of the perimeter
stay in place. The samples of a hole are spread uniformly over its circle,
starting in the direction of the first sample and running the way the loop
runs (on an ellipse: uniformly in its eccentric anomaly, see below).
Everything computed afterwards (the automatic h-widths, the mesh, the
local parameters, the templates) uses the simplified domain.

### Elliptic holes

A hole that is clearly longer than it is wide is poorly described by a
circle, and the circle of a long hole next to the perimeter may not even
fit into the domain. The
best ellipse of a hole is the one that fits the samples of its loop in the
algebraic least-squares sense (`SimpleDomain::fitEllipse`): of all conics

    f(x, y) = A x^2 + B x y + C y^2 + D x + E y + F    with    4 A C - B^2 = 1

the one with the smallest sum of `f^2` over the samples. The condition
(Fitzgibbon's) admits ellipses only and makes the answer unique. It is
solved in the form of Halir and Flusser: with `S` the 6 x 6 scatter matrix
of `(x^2, x y, y^2, x, y, 1)` in 3 x 3 blocks `S1, S2; S2^T, S3`, the linear
coefficients are `(D, E, F) = T (A, B, C)` with `T = -S3^-1 S2^T`, and
`(A, B, C)` is the one eigenvector of `C1^-1 (S1 + S2 T)` -- `C1` the matrix
of the condition, the product not symmetric -- that has `4 A C - B^2 > 0`.
The samples are first moved and scaled into the square `[-1, 1]^2`. The
centre is where the gradient of `f` vanishes; the semi-axes `a >= b` and
their directions follow from the value of `f` there and the eigenvalues of
the quadratic part. (After section 2 of the note "Ellipszis lyukak", v1.3,
2026.)

The hole becomes this ellipse if

    | 1 - (2 a) / (the diameter of the circle) |  >  simple_domain_min_ellipse,

the circle being the one described above; otherwise it stays that circle,
exactly as without the option. No ellipse is fitted to fewer than five
samples. The best ellipse of a hole that is not elliptic reaches beyond it
(that of a slot is about a sixth longer than the slot); if the simplified
domain is not [valid](#validity) with the ellipses, it is made with all
holes as circles instead.

The samples of an elliptic hole are placed at equal steps of the eccentric
anomaly `t` -- the angle of the point `(a cos t, b sin t)` in the frame of
the axes --, in the direction of the loop, starting where the first sample
is carried to the ellipse along the hyperbola that has the foci of the
ellipse. Those hyperbolas leave the ellipse at right angles, and the
parameter of a point around an elliptic hole (`SimpleDomain::Circle::parameter`)
is the `t` of the hyperbola through it, as the parameter around a circle is
the angle of the ray through the point.

`SimpleDomain::Circle` describes both: `ellipse`, `major`, `minor` and
`axis_angle` for an ellipse; `radius` is then its mean radius (the mean
distance of its points from the centre, uniformly in `t`).

### Curves given instead of fitted

`SurfGBS::simple_domain_given` (a `SimpleDomainGiven`: per side of the
perimeter whether it is a parabola and its three control points, per hole a
centre and a radius -- or, for an ellipse, its two semi-axes and the angle
of the first one from the x axis: `radius`, `other_radius`, `axis_angle` --;
no command-line option) puts these lines, parabolas, circles and ellipses in
place of the fitted ones — curves set by hand, say. It is set
after `load_ribbons`, which clears it, and before the domain is simplified.
The samples are placed on the given curves exactly as on fitted ones, with
the corners of the perimeter where the given sides have them; a hole keeps
the direction of its first sample -- as seen from the mean of the samples of
its loop -- and the way it runs (the fitted ellipse given again, or moved,
keeps the place on it where its samples start). `simple_domain_fit`
and `simple_domain_min_bulge` then decide nothing, `simple_domain_arc_samples`
still does.

What is given must have the sides and the holes of the patch; every side
must have a length and end exactly where the next begins; a radius must be
positive (the other radius of a hole 0, for a circle, or more); and the
result must pass the checks of [Validity](#validity).
Otherwise the domain is not simplified and `simple_domain_problem` says why.
A parabola may bulge either way; one whose middle control point is on its
chord is taken as the straight line. Reversed parabolas are
[repaired](#reversed-parabolas) as fitted ones are, so the curves in use
need not be the given ones. `simplifyDomain(loops, given, shape, options,
&why)` is the function behind it.

### Reversed parabolas

A parabola that bulges out of the domain is *reversed*
(`SimpleDomain::Side::reversed`): with `T0 = P1 - P0` and `T1 = P2 - P1` the
tangents at its ends, `T0 x T1 >= 0` where the domain is to the left of the
side. The implicit local parameters measure the distance from such a side
[in their own way](local-parameters.md#reversed-parabolas), and that
distance asks two things of the arc (the second after the note *Fordított
parabola élek*, v1.3, 2026):

- **Not behind its own normals.** With `h` the chord, `T0 . h >= 0` and
  `T1 . h >= 0`: the arc turns by at most a quarter turn between an end and
  its chord. Otherwise part of the arc is past the normal line at that end,
  where the distance takes it to be beyond the end of the arc
  (`SimpleDomain::behindNormal`).
- **No zone node in the domain**, for the overlap of the note
  (`ReversedOverlap::Quarters`) only. Let `N0`, `N1` be the rays from the
  two ends of the side along its normals into the domain, and `T0`, `T1` the
  rays from its ends along its tangents, away from the side. Where `N0`
  meets `T1`, and where `N1` meets `T0`, that distance has two different
  values prescribed (`SimpleDomain::zoneNodes`), so neither point may be in
  the domain (inside the perimeter of the simplified domain and outside its
  holes: `SimpleDomain::contains`). An arc that is symmetric, or
  moderately curved, has these points far away or not at all. The default
  overlap, `ReversedOverlap::Normals`, has no such nodes.

`SimpleDomain::acceptable(side, zone_nodes)` tells whether a side passes,
with or without the second.

**Repair.** A side that is not acceptable is pulled towards its chord: the
middle point `M` of its arc goes to `C + lambda (M - C)`, `C` the middle of
the chord, with the largest `lambda` in [0, 1] for which the side is
acceptable. It is found by 24 steps of bisection, each with the domain as the
side then leaves it; several sides are repaired one after another, each with
what was repaired before. The side stays a reversed parabola (with
`lambda = 0` it is the straight chord, which is always acceptable).

`simplifyDomain` always repairs a side that passes behind its normals, and
one with a zone node in the domain if `Options::repair_zone_nodes` is set
(`SurfGBS` sets it with `implicit_reversed_overlap = Quarters`); fitted
curves and given ones alike, before the samples are placed.
`SimpleDomain::repairs` (of `SurfGBS::simple_domain_shape`) lists the sides,
their `lambda` and the reason; the example program reports them. The pieces
that an h-width cuts off a reversed side are reversed parabolas of their own:
one that passes behind its own normal has the distance without caps, and
zone nodes of pieces are not checked.

### Fitting the parabola

- **By parameter** (`Fit::Parameter`). The control point is the
  least-squares solution with every sample assigned a parameter in advance
  (the centripetal one).
- **By distance** (`Fit::Distance`). Starting from the fit by parameter,
  every sample is assigned the parameter of its nearest point of the arc,
  the control point is fitted with these parameters, and this is repeated
  until the control point no longer moves. The result is kept only if it is
  no farther from the samples than the parabola it started from.

Which sides become parabolas is decided by the fit by parameter in both
cases.

The fit by parameter works for sides of moderate curvature. On a side that
turns far, such as a U, the parameter of a parabola runs very unevenly along
the arc (slowly around the apex, fast along the legs), and assigning the
samples fixed parameters pulls the curve away from them. The fit by
distance is meant for such sides.

### Validity

Straightening can make the loops cross: a chord can cut through a hole, or
a circle or an ellipse can be wider than the gap it lies in. A result that is not a valid
domain is refused: loops that intersect, a hole outside the perimeter or
inside another hole, a loop turned inside out. The developed domain is then
kept, a warning is written to `std::cerr`,
`SurfGBS::simple_domain_applied` stays `false` and
`SurfGBS::simple_domain_problem` gives the reason. None of the examples is
refused.

### API

- `SurfGBS::simple_domain_shape` holds the lines, parabolas, circles and
  ellipses (`SimpleDomain`) when the domain is simplified: the fitted ones,
  or those of `simple_domain_given`.
- `SurfGBS::simplify_domain` simplifies the current domain on request,
  between `compute_domain_boundary` and `compute_domain_mesh`. The automatic
  h-widths depend on the curves; call `compute_auto_h_widths` afterwards.
- `libcdgbs/SimpleDomain.hpp` works on any loops of polylines:
  `SimpleDomain::fit` and `sample`, `simplifyDomain` (fit, sample and
  validity check in one call) and `isValidDomain`.
- `SimpleDomain::fitEllipse` fits an ellipse to points;
  `SimpleDomain::Circle` (a hole, circle or ellipse) has `eval`, `parameter`
  and `covers`.
- `SimpleDomain::Side::arcFraction` and `parameterAtArc` convert between
  the parameter of a side and its arc length;
  `SimpleDomain::sampleParameter` gives the parameter of a sample.
- `writeDomain(shape, stream)` writes the curves as a `.dom` file
  ([dom_format.txt](format_specs/dom_format.txt)): the degree and the
  control points of every side, and of every hole its focus or foci with
  the sum of the distances from them (the radius of a circle, twice the
  major semi-axis of an ellipse). The test driver writes `<name>.dom`
  whenever the domain is simplified.

### Origin

The construction is P. Salvi's (`SimpleDomain::init` in the `side-params`
branch of [his fork](https://github.com/salvipeter/libcdgbs)), with these
differences: the circles run in the direction of the loop they replace
(there always clockwise), results that are not valid domains are refused,
and the fit by distance, the samples by arc length, the elliptic holes and
the curves given instead of fitted are additions. The `.dom` file is that of
`writeDomain` there, which has lines, parabolas and circles; an ellipse is
written with its two foci.

## Tests

`tests/simple_domain_test.cpp` covers the simplified domain,
`tests/hole_test.cpp` its elliptic holes;
`tests/periodic_test.cpp` covers the parameters of the mesh and of the
placement of the holes.
