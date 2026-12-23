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
4. **Simplification** (optional). The loops are replaced by straight lines,
   parabolas and circles.
5. **Meshing.** The region is triangulated with the samples of the loops as
   its boundary vertices.

The result of steps 1 to 4 is `domain_boundary_curves[loop][side]`, a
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

## The simplified domain

With `simple_domain` (`--simple-domain`), and whenever the implicit local
parameters are requested (`implicit_parameters`, `--implicit`), the loops
are approximated by straight lines and conic sections before the domain is
meshed:

- A side of the perimeter becomes the **straight line** between its end
  points or, if it curves into the domain far enough, a **parabolic arc**
  between them: a quadratic Bézier curve whose middle control point is
  fitted to the samples of the side.
- A hole becomes a **circle**. Its centre is the mean of the samples of the
  loop, its radius their mean distance from the centre.

| Field | Option | Default | Meaning |
|---|---|---|---|
| `simple_domain_min_bulge` | `--min-bulge <x>` | 0.1 | A side becomes a parabola if the fitted middle control point lies at least this far from the chord, on the domain's side of it, as a fraction of the chord length. (The arc itself departs half as far from the chord.) A side that curves away from the domain is always straightened. The value must not be negative (the simplification is then refused) |
| `simple_domain_fit` | `--fit-by-parameter` \| `--fit-by-distance` | by parameter | How the middle control point is fitted, see below |
| `simple_domain_fit_iterations` | – | 200 | Most rounds of the fit by distance |
| `simple_domain_arc_samples` | `--no-arc-samples` \| `--arc-samples` | off | Samples of a parabolic side at equal arc lengths along it instead of at uniform parameters of the parabola |

The samples keep their number and order, so sample `i` of a side still
belongs to sample `i` of the boundary in 3D. The corners of the perimeter
stay in place. The samples of a hole are spread uniformly over its circle,
starting in the direction of the first sample and running the way the loop
runs. Everything computed afterwards (the automatic h-widths, the mesh, the
local parameters, the templates) uses the simplified domain.

### Curves given instead of fitted

`SurfGBS::simple_domain_given` (a `SimpleDomainGiven`: per side of the
perimeter whether it is a parabola and its three control points, per hole a
centre and a radius; no command-line option) puts these lines, parabolas and
circles in place of the fitted ones — curves set by hand, say. It is set
after `load_ribbons`, which clears it, and before the domain is simplified.
The samples are placed on the given curves exactly as on fitted ones, with
the corners of the perimeter where the given sides have them; a hole keeps
the direction of its first sample and the way it runs. `simple_domain_fit`
and `simple_domain_min_bulge` then decide nothing, `simple_domain_arc_samples`
still does.

What is given must have the sides and the holes of the patch; every side
must have a length and end exactly where the next begins; the middle
control point of a parabola must lie on the domain's side of its chord, as
that of a fitted parabola does (a side that would curve away from the domain
is given as a line); a radius must be positive; and the result must pass the
checks of [Validity](#validity). Otherwise the domain is not simplified and
`simple_domain_problem` says why. `simplifyDomain(loops, given, shape,
options, &why)` is the function behind it.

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
a circle can be wider than the gap it lies in. A result that is not a valid
domain is refused: loops that intersect, a hole outside the perimeter or
inside another hole, a loop turned inside out. The developed domain is then
kept, a warning is written to `std::cerr`,
`SurfGBS::simple_domain_applied` stays `false` and
`SurfGBS::simple_domain_problem` gives the reason. Of the examples, this
happens for `Palack_V3.mgbs`.

### API

- `SurfGBS::simple_domain_shape` holds the lines, parabolas and
  circles (`SimpleDomain`) when the domain is simplified: the fitted ones,
  or those of `simple_domain_given`.
- `SurfGBS::simplify_domain` simplifies the current domain on request,
  between `compute_domain_boundary` and `compute_domain_mesh`. The automatic
  h-widths depend on the curves; call `compute_auto_h_widths` afterwards.
- `libcdgbs/SimpleDomain.hpp` works on any loops of polylines:
  `SimpleDomain::fit` and `sample`, `simplifyDomain` (fit, sample and
  validity check in one call) and `isValidDomain`.
- `SimpleDomain::Side::arcFraction` and `parameterAtArc` convert between
  the parameter of a side and its arc length;
  `SimpleDomain::sampleParameter` gives the parameter of a sample.

### Origin

The construction is P. Salvi's (`SimpleDomain::init` in the `side-params`
branch of [his fork](https://github.com/salvipeter/libcdgbs)), with these
differences: the circles run in the direction of the loop they replace
(there always clockwise), results that are not valid domains are refused,
and the fit by distance, the samples by arc length and the curves given
instead of fitted are additions.

## Tests

`tests/simple_domain_test.cpp` covers the simplified domain;
`tests/periodic_test.cpp` covers the parameters of the mesh and of the
placement of the holes.
