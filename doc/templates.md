# Medial-axis templates and interior control

`libcdgbs/MedialTemplate.hpp` builds a quad template of a domain from its
medial axis and, on it, blending functions and control points for the
interior of a patch. `libcdgbs/TemplatePatch.hpp` runs the whole chain on a
`SurfGBS` in one call. The constructions follow Vaitkus, Salvi and Várady
(2024, 2025; see the references in the README).

Two patches are built on a template:

- the **template patch**, which approximates the ribbons with a control net
  of its own;
- the **Hybrid GBS patch**, which keeps the ribbons and their GBS blends as
  the exterior, and therefore interpolates them, and adds the interior
  control points of the template.

This part of the library is work in progress.

## In one call

On a `SurfGBS` whose domain and local parameters are computed (and, for
the Hybrid GBS patch and a guide by the GBS patch, its blend functions):

```cpp
#include <libcdgbs/TemplatePatch.hpp>

libcdgbs::TemplatePatchOptions options;
options.depth = 4;
options.kind = libcdgbs::TemplatePatchOptions::Kind::Hybrid;
libcdgbs::Mesh mesh;
libcdgbs::TemplatePatch patch;               // template, blends, control points
std::string error;
libcdgbs::evaluateTemplatePatchMesh(surf, options, mesh, &patch, &error);
```

The fields of `TemplatePatchOptions`:

| Field | Default | Meaning |
|---|---|---|
| `depth` | 4 | Depth of the template, 4 to 10. 4 is the lowest with interior control points; a lower depth is an error, a higher one counts as 10 |
| `type` | `Auto` | `Bezier`, `BSpline`, or `Auto`: Bézier if the domain has no holes and every ribbon is a single Bézier span (no merged sides), B-spline otherwise |
| `kind` | `Template` | `Template` (the approximating patch), `Hybrid` (the Hybrid GBS patch) or `Subdivision` (the Catmull-Clark subdivision of the control net) |
| `interior` | `Smoothing` | How the interior control points are set: `Smoothing`, `Elevation` (Bézier type only), `GuideGBS` or `GuideBiharmonic` (smoothing, then a fit to that surface of the same ribbons). Not used by the `Subdivision` kind, which always smooths |
| `smoothing_order` | 3 | Order of the smoothing: 1, 2 or 3 |
| `guide_regularization` | 0.02 | Weight of the regularization in the fit to a guide |
| `mu`, `interior_mu` | `Default`, on | Weights of the template's blending functions, see [Weights](#weights) |
| `fixed_interior` | empty | Interior control points that are given, as pairs of template vertex and position. The smoothing and the guide fit keep them and let the others follow; after `Elevation` they replace the elevated points. Entries for vertices that are not interior are ignored |
| `medial` | defaults | A `MedialTemplateOptions`, for the simplification of the medial axis and manual edits. Its `depth`, `type` and `refinement` are overridden (the `Lattice` refinement is always used) and its Euclidean variant is switched off |

For the `Hybrid` kind the cross-degree of every side must equal `depth`:
load the ribbons with `InputParams::cross_degree = depth`, unless the
cross-degree of the input is the depth already. Otherwise the call fails.

A periodic side needs the B-spline type, and a side with corners needs at
least five columns with it. With the `Subdivision` kind the mesh returned is
the refined control net, not the domain mesh.

## The template

The parametric medial axis is the set of domain points where the two
smallest distance parameters `h` of the sides are equal. It is extracted
exactly from the domain mesh: on each triangle the parameters are affine,
so the cells are found by clipping. It gives the depth-2 template: one quad
per corner of the domain and two quads per interior edge of the axis, with
transversal edges along curves of constant side parameter `s`.
`MedialTemplateOptions::euclidean` uses the distances to the sides in the
domain instead.

For a four-sided domain, the parametric template of depth `d` has the
topology of a Bézier control net of degree `d` (the Euclidean variant need
not). `buildMedialTemplate` brings a depth outside 2 to 10 into that range. Higher depths are produced in one of three ways
(`MedialTemplateOptions::refinement`):

- **`Dual`** (default): repeated dual refinement, the topological
  counterpart of degree elevation, with new vertices at face centroids.
- **`Lattice`**: subdivision of the depth-2 quads as in Section 4.2 of the
  2025 paper. The edges are divided by arc length and the interior vertices
  come from the Coons patch of each curved quad, so the template follows
  curved boundaries and holes. `MedialTemplateOptions::type` selects the
  structure at odd depths: `Bezier` (that of the dual refinement) or
  `BSpline`, in which the foot edges between two side quads remain columns
  of the template, so that a periodic hole has the same columns at every
  depth.
- **`DualOnLattice`**: the template of `Dual`, with its vertices, edges and
  faces in the same order, at the vertex positions and edge paths of the
  Bézier-type `Lattice` (`adoptTemplateGeometry`). It is for code that
  refers to template vertices by their index in the dual refinement. Where
  the lattice cannot be used, the positions of `Dual` stay and the reason
  goes to `options.log`; on a domain with holes this is an error instead.

```cpp
libcdgbs::TemplateDomain domain;
surf.template_domain(domain, &mesh);        // after compute_local_parameters
libcdgbs::MedialTemplateOptions options;
options.depth = 4;
options.refinement = libcdgbs::MedialTemplateOptions::Refinement::Lattice;
std::string error;
auto tpl = libcdgbs::buildMedialTemplate(domain, options, &error);
```

### Domains with holes

Holes are supported for the parametric template: the medial axis then has
one cycle around every hole.

- A hole with corners is treated like the perimeter.
- A periodic hole (one closed ribbon, or a C1 loop of Bézier ribbons) is
  one side without corners. Its side quads form a closed ring, separated by
  the feet of the skeleton vertices around it.

On a domain with holes, depths above 2 need the `Lattice` or
`DualOnLattice` refinement (the plain dual refinement is not aware of the
holes and is refused), the Euclidean variant is refused, and so is a hole
too small for the domain mesh to resolve its surroundings.

## Layers and blending functions

`templateLayers` finds the control-net structure of a template: along every
side the vertices form `depth / 2 + 1` rows with the same columns in each
row. Rows 0 and 1 of a side carry its boundary curve and cross-derivative.
A vertex is exterior if it lies in row 0 or 1 of some side (it then has one
control point per such side), and interior otherwise.

`templateBlendFunctions` gives the blending functions at the vertices of
the domain mesh, for templates of depth 4 or more: the exterior functions
per side, row and column, and one interior function per interior vertex.
The interior functions share out the weight deficiency of the exterior
ones (Eq. 6 of the 2024 paper, Eq. 10 of the 2025 paper).

- The `Bezier` type uses Bernstein polynomials along the sides.
- The `BSpline` type uses cubic B-splines whose knots are the side
  parameters of the template's columns, periodic on a periodic side, with
  the paper's reparameterization of the distance parameter on the interior
  rows.

### Weights

`TemplateBlendOptions::mu` selects the weights of the template's own
blending functions:

| Value | Weights |
|---|---|
| `Corner` | `alpha` on the first two columns of a side, `beta` on the last two, 1 between |
| `BaseRefined` | The weights `[alpha, alpha, beta, beta]` of the side's cubic Bézier base, refined to its columns: by knot insertion for the B-spline type, by degree elevation for the Bézier type |
| `Default` | The rule of the papers: `Corner` for the Bézier type, `BaseRefined` for the B-spline type |

`interior_mu` (default on) says whether the interior rows carry the weights
as well. A periodic side has weight 1. `BaseRefined` on a Bézier-type side
with fewer than four columns falls back to `Corner`.

## Control points and evaluation

The control points and the patch follow Section 6 of the 2025 paper, for
both types:

| Function | Purpose |
|---|---|
| `fitTemplateExterior` | Sets the exterior control points by least-squares approximation of the boundary curves and cross-derivatives, given as a `TemplateBoundary` (`SurfGBS::template_boundary` gives those of the ribbons). Bézier boundaries of degree up to the number of columns of the side minus 1 are reproduced by the Bézier type; a side with fewer columns approximates them (degree-5 ribbons at depth 4, for example) |
| `placeTemplateInterior` | Sets the interior control points by smoothing the control net: a power of a Laplacian with mean-value weights, the exterior fixed |
| `fitTemplateInteriorToGuide` | Moves the interior control points so that the patch approximates a guide surface given at the vertices of the domain mesh |
| `elevateTemplateControlPoints` | Sets all control points of a Bézier-type template by the progressive depth elevation of the 2024 paper (Section 6.1): the degree elevation rule of Bézier surfaces applied per side from depth to depth, starting from the ribbons |
| `evaluateTemplatePatch` | Evaluates the template patch at the vertices of the domain mesh |

```cpp
auto layers = libcdgbs::templateLayers(*tpl, domain, &error);
libcdgbs::TemplateBlendOptions blend_options;       // Bezier or BSpline
auto blends = libcdgbs::templateBlendFunctions(*tpl, *layers, domain, blend_options, &error);
libcdgbs::TemplateControlPoints cps;
libcdgbs::fitTemplateExterior(*layers, *blends, surf.template_boundary(), cps, nullptr, &error);
libcdgbs::placeTemplateInterior(*tpl, *layers, *blends, domain, {}, cps, &error);
Geometry::PointVector points = libcdgbs::evaluateTemplatePatch(*layers, *blends, cps);
```

## The Hybrid GBS patch

The template patch only approximates the ribbons. The Hybrid GBS patch
(Section 7.1 of the 2025 paper) interpolates them: it keeps the exterior of
the GBS patch (the input ribbons with their blends, at a cross-degree equal
to the depth of the template) and uses the template's interior functions
and control points in place of the normalization.

```cpp
params.cross_degree = depth;                 // before load_ribbons / read*
// ... domain, parameters, compute_blend_functions(), template, blends, cps ...
libcdgbs::TemplateExteriorPart exterior;
surf.gbs_exterior_part(exterior);
Geometry::PointVector points = libcdgbs::evaluateHybridPatch(*blends, cps.interior, exterior);
```

`fitHybridInteriorToGuide` is the fit to a guide surface for it.

The ribbons should be loaded with the base-refined weights
(`base_refined_mu`, the default) or with `displacement`. The blend sum of
the exterior is then that of the template's exterior functions, as the
paper assumes. With the corner weights (`--cornermu`) it exceeds 1 on sides
with several spans, where the interior control points would enter with a
negative weight.

## Subdivision

The `Subdivision` kind produces the Catmull-Clark subdivision of the
template's control net, for depth 5 or more. The control net has one point
per template vertex. In the interior the standard Catmull-Clark rules
apply. Every side is the uniform cubic B-spline of its boundary row, fitted
to the boundary curve: between corners with the corners interpolated and
natural ends, closed around a periodic hole. The second row is placed along
the cross-derivative of the ribbon, so the surface approximates the ribbons
in position and tangent plane. `fitSubdivisionNet` and
`subdivideTemplateNet` (`src/TemplateSubdivision.cpp`) are the two steps.

## In the driver

`--template <depth>` (4 to 10) builds the template patch in addition to the
GBS patch and writes `<name>_template.obj` (the template drawn on the
patch), `<name>_template_net.obj` (its control net) and
`<name>_template_surf.obj` (the patch). With `--subdivision` the last is
the refined control net, and the template is drawn on the template patch of
the same net, which only approximates the subdivision surface. The template
options have no effect without `--template`; of `--hybrid`, `--nohybrid`
and `--subdivision` the last one given counts.

| Option | Meaning |
|---|---|
| `--hybrid` \| `--nohybrid` | The Hybrid GBS patch instead of the template patch. The ribbons are loaded with the depth as cross-degree (overriding `--cross-degree`, also for the GBS patch in `<name>_surf.obj`). The weights stay base-refined unless `--cornermu` is given |
| `--subdivision` | The Catmull-Clark subdivision instead (depth 5 or more) |
| `--template-type auto` \| `bezier` \| `bspline` | The type of the template |
| `--template-interior smooth` \| `elevate` \| `gbs` \| `biharmonic` | How the interior control points are set (`elevate`: Bézier type only; not used with `--subdivision`) |
| `--basemu` \| `--cornermu` | Select the weights of the template's blending functions as well |
| `--interior-mu` \| `--no-interior-mu` | Whether the interior rows carry the weights |

```sh
./libcdgbs_test ../examples/VShape_hole.mgbs --template 4                       # template patch
./libcdgbs_test ../examples/VShape_hole.mgbs --template 5 --hybrid              # Hybrid GBS
./libcdgbs_test ../examples/Palack_V3.mgbs --template 4 --hybrid --template-interior gbs
./libcdgbs_test ../examples/VShape_hole.mgbs --template 6 --subdivision
```

## Independence from SurfGBS

The template code reads only a `TemplateDomain`: points, triangles,
boundary polylines, the per-side `s` and `h` at the vertices, the table
of loops, and the 3D point of each vertex (used to lift the template). It can therefore be used without `SurfGBS`.

## Limitations

- With the `Lattice` refinement, the Coons patch of the quad at a reflex
  corner of the domain folds. From about depth 5 the points next to the
  corner can leave the domain, and `buildMedialTemplate` refuses the result
  once an edge is clearly outside. `DualOnLattice` then keeps the positions
  of the dual refinement, except on a domain with holes, where it fails.
- A hole with corners gives templates of different structure when its sides
  are given clockwise and when they are given counter-clockwise. One check
  of `tests/medial_template_test.cpp` fails for this reason.

## Tests

`tests/medial_template_test.cpp`.
