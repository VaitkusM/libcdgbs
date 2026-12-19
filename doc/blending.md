# Blending and evaluation

`SurfGBS::compute_blend_functions` computes the blend functions of the
control points from the local parameters, and `SurfGBS::evaluate_mesh`
evaluates a surface at the vertices of the domain mesh. Fields named here
belong to `SurfGBS::InputParams`; options are those of `libcdgbs_test`.

## The GBS patch

`evaluate_mesh(mesh, reset, SurfGBS::GBS)` (the default type) evaluates the
GBS patch. A point of the patch is the sum of the ribbons' control points
weighted by their blend functions, divided by the sum of the blend
functions.

The blend function of a control point of a side is the product of

- the B-spline basis function of its column, in the side parameter `s`;
- the Bernstein polynomial of its layer, of the cross-degree of the side,
  in the distance parameter `h`;
- a weight `mu` of its column, which keeps the ribbon from contributing on
  the two neighbouring sides (see [Weights](#weights)).

With `reset` set, `mesh` is first replaced by a copy of the domain mesh;
the result has the connectivity of the domain mesh and one point per
vertex.

## Cross-degree

`cross_degree` (`--cross-degree <n>`) sets the Bézier degree of the blend
functions in the cross (`h`) direction for all sides. The default 0 uses
the cross-degree of the input:

| Input | Cross-degree |
|---|---|
| `.mgbs`, `.gbs`, `.ngbs` | The h-degree stored for each side |
| `.cgb`, `.gbp` | The degree of the ribbon |
| `.mlp`; ribbons passed to `load_ribbons` without degrees | `2 * layers - 1` |

`load_ribbons` takes the cross-degrees of the sides as an optional
argument. A side with `l` layers (two or more) needs a cross-degree of
at least `l + 1` to keep tangent-plane continuity on the other sides. With
cross-degree `l` only positional continuity is left there; below `l`, the
layer of index equal to the cross-degree does not vanish on the other sides
and the layers above it are ignored. Such values are used, with a warning.

**Rescaling.** If the cross-degree in use differs from that of the input,
the ribbons are rescaled so that the cross-derivatives they define on the
boundary stay the same. With two layers the inner row moves to
`P0 + (d_input / d) * (P1 - P0)`; deeper layers follow the same rule for
the higher derivatives (Bézier degree elevation or its inverse, restricted
to the given rows). The same is done for a ribbon merged into a side of
another cross-degree. `SurfGBS::rescale_ribbon` is the function;
`writeMGBS` writes the rescaled ribbons with the cross-degree in use.

`SurfGBS::deg_h[loop][side]` is the cross-degree in use and
`input_cross_degree(loop, side)` that of the input.

## Drawback

The drawback of a side limits the extent of its blend functions in the
cross direction: they are evaluated at `h / x`, so they reach zero at
`h = x`. Valid values are in (0, 1]; 0 means no drawback.

- `drawback` is a `[loop][side]` list over the sides after merging. An
  empty list means no drawback; a list of another shape is ignored with a
  warning.
- `SurfGBS::set_drawback` and `set_uniform_drawback` set the drawbacks after
  `load_ribbons`, when the sides are known, and before
  `compute_blend_functions`.
- In the driver, `--drawback <x>` applies one value to every side, and
  `--drawback <list>` gives one value per side: commas between the sides,
  `/` or `;` between the loops (quote the latter in a shell), for example
  `--drawback 0.5,0,0.3,0/0.2,0.2`. A list that does not match the sides is
  an error there.

The patch is the blend-normalized sum, so the blends must still cover the
domain. This is the case if at least one side has no drawback (the blend sum
can still become very small in places). Where every
blend is zero the patch is undefined: `evaluate_mesh` reports an error,
leaves those vertices unevaluated and returns `false`.

## Weights

The blend of a control column carries a weight so that a ribbon does not
contribute on its two neighbouring sides. With `h` the distance parameter
of the side, `h_prev` and `h_next` those of its two neighbours, and `p` the
number of layers of the side:

    alpha = h_prev^p / (h_prev^p + h^p)     (0 on the previous side)
    beta  = h_next^p / (h_next^p + h^p)     (0 on the next side)

**Corner weights** (`base_refined_mu = false`, `--cornermu`). The weights
go to the ribbon's own columns: the first columns (as many as the previous
side has layers) get `alpha`, the last ones `beta`, the others 1. On a side
with several spans the middle columns then carry the full weight, and the
blend sum of the patch rises well above 1.

**Base-refined weights** (`base_refined_mu = true`, `--basemu`, the
default). The weights are taken from the *base patch*. The base of a side
with `L` layers has `2L` control columns:

- one Bézier span of degree `2L − 1` (cubic for two layers) with the
  ribbon's end points and end derivatives, or, with `base_least_squares`
  (`--lsqbase`), fitted to the ribbon by least squares with the end points
  kept;
- for a ribbon of lower degree, a spline of the ribbon's degree on a subset
  of its knots: interior knots are removed one at a time, each time the one
  whose removal changes the ribbon least, until `2L` columns are left. Its
  control points are fitted to the ribbon by least squares with the end
  points kept.

The corner weights are given to the columns of the base and refined to the
ribbon's columns by the matrix of degree elevation and knot insertion.
Every layer of a side then contributes what its base would, so for ribbons
of degree at least `2L − 1` the blend sum does not depend on their knots (a
ribbon of lower degree keeps some of its knots in its base). A ribbon with
fewer than `2L` columns keeps the corner weights, as does a side whose base
cannot be built (a ribbon that is not parametrized over [0, 1], or a base
that does not refine to its ribbon, which gives a warning).

The two rules give the same patch for Bézier ribbons of degree `2L − 1`.

A closed side (a hole that is one closed ribbon, as given or after merging)
has no neighbours: the weight of its columns is 1, it has no base, and
`displacement` leaves it as it is. The hole loops of `merge_inner_c1` have
no weights either; they are blended with a periodic C1 cubic basis on the
two inner columns of each ribbon.

Both weights use `h` without the drawback. At a corner, where `h` and the
`h` of a neighbour are both zero, the formulas are undefined and the weight
is 1/2.

## Displacement GBS

`displacement` (`--displacement`, off by default) evaluates the
Displacement GBS patch: the base patch, whose weighted control points are
refined (which leaves it unchanged), plus the displacements of the ribbons'
control points from their refined bases, with the refined weights. It
interpolates the ribbons as the GBS patch does and uses the base-refined
weights. Ribbons with fewer than `2L` columns are degree-elevated when they
are loaded.

For Bézier ribbons of degree `2L − 1` it is the GBS patch.

The bases and the refinement are in `src/BaseRefinement.cpp`, the
evaluation in `compute_blend_functions`;
`SurfGBS::side_base[loop][side]` holds the base of each side.

## The biharmonic surface

`evaluate_mesh(mesh, reset, SurfGBS::BIHARMONIC)` (or
`evaluate_mesh_biharmonic`) computes a discrete biharmonic surface on the
domain mesh instead of the GBS patch. It takes the positions of the
boundary samples and, along the boundary, the cross-derivatives of the
ribbons, which follow the cross-degree and the drawback in use. It needs the local
parameters (`compute_local_parameters`) but not the blend functions. If its
linear system cannot be solved it prints an error and returns `false`; the
mesh then holds no surface (with `reset`, the copy of the domain mesh). The
test driver has no option for it.

## Tests

`tests/blend_params_test.cpp` (cross-degree, drawback, rescaling) and
`tests/base_refinement_test.cpp` (base-refined weights, Displacement GBS).
