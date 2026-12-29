# Local parameters

Every side of a patch has two local parameters on the domain: the side
parameter `s`, which runs along the side, and the distance parameter `h`,
which is 0 on the side and grows into the domain. The blend functions of
the side are functions of `(s, h)`. `SurfGBS::compute_local_parameters`
computes them at every vertex of the domain mesh:

- `s_coords[vertex][loop][side]`, `h_coords[vertex][loop][side]`: the
  parameters as computed;
- `s_coords_deformed`, `h_coords_deformed`: after the
  [deformation](#deformation), which is what the blends use.

Two kinds of parameters are available: [harmonic](#harmonic-parameters)
(the default) and [implicit](#implicit-parameters). Fields named here belong
to `SurfGBS::InputParams`; options are those of `libcdgbs_test`.

## Harmonic parameters

Both parameters of a side are harmonic functions on the domain mesh, fixed
by their values on the boundary:

- `h` is 0 on the side. Along each of its two neighbours it rises linearly
  in the neighbour's curve parameter, from 0 at the shared corner to 1 at
  the end of a *window*; it is 1 on the rest of the boundary.
- `s` is the curve parameter of the boundary samples on the side, 0 on the
  window of the previous side and 1 on the window of the next side. It is
  left free on the rest of the boundary.

The sides of a loop without corners (see
[loops-and-merging.md](loops-and-merging.md#hole-loops)) share one pair:
`h` is 0 on the loop and 1 on the rest of the boundary, and `s` is the
periodic parameter of the loop.

### h-widths

The window on a neighbour is given by the *h-width* of the side towards
that neighbour: the fraction of the neighbour's curve parameter range that
the window covers, counted from the shared corner. With the width `w` the
window is `t` in `[1 - w, 1]` on the previous side and `t` in `[0, w]` on
the next side. A boundary sample at the edge of a window belongs to it
(within 1e-9 in `t`); windows end at samples, the automatic ones by
construction and those from the knots at the joints of merged ribbons. A
width of 1 is therefore the whole neighbour, far corner included, and gives
the same parameters as no widths at all. `SurfGBS::h_widths[loop][side]`
holds the widths towards the previous and the next side. They are set in
one of three ways:

| Setting | Widths |
|---|---|
| `use_h_widths` on (`--usehwidths`, the default) | Automatic, see below |
| `use_h_widths` off (`--nohwidths`) | The whole of both neighbours |
| `restrict_params` on (`--restrict`; default off) | From the knots of the neighbours, see below; replaces either of the above |

`h_widths` can also be set directly after `compute_domain_boundary` and
before `compute_local_parameters`; such values are used if
`use_h_widths` is on and `restrict_params` is off. (With `restrict_params`
they are overwritten by the widths from the knots; with both off every
width counts as 1.) `SurfGBS::h_widths_in_effect` tells whether the
widths are used at all.

**Automatic widths.** Long or strongly curved neighbours get narrower
windows. The window of a side on a neighbour ends at the first sample of
the neighbour, counted from the shared corner,

- that is seen from the corner at 30 degrees or more off the direction in
  which the neighbour leaves the corner, or
- up to which the neighbour is twice as long as the side itself, or longer,

whichever comes first. A neighbour that reaches neither keeps the width 1.
Only the sides of the perimeter get automatic widths; those of holes have
width 1. `compute_domain_boundary` computes them with these two thresholds;
`SurfGBS::compute_auto_h_widths(turning_angle, length_ratio)` computes them
again with other values.

**Widths from the knots** (`restrict_params`). The width of a side towards
a neighbour is the neighbour's knot span at the shared corner: its first
knot span of non-zero length from there, as a fraction of its parameter
range. This is

- the ribbon at the corner, for a side merged from several ribbons;
- the first or last knot span, for any other B-spline side;
- the whole side (width 1), for a Bézier side.

These widths apply on the perimeter and on holes with corners, for the
harmonic and the implicit parameters alike. `SurfGBS::end_knot_spans` gives
the two spans of a ribbon, and `set_knot_span_h_widths` sets the widths;
`compute_local_parameters` calls it when `restrict_params` is on.

## Deformation

After the parameters `(s, h)` of a side are computed, they can be deformed
by a bi-quadratic map of the unit square whose control points are those of
the identity except the centre `(x, y)`:

    s -> s + 4 (x - 1/2) s (1 - s) h (1 - h)
    h -> h + 4 (y - 1/2) s (1 - s) h (1 - h)

The map keeps the four edges of the square, so the patch keeps its boundary
curves and the tangent planes along them. `y` changes how fast `h` leaves
the boundary in the middle of the side; `x` slides the parameter lines
along the side, which gives the cross-derivative of the ribbon a component
along the boundary. `(1/2, 1/2)` is the identity. `x` is in [0, 1] and `y`
in [−1/4, 1]. A centre given in `deform_centers` is clamped to these
ranges; `deform_value` is used as given and should be kept within the
range of `y` (below −1/2 the map folds). At `y = 0`, `h` leaves the middle
of the side at half its speed; at `y = −1/4`, at a quarter.

Which sides are deformed:

- **By default**, a side whose ribbon has more control columns than its
  degree plus one has the centre `(1/2, deform_value)`; the other sides are
  not deformed. `deform_value` (`--deform <x>`) is 0 by default, so such
  sides *are* deformed by default; 0.5 switches the deformation off.
- **`deform_centers`** gives a centre per side, `[loop][side]`, in place of
  that rule. Centres that do not match the sides after merging are ignored
  with a warning.

A side of a loop without corners is deformed in `h` alone, the same for
every `s`:

    h -> h + (y - 1/2) h (1 - h)

This is the map above as it is in the middle of a side; the factor
`s (1 - s)` would vanish at the seam of the periodic `s`, whose position is
arbitrary. The `x` of such a centre is not used. The default rule is the
same: a closed ribbon with more control columns than its degree plus one is
deformed with `deform_value`.

The blend functions, the biharmonic surface and the templates all use the
deformed parameters. `SurfGBS::deform_parameters` and `deform_periodic`
evaluate the two maps.

## Implicit parameters

On the [simplified domain](domain.md#the-simplified-domain), the parameters
can be computed in closed form, point by point, from the distances of the
point to the sides, without a mesh and without solving a linear system.
`implicit_parameters` (`--implicit <d>`) selects them; it implies the
simplified domain.

Let `d[j]` be the distance of the point from side `j` of the perimeter and
`d[k]` its distance from hole `k`. With the weights
`w[j] = 1 / (d[j-1] d[j])` for a side of the perimeter -- the weight of the
corner where side `j` begins -- and `w[k] = 1 / (d[k] (d[k] + r[k]))` for a
hole (or `1 / d[k]^2`: see [Holes](#holes)):

- Side `i` of the perimeter:
  `h = 1 - (w[i] + w[i+1]) / sum(w)` and, by default,
  `s = d[i-1] / (d[i-1] + d[i+1])` (the *blended* `s`). In the sum, the
  corners of the sides far from side `i` can count for more: see
  [Far sides](#far-sides).
- A hole: `h = 1 - w[k] / sum(w)` (with the weight `1 / d[k]^2`: the square
  root of that), and `s` is the parameter around the hole from the start of
  the loop, in turns, in the direction in which the loop runs: the angle
  around a circle; around an ellipse the eccentric anomaly of the point
  where the hyperbola through the point that has the foci of the ellipse
  meets it ([domain.md](domain.md#elliptic-holes)).

### Distances

The distance from a hole is described under [Holes](#holes).

**Straight sides.** `implicit_line_distance` selects one of two
(`SimpleDomain::LineDistance`):

| Value | Option | Distance |
|---|---|---|
| `Smooth` (default) | `--line-distance smooth` | Beside the side (between the perpendiculars through its ends): the distance from its line. Beyond an end: that distance blended into the distance from the end, see below |
| `Segment` | `--line-distance segment` | The Euclidean distance from the segment: from the line beside the side, from the nearer end beyond it |

Beyond an end `v` of the side, let `r` be the distance of the point from
`v` and `phi` the angle of the point, seen from `v`, from the perpendicular
to the side (0 on the perpendicular, a quarter turn on the line of the
side beyond the end). The smooth distance is

    d = r (cos(phi) (1 - w) + w),    w = W(phi / (pi / 2)),
    W(t) = 6 t^5 - 15 t^4 + 10 t^3    (by default: see "Smoothness orders")

that is, the distance from the line, `r cos(phi)`, at the perpendicular,
going over into the distance from the end, `r`, on the line beyond the end.
It is the end of a parabola of the algebraic and radial distances below,
written for a line. Properties:

- It is twice continuously differentiable everywhere off the side. At the
  perpendicular it agrees with the distance from the line to the fourth
  order; across the line beyond the end its third derivative jumps (by
  `120 (2 / pi)^3 / r^2`). With a step of order `k` in place of this one,
  of order 2: it agrees with the distance from the line to the order
  `k + 2` at the perpendicular, and beyond the end it is `r` minus terms in
  the powers `k + 1`, `k + 2`, ... of the distance from the line of the
  side, taken on both sides of that line. An even power is smooth there
  and an odd one is not, so the first derivative to jump across the line
  beyond the end is the one of order `k + 1` for an even `k` and `k + 2`
  for an odd `k`: the distance is at least `k` times continuously
  differentiable, and once more for an odd `k`.
- It lies between the distance from the line and the distance from the
  segment, and is 0 only on the side.
- Along a ray from the end it is proportional to `r`, as the distance from
  the segment is; so the behaviour of `s` and `h` towards a corner is of the
  same kind.

The distance from the segment has only one continuous derivative: beyond
the perpendicular it is `r`, whose second derivative across the
perpendicular is `1 / r`, against 0 beside the side. With it, a patch has
a jump of curvature along the perpendiculars through the two ends of every
straight side, wherever the domain reaches beyond them, which it does at
every corner of more than a quarter turn. The same holds at the ends of
the piece of a side cut off at an h-width, which is a straight side of its
own. In the examples these jumps are of the order of the curvature itself
(measured on a patch scaled to unit size: typically 1 to 3, at most about
70); with the smooth distance none is found.

**Parabolic sides.** `implicit_distance` selects one of three
(`SimpleDomain::Distance`):

| Value | Option | Distance |
|---|---|---|
| `Euclidean` | `--implicit euc` | From the nearest point of the arc. (Exception: deep in the hollow of a parabola, where three normals of the parabola pass through the point, the one with the parameter of smallest absolute value is taken, which need not be the nearest) |
| `Algebraic` | `--implicit alg` | The implicit equation of the parabola, scaled to about 1 at unit distance from the arc, beside the arc. Beyond an end of the arc it is blended into the distance from the end point; behind the arc a distance from the chord is used |
| `Radial` (default) | `--implicit rad` | As algebraic, with the implicit equation replaced by a distance measured along a line towards the centre of the arc's osculating circle. It is not defined everywhere |

#### Reversed parabolas

A parabola that bulges out of the domain
([reversed](domain.md#reversed-parabolas)) has the domain in its hollow.
There the Euclidean distance has a ridge along the axis of the parabola
beyond the centre of curvature of its apex, the pole of the radial distance
(the focus) lies in the domain, and the continuation of the parabola beyond
its ends, where the implicit equation vanishes too, curves into the domain.
With `Algebraic` and with `Radial` alike, such a side therefore has a
distance of its own (`Euclidean` stays the Euclidean distance).
`implicit_reversed_distance` (`--reversed-distance capped|straightened`,
`SimpleDomain::ReversedDistance`) selects one of two:

| Value | The distance |
|---|---|
| `Capped` (default) | After the note *Fordított parabola élek* (v1.3, 2026) and the program it describes: the implicit equation of the arc over its gradient between the normals at the ends, and caps beyond them. Described first, below |
| `Straightened` | The distance from a straight side in a picture in which the arc is straight; from a chosen distance on, the distance from the chord. See [The straightened distance](#the-straightened-distance) |

With `Capped`:

- **Between the normals at its two ends** it is made of two things:

      q = f / |grad f|    and    delta

  `f(X) = (a_perp . e)^2 + D (b_perp . e)` with `e = X - v0`,
  `D = a_perp . b` is the implicit equation of the arc `v0 + b t + a t^2`.
  `q` is the distance to the first order next to the arc, so no scale is
  fitted, and the gradient vanishes nowhere. `delta` is how far the point
  is, across the axis of the parabola, beyond the strip between the two
  ends of the arc (0 between the normals, on the side of the domain). In
  the strip the distance is `q`; on the parabola continued, where `q` is 0,
  it is `delta`, which is what `delta` is for. The note has
  `rho = sqrt(q^2 + delta^2)`. Its second derivative jumps across the two
  lines along the axis through the ends of the arc, where `delta` sets in,
  and these lines run through the caps below, so through the domain.
  `implicit_reversed_seam` (`--reversed-seam band|power`,
  `SimpleDomain::ReversedSeam`) selects one of two:

  | Value | Distance off the strip |
  |---|---|
  | `Band` (default) | `rho`, but next to the two lines `q + (rho - q) S(theta / band)` for `theta = atan2(delta, q)` below `band` = `implicit_reversed_band` (`--seam-band`, 6 degrees; 1 to 90). Flat where `delta` sets in (the order of `S` plus two times continuously differentiable), as smooth as the order of `S` where the band ends, the note's `rho` beyond |
  | `Power` | `(q^p + delta^p)^(1/p)` with `p` = `implicit_reversed_delta_power` (`--delta-power`: 2, 4, 6 or 8; 4 by default; other values count as the nearest of these, an odd one as the even one above). 2 is `rho`. An even `p` above it is `p - 1` times continuously differentiable where `delta` sets in, and smooth through the parabola continued |

  Both remove the jump; they differ in how far from the lines they change
  the note's distance. With a power above 2 the distance hardly depends on
  the smaller of `q` and `delta` *anywhere* (its level lines are squarer
  all over), so a side seen from beyond its end counts nearly the same
  along a whole stretch, and the blended `s` of its neighbours can stall.
  The band confines the change to a wedge next to the lines, and must be
  narrow for the same reason. On `DoubleVB.gbs`, whose U-shaped side
  between two reversed parabolas has a weak spot where its `s` nearly
  stalls:

  | Distance off the strip | Area element `\|du x dv\|` of the patch at the weak spot |
  |---|---|
  | The note's (`Power`, 2) | 0.089 |
  | `Band`, 6 degrees | 0.089 |
  | `Band`, 15 degrees | 0.098 |
  | `Band`, 30 degrees | 0.030 |
  | `Power`, 4 | 0.0007 |

  With the power 4 the patch all but folds there, and a wide band is on the
  way to it. (Within the band the second derivative makes up for the jump
  it no longer has by a bump: the narrower the band, the nearer the note's
  distance and the steeper the bump.)
- **Beyond an end `v`** (past the normal there: the *cap* of `v`), with `r`
  the distance from `v` and `alpha` the angle from the normal into the
  domain towards the tangent that leaves the arc. `implicit_reversed_cap`
  (`--reversed-cap blend|sinus`, `SimpleDomain::ReversedCap`) selects one of
  two:

  | Value | `alpha` up to a quarter turn | On the tangent beyond the end |
  |---|---|---|
  | `Blend` (default) | `d (1 - w) + d_R w (1 - w) + r w^2`, `w = S(alpha / (pi / 2))`: `d` at the point blended into the distance from the end, with `d_R` the value of `d` at the point of the same circle on the normal. The cap of the other parabolas, with `d` in place of their distance | `r` |
  | `Sinus` | The value of `d` at the point of the same circle about `v` at the angle `sin(alpha)` in place of `alpha` (the note's cap) | `d` at one radian from the normal: about `0.54 r` for a flat arc |

  At the normal both are `d` itself to the second order. For `alpha` from a
  quarter to a half turn -- behind the tangent, which is in the domain as
  well where the corner at `v` is reflex -- both are the quintic Hermite
  interpolant, in `alpha`, between the value, slope (0) and second
  derivative of the first quarter at a quarter turn and those of `d` itself
  at a half turn, which is what lies beyond. (The derivatives along the
  circle are exact; the program of the note takes central differences.)

  The two differ in what they do to the *other* sides. Every other distance
  of the library -- from a line, from a parabola that bulges in -- is the
  distance from the end on the tangent beyond it, and `Blend` is too. With
  `Sinus` a reversed side counts as nearer there than its neighbours do,
  and the blended `s` of the sides next to it stalls more: on
  `DoubleVB.gbs`, whose two nearly straight sides that curve out are
  reversed parabolas, the deviation of the U-shaped side between them
  ([delta](#the-side-parameter)) is 0.142 with `Blend` and 0.232 with
  `Sinus` (0.168 with the two as straight lines).
- **Beyond both ends.** The caps overlap beyond the point where the two
  normals meet, and there the distance is `(1 - w) e0 + w e1` of the two
  cap values. `implicit_reversed_overlap` (`--reversed-overlap
  normals|quarters`, `SimpleDomain::ReversedOverlap`) selects how:

  | Value | The weight |
  |---|---|
  | `Normals` (default) | `w = S(a1 / (a0 + a1))` all over the overlap, with `a_k` the distance past the normal line of `v_k` |
  | `Quarters` (the note's) | Within a quarter turn of both normals: `w = S(A1 / (A0 + A1))`, `A_k = s_k u_k`, with `s_k = |(X - v_k) . T_k|` from the normal of `v_k` (`T_k` the tangent as it is, not of unit length) and `u_k` the distance from its tangent. Within a quarter turn of one normal only: the value of that cap alone. Beyond a quarter turn of both: the blend with `A0 = s0 u1`, `A1 = s1 u0` |

  On the normal of one end, what is beside the overlap is the cap of the
  *other* end, so that is what the overlap must have there. `Normals` has it
  all along both normals. `Quarters` has it only up to where the normal
  crosses the tangent of the other end; beyond that crossing it has the
  cap's own value, and the distance jumps across the rest of the normal.
  These crossings are the *zone nodes* of the note, and with `Quarters` they
  must not be in the domain: `simplifyDomain` then
  [repairs](domain.md#reversed-parabolas) the sides that have one there
  (`SurfGBS` asks for it with this choice), which leaves the node on the
  boundary of the domain, with a steep distance next to it. `Normals` needs
  neither. (The tangents were in the rule from when the outer quarter of a
  cap did not join the inner one smoothly. With the Hermite interpolant each
  cap is one twice differentiable function over its half plane, and a blend
  of two of them by the normals alone is another. Where the two normals meet
  the weight has no limit, but both caps are `d` there to the second order.)

`S`, here and in the `Blend` cap, is the step of
`implicit_parabola_blend_order` (2, the quintic, is the note's).

With the defaults the distance is twice continuously differentiable off the
arc. The note's own distance is `Sinus`, `Quarters` and `Power` with 2.

**Arcs that pass behind their own normals.** All of this takes what is past
the normal line of an end as beyond that end of the arc. An arc that turns by
more than a quarter turn between an end and its chord (`T_k . h < 0` with `h`
the chord; `SimpleDomain::behindNormal`) has part of itself past the normal
line at that end, where a cap does not vanish: with caps, the distance would
not be 0 on that part of the arc. `simplifyDomain` therefore pulls such a
side towards its chord until it no longer does, as for a zone node. A piece
that an h-width cuts off a deep arc can pass behind its own normal although
the arc does not; such a piece has the distance `d` above everywhere, without
caps, which is 0 on the piece and nowhere else.

##### The straightened distance

The capped distance follows the Euclidean distance from the arc, and with it
has that distance's ridge. The normals of an arc that the domain is in the
hollow of meet in the domain; beyond where they meet (the centres of
curvature) the nearest point of the arc jumps from one part of it to another,
and the distance hardly grows any more with the way from the side. The
blended `s` of the two neighbours is a quotient of such distances: where one
of them stalls, so does `s`, and it can turn back, which shows as a crease in
the patch. A straight side has no such place, and far from the arc it makes
no difference to the patch whether the side was an arc or its chord. So
`Straightened` lets the arc matter next to itself only:

- **The picture.** With `P0, P1, P2` the control points, `c = P2 - P0` the
  chord, `a = P0 - 2 P1 + P2`, and `n` the mean of the two unit end tangents
  (made a unit vector), `sigma(X) = n . (X - P0) / (n . c)` is 0 at the
  start, 1 at the end and constant on the lines across `n`, the *fibres*.
  On the arc `sigma = (1 - gamma) t + gamma t^2` with
  `gamma = (l1 - l0) / (l1 + l0)`, `l0` and `l1` the lengths of the two legs
  of the control polygon: `gamma` is below 1 in size, so every arc is a
  graph over its fibres, with
  `t = 2 sigma / ((1 - gamma) + sqrt((1 - gamma)^2 + 4 gamma sigma))`. The
  map

      Psi(X) = X + lambda B(sigma(X)) a_f,   B = t (1 - t),   a_f = a - gamma c

  shifts every fibre along itself, and with `lambda = 1` takes the arc to its
  chord. (For an arc with legs of one length the fibres run along the axis
  and `B = sigma (1 - sigma)`. The lines along the axis are always fibres an
  arc is a graph over, but an arc that is nearly straight and skew has its
  axis nearly along itself.) Beyond the ends the arc is not continued by
  the parabola, which would curve back into the domain, but made straight,
  in one of two ways (`implicit_reversed_continuation`,
  `--reversed-continuation tangent|faded`, `SimpleDomain::ReversedContinuation`):
  - `Tangent` (the default): `B` goes over into the straight line with the
    slope it has at the end, within 0.5 of `sigma`, so that the arc goes on
    along its tangent at the end. It leaves the end with the curvature of the
    arc and has to come back to that tangent, so in between it bends the
    other way, and more sharply than the arc is curved there (1.4 times for
    an arc with legs of one length, over twice at the end of the shorter leg
    of a skew one). The iso-lines of the distance beside it, on the outer
    side of the arc, repeat that as ripples.
  - `Faded`: the second derivative of `B` (which is `-2 / R^3`,
    `R^2 = (1 - gamma)^2 + 4 gamma sigma`) goes to 0 without changing its
    sign, as its Taylor polynomial of degree `order - 1` at the end times
    `1 - S(e / 0.25)`, `e` being how far `sigma` is beyond the end (the width
    is less at the end of the shorter leg of a skew arc: a quarter of the way
    to where the parabola stops being a graph). The arc goes on bending the
    way it does, never more than at its end, and then straight in the
    direction it has got to: a few degrees off the tangent (about 6 for an
    arc with legs of one length and ends at 30 degrees). No ripples, and
    the second derivatives of the distance around a deep or skew arc are
    smaller (in the root mean square: by a sixth for ends at 45 degrees, by
    a third at 60, by two thirds for a very skew arc).
- **The distance.** With `e1` along the chord and `e2` across it,
  `f = e2 . (Psi(X) - P0)` and `q = f / |grad f|` (with `lambda` held
  fixed). Beside the chord in the picture the distance is `|q|`: on the arc
  `f` is an implicit equation of it, so this is the distance to the first
  order, as `q` of the capped distance is. Beyond an end `v` it is, as for a
  [straight side](#distances),

      |q| (1 - w) + r w,    w = S(atan2(past, |q|) / (pi / 2)),

  with `r` the distance from `v` as it is in the plane. `past` is how far
  the point is beyond the border of that end, which leaves the end along the
  normal of the arc there and then bends over to the fibre, staying within
  half the chord of it: the borders of the two ends cannot meet, so there is
  no overlap of caps to settle and no zone node.
- **The fade.** `lambda = 1 - S(d1 / H)`, with `d1` the distance above with
  `lambda = 1`. Beyond the *reach* `H` the value is the smooth distance from
  the chord and nothing else. `H` is `implicit_reversed_reach`
  (`--reversed-reach`, 0.75 by default, from 0.05 to 10) times the length
  `l0 + l1` of the control polygon, and never less than `1.25 S'max |a_f| / 4`
  (`S'max` the largest slope of the step, 1.875 for order 2; `|a_f| / 4` the
  largest shift, about the height of the arc over its chord): with a smaller
  reach the picture would fold over itself.

`S` is the step of `implicit_line_blend_order`, and the distance is the
smooth one whatever `implicit_line_distance` says. None of the options of
the capped distance is read, and the domain is not repaired for zone nodes.

What holds: the distance is 0 on the arc and nowhere else, with a gradient
of length 1 on the arc; it is as many times continuously differentiable off
the arc as the order of `S` says (twice by default); beyond the reach it is
the distance from the chord exactly; and it is the same for the arc run the
other way.

What does not: the reach must be above the height of the arc (or the picture
folds) and below about twice the distance at which the normals of the two
ends meet (or the ridge is back), and for an arc whose ends make more than
about 50 degrees with its chord there is no such reach. With the defaults,
up to 30 degrees the distance is between 0.80 and 1.2 of the Euclidean
distance from the arc everywhere; at 45 degrees between 0.75 and 1.28, and it
no longer grows along every ray from an end; beyond that it stays a valid distance (between 0.3 and
2.2 of the Euclidean one for the arcs tried, up to 75 degrees) but is not an
even one. Such a side is better fitted flatter, or kept `Capped`. An arc that
passes behind its own normals is repaired by `simplifyDomain` with either
choice.

The pieces that an [h-width](#h-widths-in-the-implicit-parameters) cuts off a reversed
side are skew arcs of the same kind, and get the same distance.

The `s` of a reversed side is always the blended `s`, whichever side
parameter is chosen: the parameters along such a side (foot point,
confocal) jump on the axis of the parabola, which runs through the domain.
The [re-parameterization](#re-parameterizing-s) applies to it as to any
side.

### Smoothness orders

Three of the formulas go over from one expression into another with a step
function `S(t)`, 0 at `t = 0` and 1 at `t = 1`. The order `k` of a step is
the number of its derivatives that vanish at both ends; the step of order
`k` is the polynomial of degree `2k + 1`

    S_k(t) = t^(k+1) * sum over j = 0..k of (-1)^j C(k+j, j) C(2k+1, k-j) t^j

    S_1 = 3 t^2 - 2 t^3
    S_2 = 10 t^3 - 15 t^4 + 6 t^5
    S_3 = 35 t^4 - 84 t^5 + 70 t^6 - 20 t^7

What is blended with `S_k` is `k` times continuously differentiable where
the blend starts and ends (and as smooth as its two parts in between). A
higher order is smoother at the ends and steeper in the middle: the largest
slope of `S_k` is 1.5, 1.875, 2.19, 2.46, 2.71 and 2.93 for `k` = 1 to 6.
Each blend has its own order, from 1 to 6 (a value outside counts as the
nearer of the two; a [reversed parabola](#reversed-parabolas) has the
second of them in its `Blend` cap and where its two caps overlap):

| Field | Option | Default | The blend |
|---|---|---|---|
| `implicit_line_blend_order` | `--line-order <k>` | 2 | The end of a straight side with the smooth distance: from the distance from the line to the distance from the end, over the quarter turn from the perpendicular |
| `implicit_parabola_blend_order` | `--parabola-order <k>` | 2 | The end of a parabola with the algebraic or the radial distance: from the distance of the parabola to the distance from its end, over the quarter turn from the end normal |
| `implicit_cut_fade_order` | `--cut-fade-order <k>` | 1 | The gradual take-up of the h-widths (`implicit_cut_fade`): `mu` as a function of the width; the parameters are then `k` times continuously differentiable in a width at 1 and at `1 - x` |

The defaults are the steps that were fixed before the orders could be
chosen. The orders have no effect on the Euclidean distance from a
parabola or from a segment, which have no blend, nor on the distance
behind the chord of a parabola, which is mixed with rational weights.

### The side parameter

`implicit_side_parameter` selects what `s` of a side of the perimeter is
(`SimpleDomain::SideParameter`).

**Blended** (`--blended-s`, the default). The formula above. It is 0 on the
previous side and 1 on the next, as the blends require, but on the side
itself it is not the parameter of the side's curve, and its isolines meet
the side at an angle.

**Foot** (`--foot-s`). The blended `s` is mixed with a parameter `t` along
the side:

    s = (1 - lambda) blended + lambda t',
    lambda = d[i-1] d[i+1] / (d[i-1] d[i+1] + d[i]^2)

where `t'` is `t` brought into [0, 1] as described below. The weight
`lambda` is 1 on the side and 0 on the two neighbours. On the side, `s` is
therefore the parameter of the side's curve and its isolines leave the side
at right angles; on the neighbours it is the blended `s`, exactly 0 and 1.

Here `t` is the parameter of the *foot point*, the point of the side that
the distance is measured to: for a straight side the orthogonal projection
on its line; for a parabola the nearest point of the parabola, or, with the
radial distance, the point the radial distance is measured to (the nearest
point where the radial construction gives none). Where a value cannot be
computed, the Confocal parameter falls back to the Foot parameter, and both
to the blended `s`. The result is clamped to [0, 1].

**Confocal** (`--confocal-s`). As Foot, with another `t` for a parabolic
side: the parameter of the point where the side is met by the parabola
through the point that has the same focus and axis and opens the other way.
These confocal parabolas cross the side at right angles, as the normals
followed by the foot point do, and next to the side the two parameters
agree. The confocal parameter is a single expression, with no root to
choose. In the frame of the side's parabola (focus `F`, axis direction `a`,
`u` across it), with `X = (p - F) . u`, `Y = (p - F) . a` and
`r = |p - F|`:

    t = (tau0 X / sqrt(r - Y) - X0) / (c . u)

where `X0` and `tau0 = sqrt(r - Y)` belong to the first end of the side
(`tau0` is the same all along it) and `c = 2 (P1 - P0)`. It is smooth
except on the axis of the parabola beyond its focus, inside the hollow of
the arc, across which it jumps. For a straight side it is the projection on
the line, as with Foot.

**Confocal Bezier** (`--confocal-bezier-s`; after the note *Konfokális s
koordináta*, v2.8, 2026). The blended `s`, corrected only on the sides where
it runs badly, and there by a weight that is a function of the blended `s`
itself. With `sA` the blended `s` of the side and `tau` the confocal
parameter above, taken as it is, beyond [0, 1] too (for a straight side the
projection on its line):

    s = (1 - w) sA + w tau,     w = 2 sA (1 - sA)

This is the quadratic Bernstein form in `sA` with the values `sA`, `tau`,
`sA`. On the two neighbours `sA` is 0 and 1, `w` vanishes, and `s` is 0 and 1
exactly, whatever `tau` is there; near them `s` runs as the blended `s`
does; half way between them it is half way to the confocal parameter. `tau`
is not clamped: clamping would leave a bend in `s` along the confocal
parabolas `tau = 0` and `tau = 1`, and it is not needed, since `s` stays in
[0, 1] as long as `1 - sqrt(2) <= tau <= sqrt(2)` (beyond that `s` itself is
clamped).

Which sides take this form is decided once for a side and a domain. The
blended `s` is measured on the side itself against the parameter of the
side,

    delta = max over t = 1/16 ... 15/16 of | sA(side(t)) - t |

with the distances that are in use (`SimpleDomain::sideDeviations`), and a
side whose `delta` is above `implicit_deviation_threshold`
(`--deviation-threshold`, 0.2) takes the confocal form; the others keep the
blended `s`. So `s` never jumps within a domain, but the whole `s` of a side
changes when its `delta` crosses the threshold as the domain is edited. On
the side itself `s - t = (1 - w)(sA - t)`: since `w` is at most 1/2 there,
the deviation of the blended `s` is reduced, to between a half and all of
what it was, not removed. Foot softness, arc length and blend power are not
used by this form. Of the examples none has a side above 0.2 (the largest
are 0.13 and 0.12, the U-shaped sides of `DoubleVB.gbs` and `Pocket.cgb`);
`SurfGBS::implicit_parameter_options()` gives the deviations of a patch
while one of the two confocal forms that use them is chosen
(`simple_domain_shape.sideDeviations(options)` at any time).

**Calibrated** (`--calibrated-s`). The blended `s` with one of its two
distances scaled by a factor that is a function along the side:

    s = c d[i-1] / (c d[i-1] + d[i+1]),    c = c_i(tau)
    c_i(t) = t / (1 - t) * d[i+1](Q) / d[i-1](Q),   Q = the point t of side i

`tau` is the confocal parameter of the point, as for Confocal. On the side
`c` is exactly what makes the blended `s` equal to the parameter of the
side; off it, the two distances count by how they have changed from the
point of the side that the point belongs to. So `s` is the parameter of the
side on the side, 0 on the previous side and 1 on the next -- each reached
with a slope, as the blended `s` reaches them -- and strictly between them
everywhere else, without a clamp. What spoils the blended `s` along a side
that turns far (both neighbours across its hollow, their distances growing
together) is the same at the point and at `Q`, and cancels. The lines of
constant `s` do not, as a rule, leave the side at right angles.

`c_i` belongs to the side and the domain: `log c_i` is taken at 65 evenly
spaced parameters of the side and between them by the natural cubic spline
(`SimpleDomain::SideCalibration`; `sideCalibrations(options)` makes them,
and `SurfGBS::implicit_parameter_options()` has them for a patch). `s` is
therefore twice continuously differentiable, whatever the smoothness
orders are, and on the side it is the parameter to within what the spline
leaves (`SideCalibration::residual`; below 0.005 on the examples). Where the
confocal parameter is beyond [0, 1] -- in the part of the domain that a
neighbour leaning away from the side leaves beyond its end -- it is levelled
off within a quarter, twice continuously differentiable, and `c` is taken
at most an eighth beyond the end, by the spline carried on.

`implicit_calibration` (`--calibration spline|direct`; `SimpleDomain::
Calibration`) chooses between that spline and the formula itself:

| Value | | How `c` is had at a point |
|---|---|---|
| `Spline` (default) | `--calibration spline` | From the spline above. Twice continuously differentiable whatever the distances are; on the side the parameter to within the residual |
| `Direct` | `--calibration direct` | From the formula, with `d[i-1]` and `d[i+1]` taken at the point `tau` of the side. On the side the parameter to rounding; along the side as smooth as the distances are, so by the smoothness orders; two more distances per point and calibrated side. Within 1e-6 of an end, where the formula is 0 / 0, `c` is that at 1e-6 |

The formula does not go on beyond the ends of the side. Carried through the
corner -- with the absolute values of `t / (1 - t)` and of the distances --
it jumps there, since the distance from a neighbour is not one smooth
function on the two sides of the neighbour's end (by up to 0.36 in `log c`
on the examples looked at). With `Direct`, `log c` therefore goes on from
its values on the side: by its Taylor polynomial at the end, in the
levelled `tau`, of the degree that `implicit_calibration_ends`
(`--calibration-ends`; `SimpleDomain::CalibrationEnds`) says:

| Value | | `log c` beyond an end | `s` across the lines `tau` = 0 and `tau` = 1 |
|---|---|---|---|
| `Clamped` | `--calibration-ends clamped` | What it is at the end | Continuous; its gradient jumps |
| `Linear` | `--calibration-ends linear` | Goes on by its slope | Continuously differentiable |
| `Quadratic` (default) | `--calibration-ends quadratic` | By its slope and second derivative | Twice continuously differentiable, as with the spline |

The value and the two derivatives at each end are one-sided differences of
the formula just inside the side (`SideCalibration::start`, `end`; four
points 0.001 apart). `log c` can curve strongly next to an end (where a
distance from a neighbour changes its form), and the quadratic term then
carries it far in the eighth that the levelled `tau` goes beyond the end:
`Linear` is the cautious choice there. `Spline` does not read the setting.

Only the parabolas that bulge into the domain take the form. A straight
side and a reversed parabola keep the blended `s`. A re-parameterization
(`--reparameterize`) applies as to any other `s`; on a calibrated side the
function is then one of the side's own parameter, and it exists also where
the blended `s` of the side has none because it does not rise along the
side.

**Confocal Shepard** (`--confocal-shepard-s`; the first form of the confocal
`s`, section 4.2 of the same note). The confocal parameter on the side, 0 on
the previous side and 1 on the next, interpolated by the inverses of the
distances from the three sides (Shepard's interpolation):

    s = (f d[i]^-p + d[i+1]^-p) / (d[i-1]^-p + d[i]^-p + d[i+1]^-p)

`f` is the confocal parameter `tau` of the Bernstein form above, taken as it
is, beyond [0, 1] too, and `p` is `implicit_shepard_power`
(`--shepard-power`, 2 by default; the note has 1 and 2). On the side itself
`s` is the parameter of the side exactly, which the Bernstein form does not
reach; on the two neighbours it is 0 and 1. Where `tau` is beyond [0, 1],
`s` can be too, and is then clamped (which leaves a bend there). Which
sides take this form is decided as for the Bernstein form: those whose
`delta` is above `implicit_deviation_threshold`; the others keep the
blended `s`. With `--arc-s`, `tau` is replaced
by the arc length up to it as a fraction of the length of the side (beyond
the ends along the parabola continued), so that `s` runs evenly along a
side that turns far. With `p` above 1 the lines of constant `s` leave the side as
the confocal parabolas do, at right angles; with 1 the neighbours turn
them. Larger `p`: the value of the nearest of the three sides holds farther
and gives way more abruptly. Where the lines of `s` leave a neighbour they
do not take after its lines of `h`, as those of the blended `s` and of the
Bernstein form do. Foot softness and blend power are not used.

Three further settings apply to Foot and Confocal (the arc length to
Confocal Shepard too):

| Field | Option | Default | Meaning |
|---|---|---|---|
| `implicit_foot_softness` | `--foot-softness <x>` | 0.5 | Line and parabola are taken beyond their ends, and `t` is brought into [0, 1] by `t' = (sqrt(t^2 + e^2) - sqrt((t-1)^2 + e^2) + 1) / 2` with `e = softness * d[i] / chord`. On the side (`e = 0`) this is `t` clamped; away from it, the bend that clamping would leave at the ends of the side is rounded. 0 clamps everywhere |
| `implicit_arc_length` | `--arc-s` \| `--no-arc-s` | off | After the clamp, the parameter along a parabolic side is replaced by the arc length up to it, as a fraction of the length of the side. This is a closed-form expression (a square root and an inverse hyperbolic sine). `s` then runs evenly along the side, where the parameter of the parabola itself is slow around the apex and fast along the legs |
| `implicit_blend_power` | `--blend-power <k>` | 1 | Exponent in the weight: `lambda = P^k / (P^k + d[i]^(2k))` with `P = d[i-1] d[i+1]`. Must be above 0 (see [below](#when-they-are-not-available)) |

**Sides that turn far.** On a side shaped like a U, the blended `s` stalls
around the bend and the patch is strongly stretched there. The combination
`--fit-by-distance --confocal-s --arc-s` (or `--foot-s` in place of
`--confocal-s`) is meant for such sides; the fit and the arc length are
both needed, and the fit by distance with the blended `s` is worse than the
blended `s` alone. In one measurement, on a panel with a U-shaped side that is not among the
examples, with the radial distance (the figures depend on the resolution
and on the h-widths), the ratio of the largest to the smallest stretch of the triangles
of the patch was 13.4 at the 99th percentile and 76 at most with the
blended `s`, 4.8 and 8.1 with `--fit-by-distance --arc-samples --confocal-s
--arc-s`, and 2.3 and 2.6 with the harmonic parameters.

### Re-parameterizing s

`implicit_reparameterization` (`--reparameterize parabola|arc|ribbon`, none
by default) puts the `s` of every side of the perimeter, whatever the side
parameter is, through a function of one variable: `s` becomes `g(s)`. For
each side `g` is a cubic B-spline on [0, 1] with 16 uniform spans (twice
continuously differentiable), `g(0) = 0` and `g(1) = 1`, fitted once for
the domain: the `s` of the side is sampled along the side itself at 65
points, and `g` is the least-squares fit of the parameter wanted there
against it. The parameter wanted is

- `parabola`: the parameter of the side's own curve;
- `arc`: the arc length along the side as a fraction of its length;
- `ribbon`: the parameter of the boundary curve that the side stands for,
  as the samples of the side have it (what the harmonic `s` is on the side).

On the side itself `s` is then that parameter, to within the residual of
the fit (`SimpleDomain::SideSpline::residual`); on the two neighbours it
stays 0 and 1 exactly; inside the domain the lines of constant `s` are the
lines they were, with other values. `g` always rises (control values that
the fit would have fall are tied to their neighbours). A side whose `s`
does not rise all along it -- the blended `s` of a side that turns far can
stall and fall back --, or whose fit misses the parameter wanted by more
than 0.02 somewhere, has no such function and keeps its `s`
(`SideSpline::applied`; `SurfGBS::implicit_parameter_options().side_spline`
has the functions of a patch).

### Holes

After the notes "Ellipszis lyukak" (v1.4) and "A simple radial távolság"
(v1.0), 2026.

**The distance from a hole.** `implicit_hole_distance`
(`SimpleDomain::HoleDistance`) selects one of four. All are 0 on the edge
of the hole, positive outside it and negative inside. `u, v` are the
coordinates of the point in the frame of the hole (from its centre, `u`
along the major axis), `a >= b` its semi-axes, and
`f = u^2 / a^2 + v^2 / b^2 - 1`. A circle is the ellipse with `a = b`.

| Value | Option | Distance |
|---|---|---|
| `Euclidean` | `--hole-distance euc` | From the nearest point of the edge. For an ellipse the only one that needs an iteration: the root of the foot point's equation `(a u / (t + a^2))^2 + (b v / (t + b^2))^2 = 1`, by bisection (D. Eberly's form) |
| `Algebraic` | `--hole-distance alg` | `f` scaled to about 1 at unit distance outside the hole, as the implicit equation of a parabola is: divided by the mean of its values one unit beyond the four ends of the axes, `((2 a + 1) / a^2 + (2 b + 1) / b^2) / 2`. Far from the hole it grows with the square of the distance |
| `AlgebraicGradient` | `--hole-distance grad` | `f / |grad f|`, `grad f = (2 u / a^2, 2 v / b^2)`: the distance next to the edge, half of it far away. Not finite at the centre |
| `Radial` (default) | `--hole-distance rad` | The *simple radial* distance, below |

The simple radial distance has two steps, both in closed form. First the
point `X = (u, v)` is carried to the ellipse along the hyperbola through it
that has the foci of the ellipse (these hyperbolas leave the ellipse at
right angles): with `c^2 = a^2 - b^2`,

    A^2 = (u^2 + v^2 + c^2 + sqrt((u^2 + v^2 + c^2)^2 - 4 c^2 u^2)) / 2,    B^2 = A^2 - c^2

are the semi-axes of the confocal ellipse through `X`, and

    cos t = u / A,    sin t = v / B,    E = (a cos t, b sin t).

Then the ellipse is replaced by its osculating circle at `E`, and the
distance is measured from that circle: with

    d0 = |X - E| = sqrt((A - a)^2 cos^2 t + (B - b)^2 sin^2 t),
    N = sqrt(b^2 cos^2 t + a^2 sin^2 t),    rho = N^3 / (a b),
    cos phi = ((A - a) b cos^2 t + (B - b) a sin^2 t) / (d0 N)

(`rho` the radius of curvature at `E`, `phi` the angle of `X - E` from the
normal there),

    d = (d0^2 + 2 rho d0 cos phi) / (sqrt(rho^2 + d0^2 + 2 rho d0 cos phi) + rho).

There is no constant to tune. For a circle it is the distance from the
circle exactly; for an ellipse it is within a few percent of the Euclidean
distance (the note measures at most 0.1%, 2.0% and 4.8% for
`a : b = 2`, 5 and 8; `tests/hole_test.cpp` prints what it finds on its own
points, and requires 0.2%, 3% and 6%). The
code forms `d0 cos phi` without dividing by `d0`, which gives the sign
inside the hole and no `0 / 0` on the edge. On the segment between the foci
(inside the hole) the distance has no value.

This is the construction that the `Radial` distance of a parabolic side
uses, with the line from the focus in place of the hyperbola.

**The weight of a hole.** `implicit_hole_weight`
(`SimpleDomain::HoleWeight`):

| Value | Option | Weight of hole `k` | `h` of the hole |
|---|---|---|---|
| `Partner` (default) | `--hole-weight partner` | `1 / (d (d + r))`, `r = implicit_hole_partner` x the radius of the hole (of an ellipse: its mean radius) | `1 - w[k] / sum(w)` |
| `Square` | `--hole-weight square` | `1 / d^2` | `sqrt(1 - w[k] / sum(w))` |

The weight of a corner, `1 / (d[j-1] d[j])`, grows as `1 / d` next to one
of its sides, because the neighbouring side is still a distance away. A
hole has no neighbour, so `1 / d^2` grows faster, and `1 - w / sum(w)`
would leave the hole level (as `d^2`); the root of `Square` repairs the
start of `h` of the hole, but only there. `Partner` gives the hole a
neighbour instead: a virtual one at the distance `d + r`. Next to the hole
the weight is about `1 / (d r)` and `h` of the hole starts linearly without
a root; far from it the weight is about `1 / d^2` as before. The weights of
all curves then have the same form and the same dimension, and with each
corner counted for its two sides the shares add up to one:

    (1/2) sum over the sides of (1 - h) + sum over the holes of (1 - h) = 1

(with all h-widths 1: a side with an h-width below 1 has a sum of its
own). The weight goes by the size
of `d`, as `1 / d^2` does, so that it stays positive at a point of the mesh
that lies just inside the hole, between an edge of its polygon and its
arc. `implicit_hole_partner`
(`--hole-partner <x>`, default 1): smaller, and `h` of the hole starts more
level (0: the weight `1 / d^2`, without the root); larger, and it starts
more steeply. The weight of a hole is the same in `h` of the sides and in
`h` of the holes. ("M6" in the note, and with `hole_partner` 0 its "M3";
`Square` is the "M5" of its version 1.3.)

### h-widths in the implicit parameters

If an h-width of side `i` is below 1, its `h` is computed on a perimeter in
which that neighbour is cut in two at the width, so that only the near
piece counts as the neighbour. The widths are those described
[above](#h-widths).

### Far sides

In `h` of side `i` every corner of the perimeter lowers the share of the
side, also those of sides far away around the perimeter. For a side with an
h-width below 1, and for such sides only, the *pullback* lets the far sides
count as nearer than they are, the more so the farther the point is from
side `i`: their distances are divided by

    1 + implicit_pullback * d[i] / L,

with `L` the mean length of the near pieces of the two neighbours of side
`i`, before the weights of `h` of side `i` are formed. This makes `h` of a
narrowed side reach 1 sooner in the interior, as the cut makes it do along
the neighbours. `implicit_pullback` (`--pullback <x>`, default 2; 0 switches
it off) is unrelated to the *drawback* of the blend functions
([blending.md](blending.md#drawback)), which scales `h` inside the blends.

`implicit_far_sides` (`SimpleDomain::FarSides`) says which sides are far:

| Value | Option | The far sides of side `i` |
|---|---|---|
| `Pullback` (default) | `--far-sides pullback` | All but `i` and its two neighbours: P. Salvi's implementation |
| `M8` | `--far-sides m8` | All but `i - 2 ... i + 2`: the sides more than two places away, as in "M8" of the note "Ellipszis lyukak" (v1.4, section 4.2). None in a perimeter of five sides or fewer |

The pieces cut off the neighbours are far in neither. The holes, and `h` of
the holes, are not affected by either.

The two differ in this choice alone. M8 as the note has it differs in more:
it pulls back for every side, whatever its h-widths, by
`1 + c d[i] / L[i]` with `L[i]` the mean chord of the whole neighbours and
`c = 1`. In that form (implemented for a short time in December 2026) `h` of
a long side between two short ones rose too soon -- on `DoubleVB.gbs` and
`pd-pocket.mgbs` the long concave side has neighbours a fifth of its
length, and its `h` passed 0.9 at 0.61 and 0.68 of the way across the
domain instead of 0.81 and 0.84 --, and the patches lost their shape in the
middle. What is kept of it is its choice of the far sides.

**Gradual take-up** (`implicit_cut_fade`, `--cut-fade <x>`, in [0, 1],
default 0: off). At a width of exactly 1 a neighbour is whole. Just below 1 it is cut,
the piece cut off counts as a side of its own however short it is, and the
pullback acts at its full value, so `h` jumps as a width drops below 1.
With a fade `x` above 0, both are taken up gradually over the widths from 1
down to `1 - x`. With `mu = S((1 - width) / x)`, `S` the step of
`implicit_cut_fade_order` (the cubic `S_1` by default, see
[Smoothness orders](#smoothness-orders)):

- the sum of the weights is the mean of the sum with the piece cut off
  (weight `mu`) and the sum without it (weight `1 - mu`);
- the pullback is multiplied by the larger `mu` of the two widths of the
  side.

The terms are of the same kind as without the fade, so `h` is as smooth in
the point as before, and it is continuous in the widths. For widths of
`1 - x` and below, the parameters are those without the fade.

### Corners weighted by angle

`implicit_angle_weighted_corners` (`--angle-corners`, off by default)
changes the weights of the corners in `h`. With `g[j]` the gradient of the
distance from side `j` at the point (the direction away from where the side
is nearest):

    w[j]   = C[j] / (d[j-1] d[j])
    C[j]   = 1 - rho[j] (1 - sin^2 (the angle from g[j-1] to g[j]))
    rho[j] = t[j-1] t[j],    t[k] = S[k] / (1 + S[k])
    S[k]   = the sum of (d[k] / d[l])^2 over the sides l that are neither k
             nor one of its two neighbours, and over the holes

The weights of Wachspress's coordinates, which this `h` is modelled on, have
the sine of the corner's angle as a factor; the formula above leaves it out.
Here it is put back as the angle between the two gradients at the point,
which for a point of a convex polygon beside all its sides is the corner's
own angle, and squared, so that it keeps its sign at a corner that turns
the other way. Far from a corner its two sides lie in nearly the same
direction and the corner counts for little. A side that the point sees from
beyond its end, or from across the domain, then no longer gets the share of
a side that faces the point.

- `t[k]` is 0 on side `k` and near 1 where another part of the boundary is
  much nearer than the side. So `rho` is 0 on the corner's two sides, `C`
  is 1 there, and `h` on the boundary is what it is without the option.
  The neighbours of a side are left out of its `S` so that `t` goes to 0
  towards the ends of the side too: `h` then keeps its gradient at the
  corners of the perimeter. (A perimeter of three sides without holes has
  no other sides to count: the option changes nothing there, unless an
  h-width below 1 cuts a side into pieces, which count.)
- `C` is 1 where an h-width has cut a side in two (that is not a corner of
  the perimeter; the two pieces count as sides in `S`), and where a
  gradient cannot be had.
- The same weights count in `h` of the holes. `s` does not change.
- The gradients are those of the distances as the settings measure them,
  before the pullback, and are taken by central differences over a step
  of 3e-5 of the size of the perimeter (long enough for the rounding of
  the distances not to show, short enough for the difference to be the
  gradient to about eight digits): five times the distances per point.
- `h` has in effect one continuous derivative less than without the option,
  where the derivatives of the distances jump (across the end normals of
  the sides and the lines beyond their ends). A blend order higher by one
  makes up for it (see [Smoothness orders](#smoothness-orders)).

It was found on a panel with a deep notch, where the plain weights give a
long side seen from beyond its end too large a share over the whole body of
the patch. It is an option to try, not a default: with the blended `s` it
can raise the distortion of the parameter lines on other shapes.

### Properties

- A boundary vertex has `h = 0` for its own side exactly, and the limits of
  the formulas for the other sides. Its distance from its side is taken as
  zero rather than as what rounding leaves of it.
- With the blended `s`, the side parameter on the perimeter is not the curve
  parameter of the boundary samples, as it is for the harmonic parameters.
  A boundary vertex of the surface mesh lies on the boundary curve, but not
  at the sample of its index. With Foot or Confocal, and on the sides that
  take the ConfocalShepard or the Calibrated form, it is the parameter of
  the side's line or parabola at the sample (or its arc length); with a
  re-parameterization it is the parameter asked for, to within the fit.
- On a hole, the samples of the loop are at equal angles on its circle (at
  equal steps of the eccentric anomaly on an ellipse), and
  the angle is mapped to the parameter of the loop so that `s` is that
  parameter at every sample: piecewise linearly between the samples. Where
  the samples are not at equal steps of the parameter (they are placed by
  arc length by default) the pieces have different slopes, so the
  derivative of `s` jumps on the ray from the centre of the circle through
  every sample (around an ellipse: on the hyperbola through the sample that
  has its foci), and the patch has a crease there that fades away from the
  hole. With `uniform_hole_sampling` (`--uniform-holes`,
  [domain.md](domain.md#sampling)) sample `k` of `K` is at the loop
  parameter `k / K`: `s` is then the angle itself (the eccentric anomaly of
  an ellipse), in turns from the start of the loop, with no map and no
  crease.
- A hole is taken as one closed loop: all its sides share one pair, as for
  the loops without corners of the harmonic parameters.
- The deformation is applied afterwards, as for the harmonic parameters.

### When they are not available

The harmonic parameters are used instead if

- the perimeter has fewer than three sides, or is a closed loop without
  corners,
- a hole has corners (its loop is not periodic),
- the domain could not be simplified,
- a parameter is not finite at a vertex (possible with the radial
  distance), or
- an option is out of range: `implicit_pullback` or
  `implicit_hole_partner` below 0,
  `implicit_cut_fade` outside [0, 1], with the Foot or Confocal
  parameter `implicit_foot_softness` below 0 or `implicit_blend_power` not
  above 0, or with ConfocalShepard `implicit_shepard_power` not above 0.
  The reason reported then names the distance, not the option.

`SurfGBS::implicit_parameters_applied` tells whether the implicit
parameters are in use, and `implicit_parameters_problem` why not.

### API

- `SimpleDomain::computeParameters` evaluates the parameters at any point
  of the domain, with a `SimpleDomain::ParameterOptions` that holds the
  settings above (`distance`, `line_distance`, `side_parameter`,
  `calibration`, `calibration_ends`,
  `foot_softness`, `arc_length`, `blend_power`, `shepard_power`,
  `deviation_threshold`, `reparameterization`, `far_sides`,
  `pullback`, `hole_distance`, `hole_weight`, `hole_partner`, `cut_fade`,
  `angle_weighted_corners`, the three smoothness orders; and what a patch
  works out once for all its points: `side_deviation`, `side_calibration`, `side_spline`,
  `ribbon_parameter`).
- `SurfGBS::compute_implicit_parameters` computes them at the vertices of
  the domain mesh; `compute_local_parameters` calls it when
  `implicit_parameters` is set.
- For inspection, `computeParameters` can return what the parameters were
  formed from (`SimpleDomain::ParameterDetails`), and
  `SurfGBS::implicit_parameter_details` gives this for every vertex:
  - the plain distance from every side and hole;
  - per side its *view*: the curves its `h` is formed from, in the order of
    the formula (the side, then the other pieces of the perimeter in its
    direction, with the neighbours cut at its h-widths, then the holes),
    each with its distance (shortened for the far sides where that acts),
    its weight as a share of the sum, and the factor `C` of the corner it
    starts at. `h = 1 - (weight of entry 0 + weight
    of entry 1)`, and for a hole `h = 1 - weight of the hole` (with
    `HoleWeight::Square` the square root of that). On the
    boundary, where weights are infinite, the shares are their limits;
  - with Foot or Confocal, the parameter along each side and its weight
    `lambda`; with ConfocalBezier and ConfocalShepard, on the sides that
    take the form, the confocal parameter and the weight it has in `s`;
    with Calibrated, on the calibrated sides, the confocal parameter and
    the factor `c`.
- The distances are functions of the whole plane, and how one goes on
  beyond the domain tells much about what it does in it.
  `SurfGBS::implicit_parameter_details_at` gives the same details at points
  of the plane, in the domain or out of it (there the weights are the
  formulas continued and mean nothing more).
- `SimpleDomain::distanceZone` tells in which sector of the plane a point is
  for the distance from a curve — where that distance is formed in one way —,
  and `zoneSeparators` gives the lines between the sectors:

  | Curve | Sectors | Lines between them |
  |---|---|---|
  | straight side | beside it; beyond its start; beyond its end | the perpendiculars through its two ends |
  | parabola that bulges into the domain | the arc as it is; the cap of its start, of its end; behind its chord | the normals at the ends into the domain, the tangents beyond the ends, the chord |
  | reversed parabola, straightened | beside the arc; beyond its start; beyond its end | the borders of the two ends: polygons from the end, to both sides, that go on as the perpendiculars of the chord |
  | reversed parabola | between the normals at its ends; beyond its start within a quarter turn of the normal, and beyond that; the same at its end; beyond both ends | the normals at the ends (both ways), the tangents beyond the ends |
  | hole | one | none |

  With the Euclidean distance a parabola has just the normals at its ends (the
  distance goes by the nearest point); a reversed parabola that passes behind
  the normal at one of its own ends has one sector. Two more kinds of line are
  given, marked `within`: the lines along the axis of a reversed parabola
  through the ends of its arc, beyond which `delta` sets in (straightened:
  the arc continued beyond its ends, on which the distance has become the
  distance from the end, and the closed line at the reach, outside which the
  distance is that of the chord), and the line of a
  straight side beyond its ends, on which the smooth line distance has become
  the distance from the end. The distance is smooth across all of them, to the
  order chosen; what changes is the formula.

### Origin

The distance functions and the formulas for the blended `s` and for `h` are
P. Salvi's (`SimpleDomain::computeParameters` and the functions it calls,
in the `side-params` branch of
[his fork](https://github.com/salvipeter/libcdgbs)). At the interior
vertices of the domain meshes of the examples the values are identical to
his for all three distances if the distance from a straight side is set
to his (`implicit_line_distance = Segment`) and, for a patch with holes,
the holes are circles (`simple_domain_min_ellipse` at infinity) with his
weight (`implicit_hole_weight = Square`), with these exceptions:

- the `s` of a hole increases in the direction of the loop;
- the pullback there scales the distances numbered 3 to (count − 3) of a
  list that also holds the holes, which is the set described above only
  when both neighbours are cut and there are no holes; here it is always
  that set;
- points on the boundary, where the formulas divide by zero, get their
  limits.

With the defaults there are more differences:

- a hole can be an ellipse ([domain.md](domain.md#elliptic-holes)); his are
  circles (`simple_domain_min_ellipse` at infinity);
- the weight of a hole has a partner; his is `HoleWeight::Square`;
- the distance from a straight side is the smooth one described under
  [Distances](#distances). His is the Euclidean distance from the segment
  (`eucLineDistance`), for the sides and for the pieces cut off at
  h-widths alike; it is kept as `LineDistance::Segment`. The two agree
  beside a side, between the perpendiculars through its ends, and differ
  beyond them, where the smooth one is smaller (down to the distance from
  the line at the perpendicular, and equal again on the line beyond the
  end). Every distance enters every `s` and `h` through the weights, so
  with straight sides in the perimeter all parameters differ wherever some
  straight side, or cut piece of one, is seen from beyond one of its ends.
  The distances from parabolas and from circular holes are his without
  change.

The Foot and Confocal side parameters, the arc length, the blend power,
the ConfocalBezier, ConfocalShepard and Calibrated forms, the re-parameterization of
`s`, the corners weighted by angle,
the gradual take-up of the h-widths, the distances from an elliptic hole,
the choice of the smoothness orders
(his step at the end of a parabola is the quintic, order 2, the default
here), and the s of a hole taken as the angle
itself under `uniform_hole_sampling` (his maps it piecewise linearly to
the loop's parameter, as the default here does) are additions.

## Tests

`tests/h_widths_test.cpp` (h-widths), `tests/deformation_test.cpp`
(deformation), `tests/simple_domain_test.cpp` (implicit parameters) and
`tests/hole_test.cpp` (the distances from a hole, its weight, the far sides
of M8).
