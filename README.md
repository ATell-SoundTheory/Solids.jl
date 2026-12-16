# Solids.jl

[![Runtests](https://github.com/ATell-SoundTheory/Solids.jl/actions/workflows/Runtests.yml/badge.svg)](https://github.com/ATell-SoundTheory/Solids.jl/actions/workflows/Runtests.yml)

A solid modelling kernel with a boundary representation (B-rep) built on geometric
algebra, the 3D companion of [Sketch2D.jl](https://github.com/ATell-SoundTheory/Sketch2D.jl).
Face planes, cylinder axes, the lines where faces meet and all rigid motions are PGA3D
objects from [CliffordGeometry.jl](https://github.com/ATell-SoundTheory/CliffordGeometry.jl).

Faces lie on planes, cylinders, cones, spheres and tori and are bounded by segments,
circular arcs, ellipse arcs, the quartic curves where cylinders cross, and traced curves
for every other meet. Sphere faces are split in the plane of a stereographic projection, the
conformal model in which the CGA3D meets of planes and spheres stay circles; faces on
other surfaces of revolution in their unrolled domain, where parallels and meridians are
horizontal and vertical lines. Booleans are checked against
OpenCASCADE and against exact volumes in the tests.

```julia
using Solids

plate = box((0, 0, 0), (60, 40, 5))
holes = reduce(∪, [cylinder((x, 20, -1), 3, 7) for x in (15, 30, 45)])
slot = box((10, 5, 3), (50, 11, 6)) ∪ cylinder((10, 8, 3), 3, 3) ∪ cylinder((50, 8, 3), 3, 3)
part = setdiff(plate, holes ∪ slot)

volume(part), genus(part)        # (11039.336..., 3)
write_stl("part.stl", part)
write_step("part.step", part)    # exact B-rep for CAD programs
```

Profiles with arcs are extruded with `extrude`, and with Sketch2D.jl loaded, sketches,
regions and closed profiles can be extruded directly:

```julia
using Solids, Sketch2D

sk = Sketch2D.Sketch()
p = [Sketch2D.point!(sk, x, y) for (x, y) in ((0, 0), (40, 0), (40, 20), (0, 20))]
e = [Sketch2D.segment!(sk, p[i], p[mod1(i + 1, 4)]) for i in 1:4]
Sketch2D.fillet!(sk, e[1], e[2]; radius = 5)
Sketch2D.circle!(sk, (10, 10), 3)

block = extrude(sk, 4)                     # a rounded plate with a hole
```

Profiles in the `xy` plane (with `x ≥ 0`) are revolved about the `y` axis, which becomes
the `z` axis:

```julia
# a pulley: a disc with a V groove and a bore
profile = [segment2d((1, 0), (5, 0)), segment2d((5, 0), (5, 1)), segment2d((5, 1), (4, 1.5)),
           segment2d((4, 1.5), (5, 2)), segment2d((5, 2), (5, 3)), segment2d((5, 3), (1, 3)), segment2d((1, 3), (1, 0))]
pulley = revolve(profile)
quarter = revolve(profile, π / 2)          # partial revolutions get planar caps
```

A `Model` keeps a parametric feature history. Features are functions of the parameters
(and of the bodies built so far) that return solids, and are joined, cut or intersected
into bodies; changing a parameter or a feature rebuilds the model. Faces carry persistent
names (`"Base:+z"`, `"Hole:side"`), so later features can refer to them across rebuilds:

```julia
m = Model()
param!(m, :w, 40)
feature!(m, "Base", p -> box((0, 0, 0), (p.w, 20, 5)))
feature!(m, "Hole", p -> cylinder((p.w / 4, 10, -1), 3, 7); op = :cut)
feature!(m, "Boss", (p, m) -> transform(cylinder(4, 6), placement(body(m), "Base:+z")); op = :join)
param!(m, :w, 60)              # rebuilds; the boss stays centered on the top face
facenames(body(m))             # "Base:+z", "Hole:side", "Boss:top", …
```

## What there is

- **Solids** on planes, cylinders, cones, spheres and tori: `box`, `cylinder`, `cone`,
  `sphere`, `torus`, `revolve` (a profile of segments and arcs about an axis, by any
  angle), `prism` (an extruded polygon with
  holes), `extrude` (a profile of segments and arcs with holes: arcs become rounds or
  fillets), all placed by PGA3D motors, or any closed set of polygons with
  `Solid(polygons)`. With Sketch2D.jl loaded (a package extension), `extrude` takes
  sketches, regions and closed profiles, and so does `revolve`.
  Edges are segments, circular arcs, ellipse arcs (`Circle3` with two semi-axes) and
  quartics (`Quartic3`, where cylinders cross), and traced curves (`Traced3`) elsewhere;
  faces store their `surface` (`PlaneSurface`,
  `CylinderSurface`, `ConeSurface`, `SphereSurface`, `TorusSurface`).
- **Booleans** `a ∪ b`, `a ∩ b`, `setdiff(a, b)`. Where two faces meet, the exact curve is
  computed: a line for two planes (their PGA3D meet), a circle or an ellipse around the
  meet of a cylinder axis with a plane (at right or oblique angles), quartic curves where
  cylinders cross at any angle (cross-drilled holes, pipe tees), lines where planes or cylinders run parallel
  to a cylinder, and circles where a sphere meets a plane or another sphere (CGA3D meets)
  or a coaxial cylinder; surfaces of revolution about one axis meet in parallels, found
  where their meridians cross in the half-plane of the axis, and planes through the axis
  cut out meridians. The curve is clipped to both faces, each face is split in its own
  2D domain (the plane, the unrolled surface of revolution, or the stereographic image of the sphere,
  projected from a pole chosen away from all the circles involved), and the pieces are
  classified as inside, outside or on the other solid. Coplanar neighbors are merged.
- **Fillets and chamfers**: `fillet(s, edge, r)` and `chamfer(s, edge, d)` round or bevel
  edges by name (or a vector of names): straight edges between two planar faces at any
  angle, and circular edges or arcs between surfaces of revolution about the circle's axis
  (planes, cylinders, cones, spheres, tori: the rims of holes and bosses, turned parts); the
  fillet is the circle tangent to both faces' meridians. Outside edges are cut back and inside edges filled, by booleans with a prism
  along the edge or a revolved section; where three straight edges rounded together meet at an outside corner,
  the corner is a ball touching all three faces; elsewhere where fillets meet, it is their
  overlap.
  Lofts' edges are rounded by a ball rolling along both faces (rims, and edges from cap to
  cap), and bevelled by a tool lofted along them (a ring round a rim), outside or inside
  edges; so are closed edges where curved faces cross (a boss on a loft, a cross hole).
- **Shells**: `hollow(s, t; open = faces)` hollows a solid to walls of thickness `t`, open
  at the named faces: every face moves inward (planes along their normal, curved faces to
  another radius) and meets its neighbours in sharp edges. The edges must be lines, circles
  or ellipses, and the walls thinner than the rounded faces they shrink.
- **Models**: `Model`, `param!`, `feature!` (ops `:new`, `:join`, `:cut`, `:intersect`, and
  `:modify` for changes in place such as fillets),
  `edit!`, `suppress!`, `remove!`, `rebuild!`, `body`, `bodies`; failing features are
  skipped and reported in `m.errors`. Faces are named by primitives (`box`: `±x`, `±y`,
  `±z`; `cylinder`/`cone`: `bottom`, `side`, `top`; `sphere`: `north`, `south`; `torus`:
  `outer`, `inner`; `extrude`: `bottom`, `top`, `side:k`, `holeJ:k`; `revolve`: `rev:k`,
  `start`, `end`) and prefixed by features; booleans and motions keep the names
  (`facename`, `facenames`, `faces(s, name)`); extrusions and revolutions of Sketch2D
  sketches name side faces after the sketch entities (`side:12`), and edges are named
  after the faces they separate (`edgename`, `edgenames`, `edges(s, name)`). `placement(s, name)` is a motor onto a
  planar face (origin at its centroid), to place sketches and features on faces.
- **Motions**: `transform(s, M)` (or `M(s)`) for any PGA3D motor, `translate`, `rotate`,
  and `mirror` in a plane.
- **Queries**: exact `volume` and `area` (circular segments, Green's theorem on the
  unrolled surfaces of revolution, Gauss–Bonnet on spheres), `centroid`, `boundingbox`, `shells`, `nsolids`, `genus`, and
  `check`, which verifies that the solid is closed and edge-manifold, its edges and faces
  on their curves and surfaces, and the Euler–Poincaré formula satisfied.
- **Meshes**: `triangulate` (earcut for planar faces, strips on surfaces of revolution,
  Delaunay meshes of the stereographic image on spheres) and `write_stl`.
- **STEP export**: `write_step` writes solids (or named bodies) as AP214 B-reps with exact
  planes, cylinders, cones, spheres and tori and exact straight, circular and elliptic
  edges; intersection curves of curved surfaces become cubic B-splines. The files are
  tested by reading them back with OpenCASCADE.

## Limits of this stage

- Meets without a closed form here (conics on cones, spiric sections of tori, cones and
  tori with surfaces about other axes, spheres off axes) are traced: found from seeds in
  the box of the two faces, followed by predictor–corrector steps, and represented by a
  smooth reference (Fourier, or Chebyshev if open) whose exact points solve both surface
  equations in its normal planes. Surfaces that touch (singular curves) throw an
  `ArgumentError`; small closed components between seeds (about 1/14 of the box) could be
  missed.
- Cylinders crossing at small angles (a few degrees) meet in long, shallow curves, where
  volumes are accurate to about `1e-7` rather than `1e-12`.
- `revolve` takes arcs that reach the axis only if they are centered on it (no horn or
  spindle tori).
- Solids are manifold: results where the operands touch only along an edge, a line of
  tangency or at a point, or that leave material of zero thickness, are rejected with an
  `ArgumentError` (OpenCASCADE returns non-manifold bodies).
- Tolerances are relative (`1e-9` of the model size); there are no exact predicates yet.
- A face split by a boolean leaves several faces with one name.

## Testing

The tests compare volumes, surface areas and the number of solids with OpenCASCADE
(through [Gmsh.jl](https://github.com/JuliaFEM/Gmsh.jl), a test-only dependency) for
unions, intersections and differences of boxes and cylinders in arbitrary orientations. In
stress runs of 2700 booleans (random placements, grid-aligned ones full of coincident
faces and tangencies, and extruded rounded profiles), every result agreed with OpenCASCADE, except where OpenCASCADE
itself violated `V(a ∪ b) + V(a ∩ b) = V(a) + V(b)` and the touching or zero-thickness
cases above.

Tilted boxes against cylinders (ellipses) satisfy inclusion–exclusion
(`V(a ∪ b) + V(a ∩ b) = V(a) + V(b)`, `V(a \ b) + V(a ∩ b) = V(a)`) to `1e-9` and agree with
OpenCASCADE to `1e-6` (its accuracy on faces trimmed by ellipses) in stress runs of 1350
booleans. On the unrolled cylinder an ellipse is a sine curve, and both are handled as one
kind of 2D curve, `p₀ + u cos t + w sin t + l t`.

Crossing cylinders: a quartic is parametrized on the cylinder of smaller radius, as two
graphs of the height over the angle where it passes through the other cylinder, or as
ovals, parametrized by arc length along a smooth (Fourier) reference curve, so that they
stay well-conditioned through their turning points. Booleans of random cylinders at any
angle satisfy inclusion–exclusion to `1e-12` (`1e-7` for nearly parallel axes) in stress
runs of 2700 booleans, and cross-drilled holes agree with exact integrals to `1e-11`.
Cylinders of equal radii with meeting axes meet in two ellipses, as
`(x·a)² = (x·b)²`: the Steinmetz solid comes out at `16r³/3`.
OpenCASCADE approximates these curves by splines: it agrees to `1e-5`, which is also how
far its own results violate inclusion–exclusion.

Traced meets agree with exact volumes to `1e-10` (an oblique plane through a cone, a
hyperbolic cut, a sphere and an off-center cylinder) and `1e-8` (a torus and a tilted
plate); random pairs of tilted cylinders, cones, tori, spheres and boxes satisfy
inclusion–exclusion to `1e-8` in stress runs of 780 booleans.

Cones and tori about a common axis, with boxes whose side faces contain the axis, agree
with OpenCASCADE to `1e-10` in stress runs of 1800 booleans (OpenCASCADE is exact enough
for these surfaces).

OpenCASCADE integrates trimmed spheres only approximately (errors up to `1e-4`), so
sphere booleans are tested against exact volumes instead: the lens of two spheres, and
for a sphere and a box an integral of exact slice areas (a disc clipped by a polygon). In
stress runs of 2300 sphere–sphere and sphere–box booleans, every volume agreed to `1e-8`.

## Plan

1. Planar solids with booleans and meshes.
2. Analytic surfaces: cylinders with lines and circles, extrusions of profiles with arcs
   from Sketch2D, spheres with CGA3D meets, `revolve` with cones and tori (this stage);
   ellipses where planes cut cylinders at any angle, quartics where cylinders cross; then
   traced curves for all other meets.
3. Fillets, chamfers and shells with Lie sphere geometry in 3D: offsets as Laguerre
   transformations and Dupin cyclides as blend surfaces.
4. A feature history with persistent naming, sketches from Sketch2D on faces, STEP export.
