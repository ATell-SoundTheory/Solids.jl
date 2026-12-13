# Solids.jl

[![Runtests](https://github.com/ATell-SoundTheory/Solids.jl/actions/workflows/Runtests.yml/badge.svg)](https://github.com/ATell-SoundTheory/Solids.jl/actions/workflows/Runtests.yml)

A solid modelling kernel with a boundary representation (B-rep) built on geometric
algebra, the 3D companion of [Sketch2D.jl](https://github.com/ATell-SoundTheory/Sketch2D.jl).
Face planes, cylinder axes, the lines where faces meet and all rigid motions are PGA3D
objects from [CliffordGeometry.jl](https://github.com/ATell-SoundTheory/CliffordGeometry.jl).

Faces lie on planes and cylinders and are bounded by segments and circular arcs. Booleans
are checked against OpenCASCADE in the tests.

```julia
using Solids

plate = box((0, 0, 0), (60, 40, 5))
holes = reduce(∪, [cylinder((x, 20, -1), 3, 7) for x in (15, 30, 45)])
slot = box((10, 5, 3), (50, 11, 6)) ∪ cylinder((10, 8, 3), 3, 3) ∪ cylinder((50, 8, 3), 3, 3)
part = setdiff(plate, holes ∪ slot)

volume(part), genus(part)        # (11039.336..., 3)
write_stl("part.stl", part)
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

## What there is

- **Solids** on planes and cylinders: `box`, `cylinder`, `prism` (an extruded polygon with
  holes), `extrude` (a profile of segments and arcs with holes: arcs become rounds or
  fillets), all placed by PGA3D motors, or any closed set of polygons with
  `Solid(polygons)`. With Sketch2D.jl loaded (a package extension), `extrude` takes
  sketches, regions and closed profiles.
  Edges are segments and circular arcs; faces store their `surface` (`PlaneSurface`,
  `CylinderSurface`).
- **Booleans** `a ∪ b`, `a ∩ b`, `setdiff(a, b)`. Where two faces meet, the exact curve is
  computed: a line for two planes (their PGA3D meet), a circle around the meet of a
  cylinder axis with a plane at right angles, lines where planes or cylinders run parallel
  to a cylinder. The curve is clipped to both faces, each face is split in its own 2D
  domain (the plane, or the unrolled cylinder), and the pieces are classified as inside,
  outside or on the other solid. Coplanar neighbors are merged.
- **Motions**: `transform(s, M)` (or `M(s)`) for any PGA3D motor, `translate`, `rotate`,
  and `mirror` in a plane.
- **Queries**: exact `volume` and `area` (circular segments, and Green's theorem on the
  unrolled cylinder), `centroid`, `boundingbox`, `shells`, `nsolids`, `genus`, and
  `check`, which verifies that the solid is closed and edge-manifold, its edges and faces
  on their curves and surfaces, and the Euler–Poincaré formula satisfied.
- **Meshes**: `triangulate` (earcut for planar faces, strips on cylinders) and `write_stl`.

## Limits of this stage

- Planes and cylinders only. A plane at an oblique angle to a cylinder (an ellipse) and
  cylinders with non-parallel axes (quartic curves, e.g. cross-drilled holes) throw an
  `ArgumentError` for now; spheres, cones and tori come next.
- Solids are manifold: results where the operands touch only along an edge, a line of
  tangency or at a point, or that leave material of zero thickness, are rejected with an
  `ArgumentError` (OpenCASCADE returns non-manifold bodies).
- Tolerances are relative (`1e-9` of the model size); there are no exact predicates yet.
- No feature history or persistent naming of faces yet.

## Testing

The tests compare volumes, surface areas and the number of solids with OpenCASCADE
(through [Gmsh.jl](https://github.com/JuliaFEM/Gmsh.jl), a test-only dependency) for
unions, intersections and differences of boxes and cylinders in arbitrary orientations. In
stress runs of 2700 booleans (random placements, grid-aligned ones full of coincident
faces and tangencies, and extruded rounded profiles), every result agreed with OpenCASCADE, except where OpenCASCADE
itself violated `V(a ∪ b) + V(a ∩ b) = V(a) + V(b)` and the touching or zero-thickness
cases above.

## Plan

1. Planar solids with booleans and meshes.
2. Analytic surfaces: cylinders with lines and circles, extrusions of profiles with arcs
   from Sketch2D (this stage); then revolve, cones, spheres and tori with CGA3D
   intersections (circles from plane–sphere and sphere–sphere meets), ellipses.
3. Fillets, chamfers and shells with Lie sphere geometry in 3D: offsets as Laguerre
   transformations and Dupin cyclides as blend surfaces.
4. A feature history with persistent naming, sketches from Sketch2D on faces, STEP export.
