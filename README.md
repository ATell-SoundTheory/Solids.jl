# Solids.jl

[![Runtests](https://github.com/ATell-SoundTheory/Solids.jl/actions/workflows/Runtests.yml/badge.svg)](https://github.com/ATell-SoundTheory/Solids.jl/actions/workflows/Runtests.yml)

A solid modelling kernel with a boundary representation (B-rep) built on geometric
algebra, the 3D companion of [Sketch2D.jl](https://github.com/ATell-SoundTheory/Sketch2D.jl).
Face planes, the lines where faces meet and all rigid motions are PGA3D objects from
[CliffordGeometry.jl](https://github.com/ATell-SoundTheory/CliffordGeometry.jl).

This is the first stage: solids bounded by planar faces (polyhedra), with booleans that
are checked against OpenCASCADE in the tests.

```julia
using Solids

plate = box((0, 0, 0), (60, 40, 5))
hole = prism([(0, 0), (6, 0), (6, 6), (0, 6)], 10; at = PGA.translation(10, 10, -2))
part = setdiff(plate, hole) ∪ box((0, 0, 5), (10, 40, 20))

volume(part), area(part), genus(part)    # (17820.0, 7348.0, 1)
part = rotate(part, PGA.Line(PGA.Point(0, 0, 0), PGA.Point(0, 0, 1)), π / 6)
write_stl("part.stl", part)
```

## What there is

- **Solids** of planar faces with holes: `box`, `prism` (an extruded polygon with holes,
  placed by a PGA3D motor), or any closed set of polygons with `Solid(polygons)`.
- **Booleans** `a ∪ b`, `a ∩ b`, `setdiff(a, b)`. The faces of both solids are cut where
  they meet (the meet of two PGA3D planes, clipped to both faces), split in their planes,
  classified as inside, outside or on the other solid, and stitched together; coplanar
  neighbors are merged, so two stacked boxes give one box.
- **Motions**: `transform(s, M)` (or `M(s)`) for any PGA3D motor, `translate`, `rotate`,
  and `mirror` in a plane.
- **Queries**: `volume`, `area`, `centroid`, `boundingbox`, `shells`, `genus`, and `check`,
  which verifies that the solid is closed and edge-manifold, its faces planar and the
  Euler–Poincaré formula satisfied.
- **Meshes**: `triangulate` (a port of Mapbox's earcut) and `write_stl`.

## Limits of this stage

- Only planar faces. Curved surfaces (cylinders, cones, spheres, tori) come next, with
  CGA3D and Lie sphere geometry; see the plan below.
- Solids are manifold: a union of solids that touch only along an edge or at a corner
  is rejected with an `ArgumentError` (OpenCASCADE returns a non-manifold body).
- Tolerances are relative (`1e-9` of the model size); there are no exact predicates yet.
- No feature history or persistent naming of faces yet.

## Testing

The tests compare volumes, surface areas and the number of separate solids with
OpenCASCADE (through [Gmsh.jl](https://github.com/JuliaFEM/Gmsh.jl), a test-only
dependency) for unions, intersections and differences of rotated boxes. In a stress run
of 1800 random cases, including grid-aligned boxes with coincident faces, every result
agreed except the non-manifold unions above.

## Plan

1. Planar solids with booleans and meshes (this stage).
2. Analytic surfaces: extrude and revolve arcs; cylinders, cones, spheres and tori;
   intersections with CGA3D (circles from plane–sphere meets).
3. Fillets, chamfers and shells with Lie sphere geometry in 3D: offsets as Laguerre
   transformations and Dupin cyclides as blend surfaces.
4. A feature history with persistent naming, sketches from Sketch2D on faces, STEP export.
