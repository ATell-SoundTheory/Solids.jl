"""
    Solids

A solid modelling kernel with a boundary representation (B-rep) built on geometric
algebra. Faces lie on planes, cylinders, cones, spheres and tori; planes, axes, meets and
rigid motions are PGA3D and CGA3D objects from CliffordGeometry.jl. Booleans (`∪`, `∩`,
`setdiff`) split faces along the exact curves where surfaces meet and classify the pieces.
"""
module Solids

using LinearAlgebra
using CliffordGeometry
const PGA = CliffordGeometry.PGA3D

export Solid, Face, PGA
export Surface, PlaneSurface, CylinderSurface, ConeSurface, SphereSurface, TorusSurface, NurbsSurface, Circle3, Coedge, surface, axis
export box, prism, cylinder, sphere, cone, torus, extrude, revolve, sweep, loft, segment2d, arc2d, circle2d
export faces, nfaces, nvertices, nedges, plane, loops, points
export volume, area, centroid, boundingbox, shells, nsolids, euler_characteristic, genus, check
export transform, translate, rotate, mirror
export fillet, chamfer, hollow
export triangulate, facetriangles, facenormal, wireframe, write_stl, write_step
export facename, facenames, edgename, edgenames, edges, Model, Feature, param!, feature!, edit!, suppress!, remove!, rebuild!, apply!, body, bodies, placement

include("geometry.jl")
include("surfaces.jl")
include("revolved.jl")
include("curves2d.jl")
include("solid.jl")
include("earcut.jl")
include("primitives.jl")
include("boolean.jl")
include("quartic.jl")
include("sphere.jl")
include("pipe.jl")
include("nurbs.jl")
include("traced.jl")
include("revolve.jl")
include("fillet.jl")
include("chainfillet.jl")
include("cornerfillet.jl")
include("sweep.jl")
include("loft.jl")
include("mesh.jl")
include("model.jl")
include("step.jl")
include("shell.jl")
include("precompile.jl")

end
