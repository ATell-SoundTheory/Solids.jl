"""
    Solids

A solid modelling kernel with a boundary representation (B-rep) built on geometric
algebra. Solids are bounded by planar faces whose supporting planes, intersection lines
and rigid motions are PGA3D objects from CliffordGeometry.jl; booleans (`∪`, `∩`,
`setdiff`) split faces along plane–plane meets and classify the pieces.

This is the first, plane-only stage of the kernel (polyhedral solids).
"""
module Solids

using LinearAlgebra
using CliffordGeometry
const PGA = CliffordGeometry.PGA3D

export Solid, Face, PGA
export Surface, PlaneSurface, CylinderSurface, SphereSurface, Circle3, Coedge, surface, axis
export box, prism, cylinder, sphere, extrude, segment2d, arc2d, circle2d
export faces, nfaces, nvertices, nedges, plane, loops, points
export volume, area, centroid, boundingbox, shells, nsolids, euler_characteristic, genus, check
export transform, translate, rotate, mirror
export triangulate, write_stl

include("geometry.jl")
include("surfaces.jl")
include("curves2d.jl")
include("solid.jl")
include("earcut.jl")
include("primitives.jl")
include("boolean.jl")
include("sphere.jl")
include("mesh.jl")

end
