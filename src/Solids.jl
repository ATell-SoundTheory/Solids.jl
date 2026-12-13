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
export box, prism
export faces, nfaces, nvertices, nedges, plane, loops, points
export volume, area, centroid, boundingbox, shells, euler_characteristic, genus, check
export transform, translate, rotate, mirror
export triangulate, write_stl

include("geometry.jl")
include("solid.jl")
include("earcut.jl")
include("planar.jl")
include("primitives.jl")
include("boolean.jl")
include("mesh.jl")

end
