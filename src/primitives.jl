# Solids from profiles.

"""
    prism(outer, height; holes = [], at = nothing) -> Solid

Extrude a polygon (`(x, y)` points, in either orientation) with optional polygonal
holes along `+z` by `height`. `at` is a PGA3D motor that places the result, e.g. a
workplane; by default the profile lies in the `xy` plane.
"""
function prism(outer, height::Real; holes = Vector{NTuple{2,Float64}}[], at::Union{Nothing,PGA.Motor} = nothing)
    height > 0 || throw(ArgumentError("height must be positive"))
    o = [(Float64(p[1]), Float64(p[2])) for p in outer]
    _area2(o) < 0 && reverse!(o)
    hs = [[(Float64(p[1]), Float64(p[2])) for p in h] for h in holes]
    for h in hs
        _area2(h) > 0 && reverse!(h)
    end
    b(p) = (p[1], p[2], 0.0)
    t(p) = (p[1], p[2], Float64(height))
    polys = Vector{Vector{V3}}[]
    push!(polys, [[reverse(b.(o))]; [reverse(b.(h)) for h in hs]])   # bottom, facing -z
    push!(polys, [[t.(o)]; [t.(h) for h in hs]])                     # top, facing +z
    for l in (o, hs...), i in eachindex(l)
        p, q = l[i], l[mod1(i + 1, length(l))]
        push!(polys, [[b(p), b(q), t(q), t(p)]])
    end
    s = Solid(polys)
    at === nothing ? s : transform(s, at)
end

"""
    box(lo, hi) -> Solid

The axis-aligned box with opposite corners `lo = (x0, y0, z0)` and `hi = (x1, y1, z1)`.
"""
function box(lo, hi)
    (x0, y0, z0), (x1, y1, z1) = _v3(lo), _v3(hi)
    (x1 > x0 && y1 > y0 && z1 > z0) || throw(ArgumentError("the box needs hi > lo in every coordinate"))
    prism([(x0, y0), (x1, y0), (x1, y1), (x0, y1)], z1 - z0; at = PGA.translation(0, 0, z0))
end
