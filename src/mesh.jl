# Triangle meshes for display, centroids and STL export.

"""
    triangulate(s; n = 64) -> (points, triangles)

A triangle mesh of the boundary: `points` and index triples, counterclockwise seen from
outside. Arcs and cylinders are divided into `n` steps per full turn.
"""
function triangulate(s::Solid; n::Int = 64)
    ix = _PointIndex{V3}(1e3 * _tol(s))
    tris = NTuple{3,Int}[]
    for f in s.faces
        _mesh!(tris, ix, s, f, f.surface, _loops2d(s, f), n)
    end
    ix.pts, tris
end

_mesh!(tris, ix, s::Solid, f::Face, S::CylinderSurface, lps, n) = _cylmesh!(tris, ix, S, lps, n)
function _mesh!(tris, ix, s::Solid, f::Face, S::PlaneSurface, lps, n)
            pts = V2[]
            idx = Vector{Int}[]
            for l in lps
                ring = Int[]
                for p in l
                    m = _isarc(p) ? max(1, ceil(Int, n * abs(p.φ) / 2π)) : 1
                    for k in 0:m-1
                        push!(pts, _at(p, k / m))
                        push!(ring, length(pts))
                    end
                end
                push!(idx, ring)
            end
            g = [get!(ix, _to3d(S, q)) for q in pts]
            for (a, b, c) in _triangulate2d(pts, idx[1], idx[2:end])
                push!(tris, (g[a], g[b], g[c]))
            end
end

# vertical strips of the unrolled cylinder, each cut into quads between its boundary pieces
function _cylmesh!(tris, ix, S::CylinderSurface, lps, n)
    pieces = reduce(vcat, lps)
    lo, hi = extrema(u for p in pieces for u in (p.a[1], p.b[1]))
    step = 2π * S.r / n
    us = sort!(unique!([[u for p in pieces for u in (p.a[1], p.b[1])]; collect(range(lo, hi; length = max(2, ceil(Int, (hi - lo) / step) + 1)))]))
    vat(p, u) = p.a[1] == p.b[1] ? p.a[2] : p.a[2] + (u - p.a[1]) / (p.b[1] - p.a[1]) * (p.b[2] - p.a[2])
    P(u, v) = get!(ix, _cylpoint(S, u, v))
    for k in 1:length(us)-1
        u0, u1 = us[k], us[k+1]
        u1 - u0 > 1e-12 * max(1.0, abs(u1)) || continue
        um = (u0 + u1) / 2
        cross = sort!([p for p in pieces if min(p.a[1], p.b[1]) < um < max(p.a[1], p.b[1])]; by = p -> vat(p, um))
        for j in 1:2:length(cross)-1
            lo_, hi_ = cross[j], cross[j+1]
            a, b = P(u0, vat(lo_, u0)), P(u1, vat(lo_, u1))
            c, d = P(u1, vat(hi_, u1)), P(u0, vat(hi_, u0))
            push!(tris, (a, b, c), (a, c, d))
        end
    end
end

"""
    write_stl(io_or_path, s; n = 64)

Write the boundary of `s` as an ASCII STL file.
"""
function write_stl(io::IO, s::Solid; name = "solid", n::Int = 64)
    pts, tris = triangulate(s; n)
    println(io, "solid ", name)
    for (i, j, k) in tris
        nv = _cross(_sub(pts[j], pts[i]), _sub(pts[k], pts[i]))
        nv = _norm(nv) > 0 ? _unit(nv) : nv
        println(io, "  facet normal ", join(nv, " "))
        println(io, "    outer loop")
        for v in (i, j, k)
            println(io, "      vertex ", join(pts[v], " "))
        end
        println(io, "    endloop")
        println(io, "  endfacet")
    end
    println(io, "endsolid ", name)
    nothing
end
write_stl(path::AbstractString, s::Solid; kw...) = open(io -> write_stl(io, s; kw...), path, "w")
