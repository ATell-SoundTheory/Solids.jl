# Triangle meshes for display, centroids and STL export.

"""
    triangulate(s; n = 64, tol = 0) -> (points, triangles)

A triangle mesh of the boundary: `points` and index triples, counterclockwise seen from
outside. Arcs and curved surfaces are divided into `n` steps per full turn, or more if a
chord would stray further than `tol` from the curve (if `tol > 0`), so that large radii
look as smooth as small ones.
"""
function triangulate(s::Solid; n::Int = 64, tol::Real = 0)
    pts, tris, _ = facetriangles(s; n, tol)
    pts, tris
end

# the resolution of meshes: at least n steps per full turn, and chords within tol
struct _Res
    n::Int
    tol::Float64
end
_res(n, tol) = tol > 0 ? _Res(n, tol) : n
_turns(n::Integer, r) = n
function _turns(R::_Res, r)
    (isfinite(r) && r > R.tol / 2) || return R.n
    # (all but straight: no more steps than the turn's)
    a = acos(1 - R.tol / r)
    a > 0 ? clamp(ceil(Int, min(π / a, 4096.0)), R.n, 4096) : R.n
end
# a radius of curvature of a curve, from circles through its samples (the smallest)
function _curvrad(f, a = 0.0, b = 1.0; k = 16)
    q = [f(a + (b - a) * i / k) for i in 0:k]
    r = Inf
    for i in 2:k
        A, B, C = q[i-1], q[i], q[i+1]
        x, y, z = _norm(_sub(B, A)), _norm(_sub(C, B)), _norm(_sub(C, A))
        u = _sub(B, A)
        v = _sub(C, A)
        w = length(u) == 2 ? abs(u[1] * v[2] - u[2] * v[1]) : _norm(_cross(u, v))
        w > 0 && (r = min(r, x * y * z / 2w))
    end
    r
end

"""
    facetriangles(s; n = 64, tol = 0) -> (points, triangles, faceindex)
    wireframe(s; n = 64, tol = 0, seams = true) -> Vector{Tuple{String,Vector{NTuple{3,Float64}}}}

For viewers: the mesh of [`triangulate`](@ref) with the index of the face of each
triangle (into `s.faces`), and the edges as named polylines (see [`edgename`](@ref)).
Without `seams`, edges inside a smooth surface are left out: where a face meets itself
(the seam of a cylinder) or another face of the same surface (halves of a sphere).
"""
function facetriangles(s::Solid; n::Int = 64, tol::Real = 0)
    n = _res(n, tol)
    ix = _PointIndex{V3}(1e3 * _tol(s))
    tris = NTuple{3,Int}[]
    fidx = Int[]
    for (k, f) in enumerate(s.faces)
        m = length(tris)
        _mesh!(tris, ix, s, f, f.surface, _loops2d(s, f), n)
        append!(fidx, fill(k, length(tris) - m))
    end
    ix.pts, tris, fidx
end
function wireframe(s::Solid; n::Int = 64, tol::Real = 0, seams::Bool = true)
    n = _res(n, tol)
    es = seams ? _edgelist(s) : filter(e -> !_isseam(s, e), _edgelist(s))
    map(es) do e
        pts = _samples(s, e, n)
        push!(pts, s.vertices[e.b])
        (edgename(s, e), pts)
    end
end

"""
    facenormal(f::Face, p) -> (x, y, z)

The unit normal out of the solid at the point `p` of the face `f` (exact, from its
surface: for smooth shading of [`facetriangles`](@ref) meshes). It is undefined (`NaN`) at
singular points such as the apex of a cone.
"""
facenormal(f::Face, p) = _normal_at(f.surface, (Float64(p[1]), Float64(p[2]), Float64(p[3])))

# an edge within a surface: between a face and itself, or two faces on the same surface
function _isseam(s::Solid, e::Coedge)
    fs = [f for f in s.faces for l in f.loops for c in l if c == e || c == reverse(e)]
    length(fs) == 2 || return false
    fs[1] === fs[2] && return true
    _coincident(fs[1].surface, fs[2].surface, 1e3 * _tol(s)) == :same
end

_mesh!(tris, ix, s::Solid, f::Face, S::_RevSurface, lps, n) = _revmesh!(tris, ix, S, lps, n)
function _mesh!(tris, ix, s::Solid, f::Face, S::PlaneSurface, lps, n)
            pts = V2[]
            idx = Vector{Int}[]
            for l in lps
                ring = Int[]
                for p in l
                    m = _isarc(p) ? max(1, ceil(Int, _turns(n, p.r) * abs(p.φ) / 2π)) :
                        _isgen(p) ? max(1, ceil(Int, _turns(n, n isa _Res ? _curvrad(t -> _at(p, t)) : Inf) * abs(p.φ) / 2π)) : 1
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

# vertical strips of the unrolled surface, each cut into quads between its boundary pieces
# (and into rows where the meridian curves); triangles collapsed at an apex are dropped
function _revmesh!(tris, ix, S::_RevSurface, lps, n)
    # pieces monotone in u, so that each crosses a vertical line at most once
    pieces = [m for p in reduce(vcat, lps) for m in (_isgen(p) ? _gmonotone(p, 1) : Piece[p])]
    lo, hi = extrema(u for p in pieces for u in (p.a[1], p.b[1]))
    # steps for the largest radius of the face
    ρ = n isa _Res ? maximum(_meridian(S, v)[1] for p in pieces for v in (p.a[2], p.b[2], _at(p, 0.5)[2])) : Inf
    step = 2π * _uscale(S) / _turns(n, ρ)
    us = sort!(unique!([[u for p in pieces for u in (p.a[1], p.b[1])]; collect(range(lo, hi; length = max(2, ceil(Int, (hi - lo) / step) + 1)))]))
    vat(p, u) = _isgen(p) ? _vatu(p, u) : p.a[1] == p.b[1] ? p.a[2] : p.a[2] + (u - p.a[1]) / (p.b[1] - p.a[1]) * (p.b[2] - p.a[2])
    P(u, v) = get!(ix, _revpoint(S, u, v))
    tri!(a, b, c) = (a != b && b != c && a != c) && push!(tris, (a, b, c))
    vs = _vstep(S, _turns(n, S isa TorusSurface ? S.r : Inf))
    for k in 1:length(us)-1
        u0, u1 = us[k], us[k+1]
        u1 - u0 > 1e-12 * max(1.0, abs(u1)) || continue
        um = (u0 + u1) / 2
        cross = sort!([p for p in pieces if min(p.a[1], p.b[1]) < um < max(p.a[1], p.b[1])]; by = p -> vat(p, um))
        for j in 1:2:length(cross)-1
            l0, l1, h0, h1 = vat(cross[j], u0), vat(cross[j], u1), vat(cross[j+1], u0), vat(cross[j+1], u1)
            m = isfinite(vs) ? max(1, ceil(Int, max(h0 - l0, h1 - l1) / vs)) : 1
            for i in 1:m
                t0, t1 = (i - 1) / m, i / m
                a, b = P(u0, l0 + t0 * (h0 - l0)), P(u1, l1 + t0 * (h1 - l1))
                c, d = P(u1, l1 + t1 * (h1 - l1)), P(u0, l0 + t1 * (h0 - l0))
                tri!(a, b, c)
                tri!(a, c, d)
            end
        end
    end
end

# v where a u-monotone general piece crosses u (bisection)
function _vatu(p::Piece, u)
    lo, hi = 0.0, 1.0
    up = p.b[1] > p.a[1]
    for _ in 1:60
        m = (lo + hi) / 2
        (_at(p, m)[1] < u) == up ? (lo = m) : (hi = m)
    end
    _at(p, (lo + hi) / 2)[2]
end

"""
    write_stl(io_or_path, s; n = 64, tol = 0)

Write the boundary of `s` as an ASCII STL file (meshed as by [`triangulate`](@ref)).
"""
function write_stl(io::IO, s::Solid; name = "solid", n::Int = 64, tol::Real = 0)
    pts, tris = triangulate(s; n, tol)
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
