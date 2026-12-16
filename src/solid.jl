# The boundary representation: vertices, circles, and faces on surfaces bounded by loops
# of coedges (directed segments and circular arcs).

"""
    Circle3(c, n, r)
    Circle3(c, n, r, e1, r2)

A circle in space: center `c`, unit normal `n` and radius `r`; or an ellipse with the
semi-axis `r` along the unit vector `e1 ⟂ n` and `r2` along `n × e1`. Points are
`c + r cos t e1 + r2 sin t (n × e1)`, and arcs run counterclockwise about `n` (or about
`-n`, see [`Coedge`](@ref)).
"""
abstract type _Curve3 end

struct Circle3 <: _Curve3
    c::V3
    n::V3
    r::Float64
    e1::V3
    r2::Float64
end
Circle3(c::V3, n::V3, r::Real) = Circle3(c, n, Float64(r), _perp(n), Float64(r))
_isellipse(C::Circle3) = C.r2 != C.r
# the same curve with the normal n (±C.n): the parameter runs the other way if flipped
_withnormal(C::Circle3, n::V3) = _isellipse(C) ? Circle3(C.c, n, C.r, C.e1, C.r2) : Circle3(C.c, n, C.r)
# the curve moved by a map of points and directions
# (mirrors flip the normal: the reversed loops run counterclockwise about it again)
function _movecurve(C::Circle3, P, D, flip::Bool)
    n = _mul(_unit(D(C.n)), flip ? -1 : 1)
    _isellipse(C) ? Circle3(P(C.c), n, C.r, _unit(D(C.e1)), C.r2) : Circle3(P(C.c), n, C.r)
end
_reversed(C::Circle3) = _withnormal(C, _mul(C.n, -1))
# whether p lies on the curve (within tol)
function _oncurve(C::Circle3, p::V3, tol)
    d = _sub(p, C.c)
    abs(_dot(d, C.n)) <= tol || return false
    _isellipse(C) || return abs(_norm(d) - C.r) <= tol
    e1, e2 = _circleframe(C)
    abs(hypot(_dot(d, e1) / C.r, _dot(d, e2) / C.r2) - 1) * min(C.r, C.r2) <= tol
end

"""
    Coedge(a, b, k)

A directed edge of a loop from vertex `a` to vertex `b`: a straight segment if `k == 0`,
otherwise an arc of circle `abs(k)` running counterclockwise about `sign(k)` times its
normal (a full circle if `a == b`). Its reverse is `Coedge(b, a, -k)`.
"""
struct Coedge
    a::Int
    b::Int
    k::Int
end
Base.reverse(e::Coedge) = Coedge(e.b, e.a, -e.k)

"""
    Face

A face of a [`Solid`](@ref): a [`Surface`](@ref) whose normal points out of the solid,
and boundary loops of [`Coedge`](@ref)s, the outer loop first (counterclockwise seen from
outside) followed by the holes.
"""
struct Face
    surface::Surface
    loops::Vector{Vector{Coedge}}
    name::String
end
Face(S::Surface, loops) = Face(S, loops, "")


"""
    Solid(vertices, circles, faces)
    Solid(polygons)

A solid bounded by faces on planes and cylinders. The second form builds a polyhedron
from faces given as vectors of loops of points (outer loop first, counterclockwise seen
from outside), merging coincident points.

Each coedge must be matched by its reverse in another loop (or as a seam in the same
loop) for the solid to be closed, see [`check`](@ref).
"""
struct Solid
    vertices::Vector{V3}
    circles::Vector{_Curve3}
    faces::Vector{Face}
end

Solid() = Solid(V3[], _Curve3[], Face[])

"""
    facename(f::Face) -> String
    facenames(s) -> Vector{String}
    faces(s, name) -> Vector{Face}

Faces carry persistent names: given by the primitive or feature that made them (`"+x"`,
`"top"`, `"side"`, `"side:3"`, prefixed by the feature in a [`Model`](@ref)) and kept by
booleans and motions. A face split by a boolean leaves several faces with its name.
"""
facename(f::Face) = f.name
facenames(s::Solid) = unique!([f.name for f in s.faces])
faces(s::Solid, name::AbstractString) = [f for f in s.faces if f.name == name]
"""
    edgename(s, e::Coedge) -> String
    edgenames(s) -> Vector{String}
    edges(s, name) -> Vector{Coedge}

Edges are named after the two faces they separate, sorted and joined by `|`
(`"Base:+z|Hole:side"`); `edges` returns one coedge per edge.
"""
function edgename(s::Solid, e::Coedge)
    d = _directed(s)
    join(sort([s.faces[d[e]].name, s.faces[get(d, reverse(e), d[e])].name]), "|")
end
_edgelist(s::Solid) = unique!([(e.a, e.b, e.k) <= (e.b, e.a, -e.k) ? e : reverse(e) for f in s.faces for l in f.loops for e in l])
function edgenames(s::Solid)
    d = _directed(s)
    sort!(unique!([join(sort([s.faces[d[e]].name, s.faces[get(d, reverse(e), d[e])].name]), "|") for e in _edgelist(s)]))
end
edges(s::Solid, name::AbstractString) = [e for e in _edgelist(s) if edgename(s, e) == name]

# the solid with face names mapped (names not in the map are kept)
_rename(s::Solid, m::AbstractDict) = Solid(s.vertices, s.circles, [Face(f.surface, f.loops, get(m, f.name, f.name)) for f in s.faces])
_prefixed(s::Solid, p::AbstractString) = Solid(s.vertices, s.circles, [Face(f.surface, f.loops, isempty(f.name) ? p : "$p:$(f.name)") for f in s.faces])

function Solid(polygons::AbstractVector; tol = nothing, names = nothing)
    pts = [_v3(p) for poly in polygons for loop in poly for p in loop]
    tol = something(tol, _tol(pts))
    ix = _PointIndex{V3}(tol)
    faces = Face[]
    for (k, poly) in enumerate(polygons)
        lps = [_dedup([get!(ix, _v3(p)) for p in loop]) for loop in poly]
        filter!(l -> length(l) >= 3, lps)
        isempty(lps) && continue
        n = _newell([ix.pts[i] for i in lps[1]])
        _norm(n) > 0 || continue
        push!(faces, Face(PlaneSurface(_plane(n, ix.pts[lps[1][1]])), [_segloop(l) for l in lps], names === nothing ? "" : names[k]))
    end
    Solid(ix.pts, Circle3[], faces)
end
_segloop(l::Vector{Int}) = [Coedge(l[i], l[mod1(i + 1, length(l))], 0) for i in eachindex(l)]

function _dedup(l::Vector{Int})
    out = Int[]
    for i in l
        (isempty(out) || out[end] != i) && push!(out, i)
    end
    while length(out) > 1 && out[1] == out[end]
        pop!(out)
    end
    out
end

_extent(pts) = isempty(pts) ? 1.0 : max(1.0, maximum(p -> maximum(abs, p), pts))
_tol(pts) = 1e-9 * _extent(pts)
_tol(s::Solid) = _tol(s.vertices)

Base.isempty(s::Solid) = isempty(s.faces)
faces(s::Solid) = s.faces
nfaces(s::Solid) = length(s.faces)
nvertices(s::Solid) = length(unique(i for f in s.faces for l in f.loops for e in l for i in (e.a, e.b)))
nedges(s::Solid) = length(_directed(s)) ÷ 2
surface(f::Face) = f.surface
plane(f::Face) = f.surface isa PlaneSurface ? f.surface.plane : throw(ArgumentError("the face is not planar"))

function Base.show(io::IO, s::Solid)
    isempty(s) && return print(io, "Solid(empty)")
    print(io, "Solid(", nfaces(s), " faces, ", nedges(s), " edges, ", nvertices(s), " vertices")
    ns = length(shells(s))
    ns > 1 && print(io, ", ", ns, " shells")
    print(io, ")")
end

# --- circles and arcs ----------------------------------------------------------------------

_circle(s::Solid, e::Coedge) = s.circles[abs(e.k)]
_arcnormal(s::Solid, e::Coedge) = _mul(_circle(s, e).n, sign(e.k))
# the curve of a coedge, oriented so that its parameter runs from e.a to e.b
function _oriented(s::Solid, e::Coedge)
    C = _circle(s, e)
    C isa Circle3 ? _withnormal(C, _arcnormal(s, e)) : e.k > 0 ? C : _reversed(C)
end
_circleframe(C::Circle3) = (C.e1, _cross(C.n, C.e1))
_cangle(C::Circle3, p::V3) = ((e1, e2) = _circleframe(C); d = _sub(p, C.c); atan(_dot(d, e2) / C.r2, _dot(d, e1) / C.r))
_cpoint(C::Circle3, θ) = ((e1, e2) = _circleframe(C); _add(C.c, _add(_mul(e1, C.r * cos(θ)), _mul(e2, C.r2 * sin(θ)))))

# the sweep (> 0) of an arc coedge about its own normal
function _sweep(s::Solid, e::Coedge)
    e.a == e.b && return 2π
    C = _circle(s, e)
    mod(sign(e.k) * (_cangle(C, s.vertices[e.b]) - _cangle(C, s.vertices[e.a])), 2π)
end

# points along a coedge (without its end point); n per full turn for arcs
function _samples(s::Solid, e::Coedge, n = 64)
    e.k == 0 && return [s.vertices[e.a]]
    C = _circle(s, e)
    φ = _sweep(s, e)
    r = n isa Integer ? Inf : C isa Circle3 ? max(C.r, C.r2) : _curvrad(θ -> _cpoint(C, θ), _cangle(C, s.vertices[e.a]), _cangle(C, s.vertices[e.a]) + sign(e.k) * φ)
    m = max(1, ceil(Int, _turns(n, r) * φ / 2π))
    θ0 = _cangle(C, s.vertices[e.a])
    [k == 0 ? s.vertices[e.a] : _cpoint(C, θ0 + sign(e.k) * φ * k / m) for k in 0:m-1]
end

# --- faces in their 2D domain ------------------------------------------------------------

_frame(s::PlaneSurface) = _frame(s.plane)

# the loops of a face as pieces in its 2D domain: the plane's frame, or the unrolled cylinder
_loops2d(s::Solid, f::Face) = _loops2d(s, f, f.surface)
_loops2d(s::Solid, f::Face, S::PlaneSurface) = [_planeloop(s, S, l) for l in f.loops]
_loops2d(s::Solid, f::Face, S::_RevSurface) = _revloops(s, S, f.loops)

function _planeloop(s::Solid, S::PlaneSurface, l)
    fr = _frame(S)
    n = _normal(S.plane)
    map(l) do e
        a, b = _to2d(fr, s.vertices[e.a]), _to2d(fr, s.vertices[e.b])
        e.k == 0 && return _seg(a, b)
        C = _circle(s, e)
        if C isa Union{Traced3,Contact3,Nurbs3,OffsetCurve3}
            t0 = _cangle(C, s.vertices[e.a])
            q = _genpiece(_tr2(S, C), t0, t0 + sign(e.k) * _sweep(s, e))
            return Piece(a, b, q.c, q.r, q.φ, q.g)
        end
        if _isellipse(C)
            q = _ellpiece2d(fr, C, _cangle(C, s.vertices[e.a]), sign(e.k) * _sweep(s, e))
            return Piece(a, b, q.c, q.r, q.φ, q.g)
        end
        ccw = _dot(_arcnormal(s, e), n) > 0
        Piece(a, b, _to2d(fr, C.c), C.r, (ccw ? 1 : -1) * _sweep(s, e))
    end
end

# a circle about the axis of a surface of revolution (rather than a meridian circle)
_isparallel(S::_RevSurface, C::_Curve3, tol) = false
_isparallel(S::_RevSurface, C::Circle3, tol) = !_isellipse(C) && abs(abs(_dot(C.n, S.a)) - 1) < 1e-9 && _norm(_radial(S, C.c)) <= tol
_onaxis(S::_RevSurface, p::V3) = _norm(_radial(S, p)) <= 1e-9 * _uscale(S)

# Unroll loops on a surface of revolution by walking along them: meridians (segments, or
# arcs on tori) are vertical, parallels horizontal. At a cone's apex the walk moves along
# the degenerate parallel to the next meridian. Holes are shifted by whole turns into the
# range of the outer loop.
function _revloops(s::Solid, S::_RevSurface, loops)
    k_ = _uscale(S)
    T = 2π * k_
    out = Vector{Piece}[]
    for (k, l0) in enumerate(loops)
        i0 = findfirst(e -> !_onaxis(S, s.vertices[e.a]), l0)
        i0 === nothing && error("internal: a loop on the axis")
        l = circshift(l0, 1 - i0)
        p0 = s.vertices[l[1].a]
        u, v = S.sense * k_ * _theta(S, p0), _vpar(S, p0)
        pieces = Piece[]
        for (j, e) in enumerate(l)
            q = s.vertices[e.b]
            if e.k != 0 && _circle(s, e) isa Union{Quartic3,Traced3,Contact3,Nurbs3,OffsetCurve3}     # where cylinders cross, traced, or a fillet's
                C = _circle(s, e)
                t0 = _cangle(C, s.vertices[e.a])
                g = C isa Quartic3 ? _quart2(S, C) : _tr2(S, C)
                g = _shift(g, u - _q(g, t0)[1])
                p = _genpiece(g, t0, t0 + sign(e.k) * _sweep(s, e))
                u2, v2 = p.b[1], _vpar(S, s.vertices[e.b])
                push!(pieces, Piece((u, v), (u2, v2), p.c, p.r, p.φ, p.g))
            elseif e.k != 0 && _isellipse(_circle(s, e))      # a plane section of a cylinder
                C = _circle(s, e)
                t0 = _cangle(C, s.vertices[e.a])
                q = _ellsine(S, C, u, t0, t0 + sign(e.k) * _sweep(s, e))
                u2, v2 = q.b[1], _vpar(S, s.vertices[e.b])
                push!(pieces, Piece((u, v), (u2, v2), q.c, q.r, q.φ, q.g))
            elseif e.k != 0 && _isparallel(S, _circle(s, e), 1e-9 * k_)
                dθ = sign(_dot(_arcnormal(s, e), S.a)) * _sweep(s, e)
                u2, v2 = u + S.sense * k_ * dθ, v
                push!(pieces, _seg((u, v), (u2, v2)))
            else
                u2, v2 = u, _vpar(S, q)
                push!(pieces, _seg((u, v), (u2, v2)))
                if _onaxis(S, q)
                    nq = s.vertices[l[mod1(j + 1, length(l))].b]
                    un = S.sense * k_ * _theta(S, nq)
                    if v2 > v       # at the top, the loop runs back (to smaller u)
                        un += T * floor((u - un) / T - 1e-9)
                        un = u - un < 1e-9 * T ? un - T : un
                    else
                        un += T * ceil((u - un) / T + 1e-9)
                        un - u < 1e-9 * T && (un += T)
                    end
                    push!(pieces, _seg((u2, v2), (un, v2)))
                    u2 = un
                end
            end
            u, v = u2, v2
        end
        if k > 1
            lo, hi = extrema(p -> p.a[1], out[1])
            m = sum(p -> p.a[1], pieces) / length(pieces)
            shift = T * round(((lo + hi) / 2 - m) / T)
            pieces = [_shiftu(p, shift) for p in pieces]
        end
        push!(out, pieces)
    end
    out
end

# an ellipse arc in a plane's frame, from parameter t0 over the signed sweep φ
_dir2d((o, u, v), d::V3) = (_dot(d, u), _dot(d, v))
function _ellpiece2d(fr, C::Circle3, t0, φ)
    e1, e2 = _circleframe(C)
    _trigpiece(_to2d(fr, C.c), _mul(_dir2d(fr, e1), C.r), _mul(_dir2d(fr, e2), C.r2), (0.0, 0.0), t0, t0 + φ)
end
# An ellipse centered on a cylinder's axis, unrolled: θ is linear in the ellipse parameter
# (u = u0 at t0) and the height a sine curve.
function _ellsine(S::CylinderSurface, C::Circle3, u0, t0, t1)
    e1, e2 = _circleframe(C)
    E1, E2 = _mul(e1, C.r), _mul(e2, C.r2)
    σ = sign(_dot(_cross(E1, E2), S.a))
    l = S.sense * S.r * σ
    v0 = _height(S, C.c)
    _trigpiece((u0 - l * t0, v0), (0.0, C.r * _dot(e1, S.a)), (0.0, C.r2 * _dot(e2, S.a)), (l, 0.0), t0, t1)
end
_ellsine(S::_RevSurface, C, u0, t0, t1) = error("internal: an ellipse on a cone or torus")

_to3d(S::PlaneSurface, q::V2) = _to3d(_frame(S), q)
_to3d(S::_RevSurface, q::V2) = _revpoint(S, q[1], q[2])

# --- topology ----------------------------------------------------------------------------

function _directed(s::Solid)
    d = Dict{Coedge,Int}()
    for (k, f) in enumerate(s.faces), l in f.loops, e in l
        d[e] = k
    end
    d
end

"""
    shells(s) -> Vector{Vector{Int}}

The face indices of each connected shell (faces connected through shared edges).
"""
function shells(s::Solid)
    parent = collect(eachindex(s.faces))
    find(i) = parent[i] == i ? i : (parent[i] = find(parent[i]))
    d = _directed(s)
    for (e, k) in d
        j = get(d, reverse(e), 0)
        j > 0 && (parent[find(k)] = find(j))
    end
    groups = Dict{Int,Vector{Int}}()
    for k in eachindex(s.faces)
        push!(get!(groups, find(k), Int[]), k)
    end
    sort!(collect(values(groups)); by = first)
end

"""
    nsolids(s) -> Int

The number of separate solids in `s`. A solid with an internal cavity has two
[`shells`](@ref) but is one solid.
"""
nsolids

"""
    euler_characteristic(s) -> Int
    genus(s) -> Int

`V - E + F - H` with `H` the number of hole loops in faces (Euler–Poincaré), which is
`2(S - G)` for `S` shells of total genus `G`; `genus` returns `G`.
"""
euler_characteristic(s::Solid) = nvertices(s) - nedges(s) + nfaces(s) - sum(f -> length(f.loops) - 1, s.faces; init = 0)
genus(s::Solid) = (2 * length(shells(s)) - euler_characteristic(s)) ÷ 2

"""
    check(s; tol) -> Vector{String}

Problems that keep `s` from being a valid closed solid, or an empty vector: every coedge
must appear once and be matched by its reverse (closed, edge-manifold), the vertices and
arcs of each face must lie on its surface, and the Euler–Poincaré formula must hold.
"""
function check(s::Solid; tol = 1e3 * _tol(s))
    problems = String[]
    seen = Dict{Coedge,Int}()
    for f in s.faces, l in f.loops, e in l
        seen[e] = get(seen, e, 0) + 1
    end
    for (e, n) in seen
        n > 1 && push!(problems, "edge $(e.a)→$(e.b) is used $n times")
        haskey(seen, reverse(e)) || push!(problems, "edge $(e.a)→$(e.b) has no matching reverse edge")
    end
    for (k, f) in enumerate(s.faces)
        any(abs(_sdist(f.surface, p)) > tol for l in f.loops for e in l for p in _samples(s, e, 8)) &&
            push!(problems, "face $k does not lie on its surface")
        for l in f.loops, e in l
            e.k == 0 && continue
            C = _circle(s, e)
            any(v -> !_oncurve(C, s.vertices[v], tol), (e.a, e.b)) &&
                push!(problems, "arc $(e.a)→$(e.b) does not end on its circle")
        end
    end
    isempty(problems) && isodd(euler_characteristic(s)) && push!(problems, "odd Euler characteristic")
    problems
end
Base.isvalid(s::Solid) = isempty(check(s))

# --- measures ----------------------------------------------------------------------------

"""
    area(s) -> surface area
    volume(s) -> enclosed volume
    centroid(s) -> center of mass (x, y, z)

Areas and volumes are exact for planar faces (circular segments), spheres (Gauss–Bonnet)
and surfaces of revolution (Green's theorem in the unrolled domain, with closed-form
integrals around the axis and Gauss quadrature along meridians, exact to rounding); the
centroid is computed from a fine mesh.
"""
area(s::Solid) = sum(f -> _facearea(s, f), s.faces; init = 0.0)
_facearea(s::Solid, f::Face) = _facearea(s, f, f.surface)
# the domain of a plane is isometric
_facearea(s::Solid, f::Face, ::PlaneSurface) = sum(_area2, _loops2d(s, f); init = 0.0)
# on a surface of revolution dA = ρ(v)/k du dv; with ∂P/∂u = ρ/k, ∫∫ dA = ∮ P dv
_facearea(s::Solid, f::Face, S::_RevSurface) = _revgreen((u, v) -> u * _meridian(S, v)[1] / _uscale(S), _loops2d(s, f))

volume(s::Solid) = _volume(s, s.faces)

# the number of separate solids: shells enclosing positive volume (cavities are shells
# with negative volume inside another solid)
nsolids(s::Solid) = count(sh -> _volume(s, s.faces[sh]) > 0, shells(s))

# divergence theorem: V = 1/3 ∑ ∫ x·n dA over the faces
_volume(s::Solid, fs) = sum(f -> _facevolume(s, f, f.surface), fs; init = 0.0)
_facevolume(s::Solid, f::Face, S::PlaneSurface) = -_offset(S.plane) * _facearea(s, f) / 3
function _facevolume(s::Solid, f::Face, S::_RevSurface)
    # x·n = sense ((c·e_ρ(θ) + ρ) m_ρ + (c·a + h) m_h) with the meridian normal m, and
    # dA = ρ/k du dv: P(u, v) = ∫ x·n ρ/k du in closed form, then ∫∫ = ∮ P dv
    k = _uscale(S)
    c1, c2, ca = _dot(S.c, S.e1), _dot(S.c, _e2(S)), _dot(S.c, S.a)
    function P(u, v)
        (ρ, h), (mρ, mh) = _meridian(S, v), _mnormal(S, v)
        θ = S.sense * u / k
        mρ * ρ * (c1 * sin(θ) - c2 * cos(θ)) + S.sense * u / k * ((ca + h) * mh + ρ * mρ) * ρ
    end
    _revgreen(P, _loops2d(s, f)) / 3
end

# ∮ P dv over the loops (composite Gauss on each piece)
_revgreen(P, lps) = sum(lps; init = 0.0) do l
    sum(l; init = 0.0) do p
        if _isgen(p)
            return p.φ * _gaussconv(0.0, 1.0, max(8, ceil(Int, abs(p.φ) / (π / 8)))) do t
                τ = _tof(p, t)
                x = _q(p.g, τ)
                P(x[1], x[2]) * _dq(p.g, τ)[2]
            end
        end
        dv = p.b[2] - p.a[2]
        dv == 0 ? 0.0 : dv * _gaussn(t -> P(p.a[1] + t * (p.b[1] - p.a[1]), p.a[2] + t * dv), 0.0, 1.0, 8)
    end
end
_gaussn(f, a, b, n) = sum(k -> _gauss(f, a + (b - a) * (k - 1) / n, a + (b - a) * k / n), 1:n)
# composite Gauss doubling the subintervals until two results agree
function _gaussconv(f, a, b, n = 8)
    I = _gaussn(f, a, b, n)
    while n < 4096
        n *= 2
        J = _gaussn(f, a, b, n)
        abs(J - I) <= 1e-13 * (1 + abs(J)) && return J
        I = J
    end
    I
end

# 5-point Gauss–Legendre quadrature on [a, b]
const _GX = (-0.906179845938664, -0.538469310105683, 0.0, 0.538469310105683, 0.906179845938664)
const _GW = (0.236926885056189, 0.478628670499366, 0.568888888888889, 0.478628670499366, 0.236926885056189)
_gauss(f, a, b) = (b - a) / 2 * sum(w * f((a + b) / 2 + (b - a) / 2 * x) for (x, w) in zip(_GX, _GW))

function centroid(s::Solid)
    pts, tris = triangulate(s; n = 96)
    v, c = 0.0, (0.0, 0.0, 0.0)
    for (i, j, k) in tris
        p, q, r = pts[i], pts[j], pts[k]
        w = _dot(p, _cross(q, r)) / 6
        v += w
        c = _add(c, _mul(_add(p, _add(q, r)), w / 4))
    end
    _mul(c, 1 / v)
end

"""
    boundingbox(s) -> ((xmin, ymin, zmin), (xmax, ymax, zmax))
"""
function boundingbox(s::Solid)
    ps = [p for f in s.faces for l in f.loops for e in l for p in _samples(s, e, 256)]
    # spheres bulge beyond their boundaries: add their extreme points that lie on the face
    for f in s.faces
        # a fillet's tube is within its radius of its spine
        if f.surface isa PipeSurface
            S = f.surface
            for x in S.sp.ps, k in 1:3, σ in (-1.0, 1.0)
                push!(ps, _pworld(S, _add(x, ntuple(j -> j == k ? σ * S.r : 0.0, 3))))
            end
            continue
        end
        # tubes and lofts' patches bulge beyond their edges: add mesh points
        if f.surface isa Union{TorusSurface,NurbsSurface,NurbsOffset}
            ix = _PointIndex{V3}(1e-9)
            _mesh!(NTuple{3,Int}[], ix, s, f, f.surface, _loops2d(s, f), f.surface isa TorusSurface ? 128 : 48)
            append!(ps, ix.pts)
        end
        f.surface isa SphereSurface || continue
        S = f.surface
        l2 = _loops2d(s, f)
        for k in 1:3, σ in (-1, 1)
            p = _add(S.c, ntuple(j -> j == k ? σ * S.r : 0.0, 3))
            _norm(_sub(p, _add(S.c, _mul(S.d, S.r)))) < 1e-9 * S.r && continue     # the pole
            _locate(_proj(S, p), l2, 1e-9 * S.r) == :outside || push!(ps, p)
        end
    end
    isempty(ps) && return ((0.0, 0.0, 0.0), (0.0, 0.0, 0.0))
    (ntuple(k -> minimum(p -> p[k], ps), 3), ntuple(k -> maximum(p -> p[k], ps), 3))
end

"""
    loops(s, f::Face) -> loops of points (arcs sampled)
    points(s, f::Face) -> the points of the outer loop
"""
loops(s::Solid, f::Face) = [reduce(vcat, (_samples(s, e) for e in l)) for l in f.loops]
points(s::Solid, f::Face) = loops(s, f)[1]

# --- rigid motions and reflections --------------------------------------------------------

"""
    transform(s, M::PGA3D.Motor) -> Solid
    M(s)

Move a solid by a PGA3D motor (any composition of rotations and translations): vertices,
circles and surfaces are transformed by the sandwich product.
"""
function transform(s::Solid, M::PGA.Motor)
    Solid([_move(M, p) for p in s.vertices], _Curve3[_movecurve(C, p -> _move(M, p), d -> _dir(M, d), false) for C in s.circles],
          [Face(_transform(f.surface, M), f.loops, f.name) for f in s.faces])
end
(M::PGA.Motor)(s::Solid) = transform(s, M)

"""
    translate(s, dx, dy, dz)
    rotate(s, axis::PGA3D.Line, θ)
    mirror(s, pl::PGA3D.Plane)

Translations and rotations are motors; a mirror image is the sandwich with the plane (a
reflection), which also reverses the loops so that faces keep facing outward.
"""
translate(s::Solid, dx, dy, dz) = transform(s, PGA.translation(dx, dy, dz))
rotate(s::Solid, axis::PGA.Line, θ) = transform(s, PGA.rotation(axis, θ))
function mirror(s::Solid, pl::PGA.Plane)
    # a reflection turns counterclockwise arcs clockwise: the reversed loops run
    # counterclockwise again about the negated reflected circle normals
    Solid([_move(pl, p) for p in s.vertices], _Curve3[_movecurve(C, p -> _move(pl, p), d -> _dir(pl, d), true) for C in s.circles],
          [Face(_reflect(f.surface, pl), [reverse!([reverse(e) for e in l]) for l in f.loops], f.name) for f in s.faces])
end
