# Spheres. Faces are split in the plane of a stereographic projection, which maps every
# circle on the sphere to a circle (or a line): the conformal model of the sphere, in
# which the plane and sphere meets of CGA3D stay circles.

const CGA = CliffordGeometry.CGA3D

"""
    SphereSurface(c, r, sense, d)

A face on the sphere around `c` with radius `r`; `sense = +1` with the solid inside
(normals pointing away from the center), `-1` for a spherical cavity. The face is mapped
to the plane by the stereographic projection from the pole `c + r d` (a unit vector
`d`), which must not lie on the face: circles on the sphere become circles or lines.
"""
struct SphereSurface <: Surface
    c::V3
    r::Float64
    sense::Int
    d::V3
end

_flip(S::SphereSurface) = SphereSurface(S.c, S.r, -S.sense, S.d)
_sdist(S::SphereSurface, p::V3) = S.sense * (_norm(_sub(p, S.c)) - S.r)
_normal_at(S::SphereSurface, p::V3) = _mul(_unit(_sub(p, S.c)), S.sense)
function _coincident(P::SphereSurface, Q::SphereSurface, tol)
    _norm(_sub(P.c, Q.c)) <= tol && abs(P.r - Q.r) <= tol || return nothing
    P.sense == Q.sense ? :same : :opposite
end
_transform(S::SphereSurface, M::PGA.Motor) = SphereSurface(_move(M, S.c), S.r, S.sense, _unit(_dir(M, S.d)))
_reflect(S::SphereSurface, pl::PGA.Plane) = SphereSurface(_move(pl, S.c), S.r, S.sense, _unit(_dir(pl, S.d)))

function _rayhits(S::SphereSurface, p::V3, d::V3)
    w = _sub(p, S.c)
    B, C = 2 * _dot(w, d), _dot(w, w) - S.r^2
    disc = B^2 - 4C
    disc < 0 && return Float64[]
    disc < 1e-14 * max(1.0, B^2) && return [NaN]     # grazing: retry with another ray
    q = sqrt(disc)
    [(-B - q) / 2, (-B + q) / 2]
end

# --- the stereographic domain ------------------------------------------------------------

# a frame of the projection plane in which faces stay counterclockwise seen from outside
_sframe(S::SphereSurface) = (e1 = _perp(S.d); (e1, _mul(_cross(e1, S.d), S.sense)))

function _proj(S::SphereSurface, X::V3)
    x = _mul(_sub(X, S.c), 1 / S.r)
    t = _dot(x, S.d)
    y = _mul(_sub(x, _mul(S.d, t)), 1 / (1 - t))
    e1, e2 = _sframe(S)
    (S.r * _dot(y, e1), S.r * _dot(y, e2))
end
function _to3d(S::SphereSurface, q::V2)
    e1, e2 = _sframe(S)
    Y = (q[1] / S.r, q[2] / S.r)
    s = Y[1]^2 + Y[2]^2
    v = _mul(_add(_mul(_add(_mul(e1, Y[1]), _mul(e2, Y[2])), 2), _mul(S.d, s - 1)), 1 / (s + 1))
    _add(S.c, _mul(v, S.r))
end

# The image of an arc of the 3D circle C from a through m to b: the circle (or line) through
# the images of three points spread over C, not just of the arc's own points, which are
# close together on short arcs.
function _arcproj(S::SphereSurface, C::Circle3, a::V2, m::V2, b::V2)
    q1, q2, q3 = (_proj(S, _cpoint(C, θ)) for θ in (0.0, 2π / 3, 4π / 3))
    w = _wedge(_sub(q2, q1), _sub(q3, q2))
    scale = max(_dot(_sub(q2, q1), _sub(q2, q1)), _dot(_sub(q3, q2), _sub(q3, q2)), _dot(_sub(q1, q3), _sub(q1, q3)))
    (!isfinite(w) || abs(w) <= 1e-12 * scale) && return _seg(a, b)
    c = _circumcenter(q1, q2, q3)
    θa, θm, θb = _ang(c, a), _ang(c, m), _ang(c, b)
    ccw = mod(θb - θa, 2π)
    φ = mod(θm - θa, 2π) < ccw ? ccw : -mod(θa - θb, 2π)
    Piece(a, b, c, (_norm(_sub(a, c)) + _norm(_sub(b, c))) / 2, φ)
end
# the full circle through three points, starting and ending at the first
function _circle3pts(p1::V2, p2::V2, p3::V2)
    c = _circumcenter(p1, p2, p3)
    Piece(p1, p1, c, _norm(_sub(p1, c)), _wedge(_sub(p2, p1), _sub(p3, p2)) > 0 ? 2π : -2π)
end
function _circumcenter(a::V2, b::V2, c::V2)
    d = 2 * (a[1] * (b[2] - c[2]) + b[1] * (c[2] - a[2]) + c[1] * (a[2] - b[2]))
    sa, sb, sc = _dot(a, a), _dot(b, b), _dot(c, c)
    ((sa * (b[2] - c[2]) + sb * (c[2] - a[2]) + sc * (a[2] - b[2])) / d,
     (sa * (c[1] - b[1]) + sb * (a[1] - c[1]) + sc * (b[1] - a[1])) / d)
end

# the circle in space through three points, oriented so that p1 → p2 → p3 runs
# counterclockwise about its normal
function _circle3(p1::V3, p2::V3, p3::V3)
    a, b = _sub(p1, p3), _sub(p2, p3)
    axb = _cross(a, b)
    c = _add(p3, _mul(_cross(_sub(_mul(b, _dot(a, a)), _mul(a, _dot(b, b))), axb), 1 / (2 * _dot(axb, axb))))
    Circle3(c, _unit(_cross(_sub(p2, p1), _sub(p3, p2))), _norm(_sub(p1, c)))
end

# a point on an arc coedge at fraction t of its sweep
function _arcat(s::Solid, e::Coedge, t)
    C = _circle(s, e)
    _cpoint(C, _cangle(C, s.vertices[e.a]) + sign(e.k) * _sweep(s, e) * t)
end

function _loops2d(s::Solid, f::Face, S::SphereSurface)
    map(f.loops) do l
        map(l) do e
            e.k == 0 && error("internal: a straight edge on a sphere")
            C = _circle(s, e)
            if C isa Union{Traced3,Contact3,Nurbs3,OffsetCurve3}
                t0 = _cangle(C, s.vertices[e.a])
                q = _genpiece(_tr2(S, C), t0, t0 + sign(e.k) * _sweep(s, e))
                return Piece(_proj(S, s.vertices[e.a]), _proj(S, s.vertices[e.b]), q.c, q.r, q.φ, q.g)
            end
            if e.a == e.b
                _circle3pts((_proj(S, _arcat(s, e, t)) for t in (0.0, 1 / 3, 2 / 3))...)
            else
                _arcproj(S, _circle(s, e), _proj(S, s.vertices[e.a]), _proj(S, _arcat(s, e, 0.5)), _proj(S, s.vertices[e.b]))
            end
        end
    end
end

# --- measures ----------------------------------------------------------------------------

# Gauss–Bonnet: A / r² + ∑ ∫ κ_g ds + ∑ (exterior angles) = 2π χ, with χ = 1 - holes
function _facearea(s::Solid, f::Face, S::SphereSurface)
    any(e -> _circle(s, e) isa Union{Traced3,Contact3,Nurbs3,OffsetCurve3}, (e for l in f.loops for e in l if e.k != 0)) && return _sphgreen(S, _loops2d(s, f))
    total = 0.0
    tangent(e, X) = (C = _circle(s, e); _unit(_cross(_arcnormal(s, e), _sub(X, C.c))))
    for l in f.loops, (i, e) in enumerate(l)
        C = _circle(s, e)
        X = s.vertices[e.a]
        κg = _dot(_mul(_sub(C.c, X), 1 / C.r^2), _cross(_normal_at(S, X), tangent(e, X)))
        total += κg * C.r * _sweep(s, e)
        g = l[mod1(i + 1, length(l))]
        Y = s.vertices[e.b]
        tin, tout = tangent(e, Y), tangent(g, Y)
        total += atan(_dot(_normal_at(S, Y), _cross(tin, tout)), _dot(tin, tout))
    end
    S.r^2 * (2π * (2 - length(f.loops)) - total)
end

# divergence theorem: ∫ x·n dA = c·∫ n dA + sense r A, with the vector area
# ∫ n dA = ½ ∮ x × dx along the boundary arcs
function _facevolume(s::Solid, f::Face, S::SphereSurface)
    va = (0.0, 0.0, 0.0)
    for l in f.loops, e in l
        C = _circle(s, e)
        if C isa Union{Traced3,Contact3,Nurbs3,OffsetCurve3}        # ½∫ x × x' dt along the curve
            t0 = _cangle(C, s.vertices[e.a])
            φ = sign(e.k) * _sweep(s, e)
            function xd(u)
                t, h = t0 + φ * u, 1e-3
                a2, a1, b1, b2 = (_cpoint(C, t + k * h) for k in (2, 1, -1, -2))
                d = _mul(_sub(_mul(_sub(a1, b1), 8), _sub(a2, b2)), 1 / 12h)
                _mul(_cross(_cpoint(C, t), d), φ / 2)
            end
            n = max(8, ceil(Int, abs(φ) / (π / 8)))
            va = _add(va, ntuple(k -> _gaussconv(u -> xd(u)[k], 0.0, 1.0, n), 3))
            continue
        end
        m = _arcnormal(s, e)
        u = _mul(_sub(s.vertices[e.a], C.c), 1 / C.r)
        ue = _mul(_sub(s.vertices[e.b], C.c), 1 / C.r)
        va = _add(va, _mul(_add(_mul(_cross(C.c, _sub(ue, u)), C.r), _mul(m, C.r^2 * _sweep(s, e))), 0.5))
    end
    (_dot(S.c, va) + S.sense * S.r * _facearea(s, f, S)) / 3
end

# Green's theorem in the projection plane: dA = λ² dq with λ² = 4r⁴/(r² + |q|²)², and
# ∫₀^x λ² dq₁ in closed form (a² = r² + q₂²)
function _sphgreen(S::SphereSurface, lps)
    r4 = S.r^4
    function P(q)
        a2 = S.r^2 + q[2]^2
        a = sqrt(a2)
        4r4 * (q[1] / (2a2 * (a2 + q[1]^2)) + atan(q[1] / a) / (2a2 * a))
    end
    sum(lps; init = 0.0) do l
        sum(l; init = 0.0) do p
            _gaussconv(0.0, 1.0, max(8, ceil(Int, abs(p.φ) / (π / 8)))) do u
                P(_at(p, u)) * _dpiece(p, u)[2]
            end
        end
    end
end
# the derivative of a piece by its fraction
function _dpiece(p::Piece, u)
    _isgen(p) && return _mul(_dq(p.g, _tof(p, u)), p.φ)
    _isarc(p) || return _sub(p.b, p.a)
    θ = _θa(p) + p.φ * u
    (-p.r * sin(θ) * p.φ, p.r * cos(θ) * p.φ)
end

# --- meshes ------------------------------------------------------------------------------

# A Delaunay mesh in the projection plane of boundary samples and a jittered grid of
# interior points (earcut's long slivers would cut through the sphere). The projection
# stretches lengths by at most 2, so a grid step of half a mesh step keeps triangles small
# on the sphere; the boundary is sampled four times finer, so that no interior point lies
# in the circle on a boundary edge and the boundary edges are Delaunay edges.
function _mesh!(tris, ix, s::Solid, f::Face, S::SphereSurface, lps, n)
    step = 2π * S.r / _turns(n, S.r)
    g = step / 2
    pts = V2[]
    for l in lps, p in l
        qs = [_to3d(S, _at(p, k / 16)) for k in 0:16]
        len = sum(k -> _norm(_sub(qs[k+1], qs[k])), 1:16)       # length on the sphere
        m = max(2, ceil(Int, 4 * len / step))
        append!(pts, (_at(p, k / m) for k in 0:m-1))
    end
    (x0, x1), (y0, y1) = extrema(q -> q[1], pts), extrema(q -> q[2], pts)
    tol = 1e-9 * S.r
    pieces = [p for l in lps for p in l]
    for (i, x) in enumerate(x0+g/3:g:x1), (j, y) in enumerate(y0+g/7:g:y1)
        # a deterministic jitter keeps the points out of exact rows
        q = (x + 0.3g * (mod(0.6180339887 * (7i + 13j), 1) - 0.5), y + 0.3g * (mod(0.4142135623 * (11i + 5j), 1) - 0.5))
        _locate(q, lps, tol) == :inside && minimum(p -> _pdist(q, p), pieces) > 0.6g && push!(pts, q)
    end
    gi = [get!(ix, _to3d(S, q)) for q in pts]
    for (a, b, c) in _delaunay(pts)
        m = _mul(_add(pts[a], _add(pts[b], pts[c])), 1 / 3)
        _locate(m, lps, tol) == :inside && push!(tris, (gi[a], gi[b], gi[c]))
    end
end

# Delaunay triangulation (Bowyer–Watson), counterclockwise triangles. The boundary samples
# of a face are cocircular, so roundoff can make the cavity of in-circle triangles not
# star-shaped; triangles are dropped from it until every cavity edge sees the new point
# counterclockwise.
function _delaunay(pts::Vector{V2})
    (x0, x1), (y0, y1) = extrema(q -> q[1], pts), extrema(q -> q[2], pts)
    d = max(x1 - x0, y1 - y0, 1e-12)
    cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
    P = [pts; (cx - 20d, cy - 10d); (cx + 20d, cy - 10d); (cx, cy + 20d)]
    N = length(pts)
    circ(t) = (o = _circumcenter(P[t[1]], P[t[2]], P[t[3]]); (o, _dot(_sub(P[t[1]], o), _sub(P[t[1]], o))))
    orient(a, b, q) = _wedge(_sub(P[b], P[a]), _sub(q, P[a]))
    T = [(N + 1, N + 2, N + 3)]
    C = [circ(T[1])]
    alive = [true]
    edges(t) = ((t[1], t[2]), (t[2], t[3]), (t[3], t[1]))
    for i in 1:N
        q = P[i]
        bad = Set(k for k in eachindex(T) if alive[k] && _dot(_sub(q, C[k][1]), _sub(q, C[k][1])) < C[k][2])
        while true
            owner = Dict{Tuple{Int,Int},Int}()
            seen = Dict{Tuple{Int,Int},Int}()
            for k in bad, (a, b) in edges(T[k])
                seen[minmax(a, b)] = get(seen, minmax(a, b), 0) + 1
                owner[(a, b)] = k
            end
            rim = [(e, k) for (e, k) in owner if seen[minmax(e...)] == 1]
            drop = [k for ((a, b), k) in rim if orient(a, b, q) <= 0]
            if isempty(drop)
                for ((a, b), _) in rim
                    push!(T, (a, b, i)); push!(C, circ((a, b, i))); push!(alive, true)
                end
                break
            end
            setdiff!(bad, drop)
            isempty(bad) && break      # q duplicates a point: skip it
        end
        for k in bad
            alive[k] = false
        end
    end
    [t for (t, a) in zip(T, alive) if a && all(<=(N), t)]
end

# --- primitives --------------------------------------------------------------------------

"""
    sphere(center, r) -> Solid

The sphere around `center = (x, y, z)` with radius `r`: two hemispheres meeting at the
equator (a circle about the `z` axis).
"""
function sphere(center, r::Real)
    r > 0 || throw(ArgumentError("radius must be positive"))
    c, r = _v3(center), Float64(r)
    z = (0.0, 0.0, 1.0)
    s = Solid([_add(c, (r, 0.0, 0.0))], [Circle3(c, z, r)],
              [Face(SphereSurface(c, r, 1, _mul(z, -1)), [[Coedge(1, 1, 1)]], "north"),    # seen from the south pole
               Face(SphereSurface(c, r, 1, z), [[Coedge(1, 1, -1)]], "south")])
    s
end

# --- choosing projection poles -------------------------------------------------------------

# A circle that passes near the pole of a face projects to a huge circle, whose meets lose
# precision. Before a boolean, each sphere face takes the pole off the face that is farthest
# from its own boundary circles and from the circles where the other solid cuts its sphere.
function _repole(s::Solid, other::Solid, tol)
    any(f -> f.surface isa SphereSurface, s.faces) || return s
    faces = map(s.faces) do f
        S = f.surface
        S isa SphereSurface || return f
        planes = Tuple{V3,V3}[(C.c, C.n) for C in (_circle(s, e) for l in f.loops for e in l if e.k != 0) if C isa Circle3]
        # traced edges, and surfaces meeting the sphere in traced curves: the pole stays away
        pts = V3[p for l in f.loops for e in l if e.k != 0 && _circle(s, e) isa Union{Traced3,Contact3,Nurbs3,OffsetCurve3} for p in _samples(s, e, 32)]
        surfs = Surface[]
        for g in other.faces
            K = try
                _meet(S, g.surface, tol)
            catch e
                e isa _Unsupported || rethrow()
                push!(surfs, g.surface)
                continue
            end
            if K === :coincident
                append!(planes, ((C.c, C.n) for C in (_circle(other, e) for l in g.loops for e in l if e.k != 0) if C isa Circle3))
            else
                append!(planes, ((k.C.c, k.C.n) for k in K if k isa _Circ))
            end
        end
        isempty(planes) && isempty(pts) && isempty(surfs) && return f
        function score(d)
            P = _add(S.c, _mul(d, S.r))
            min(minimum(((c, n),) -> abs(_dot(n, _sub(P, c))), planes; init = Inf),
                minimum(q -> _norm(_sub(P, q)), pts; init = Inf), minimum(T -> abs(_sdist(T, P)), surfs; init = Inf)) / S.r
        end
        score(S.d) >= 0.1 && return f
        lps = _loops2d(s, f)
        best, bs = S.d, score(S.d)
        N = 96
        for k in 0:N-1     # a Fibonacci sphere of candidate poles
            z = 1 - (2k + 1) / N
            ρ = sqrt(1 - z^2)
            φ = k * π * (3 - sqrt(5))
            d = (ρ * cos(φ), ρ * sin(φ), z)
            sc = score(d)
            sc > bs && _locate(_proj(S, _add(S.c, _mul(d, S.r))), lps, tol) == :outside && ((best, bs) = (d, sc))
        end
        best === S.d ? f : Face(SphereSurface(S.c, S.r, S.sense, best), f.loops, f.name)
    end
    Solid(s.vertices, s.circles, faces)
end

# --- where spheres meet planes, spheres and cylinders --------------------------------------

_cga(S::SphereSurface) = CGA.Sphere(CGA.Point(S.c...), S.r)
_cga(P::PlaneSurface) = CGA.Plane(_abcd(P.plane)...)

# the circle where a sphere meets a plane or another sphere: the CGA3D meet
function _cgacircle(A, B)
    k = CGA.meet(_cga(A), _cga(B))
    Circle3(_v3(CGA.coordinates(CGA.center(k))), _unit(_v3(CGA.normal(k))), Float64(CGA.radius(k)))
end

function _meet(A::SphereSurface, P::PlaneSurface, tol)
    abs(_sdist(P, A.c)) >= A.r - tol && return []      # apart or touching
    [_Circ(_cgacircle(A, P))]
end
_meet(P::PlaneSurface, A::SphereSurface, tol) = _meet(A, P, tol)
function _meet(A::SphereSurface, B::SphereSurface, tol)
    _coincident(A, B, tol) !== nothing && return :coincident
    D = _norm(_sub(A.c, B.c))
    (D >= A.r + B.r - tol || D <= abs(A.r - B.r) + tol) && return []
    [_Circ(_cgacircle(A, B))]
end
function _meet(C::CylinderSurface, A::SphereSurface, tol)
    _norm(_radial(C, A.c)) <= tol || _unsupported("a sphere whose center is off a cylinder's axis")
    A.r <= C.r + tol && return []
    h = sqrt(A.r^2 - C.r^2)
    [_Circ(Circle3(_add(A.c, _mul(C.a, s * h)), C.a, C.r)) for s in (-1, 1)]
end
_meet(A::SphereSurface, C::CylinderSurface, tol) = _meet(C, A, tol)
