# Solids of revolution, and where cones and tori meet other surfaces.
#
# Surfaces of revolution about one axis meet in parallels: the circles through the points
# where their meridians cross in the half-plane (ρ, h). Planes at right angles to the axis
# are horizontal lines there; a plane containing the axis cuts out meridians.

const _ConeTorus = Union{ConeSurface,TorusSurface}

_meet(A::_ConeTorus, B::PlaneSurface, tol) = _revmeet(A, B, tol)
_meet(B::PlaneSurface, A::_ConeTorus, tol) = _revmeet(A, B, tol)
_meet(A::_ConeTorus, B::CylinderSurface, tol) = _revmeet(A, B, tol)
_meet(B::CylinderSurface, A::_ConeTorus, tol) = _revmeet(A, B, tol)
_meet(A::_ConeTorus, B::SphereSurface, tol) = _revmeet(A, B, tol)
_meet(B::SphereSurface, A::_ConeTorus, tol) = _revmeet(A, B, tol)
_meet(A::_ConeTorus, B::_ConeTorus, tol) = _revmeet(A, B, tol)

# the meridian of a surface as a 2D piece in the half-plane (ρ, h) of the axis of A
# (lines as long segments, circles whole)
function _meridian2d(A::_RevSurface, B, L)
    rh(p) = (_norm(_radial(A, p)), _height(A, p))
    line(p, q) = (d = _sub(q, p); d = _mul(d, 1 / _norm(d)); _seg(_sub(p, _mul(d, L)), _add(p, _mul(d, L))))
    B isa PlaneSurface && (h = -_sdist(B, A.c) / _dot(_normal(B.plane), A.a); return _seg((-L, h), (L, h)))
    B isa SphereSurface && return _arcpiece((0.0, _height(A, B.c)), B.r, 0.0, 2π)
    B isa TorusSurface && return _arcpiece((B.R, _height(A, B.c)), B.r, 0.0, 2π)
    B isa CylinderSurface && return _seg((B.r, -L), (B.r, L))
    line(rh(_revpoint(B, 0.0, 0.0)), rh(_revpoint(B, 0.0, B.k)))
end

function _revmeet(A::_ConeTorus, B, tol)
    _coincident(A, B, tol) !== nothing && return :coincident
    if B isa PlaneSurface
        n = _normal(B.plane)
        na = _dot(n, A.a)
        if abs(na) < 1e-12 && abs(_sdist(B, A.c)) <= tol
            return _meridians(A, _unit(_cross(n, A.a)))
        end
        # parallel to the axis beyond the largest radius of the face (k bounds it)
        abs(na) < 1e-12 && abs(_sdist(B, A.c)) > _uscale(A) + tol && return []
        abs(na) < 1e-12 && _unsupported("a plane parallel to the axis of a cone or torus, off the axis (a hyperbola or spiric curve)")
        abs(na) > 1 - 1e-12 || _unsupported("a plane at an oblique angle to the axis of a cone or torus")
    elseif B isa SphereSurface
        _norm(_radial(A, B.c)) <= tol || _unsupported("a sphere whose center is off the axis of a cone or torus")
    else
        _coaxial(A, B, tol) || _unsupported("surfaces of revolution about different axes")
    end
    L = 10 * (_uscale(A) + _norm(_sub(A.c, B isa PlaneSurface ? A.c : B.c)) + (B isa _RevSurface ? _uscale(B) : B isa SphereSurface ? B.r : 0.0))
    pts = V2[]
    for x in _meetpoints(_meridian2d(A, A, L), _meridian2d(A, B, L), tol)
        x[1] > tol && !any(y -> _norm(_sub(x, y)) <= 10tol, pts) && push!(pts, x)
    end
    [_Circ(Circle3(_add(A.c, _mul(A.a, x[2])), A.a, x[1])) for x in pts]
end

# the meridians of A in the plane through its axis spanned by the unit vector w ⟂ axis
function _meridians(A::ConeSurface, w::V3)
    out = _Line[]
    sb, cb = sin(A.β), cos(A.β)
    s = abs(sb) < 1e-12 ? 0.0 : (A.k - A.ρ0) / sb       # where ρ = k, off the apex
    for e in (w, _mul(w, -1))
        p = _add(A.c, _add(_mul(A.a, s * cb), _mul(e, A.ρ0 + s * sb)))
        push!(out, _Line(p, _unit(_add(_mul(e, sb), _mul(A.a, cb)))))
    end
    out
end
_meridians(A::TorusSurface, w::V3) = [_Circ(Circle3(_add(A.c, _mul(e, A.R)), _cross(A.a, e), A.r)) for e in (w, _mul(w, -1))]

# --- revolve ----------------------------------------------------------------------------------

# The profile moved so that the line `axis` becomes its y axis (the profile on the side of
# positive x), and the motor that puts the result back into the profile's frame.
function _toaxis(outer, holes, axis)
    p = (Float64(axis[1][1]), Float64(axis[1][2]))
    d = (Float64(axis[2][1]), Float64(axis[2][2]))
    n = hypot(d...)
    n > 0 || throw(ArgumentError("the axis has no direction"))
    u = d ./ n
    xs = [_dot(_sub(q, p), (u[2], -u[1])) for l in [[outer]; holes] for q in l for q in (q.a, q.b)]
    maximum(xs) <= -minimum(xs) && (u = (-u[1], -u[2]))      # the profile is on the other side
    ex = (u[2], -u[1])
    tr(q::V2) = (w = _sub(q, p); (_dot(w, ex), _dot(w, u)))
    mv(q::Piece) = _isgen(q) ? throw(ArgumentError("only segments and arcs can be revolved about an axis")) :
                   _isarc(q) ? Piece(tr(q.a), tr(q.b), tr(q.c), q.r, q.φ) : _seg(tr(q.a), tr(q.b))
    [mv(q) for q in outer], [[mv(q) for q in h] for h in holes], _framemotor((p[1], 0.0, p[2]), (ex[1], 0.0, ex[2]), (0.0, 1.0, 0.0))
end

"""
    revolve(outer, angle = 2π; holes = [], at = nothing, axis = nothing) -> Solid

Revolve a closed profile of segments and arcs (see [`segment2d`](@ref), [`arc2d`](@ref)) with
optional holes about the profile's `y` axis by `angle`. The profile lies in `x ≥ 0`: `x` is
the distance from the axis, which becomes the `z` axis, and the profile plane at angle 0
is the `xz` plane (the revolution turns counterclockwise about `+z`). The result is placed
by the PGA3D motor `at`.

`axis = (point, direction)` revolves about another line of the profile plane instead,
turning counterclockwise about `direction` (reversed if the profile lies on its left).
The result stays in the profile's frame.

Segments give planes at right angles to the axis, cylinders and cones; arcs centered on
the axis give spheres, other arcs tori. Arcs may touch the axis only if they are centered
on it.
"""
function revolve(outer::AbstractVector{Piece}, angle::Real = 2π; holes = Vector{Piece}[], at::Union{Nothing,PGA.Motor} = nothing, tags = nothing, axis = nothing)
    if axis !== nothing
        outer, holes, A = _toaxis(outer, holes, axis)
        at = at === nothing ? A : at * A
    end
    Θ = Float64(angle)
    0 < Θ <= 2π + 1e-12 || throw(ArgumentError("the angle must be in (0, 2π]"))
    full = Θ >= 2π - 1e-9
    full && (Θ = 2π)
    loops, tgs = _profileloops(outer, holes, tags)
    scale = maximum(p -> max(maximum(abs, p.a), maximum(abs, p.b), _isarc(p) ? abs(p.c[1]) + p.r : 0.0), reduce(vcat, loops))
    tol = 1e-9 * scale
    snap(x::V2) = abs(x[1]) <= 1e3 * tol ? (0.0, x[2]) : x
    split = map(zip(loops, tgs)) do (l, tl)
        out, ot = Piece[], String[]
        for (p, t) in zip(l, tl)
            p = _isarc(p) ? Piece(snap(p.a), snap(p.b), abs(p.c[1]) <= 1e3 * tol ? (0.0, p.c[2]) : p.c, p.r, p.φ) : _seg(snap(p.a), snap(p.b))
            if _isarc(p) && abs(p.φ) > π - 1e-9     # tori and spheres keep faces within half a turn
                m = _mid(p)
                append!(out, (Piece(p.a, m, p.c, p.r, p.φ / 2), Piece(m, p.b, p.c, p.r, p.φ / 2)))
                append!(ot, (t, t))
            else
                push!(out, p)
                push!(ot, t)
            end
        end
        out, ot
    end
    loops, tgs = first.(split), last.(split)
    for l in loops, p in l
        xmin = min(p.a[1], p.b[1])
        _isarc(p) && _onpiece(p, (p.c[1] - p.r, p.c[2]), tol) && (xmin = p.c[1] - p.r)
        xmin >= -1e3 * tol || throw(ArgumentError("the profile must lie in x ≥ 0 (on one side of the axis)"))
        _isarc(p) && p.c[1] != 0 && xmin <= 1e3 * tol && throw(ArgumentError("arcs that reach the axis must be centered on it"))
    end
    mt = 1e3 * tol
    ix = _PointIndex{V3}(mt)
    circles = Circle3[]
    z = (0.0, 0.0, 1.0)
    V(x::V2, θ) = get!(ix, (x[1] * cos(θ), x[1] * sin(θ), x[2]))
    par(x::V2) = _circleid!(circles, Circle3((0.0, 0.0, x[2]), z, x[1]), mt)
    # the meridian edge of piece p at angle θ, along p (or against it)
    function mer(p::Piece, θ, along::Bool)
        e = if _isarc(p)
            C = Circle3((p.c[1] * cos(θ), p.c[1] * sin(θ), p.c[2]), (sin(θ), -cos(θ), 0.0), p.r)
            Coedge(V(p.a, θ), V(p.b, θ), Int(sign(p.φ)) * _circleid!(circles, C, mt))
        else
            Coedge(V(p.a, θ), V(p.b, θ), 0)
        end
        along ? e : reverse(e)
    end
    on(x::V2) = x[1] <= mt
    faces = Face[]
    for (j, l) in enumerate(loops), (i, p) in enumerate(l)
        nm = _piecename("rev", j, i, tgs[j][i])
        S = _revsurface(p, Θ, full, mt)
        S === nothing && continue
        if full && S isa Union{PlaneSurface,SphereSurface}
            ls = Vector{Coedge}[]
            on(p.a) || push!(ls, [Coedge(V(p.a, 0.0), V(p.a, 0.0), par(p.a))])
            on(p.b) || push!(ls, [Coedge(V(p.b, 0.0), V(p.b, 0.0), -par(p.b))])
            length(ls) == 2 && p.b[1] > p.a[1] && reverse!(ls)        # the outer circle first
            push!(faces, Face(S, ls, nm))
            continue
        end
        E = Coedge[]
        on(p.a) || push!(E, Coedge(V(p.a, 0.0), V(p.a, Θ), par(p.a)))
        push!(E, mer(p, Θ, true))
        on(p.b) || push!(E, Coedge(V(p.b, Θ), V(p.b, 0.0), -par(p.b)))
        push!(E, mer(p, 0.0, false))
        push!(faces, Face(S, [E], nm))
    end
    if !full     # the profile at angle 0 and turned by Θ
        push!(faces, Face(PlaneSurface(_plane((0.0, -1.0, 0.0), (0.0, 0.0, 0.0))), [[mer(p, 0.0, true) for p in l] for l in loops], "start"))
        push!(faces, Face(PlaneSurface(_plane((-sin(Θ), cos(Θ), 0.0), (0.0, 0.0, 0.0))),
                          [reverse!([mer(p, Θ, false) for p in l]) for l in loops], "end"))
    end
    s = Solid(ix.pts, circles, faces)
    problems = check(s)
    isempty(problems) || throw(ArgumentError("the profile does not give a valid solid: " * first(problems)))
    at === nothing ? s : transform(s, at)
end

# the surface swept by a profile piece (nothing for pieces on the axis)
function _revsurface(p::Piece, Θ, full, tol)
    z, x = (0.0, 0.0, 1.0), (1.0, 0.0, 0.0)
    if !_isarc(p)
        (dρ, dh) = _sub(p.b, p.a)
        abs(dh) <= tol && return abs(dρ) <= tol ? nothing : PlaneSurface(_plane((0.0, 0.0, -sign(dρ)), (0.0, 0.0, p.a[2])))
        if abs(dρ) <= tol
            p.a[1] <= tol && return nothing
            return CylinderSurface((0.0, 0.0, 0.0), z, x, (p.a[1] + p.b[1]) / 2, dh > 0 ? 1 : -1)
        end
        σ = dh > 0 ? 1 : -1
        return ConeSurface((0.0, 0.0, p.a[2]), z, x, p.a[1], atan(σ * dρ, σ * dh), σ, max(p.a[1], p.b[1]))
    end
    σ = p.φ > 0 ? 1 : -1
    if p.c[1] == 0      # a sphere: project from a pole off the face
        d = if full
            top = _onpiece(p, (0.0, p.c[2] + p.r), tol)
            top ? _mul(z, -1) : z
        else
            (cos(Θ / 2 + π), sin(Θ / 2 + π), 0.0)
        end
        return SphereSurface((0.0, 0.0, p.c[2]), p.r, σ, d)
    end
    TorusSurface((0.0, 0.0, p.c[2]), z, x, p.c[1], p.r, _ang(p.c, _mid(p)), σ)
end

"""
    cone(r1, r2, height; at = nothing) -> Solid
    torus(R, r; at = nothing) -> Solid

A (truncated) cone around the `z` axis with radius `r1` at `z = 0` and `r2 ≥ 0` at
`z = height`, and the torus around the `z` axis whose tube of radius `r < R` follows the
circle of radius `R` in the `xy` plane; placed by the PGA3D motor `at`.
"""
function cone(r1::Real, r2::Real, height::Real; at::Union{Nothing,PGA.Motor} = nothing)
    (r1 >= 0 && r2 >= 0 && r1 + r2 > 0 && height > 0) || throw(ArgumentError("radii must be nonnegative (not both zero) and the height positive"))
    pts = [(0.0, 0.0); (r1 > 0 ? [(Float64(r1), 0.0)] : []); (r2 > 0 ? [(Float64(r2), Float64(height))] : []); (0.0, Float64(height))]
    s = revolve([segment2d(pts[i], pts[mod1(i + 1, length(pts))]) for i in eachindex(pts)]; at)
    # the profile runs out along the base, up the side and back along the top
    names = [(r1 > 0 ? ["bottom"] : String[]); "side"; (r2 > 0 ? ["top"] : String[])]
    _rename(s, Dict("rev:$i" => n for (i, n) in enumerate(names)))
end
function torus(R::Real, r::Real; at::Union{Nothing,PGA.Motor} = nothing)
    0 < r < R || throw(ArgumentError("the tube radius must be positive and less than R"))
    _rename(revolve([circle2d((R, 0), r)]; at), Dict("rev:1" => "outer", "rev:2" => "inner"))
end
