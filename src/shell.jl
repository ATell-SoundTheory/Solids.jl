# Shells: a solid hollowed to a wall thickness, with some faces left open.

"""
    hollow(s, t; open = String[]) -> Solid

The solid `s` hollowed out to walls of thickness `t`, with the faces named in `open` left
open (the hollow reaches through them). The inside is `s` with every face moved inward by
`t` (planes along their normal; cylinders, cones, spheres and tori to a smaller or larger
radius), meeting in sharp edges as the faces of `s` do; open faces are moved outward.

The inside must have the same faces and edges as `s`: the thickness must be less than the
radii of rounded faces that it shrinks and less than half the width of slots, and the
edges must be lines, circles or ellipses (not intersections of curved surfaces).
"""
function hollow(s::Solid, t::Real; open = String[])
    t > 0 || throw(ArgumentError("the thickness must be positive"))
    names = Set(String.(open))
    for n in names
        isempty(faces(s, n)) && throw(ArgumentError("there is no face named $n"))
    end
    length(names) == length(unique(f.name for f in s.faces)) && throw(ArgumentError("a shell needs a face that is not open"))
    inner = _inner(s, Float64(t), names)
    isempty(check(inner)) && _volume(inner, inner.faces) > 0 ||
        throw(ArgumentError("the walls are too thick for this body (its inside would not be a solid)"))
    setdiff(s, inner)
end

# the inside: every face offset inward by t (open faces outward), with the same topology
function _inner(s::Solid, t::Float64, open)
    d(f) = f.name in open ? -t : t
    surfs = [_offset(f.surface, d(f)) for f in s.faces]
    scale = 1.0 + maximum(p -> maximum(abs, p), s.vertices; init = 0.0)
    # vertices where the offset surfaces of their faces meet, and curves along them
    vfaces, cfaces = Dict{Int,Vector{Int}}(), Dict{Int,Vector{Int}}()
    for (k, f) in enumerate(s.faces), l in f.loops, e in l
        push!(get!(vfaces, e.a, Int[]), k)
        push!(get!(vfaces, e.b, Int[]), k)
        e.k == 0 || push!(get!(cfaces, abs(e.k), Int[]), k)
    end
    verts = copy(s.vertices)
    for (v, ks) in vfaces
        verts[v] = _meet([surfs[k] for k in unique(ks)], s.vertices[v], scale)
    end
    # straight edges keep their direction (else the faces have passed each other)
    for f in s.faces, l in f.loops, e in l
        e.k == 0 && e.a != e.b || continue
        _dot(_sub(verts[e.b], verts[e.a]), _sub(s.vertices[e.b], s.vertices[e.a])) > 0 ||
            throw(ArgumentError("the walls are too thick for this body (its inside would turn inside out)"))
    end
    curves = Vector{_Curve3}(copy(s.circles))
    for (c, ks) in cfaces
        curves[c] = _offsetcurve(s.circles[c], [surfs[k] for k in unique(ks)], scale)
    end
    Solid(verts, curves, [Face(surfs[k], f.loops, isempty(f.name) ? "inside" : "$(f.name):inside") for (k, f) in enumerate(s.faces)])
end

# a surface moved inward (against its outward normal) by d
_thin() = throw(ArgumentError("the walls are thicker than the radius of a rounded face"))
function _offset(S::PlaneSurface, d)
    n = _normal(S.plane)
    PlaneSurface(_plane(n, _sub(_frame(S.plane)[1], _mul(n, d))))
end
_offset(S::CylinderSurface, d) = (r = S.r - S.sense * d; r > 0 || _thin(); CylinderSurface(S.c, S.a, S.e1, r, S.sense))
_offset(S::SphereSurface, d) = (r = S.r - S.sense * d; r > 0 || _thin(); SphereSurface(S.c, r, S.sense, S.d))
_offset(S::TorusSurface, d) = (r = S.r - S.sense * d; r > 0 || _thin(); TorusSurface(S.c, S.a, S.e1, S.R, r, S.ψ0, S.sense))
function _offset(S::ConeSurface, d)
    abs(cos(S.β)) > 1e-9 || throw(ArgumentError("can't hollow a flat cone"))
    ConeSurface(S.c, S.a, S.e1, S.ρ0 - S.sense * d / cos(S.β), S.β, S.sense, S.k)
end

# the point nearest to x0 on all the surfaces (Gauss–Newton with minimum-norm steps)
function _meet(surfs, x0, scale)
    x = x0
    for _ in 1:60
        F = [_sdist(S, x) for S in surfs]
        maximum(abs, F) < 1e-13 * scale && return x
        J = reduce(vcat, [collect(_normal_at(S, x))' for S in surfs])
        all(isfinite, J) || break
        dx = -(pinv(J; rtol = 1e-10) * F)
        x = _add(x, (dx[1], dx[2], dx[3]))
    end
    maximum(abs, (_sdist(S, x) for S in surfs)) < 1e-9 * scale && return x
    throw(ArgumentError("can't hollow this body: its faces don't meet when moved in"))
end

# the curve where the offset surfaces of a curve's faces meet: circles stay circles about
# the same axis, ellipses of a plane and a cylinder stay such ellipses
function _offsetcurve(C::_Curve3, surfs, scale)
    C isa Circle3 || throw(ArgumentError("can't hollow bodies with edges where curved surfaces cross"))
    e2 = _cross(C.n, C.e1)
    if !_isellipse(C)
        q = _meet(surfs, _add(C.c, _mul(C.e1, C.r)), scale)
        c = _add(C.c, _mul(C.n, _dot(_sub(q, C.c), C.n)))
        r = _norm(_sub(q, c))
        q2 = _meet(surfs, _add(C.c, _mul(e2, C.r)), scale)
        abs(_norm(_sub(q2, c)) - r) < 1e-7 * scale && abs(_dot(_sub(q2, c), C.n)) < 1e-7 * scale ||
            throw(ArgumentError("can't hollow this body: a circular edge doesn't stay circular"))
        r > 1e-9 * scale || _thin()
        return Circle3(c, C.n, r, C.e1, r)
    end
    pl = findfirst(S -> S isa PlaneSurface, surfs)
    cy = findfirst(S -> S isa CylinderSurface, surfs)
    (pl === nothing || cy === nothing) && throw(ArgumentError("can't hollow this body: an elliptic edge isn't on a plane and a cylinder"))
    P, Y = surfs[pl], surfs[cy]
    m = _normal(P.plane)
    am = _dot(Y.a, m)
    abs(am) > 1e-12 || throw(ArgumentError("can't hollow this body: an elliptic edge"))
    # the center where the axis crosses the plane; the minor axis (the radius) at right
    # angles to the axis and the normal, the major one stretched by 1 / |a·m|
    c = _sub(Y.c, _mul(Y.a, _sd(_abcd(P.plane), Y.c) / am))
    minor = _unit(_cross(Y.a, m))
    a1 = abs(_dot(C.e1, minor)) > 0.5 ? Y.r : Y.r / abs(am)
    a2 = abs(_dot(C.e1, minor)) > 0.5 ? Y.r / abs(am) : Y.r
    Circle3(c, C.n, a1, C.e1, a2)
end
