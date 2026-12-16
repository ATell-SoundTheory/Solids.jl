# Shells: a solid hollowed to a wall thickness, with some faces left open.

"""
    hollow(s, t; open = String[]) -> Solid

The solid `s` hollowed out to walls of thickness `t`, with the faces named in `open` left
open (the hollow reaches through them). The inside is `s` with every face moved inward by
`t` (planes along their normal; cylinders, cones, spheres and tori to a smaller or larger
radius; lofts' patches exactly, each point along the normal there), meeting in sharp edges
as the faces of `s` do; open faces are moved outward. A loft's seams where its patches meet
smoothly move with them; its other edges are found again between the moved faces.

The inside must have the same faces and edges as `s`: the thickness must be less than the
radii of rounded faces that it shrinks and less than half the width of slots. Edges where
curved faces cross (crossing cylinders, a cone or a sphere meeting a cylinder) are found
again between the moved faces.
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
    # a vertex on the seam of a surface of revolution stays on it: in the plane through the
    # axis (two faces alone, a curved face and itself, would let it slide along their meet)
    seams = Dict{Int,Vector{Surface}}()
    for f in s.faces, l in f.loops, e in l
        e.k == 0 && f.surface isa _RevSurface && _isseam(s, e) || continue
        S = f.surface
        for v in (e.a, e.b)
            r = _sub(s.vertices[v], S.c)
            n = _cross(S.a, r)
            _norm(n) > 1e-9 * scale && push!(get!(seams, v, Surface[]), PlaneSurface(_plane(_unit(n), S.c)))
        end
    end
    # and a vertex on a circle within one surface (a fillet tube's cross section) stays in the
    # circle's plane
    for (k, f) in enumerate(s.faces), l in f.loops, e in l
        e.k != 0 && s.circles[abs(e.k)] isa Circle3 && f.surface isa PipeSurface || continue
        C = s.circles[abs(e.k)]
        g = findfirst(h -> h !== f && any(l2 -> any(x -> x == reverse(e), l2), h.loops), s.faces)
        g === nothing || _samesurface(s.faces[g].surface, f.surface, s.vertices[e.a], scale) || continue
        for v in (e.a, e.b)
            push!(get!(seams, v, Surface[]), PlaneSurface(_plane(_unit(C.n), C.c)))
        end
    end
    curves = Vector{_Curve3}(copy(s.circles))
    # (where each curve's edge runs on it)
    spans = Dict{Int,Tuple{Float64,Float64}}()
    for f in s.faces, l in f.loops, e in l
        e.k != 0 && e.a != e.b || continue
        t0 = _cangle(s.circles[abs(e.k)], s.vertices[e.a])
        spans[abs(e.k)] = minmax(t0, t0 + sign(e.k) * _sweep(s, e))
    end
    for (c, ks) in cfaces
        # (faces on one surface, like a sphere's halves, count once)
        x = _cpoint(s.circles[c], 0.0)
        S = Surface[]
        for k in unique(ks)
            any(T -> _samesurface(T, surfs[k], x, scale), S) || push!(S, surfs[k])
        end
        curves[c] = s.circles[c] isa Union{Circle3,Nurbs3} ? _offsetcurve(s.circles[c], S, scale; span = get(spans, c, nothing)) : _offsetcurve(s.circles[c], S, scale)
    end
    # straight edges by a loft's faces: curves where the moved faces meet (an edge along a
    # twisted side doesn't stay straight)
    loops = [[copy(l) for l in f.loops] for f in s.faces]
    straight = Dict{Tuple{Int,Int},Vector{Int}}()
    for (k, f) in enumerate(s.faces), l in f.loops, e in l
        e.k == 0 && push!(get!(straight, minmax(e.a, e.b), Int[]), k)
    end
    for ((a, b), ks) in straight
        any(k -> s.faces[k].surface isa NurbsSurface, ks) || continue
        S = Surface[surfs[k] for k in unique(ks)]
        C = _offsetcurve(_line3(s.vertices[a], s.vertices[b]), S, scale)
        push!(curves, C)
        ci = length(curves)
        for ls in loops, l in ls, (i, e) in enumerate(l)
            e.k == 0 && minmax(e.a, e.b) == (a, b) && (l[i] = Coedge(e.a, e.b, e.a == a ? ci : -ci))
        end
    end
    verts = copy(s.vertices)
    for (v, ks) in vfaces
        y = _seamvertex(s, v, unique(ks), surfs, loops, curves, scale)
        y === nothing || (verts[v] = y; continue)
        verts[v] = _meet([[surfs[k] for k in unique(ks)]; get(seams, v, Surface[])], s.vertices[v], scale)
    end
    # straight edges keep their direction (else the faces have passed each other)
    for f in s.faces, l in f.loops, e in l
        e.k == 0 && e.a != e.b || continue
        _dot(_sub(verts[e.b], verts[e.a]), _sub(s.vertices[e.b], s.vertices[e.a])) > 0 ||
            throw(ArgumentError("the walls are too thick for this body (its inside would turn inside out)"))
    end
    Solid(verts, curves, [Face(surfs[k], loops[k], isempty(f.name) ? "inside" : "$(f.name):inside") for (k, f) in enumerate(s.faces)])
end

# A vertex where two of its faces are patches meeting smoothly (on a loft's seam): their
# offsets touch there, so it is where the moved seam meets the other faces; else nothing.
function _seamvertex(s::Solid, v, ks, surfs, loops, curves, scale)
    x = s.vertices[v]
    pk = [k for k in ks if s.faces[k].surface isa NurbsSurface]
    length(pk) >= 2 || return nothing
    ns = [_normal_at(s.faces[k].surface, x) for k in pk]
    any(_norm(_cross(ns[i], ns[j])) < 1e-6 for i in eachindex(ns) for j in i+1:length(ns)) || return nothing
    # the moved seam (an edge at v whose new curve is one), and the faces not along it
    for ls in loops, l in ls, e in l
        v in (e.a, e.b) && e.k != 0 && curves[abs(e.k)] isa OffsetCurve3 || continue
        C = curves[abs(e.k)]
        others = [surfs[k] for k in ks if !(s.faces[k].surface isa NurbsSurface && _norm(_cross(_normal_at(s.faces[k].surface, x), ns[1])) < 1e-6)]
        isempty(others) && return nothing
        f(t) = (y = _cpoint(C, t); sum(_sdist(S, y)^2 for S in others))
        # along the seam from the old vertex's place: a scalar root (least squares) by secants
        t = _cangle(C.C, x)
        h = 1e-6 * (1 + abs(t))
        for _ in 1:60
            g(t) = (y = _cpoint(C, t); _sdist(others[1], y))
            g0 = g(t)
            abs(g0) < 1e-13 * scale && break
            dg = (g(t + h) - g(t - h)) / 2h
            abs(dg) > 1e-300 || break
            t -= g0 / dg
        end
        y = _cpoint(C, t)
        all(S -> abs(_sdist(S, y)) < 1e-8 * scale, others) && return y
    end
    nothing
end

# whether two surfaces are one (the same signed distance about x)
function _samesurface(A::Surface, B::Surface, x, scale)
    typeof(A) == typeof(B) || return false
    h = 1e-2 * scale
    all(v -> abs(_sdist(A, _add(x, v)) - _sdist(B, _add(x, v))) <= 1e-9 * scale,
        ((0.0, 0.0, 0.0), (h, 0.0, 0.0), (0.0, h, 0.0), (0.0, 0.0, h), (-h, h, -h)))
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
# the same axis, ellipses of a plane and a cylinder stay such ellipses, the meets of
# crossing cylinders and traced curves are found again between the offset surfaces
function _offsetcurve(C::Quartic3, surfs, scale)
    length(surfs) == 2 && all(S -> S isa CylinderSurface, surfs) ||
        throw(ArgumentError("can't hollow this body: an edge where cylinders cross isn't between two cylinders"))
    tol = 1e-9 * scale
    q = _meet(surfs, _cpoint(C, 0.0), scale)
    cands = try
        _cylmeet(surfs[1], surfs[2], tol)
    catch err
        err isa _Unsupported || rethrow()
        throw(ArgumentError("can't hollow this body: where its cylinders cross, the inside's would touch"))
    end
    k = findfirst(K -> K isa _Quart && _oncurve(K.C, q, 1e-6 * scale), cands)
    k === nothing && throw(ArgumentError("the walls are too thick for this body (where its cylinders cross)"))
    _alongas(cands[k].C, C, q, _ctan(C, 0.0))
end
function _offsetcurve(C::Traced3, surfs, scale)
    length(surfs) == 2 || throw(ArgumentError("can't hollow this body: a traced edge isn't between two faces"))
    # the curve traced again between the offset surfaces, in a box about the old one moved
    # onto them: the component through a point of it
    pts = [_meet(surfs, _apply(C, p), scale) for p in C.ref.pts]
    lo = (minimum(p[1] for p in pts), minimum(p[2] for p in pts), minimum(p[3] for p in pts))
    hi = (maximum(p[1] for p in pts), maximum(p[2] for p in pts), maximum(p[3] for p in pts))
    m = 0.05 * _norm(_sub(hi, lo)) + 1e-6 * scale
    lo, hi = _sub(lo, (m, m, m)), _add(hi, (m, m, m))
    q = pts[1]
    cands = _tracedmeet(surfs[1], surfs[2], lo, hi, 1e-9 * scale)
    k = findfirst(K -> K.C.ref.closed == C.ref.closed && _oncurve(K.C, q, 1e-6 * scale), cands)
    k === nothing && throw(ArgumentError("can't hollow this body: an edge where curved faces cross can't be found again inside"))
    _alongas(cands[k].C, C, q, _ctan(C, _cangle(C, _apply(C, C.ref.pts[1]))))
end
# a fillet's contact curve on the offset faces: the same spine and normal lines, at the
# offset tube's radius
function _offsetcurve(C::Contact3, surfs, scale)
    k = findfirst(S -> S isa PipeSurface, surfs)
    k === nothing && throw(ArgumentError("can't hollow this body: a fillet's edge isn't on its tube"))
    Contact3(C.sp, C.S, C.O, sign(C.k) * surfs[k].r, C.dir, C.Q, C.T)
end
# D, or D reversed, to run at q the way C runs (with tangent t) at its matching point
function _alongas(D::_Curve3, C::_Curve3, q, t)
    _dot(_ctan(D, _cangle(D, q)), t) >= 0 ? D : _reversed(D)
end
_ctan(C::_Curve3, s, h = 1e-5) = _sub(_cpoint(C, s + h), _cpoint(C, s - h))
# the curve where the offset surfaces meet, traced through points of C moved onto them (in a
# box about them), running as C does
function _tracedoffset(C::_Curve3, surfs, scale; span = nothing)
    length(surfs) == 2 || throw(ArgumentError("can't hollow this body: an edge isn't between two faces"))
    closed, a, b = _crange(C)
    span === nothing || ((a, b) = span)
    pts = [_meet(surfs, _cpoint(C, t), scale) for t in range(a, b; length = 33)]
    lo = (minimum(p[1] for p in pts), minimum(p[2] for p in pts), minimum(p[3] for p in pts))
    hi = (maximum(p[1] for p in pts), maximum(p[2] for p in pts), maximum(p[3] for p in pts))
    m = 0.05 * _norm(_sub(hi, lo)) + 1e-6 * scale
    lo, hi = _sub(lo, (m, m, m)), _add(hi, (m, m, m))
    q = pts[17]
    cands = _tracedmeet(surfs[1], surfs[2], lo, hi, 1e-9 * scale)
    k = findfirst(K -> _oncurve(K.C, q, 1e-6 * scale), cands)
    k === nothing && throw(ArgumentError("can't hollow this body: an edge can't be found again inside"))
    _alongas(cands[k].C, C, q, _ctan(C, (a + b) / 2))
end
# a loft's edge along it: where the moved patches meet, or where they meet smoothly (a seam),
# the edge moved with them
function _offsetcurve(C::Nurbs3, surfs, scale; span = nothing)
    x = _cpoint(C, sum(_crange(C)[2:3]) / 2)
    base = [S isa NurbsOffset ? S.S : S for S in surfs]
    # (patches that are one smooth surface there count once)
    length(surfs) == 1 && surfs[1] isa NurbsOffset && return OffsetCurve3(C, base[1], surfs[1].d)
    if length(base) == 2 && all(S -> S isa NurbsSurface, base) && _norm(_cross(_normal_at(base[1], x), _normal_at(base[2], x))) < 1e-6
        return OffsetCurve3(C, base[1], surfs[1].d)
    end
    _tracedoffset(C, surfs, scale; span)
end
function _offsetcurve(C::_Curve3, surfs, scale; span = nothing)
    C isa Circle3 || throw(ArgumentError("can't hollow bodies with edges of this kind"))
    e2 = _cross(C.n, C.e1)
    if !_isellipse(C)
        q = _meet(surfs, _add(C.c, _mul(C.e1, C.r)), scale)
        c = _add(C.c, _mul(C.n, _dot(_sub(q, C.c), C.n)))
        r = _norm(_sub(q, c))
        q2 = _meet(surfs, _add(C.c, _mul(e2, C.r)), scale)
        circular = abs(_norm(_sub(q2, c)) - r) < 1e-7 * scale && abs(_dot(_sub(q2, c), C.n)) < 1e-7 * scale
        # (a profile's arc on a loft's side, moved in with it, need not stay circular)
        !circular && any(S -> S isa NurbsOffset, surfs) && return _tracedoffset(C, surfs, scale; span)
        circular || throw(ArgumentError("can't hollow this body: a circular edge doesn't stay circular"))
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
