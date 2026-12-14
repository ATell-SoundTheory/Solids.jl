# Fillets and chamfers of edges, built from booleans: a straight edge between two planes is
# rounded or bevelled by removing (or, for an inside edge, adding) a prism along it whose
# section is the corner between the faces and the fillet's arc (or the chamfer's line); a
# circle between a plane and a cylinder about its axis by the same section revolved.

"""
    fillet(s, edge, r) -> Solid
    chamfer(s, edge, d) -> Solid

Round (with radius `r`) or bevel (cutting `d` back along both faces) the edges named
`edge` (see [`edgename`](@ref), e.g. `"Base:+x|Base:+z"`), or the edges given as a vector
of names. Outside edges are cut back, inside edges filled. Supported are straight edges
between two planar faces and circular edges between a planar face and a cylinder about
the circle's axis (the rims of holes and bosses). Where rounded edges meet, the corner is
the overlap of the separate fillets. The new faces are named `"fillet"` or `"chamfer"`.
"""
fillet(s::Solid, edge, r::Real) = _blend(s, edge, Float64(r), :fillet)
chamfer(s::Solid, edge, d::Real) = _blend(s, edge, Float64(d), :chamfer)

function _blend(s::Solid, names, r::Float64, kind::Symbol)
    r > 0 || throw(ArgumentError("the size must be positive"))
    names = names isa AbstractString ? [names] : collect(names)
    es = Coedge[]
    for n in names
        found = edges(s, n)
        isempty(found) && throw(ArgumentError("there is no edge named $n"))
        append!(es, found)
    end
    cut, add = Solid[], Solid[]
    for e in es
        tool, convex = _blendtool(s, e, r, kind)
        # the new faces are named "fillet" or "chamfer"; the tool's others meet faces of s
        push!(convex ? cut : add, _rename(tool, Dict(n => string(kind) for n in facenames(tool))))
    end
    out = s
    isempty(cut) || (out = setdiff(out, reduce(∪, cut)))
    isempty(add) || (out = reduce(∪, add; init = out))
    out
end

# the faces at a coedge: the one whose loop has it, and the other one
function _edgefaces(s::Solid, e::Coedge)
    d = _directed(s)
    haskey(d, e) || (e = reverse(e))
    s.faces[d[e]], s.faces[d[reverse(e)]], e
end

# the directions into both faces from a point p of the edge with tangent t (as the coedge
# runs in the first face's loop), and whether the edge is convex (an outside edge)
function _wedge(f1::Face, f2::Face, p::V3, t::V3)
    n1, n2 = _normal_at(f1.surface, p), _normal_at(f2.surface, p)
    u1 = _unit(_cross(n1, t))            # faces are counterclockwise: inside is to the left
    u2 = _unit(_cross(n2, _mul(t, -1.0)))
    u1, u2, _dot(u1, n2) < 0
end

# the section of the tool in 2D, with the corner at E and the faces along u1, u2 (2D unit
# vectors): the region between the corner and the fillet's arc, or the chamfer's line
function _section(E, u1, u2, r, kind)
    φ = acos(clamp(u1[1] * u2[1] + u1[2] * u2[2], -1.0, 1.0))
    (φ < 1e-6 || φ > π - 1e-6) && throw(ArgumentError("the faces at the edge are tangent"))
    at(u, s) = (E[1] + s * u[1], E[2] + s * u[2])
    if kind == :chamfer
        a = r
        return [segment2d(E, at(u1, a)), segment2d(at(u1, a), at(u2, a)), segment2d(at(u2, a), E)]
    end
    a = r / tan(φ / 2)                   # from the corner to where the arc touches the faces
    T1, T2 = at(u1, a), at(u2, a)
    bis = _unit2((u1[1] + u2[1], u1[2] + u2[2]))
    C = at(bis, r / sin(φ / 2))
    θ1, θ2 = atan(T1[2] - C[2], T1[1] - C[1]), atan(T2[2] - C[2], T2[1] - C[1])
    sweep = mod(θ2 - θ1 + π, 2π) - π     # the short way round, past the corner
    [segment2d(E, T1), arc2d(C, r, θ1, sweep), segment2d(T2, E)]
end
_unit2(v) = (n = hypot(v[1], v[2]); (v[1] / n, v[2] / n))

function _blendtool(s::Solid, e::Coedge, r::Float64, kind::Symbol)
    f1, f2, e = _edgefaces(s, e)
    if e.k == 0
        f1.surface isa PlaneSurface && f2.surface isa PlaneSurface ||
            throw(ArgumentError("only straight edges between two flat faces can be rounded"))
        a, b = s.vertices[e.a], s.vertices[e.b]
        L = _norm(_sub(b, a))
        t = _mul(_sub(b, a), 1 / L)
        u1, u2, convex = _wedge(f1, f2, a, t)
        # the section in the plane across the edge: x along u1, y towards u2
        y = _unit(_sub(u2, _mul(u1, _dot(u2, u1))))
        z = _cross(u1, y)
        s2 = _section((0.0, 0.0), (1.0, 0.0), (_dot(u2, u1), _dot(u2, y)), r, kind)
        # an outside edge's cutter reaches a little past the ends, to cut cleanly
        m = convex ? 0.01 * L + 10 * _tol(s) : 0.0
        start = _dot(z, t) > 0 ? a : b
        o = _sub(start, _mul(z, m))
        return extrude(s2, L + 2m; at = _framemotor(o, u1, y)), convex
    end
    C = _circle(s, e)
    C isa Circle3 && C.r2 == C.r || throw(ArgumentError("only straight and circular edges can be rounded"))
    S1, S2 = f1.surface, f2.surface
    (S1 isa PlaneSurface && S2 isa CylinderSurface) || (S2 isa PlaneSurface && S1 isa CylinderSurface) ||
        throw(ArgumentError("only circular edges between a flat face and a cylinder can be rounded"))
    cyl = S1 isa CylinderSurface ? S1 : S2
    abs(abs(_dot(cyl.a, C.n)) - 1) < 1e-9 && _norm(_cross(_sub(C.c, cyl.c), cyl.a)) < 1e3 * _tol(s) ||
        throw(ArgumentError("the circle is not about the cylinder's axis"))
    e.a == e.b || throw(ArgumentError("only full circular edges can be rounded"))
    pts = _samples(s, e, 64)
    p, q = pts[1], pts[2]
    ax = C.n
    rad = _unit(_sub(p, C.c))
    t = _cross(ax, rad)                  # the tangent, the way the coedge runs
    _dot(t, _sub(q, p)) < 0 && (t = _mul(t, -1.0))
    u1, u2, convex = _wedge(f1, f2, p, t)
    # the section in the half plane through p: x radial, y along the axis
    R, h = _norm(_sub(p, C.c)), 0.0
    to2(u) = _unit2((_dot(u, rad), _dot(u, ax)))
    s2 = _section((R, h), to2(u1), to2(u2), r, kind)
    any(pc -> pc.a[1] < -1e-12 || pc.b[1] < -1e-12, s2) && throw(ArgumentError("the size is too large for the circle"))
    # revolve turns about its z axis, with the section's y along it
    return revolve(s2, 2π; at = _framemotor(C.c, rad, _cross(ax, rad))), convex
end
