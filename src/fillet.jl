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
between two planar faces, and circular edges (or arcs) between surfaces of revolution about
the circle's axis: planes square to it, cylinders, cones, spheres and tori (the rims of
holes and bosses, and the edges of turned parts). Closed edges where curved faces cross (a
branch pipe on a pipe, a cross hole) are rounded by a ball rolling along both faces: a tube
about the curve its centre runs on (see `PipeSurface`), and so are the edges of lofts' faces
along the smooth closed chain an edge is in (a loft's rim, the edge where a boss meets its
side, a rim running along fillets of the edges up the sides, rounded before), or an open
edge from one face to another (a loft's edge from cap to cap, or along a cap from corner to
corner: the tube is cut off by those faces; not yet where they are fillets; such edges
meeting at corners, rounded together, are mitred where their tubes meet). Edges of lofts'
faces, and closed edges where curved faces cross, are bevelled by a tool lofted through sections square to them (a ring round a
closed chain), taken away at outside edges and added at inside ones (cut off by the flat
faces an open edge ends on); their faces must meet at an angle, not almost smoothly.
Where three straight edges between planes, rounded with one radius (together or one after
another), meet at an outside corner, the corner is the ball touching all three faces; an
edge rounded after a larger fillet it runs into tangentially goes on round that fillet's rim
(unequal radii meeting smoothly: round the larger first); elsewhere where rounded edges meet, the
corner is the overlap of the separate fillets. The new faces are named `"fillet"` or `"chamfer"`.
"""
fillet(s::Solid, edge, r::Real) = _blend(s, edge, Float64(r), :fillet)
chamfer(s::Solid, edge, d::Real) = _blend(s, edge, Float64(d), :chamfer)

function _blend(s::Solid, names, r::Float64, kind::Symbol; trim = true)
    r > 0 || throw(ArgumentError("the size must be positive"))
    names = names isa AbstractString ? [names] : collect(names)
    # edges where curved faces cross: rounded in place, one after another
    rest = String[]
    opens = String[]
    original = Set(edgenames(s))
    for n in names
        found = edges(s, n)
        isempty(found) && n in original && continue      # (rounded with a chain before)
        isempty(found) && throw(ArgumentError("there is no edge named $n"))
        # an edge of a loft's patch (a rim, say): rounded along the smooth closed chain it
        # is in (names of the chain's other edges given too are then gone)
        if !any(e -> _crossedge(s, e), found) && any(e -> any(f -> f.surface isa NurbsSurface, _edgefaces(s, e)[1:2]), found)
            ch = _smoothchain(s, found[1])
            if kind == :chamfer
                s = ch === nothing ? _loftchamfer(s, found[1], r) : _rimchamfer(s, ch[1], r)
                continue
            end
            if ch !== nothing
                s = _chainfillet(s, ch[1], r)
            else
                # an open edge (a loft's edge from cap to cap, or along a cap): with the others
                # given, which may meet it at corners
                found[1].a != found[1].b || throw(ArgumentError("can't round this edge"))
                push!(opens, n)
            end
            continue
        end
        any(e -> _crossedge(s, e), found) || (push!(rest, n); continue)
        while (k = findfirst(e -> _crossedge(s, e), edges(s, n))) !== nothing
            if kind == :fillet
                s = _crossfillet(s, edges(s, n)[k], r)
            else
                # (bevelled by a ring round the closed chain the edge is in)
                ch = _smoothchain(s, edges(s, n)[k])
                ch === nothing && throw(ArgumentError("edges where curved faces cross can be bevelled where they close round"))
                s = _rimchamfer(s, ch[1], r)
            end
        end
        any(e -> !_crossedge(s, e) && !_isseam(s, e), edges(s, n)) && push!(rest, n)   # (not seams)
    end
    if !isempty(opens)
        es = [first(edges(s, n)) for n in opens]
        meet = any(i -> any(j -> j != i && !isdisjoint((es[i].a, es[i].b), (es[j].a, es[j].b)), eachindex(es)), eachindex(es))
        if meet
            s = _openfillets(s, es, r)
        else
            for n in opens
                s = _openfillet(s, first(edges(s, n)), r)
            end
        end
    end
    isempty(rest) && return s
    names = rest
    es = Coedge[]
    for n in names
        found = edges(s, n)
        isempty(found) && throw(ArgumentError("there is no edge named $n"))
        append!(es, found)
    end
    # an edge running on tangentially into the rim of an outside edge's larger fillet from
    # before (round that edge first, then these): rounded on round the rim too, the ball
    # rolling round the corner (unequal radii meeting smoothly)
    if kind == :fillet
        bigger(f) = f.surface isa CylinderSurface && f.surface.sense > 0 && endswith(f.name, "fillet") && f.surface.r > r * (1 + 1e-9)
        grown = true
        while grown
            grown = false
            for e in copy(es), v in (e.a, e.b), x in _edgelist(s)
                (x == e || x == reverse(e) || any(y -> y == x || y == reverse(x), es)) && continue
                v in (x.a, x.b) && x.k != 0 && _tangentat(s, e, v, x) || continue
                any(bigger, _edgefaces(s, x)[1:2]) || continue
                push!(es, x)
                grown = true
            end
        end
    end
    # where an edge runs on tangentially into another (a straight edge into a rounded
    # corner), the tools must meet end to end: their sections agree there, and an overrun
    # would meet the neighbor's tool or face tangentially
    tight = Set{Int}()
    all_es = _edgelist(s)
    for e in es, v in (e.a, e.b)
        e.a == e.b && continue
        any(x -> x != e && x != reverse(e) && v in (x.a, x.b) && _tangentat(s, e, v, x), all_es) && push!(tight, v)
    end
    cut, add = Solid[], Solid[]
    for e in es
        f1, f2, _ = _edgefaces(s, e)
        # (a straight edge between planes: the fillet's contact lines must be on the faces)
        if e.k == 0 && f1.surface isa PlaneSurface && f2.surface isa PlaneSurface
            g1, g2, eo = _edgefaces(s, e)
            pa, pb = s.vertices[eo.a], s.vertices[eo.b]
            mid = _mul(_add(pa, pb), 0.5)
            u1, u2, cv = _wedge(g1, g2, mid, _unit(_sub(pb, pa)))
            φ = acos(clamp(_dot(u1, u2), -1.0, 1.0))
            a = kind == :chamfer ? r : r / tan(φ / 2)
            tl = 1e3 * _tol(s)
            for (g, u) in ((g1, u1), (g2, u2))
                _locate3(_FaceData(s, g), _add(mid, _mul(u, a)), tl) == :outside &&
                    throw(ArgumentError("the $(kind == :fillet ? "radius" : "distance") is too large for the edge $(edgename(s, e)) (the $(kind) would run off its faces)"))
            end
        end
        # an outside edge that runs into another face (a wall, the side of a hole) is rounded
        # up to that face, as if the fillet went on and was cut off by it: the tool reaches
        # well past the end and is trimmed by the face's surface, on the edge's side
        # (not where it runs into an outside edge's fillet from before: the fillets overlap there,
        # as if rounded together)
        # (of the same radius: unequal ones keep being cut off by it)
        earlier(f) = f.surface isa CylinderSurface && f.surface.sense > 0 && endswith(f.name, "fillet") && abs(f.surface.r - r) <= 1e-9 * (1 + r)
        ends = e.a == e.b ? Tuple{Int,Face}[] : [(v, f) for v in (e.a, e.b) if !(v in tight) for f in s.faces
                                                  if f !== f1 && f !== f2 && any(l -> any(c -> v in (c.a, c.b), l), f.loops) && _trimmable(f.surface) && !earlier(f)]
        # (where it ends at such a fillet, its tool reaches on past that fillet's corner, as
        # the edge did before it was rounded)
        # (not where it runs on into another edge given: a tangent chain's tools meet end to end)
        atold = Set(v for v in (e.a, e.b) if e.a != e.b && !any(x -> x != e && x != reverse(e) && v in (x.a, x.b), es) &&
                    any(f -> earlier(f) && any(l -> any(c -> v in (c.a, c.b), l), f.loops), s.faces))
        rold = maximum((f.surface.r for f in s.faces if earlier(f) && any(v -> any(l -> any(c -> v in (c.a, c.b), l), f.loops), atold)); init = 0.0)
        # (there the overlap's edge runs on from it tangentially, but this tool must reach on)
        tight_e = setdiff(tight, atold)
        tool, convex = isempty(atold) ? _blendtool(s, e, r, kind; tight) : _blendtool(s, e, r, kind; tight = tight_e, long = atold, reach = 1.5 * (r + rold))
        if trim && convex && !isempty(ends)
            mid = _edgemid(s, e)
            L = 10 * _extent(s.vertices) + 10r
            # (a long overrun may come out of the face again beyond a narrow feature: then
            # shorter ones)
            for k in (3.0, 1.5, 0.75)
                t = try
                    x, _ = _blendtool(s, e, r, kind; tight = tight_e, long = union(Set(first.(ends)), atold), reach = max(k * r, 1.5 * (r + rold)))
                    for (v, f) in ends
                        # where nothing is beyond the face (the inside of a hole), the tool
                        # may reach a little past it, which avoids faces on top of each other
                        ε = _emptybeyond(s, e, v, r) ? 0.05r : 0.0
                        ins = _inside(f.surface, mid)
                        H = _halfsolid(f.surface, L, ins ? ε : -ε)
                        x = ins ? x ∩ H : setdiff(x, H)
                    end
                    x
                catch err
                    err isa InterruptException && rethrow()
                    nothing
                end
                t === nothing || (tool = t; break)
            end
        end
        # the new faces are named "fillet" or "chamfer"; the tool's others meet faces of s
        push!(convex ? cut : add, _rename(tool, Dict(n => string(kind) for n in facenames(tool))))
    end
    out = s
    try
        isempty(cut) || (out = setdiff(out, reduce(∪, cut)))
        isempty(add) || (out = reduce(∪, add; init = out))
    catch err
        # (trimmed ends can meet in degenerate ways, e.g. tangent to the side of a hole:
        # then the fillets end where their edges do)
        (trim && !(err isa InterruptException)) || rethrow()
        return _blend(s, names, r, kind; trim = false)
    end
    kind == :fillet ? _laterballs(_ballcorners(s, out, es, r), r) : out
end

# Where three straight edges rounded together meet at an outside corner of three planes, the
# corner is the ball touching all three (its centre c at distance r from each): each fillet's
# section square to its edge through c is a great circle of it. The corner beyond those
# sections (K, toward the vertex) is cut away and the ball's part in K put in instead; they
# meet in the sections, where the fillets' cut faces are the ball's sectors.
function _ballcorners(s::Solid, out::Solid, es::Vector{Coedge}, r)
    ons(e) = any(x -> x == e || x == reverse(e), es)
    for v in eachindex(s.vertices)
        at = unique(e -> minmax(e.a, e.b), [e for e in _edgelist(s) if v in (e.a, e.b)])
        (length(at) == 3 && all(ons, at) && all(e -> e.k == 0, at)) || continue
        fs = unique(objectid, [f for e in at for f in _edgefaces(s, e)[1:2]])
        (length(fs) == 3 && all(f -> f.surface isa PlaneSurface, fs)) || continue
        convex(e) = ((f1, f2, e) = _edgefaces(s, e); _wedge(f1, f2, _edgemid(s, e), _unit(_sub(s.vertices[e.b], s.vertices[e.a])))[3])
        all(convex, at) || continue
        p = s.vertices[v]
        out = _putball(out, [_normal_at(f.surface, p) for f in fs], p, r)
    end
    out
end
# The ball corner at the corner p of three planes (outward normals ns): the corner beyond the
# sections through its centre (square to the fillets' axes) cut away and its part there put in.
# (A corner too tight for the ball: left so.)
function _putball(out::Solid, ns, p, r)
    c = _solve3(Tuple(ns), Tuple(_dot(n, p) - r for n in ns))
    ts = [(t = _unit(_cross(ns[i], ns[j])); _dot(t, _sub(p, c)) < 0 ? _mul(t, -1.0) : t) for (i, j) in ((1, 2), (2, 3), (1, 3))]
    any(t -> _dot(t, _sub(p, c)) <= 1e-9 * r, ts) && return out
    L = 2 * (_norm(_sub(p, c)) + r)
    K = box(_sub(c, (L, L, L)), _add(c, (L, L, L)))
    for t in ts
        x = _unit(_cross(t, abs(t[1]) < 0.9 ? (1.0, 0.0, 0.0) : (0.0, 1.0, 0.0)))
        K = K ∩ transform(box((-2L, -2L, 0), (2L, 2L, 2L)), _framemotor(c, x, _cross(t, x)))
    end
    ball = _rename(sphere(c, r) ∩ K, Dict(n => "fillet" for n in facenames(sphere(c, r))))
    setdiff(out, K) ∪ ball
end
# Corners where fillets of radius r rounded in separate steps overlap: three cylinders of
# that radius meeting each other (in their overlaps' edges), their axes through one point
# (the ball's centre), each touching two of three planes (the corner's faces): made balls too.
function _laterballs(s::Solid, r)
    scale = 1 + maximum(p -> maximum(abs, p), s.vertices; init = 0.0)
    tol = 1e-7 * scale
    isfillet(f) = f.surface isa CylinderSurface && abs(f.surface.r - r) <= 1e-9 * (1 + r) && endswith(f.name, "fillet")
    cyl = [k for (k, f) in enumerate(s.faces) if isfillet(f)]
    length(cyl) >= 3 || return s
    owner = Dict{Tuple{Int,Int},Vector{Int}}()
    for (k, f) in enumerate(s.faces), l in f.loops, e in l
        push!(get!(owner, minmax(e.a, e.b), Int[]), k)
    end
    nb = Dict(k => Set(o for es in values(owner) if k in es for o in es if o != k) for k in eachindex(s.faces))
    # the point nearest two axes (nothing if they're parallel)
    function axesmeet(A, B)
        w = _cross(A.a, B.a)
        _norm(w) < 1e-9 && return nothing
        d = _sub(B.c, A.c)
        t = _dot(_cross(d, B.a), w) / _dot(w, w)
        u = _dot(_cross(d, A.a), w) / _dot(w, w)
        x, y = _add(A.c, _mul(A.a, t)), _add(B.c, _mul(B.a, u))
        _norm(_sub(x, y)) <= tol ? _mul(_add(x, y), 0.5) : nothing
    end
    ondist(A, x) = (w = _sub(x, A.c); _norm(_sub(w, _mul(A.a, _dot(w, A.a)))))
    done = V3[c.c for c in (f.surface for f in s.faces) if c isa SphereSurface]
    jobs = []
    for i in eachindex(cyl), j in i+1:length(cyl), k in j+1:length(cyl)
        a, b, c = cyl[i], cyl[j], cyl[k]
        (b in nb[a] && c in nb[a] && c in nb[b]) || continue
        A, B, C = s.faces[a].surface, s.faces[b].surface, s.faces[c].surface
        x = axesmeet(A, B)
        x === nothing && continue
        abs(ondist(C, x)) <= tol || continue
        any(y -> _norm(_sub(y, x)) <= tol, done) && continue
        # the planes: flat neighbours of the three, touching them (at distance r from x)
        pls = PlaneSurface[]
        for q in (a, b, c), o in nb[q]
            S = s.faces[o].surface
            S isa PlaneSurface && abs(abs(_sdist(S, x)) - r) <= tol || continue
            any(P -> _coincident(P, S, tol) !== nothing, pls) || push!(pls, S)
        end
        length(pls) == 3 || continue
        ns = [_normal_at(P, x) for P in pls]
        all(P -> _sdist(P, x) < 0, pls) || continue          # (an outside corner)
        p = _solve3(Tuple(ns), Tuple(_dot(n, x) + r for n in ns))
        push!(jobs, (ns, p))
        push!(done, x)
    end
    for (ns, p) in jobs
        s = _putball(s, ns, p, r)
    end
    s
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

# whether edges e and x meet tangentially at their common vertex v
function _edgetangent(s::Solid, e::Coedge, v::Int)
    e.k == 0 && return _unit(_sub(s.vertices[e.b], s.vertices[e.a]))
    C = _circle(s, e)
    C isa Circle3 && return _unit(_cross(C.n, _sub(s.vertices[v], C.c)))
    # (other curves: a one-sided difference of second order along the edge from its end)
    K, a, b = _curve(s, e)
    t, h = v == e.a ? (a, 1e-4 * (b - a)) : (b, -1e-4 * (b - a))
    _unit(_mul(_add(_sub(_mul(_eval(K, t + h), 4.0), _mul(_eval(K, t), 3.0)), _mul(_eval(K, t + 2h), -1.0)), sign(h)))
end
function _tangentat(s::Solid, e::Coedge, v::Int, x::Coedge)
    d1, d2 = _edgetangent(s, e, v), _edgetangent(s, x, v)
    (d1 === nothing || d2 === nothing) && return false
    _norm(_cross(d1, d2)) < 1e-6
end

_trimmable(S) = S isa PlaneSurface || S isa CylinderSurface || S isa SphereSurface
# the solid on the inside of a surface (the positive side of a plane's normal; the inside
# of a cylinder or sphere), big enough to hold everything near the model
# (grown by ε, outwards)
function _halfsolid(S::PlaneSurface, L, ε = 0.0)
    n = _normal(S.plane)
    o = _mul(n, -_sdist(S, (0.0, 0.0, 0.0)) - ε)
    u = _unit(_cross(n, abs(n[1]) < 0.9 ? (1.0, 0.0, 0.0) : (0.0, 1.0, 0.0)))
    box((-L, -L, 0), (L, L, L)) |> (B -> transform(B, _framemotor(o, u, _cross(n, u))))
end
_halfsolid(S::CylinderSurface, L, ε = 0.0) = cylinder(S.r + ε, 2L; at = _framemotor(_sub(S.c, _mul(S.a, L)), S.e1, _cross(S.a, S.e1)))
_halfsolid(S::SphereSurface, L, ε = 0.0) = sphere(S.c, S.r + ε)
# whether there is no material just beyond the end v of edge e, near the corner
function _emptybeyond(s::Solid, e::Coedge, v::Int, r)
    f1, f2, e = _edgefaces(s, e)
    p = s.vertices[v]
    q = e.k == 0 ? s.vertices[v == e.a ? e.b : e.a] : _edgemid(s, e)
    t = _unit(_sub(p, q))
    if e.k != 0                       # along the circle, away from the edge
        C = _circle(s, e)
        t = _unit(_cross(C.n, _sub(p, C.c)))
        _dot(t, _sub(p, q)) < 0 && (t = _mul(t, -1.0))
    end
    # (the faces' inward directions for the edge's direction in the first face)
    te = v == e.b ? t : _mul(t, -1.0)
    u1, u2, _ = _wedge(f1, f2, p, te)
    x = _add(p, _add(_mul(t, 0.5r), _mul(_add(u1, u2), 0.25r)))
    FS = [_FaceData(s, f) for f in s.faces]
    _classify(x, (0.0, 0.0, 1.0), FS, 1e-9 * _extent(s.vertices)) == :outside
end
_inside(S::PlaneSurface, p) = _sdist(S, p) > 0
_inside(S::CylinderSurface, p) = _norm(_radial(S, p)) < S.r
_inside(S::SphereSurface, p) = _norm(_sub(p, S.c)) < S.r
# a point in the middle of an edge
function _edgemid(s::Solid, e::Coedge)
    e.k == 0 && return _mul(_add(s.vertices[e.a], s.vertices[e.b]), 0.5)
    pts = _samples(s, e, 256)
    pts[cld(length(pts), 2)]
end

function _blendtool(s::Solid, e::Coedge, r::Float64, kind::Symbol; tight = Set{Int}(), long = Set{Int}(), reach = 3r)
    f1, f2, e = _edgefaces(s, e)
    (f1.surface isa NurbsSurface || f2.surface isa NurbsSurface) &&
        throw(ArgumentError("of the edges of lofted faces, only closed ones where they cross other faces can be rounded yet"))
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
        sv, ev = _dot(z, t) > 0 ? (e.a, e.b) : (e.b, e.a)
        mover(v) = v in tight ? 0.0 : v in long && convex ? m + reach : m
        m0, m1 = mover(sv), mover(ev)
        o = _sub(s.vertices[sv], _mul(z, m0))
        return extrude(s2, L + m0 + m1; at = _framemotor(o, u1, y)), convex
    end
    C = _circle(s, e)
    C isa Circle3 && C.r2 == C.r || throw(ArgumentError("only straight and circular edges can be rounded"))
    pts = _samples(s, e, 64)
    p, q = pts[1], pts[2]
    ax = C.n
    rad = _unit(_sub(p, C.c))
    t = _cross(ax, rad)                  # the tangent, the way the coedge runs
    _dot(t, _sub(q, p)) < 0 && (t = _mul(t, -1.0))
    u1, u2, convex = _wedge(f1, f2, p, t)
    # the section in the half plane through p: x radial, y along the axis; both faces must
    # be surfaces of revolution about the circle's axis, whose meridians are lines or circles
    to2(v) = (_dot(v, rad), _dot(v, ax))
    tol = 1e3 * _tol(s)
    m1 = _meridian2(f1.surface, C, ax, to2, tol)
    m2 = _meridian2(f2.surface, C, ax, to2, tol)
    E = (_norm(_sub(p, C.c)), 0.0)
    R = E[1]
    n1, n2 = _unit2(to2(_normal_at(f1.surface, p))), _unit2(to2(_normal_at(f2.surface, p)))
    s2 = _revsection(E, m1, m2, _unit2(to2(u1)), _unit2(to2(u2)), n1, n2, convex, r, kind)
    # revolve turns counterclockwise about its z axis (here ax) from its x axis, with the
    # section's y along z: a full circle, or the arc's angle from the end where it starts
    # counterclockwise (an outside edge's cutter a little more at both ends, to cut cleanly)
    φ = _sweep(s, e)
    if φ < 2π
        sv, ev = _dot(t, _cross(ax, rad)) > 0 ? (e.a, e.b) : (e.b, e.a)
        rad0 = _unit(_sub(s.vertices[sv], C.c))
        δ = convex ? 0.01φ + 10 * _tol(s) / R : 0.0
        δover(v) = v in tight ? 0.0 : v in long && convex ? δ + reach / R : δ
        δ0, δ1 = δover(sv), δover(ev)
        if φ + δ0 + δ1 < 2π
            rad0 = _sub(_mul(rad0, cos(δ0)), _mul(_cross(ax, rad0), sin(δ0)))
            return revolve(s2, φ + δ0 + δ1; at = _framemotor(C.c, rad0, _cross(ax, rad0))), convex
        end
    end
    return revolve(s2, 2π; at = _framemotor(C.c, rad, _cross(ax, rad))), convex
end

# the meridian of a surface of revolution about the axis of circle C, in the half plane
# (x radial, y along ax, from C.c): (:line, nothing) for planes square to the axis,
# cylinders and cones (the line is the face's direction at the edge), or (:circle, (Q, ρ))
# for spheres and tori
function _meridian2(S::Surface, C::Circle3, ax::V3, to2, tol)
    onaxis(c) = _norm(_cross(_sub(c, C.c), ax)) <= tol
    if S isa PlaneSurface
        abs(abs(_dot(_normal(S.plane), ax)) - 1) < 1e-9 && return (:line, nothing)
    elseif S isa CylinderSurface || S isa ConeSurface
        abs(abs(_dot(S.a, ax)) - 1) < 1e-9 && onaxis(S.c) && return (:line, nothing)
    elseif S isa SphereSurface
        onaxis(S.c) && return (:circle, ((0.0, to2(_sub(S.c, C.c))[2]), S.r))
    elseif S isa TorusSurface
        abs(abs(_dot(S.a, ax)) - 1) < 1e-9 && onaxis(S.c) && return (:circle, ((S.R, to2(_sub(S.c, C.c))[2]), S.r))
    end
    throw(ArgumentError("only circular edges between surfaces about the circle's axis (planes, cylinders, cones, spheres, tori) can be rounded"))
end

# the section of the tool for a circular edge: from the corner E along the first face's
# meridian to where the fillet (or chamfer) starts, across, and back along the second face's
_unitdir2(a, b) = _unit2((b[1] - a[1], b[2] - a[2]))
_short(θa, θb) = mod(θb - θa + π, 2π) - π
function _along(E, m, u, d)                       # the point at distance d from E into the face
    m[1] == :line && return (E[1] + d * u[1], E[2] + d * u[2])
    Q, ρ = m[2]
    θ = atan(E[2] - Q[2], E[1] - Q[1])
    w = (-(E[2] - Q[2]), E[1] - Q[1])             # counterclockwise about Q
    dθ = 2asin(min(1.0, d / (2ρ))) * (w[1] * u[1] + w[2] * u[2] > 0 ? 1 : -1)
    (Q[1] + ρ * cos(θ + dθ), Q[2] + ρ * sin(θ + dθ))
end
function _foot(E, m, u, c)                         # the nearest point of the meridian to c
    m[1] == :line && (k = (c[1] - E[1]) * u[1] + (c[2] - E[2]) * u[2]; return (E[1] + k * u[1], E[2] + k * u[2]))
    Q, ρ = m[2]
    v = _unitdir2(Q, c)
    (Q[1] + ρ * v[1], Q[2] + ρ * v[2])
end
function _piece2(E, m, a, b)                       # the meridian between two of its points
    m[1] == :line && return segment2d(a, b)
    Q, ρ = m[2]
    θa, θb = atan(a[2] - Q[2], a[1] - Q[1]), atan(b[2] - Q[2], b[1] - Q[1])
    arc2d(Q, ρ, θa, _short(θa, θb))
end
# the fillet circle's center: at distance r from both meridians, on the material side of
# both faces for an outside edge (σ = -1) or outside both for an inside edge (σ = +1)
function _offset(E, m, u, n, σr)
    m[1] == :line && return (:line, ((E[1] + σr * n[1], E[2] + σr * n[2]), u))
    Q, ρ = m[2]
    away = (E[1] - Q[1]) * n[1] + (E[2] - Q[2]) * n[2] > 0
    (:circle, (Q, away ? ρ + σr : ρ - σr))
end
function _meets2(A, B)
    if A[1] == :line && B[1] == :line
        (p, u), (q, v) = A[2], B[2]
        d = u[1] * v[2] - u[2] * v[1]
        abs(d) < 1e-12 && return NTuple{2,Float64}[]
        k = ((q[1] - p[1]) * v[2] - (q[2] - p[2]) * v[1]) / d
        return [(p[1] + k * u[1], p[2] + k * u[2])]
    elseif A[1] == :circle && B[1] == :line
        return _meets2(B, A)
    elseif A[1] == :line
        (p, u), (Q, ρ) = A[2], B[2]
        w = (p[1] - Q[1], p[2] - Q[2])
        b = w[1] * u[1] + w[2] * u[2]
        disc = b^2 - (w[1]^2 + w[2]^2 - ρ^2)
        disc < 0 && return NTuple{2,Float64}[]
        return [(p[1] + k * u[1], p[2] + k * u[2]) for k in (-b - sqrt(disc), -b + sqrt(disc))]
    end
    (P, ρ1), (Q, ρ2) = A[2], B[2]
    D = hypot(Q[1] - P[1], Q[2] - P[2])
    (D < 1e-12 || D > ρ1 + ρ2 || D < abs(ρ1 - ρ2)) && return NTuple{2,Float64}[]
    l = (D^2 + ρ1^2 - ρ2^2) / (2D)
    h = sqrt(max(ρ1^2 - l^2, 0.0))
    e = ((Q[1] - P[1]) / D, (Q[2] - P[2]) / D)
    M = (P[1] + l * e[1], P[2] + l * e[2])
    [(M[1] - h * e[2], M[2] + h * e[1]), (M[1] + h * e[2], M[2] - h * e[1])]
end
function _revsection(E, m1, m2, u1, u2, n1, n2, convex, r, kind)
    φ = acos(clamp(u1[1] * u2[1] + u1[2] * u2[2], -1.0, 1.0))
    (φ < 1e-6 || φ > π - 1e-6) && throw(ArgumentError("the faces at the edge are tangent"))
    if kind == :chamfer
        T1, T2 = _along(E, m1, u1, r), _along(E, m2, u2, r)
        return [_piece2(E, m1, E, T1), segment2d(T1, T2), _piece2(E, m2, T2, E)]
    end
    σr = convex ? -r : r
    bis = _unit2((u1[1] + u2[1], u1[2] + u2[2]))
    guess = (E[1] + bis[1] * r / sin(φ / 2), E[2] + bis[2] * r / sin(φ / 2))
    cs = _meets2(_offset(E, m1, u1, n1, σr), _offset(E, m2, u2, n2, σr))
    isempty(cs) && throw(ArgumentError("the size is too large for the faces at the edge"))
    c = argmin(x -> hypot(x[1] - guess[1], x[2] - guess[2]), cs)
    T1, T2 = _foot(E, m1, u1, c), _foot(E, m2, u2, c)
    θ1, θ2 = atan(T1[2] - c[2], T1[1] - c[1]), atan(T2[2] - c[2], T2[1] - c[1])
    [_piece2(E, m1, E, T1), arc2d(c, r, θ1, _short(θ1, θ2)), _piece2(E, m2, T2, E)]
end
