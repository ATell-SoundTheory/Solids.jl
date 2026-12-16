# STEP export (ISO 10303-21, AP214): solids as manifold B-reps with analytic surfaces.
# Lines, circles and ellipses are written exactly; other curves (intersections of curved
# surfaces) as cubic B-splines through points along them.

"""
    write_step(io_or_path, s::Solid; name = "solid", tol = 0)
    write_step(io_or_path, bodies; name = "model", tol = 0)

Write a solid, or named bodies (`name => solid` pairs, e.g. the bodies of a [`Model`](@ref)),
as a STEP file (AP214) in millimetres. Planes, cylinders, cones, spheres and tori are
written exactly, and so are straight, circular and elliptic edges; other edges become
cubic B-splines within `tol` of the curve (by default `1e-5` of the size of the model).
Each body becomes one solid per connected part, with its voids.
"""
function write_step(io::IO, bodies::AbstractVector{<:Pair{<:AbstractString,Solid}}; name::AbstractString = "model", tol::Real = 0)
    w = _StepWriter()
    boxes = [boundingbox(s) for (_, s) in bodies if !isempty(s.faces)]
    size = isempty(boxes) ? 1.0 : _norm(_sub(reduce((a, b) -> max.(a, b), last.(boxes)), reduce((a, b) -> min.(a, b), first.(boxes))))
    tol = tol > 0 ? Float64(tol) : 1e-5 * max(size, 1e-9)
    items = String[]
    for (n, s) in bodies
        append!(items, _stepbody!(w, s, String(n), tol))
    end
    _stepfile(io, w, items, String(name))
    nothing
end
write_step(io::IO, s::Solid; name::AbstractString = "solid", kw...) = write_step(io, [String(name) => s]; name, kw...)
write_step(path::AbstractString, x; kw...) = open(io -> write_step(io, x; kw...), path, "w")

mutable struct _StepWriter
    lines::Vector{String}
end
_StepWriter() = _StepWriter(String[])
_ent!(w::_StepWriter, s::AbstractString) = (push!(w.lines, s); "#$(length(w.lines))")

_sreal(x::Real) = (t = repr(Float64(x) == 0 ? 0.0 : Float64(x)); replace(occursin('.', t) || occursin('e', t) ? t : t * ".", "e" => "E"))
_sstr(s::AbstractString) = "'" * replace(map(c -> isascii(c) && isprint(c) ? c : '_', s), "'" => "''") * "'"
_slist(xs) = "(" * join(xs, ",") * ")"
_sbool(b::Bool) = b ? ".T." : ".F."

_spt!(w, p) = _ent!(w, "CARTESIAN_POINT('',$(_slist(_sreal.(p))))")
_sdir!(w, d) = _ent!(w, "DIRECTION('',$(_slist(_sreal.(_unit(d)))))")
function _sax!(w, o, z, x)
    z = _unit(z)
    x = _unit(_sub(x, _mul(z, _dot(x, z))))      # exactly at right angles
    _ent!(w, "AXIS2_PLACEMENT_3D('',$(_spt!(w, o)),$(_sdir!(w, z)),$(_sdir!(w, x)))")
end
_anyperp(a::V3) = _frame(_plane(a, (0.0, 0.0, 0.0)))[2]

# --- surfaces: (entity, same sense as the outward normal) ---------------------------------------

function _stepsurface!(w, S::PlaneSurface)
    o, u, _ = _frame(S.plane)
    _ent!(w, "PLANE('',$(_sax!(w, o, _normal(S.plane), u)))"), true
end
# A patch's offset: a bicubic B-spline through its points on a grid (its basis's domain and
# a little beyond), fine enough to be within 1e-7 of the model's size. (An OFFSET_SURFACE
# would be exact, but readers want a basis at least C¹ in its parameters, and a loft's
# patches are only G¹ where their arcs' spans meet.) Its normal is the patch's.
function _stepsurface!(w, O::NurbsOffset)
    u0, u1, v0, v1 = -0.02, 1.02, -0.02, 1.02
    scale = 1.0 + maximum(q -> _norm(q[3]), O.grid)
    local rows, Uu, Uv
    for (nu, nv) in ((24, 12), (48, 24), (96, 48), (192, 96))
        us, vs = range(u0, u1; length = nu), range(v0, v1; length = nv)
        G = [_npoint(O, u, v) for u in us, v in vs]
        Uu, Pu = _interpgrid(nu)
        Uv, Pv = _interpgrid(nv)
        C = [Pu * [G[i, j][k] for i in 1:nu, j in 1:nv] * Pv' for k in 1:3]
        cp(i, j) = (C[1][i, j], C[2][i, j], C[3][i, j])
        function ev(a, b)
            su, sv = _bspan(Uu, 3, a, nu - 1), _bspan(Uv, 3, b, nv - 1)
            Nu, Nv = _bbasis(Uu, 3, su, a), _bbasis(Uv, 3, sv, b)
            reduce(_add, (_mul(cp(su - 4 + i, sv - 4 + j), Nu[i] * Nv[j]) for i in 1:4, j in 1:4))
        end
        err = maximum(_norm(_sub(ev((i - 0.5) / (nu - 1), (j - 0.5) / (nv - 1)), _npoint(O, u0 + (u1 - u0) * (i - 0.5) / (nu - 1), v0 + (v1 - v0) * (j - 0.5) / (nv - 1))))
                      for i in 1:3:nu-1, j in 1:3:nv-1)
        rows = [_slist([_spt!(w, cp(i, j)) for j in 1:nv]) for i in 1:nu]
        err < 1e-7 * scale && break
    end
    mult(U, ks) = [count(==(k), U) for k in ks]
    ku, kv = unique(Uu), unique(Uv)
    _ent!(w, "B_SPLINE_SURFACE_WITH_KNOTS('',3,3,$(_slist(rows)),.UNSPECIFIED.,.F.,.F.,.F.,$(_slist(mult(Uu, ku))),$(_slist(mult(Uv, kv))),$(_slist(_sreal.(ku))),$(_slist(_sreal.(kv))),.UNSPECIFIED.)"), O.S.sense > 0
end
# a NURBS patch as it is (S_u × S_v outward with sense +1)
function _stepsurface!(w, S::NurbsSurface)
    rows = [_slist([_spt!(w, S.P[i, j]) for j in axes(S.P, 2)]) for i in axes(S.P, 1)]
    ku, kv = unique(S.U), unique(S.V)
    mult(U, ks) = [count(==(k), U) for k in ks]
    wrows = _slist([_slist(_sreal.(S.W[i, :])) for i in axes(S.W, 1)])
    _ent!(w, "(BOUNDED_SURFACE() B_SPLINE_SURFACE($(S.pu),$(S.pv),$(_slist(rows)),.UNSPECIFIED.,.F.,.F.,.F.) " *
             "B_SPLINE_SURFACE_WITH_KNOTS($(_slist(mult(S.U, ku))),$(_slist(mult(S.V, kv))),$(_slist(_sreal.(ku))),$(_slist(_sreal.(kv))),.UNSPECIFIED.) " *
             "GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE($wrows) REPRESENTATION_ITEM('') SURFACE())"), S.sense > 0
end
_stepsurface!(w, S::CylinderSurface) = _ent!(w, "CYLINDRICAL_SURFACE('',$(_sax!(w, S.c, S.a, S.e1)),$(_sreal(S.r)))"), S.sense > 0
function _stepsurface!(w, S::ConeSurface)
    abs(S.β) < 1e-12 && return _ent!(w, "CYLINDRICAL_SURFACE('',$(_sax!(w, S.c, S.a, S.e1)),$(_sreal(S.ρ0)))"), S.sense > 0
    # a positive semi-angle about the axis turned toward the wider end, at a radius ≥ 0
    a = S.β > 0 ? S.a : _mul(S.a, -1)
    o, ρ = S.ρ0 >= 0 ? (S.c, S.ρ0) : (_apex(S), 0.0)
    _ent!(w, "CONICAL_SURFACE('',$(_sax!(w, o, a, S.e1)),$(_sreal(ρ)),$(_sreal(abs(S.β))))"), S.sense > 0
end
_stepsurface!(w, S::SphereSurface) = _ent!(w, "SPHERICAL_SURFACE('',$(_sax!(w, S.c, S.d, _anyperp(S.d))),$(_sreal(S.r)))"), S.sense > 0
function _stepsurface!(w, S::TorusSurface)
    ax = _sax!(w, S.c, S.a, S.e1)
    abs(S.R) < 1e-12 && return _ent!(w, "SPHERICAL_SURFACE('',$ax,$(_sreal(S.r)))"), S.sense > 0
    # the tube is around the circle of radius R (on the other side of the axis if R < 0);
    # a torus whose tube crosses the axis is degenerate: its outer (apple) or inner
    # (lemon) part
    if abs(S.R) > S.r
        _ent!(w, "TOROIDAL_SURFACE('',$ax,$(_sreal(abs(S.R))),$(_sreal(S.r)))"), S.sense > 0
    else
        _ent!(w, "DEGENERATE_TOROIDAL_SURFACE('',$ax,$(_sreal(abs(S.R))),$(_sreal(S.r)),$(_sbool(S.R > 0)))"), S.sense > 0
    end
end

# --- curves -----------------------------------------------------------------------------------

function _stepcurve!(w, s::Solid, e::Coedge, tol)
    a, b = s.vertices[e.a], s.vertices[e.b]
    if e.k == 0
        d = _sub(b, a)
        return _ent!(w, "LINE('',$(_spt!(w, a)),$(_ent!(w, "VECTOR('',$(_sdir!(w, d)),$(_sreal(_norm(d))))")))"), true
    end
    C = _circle(s, e)
    if C isa Circle3
        ax = _sax!(w, C.c, C.n, C.e1)
        c = _isellipse(C) ? _ent!(w, "ELLIPSE('',$ax,$(_sreal(C.r)),$(_sreal(C.r2)))") : _ent!(w, "CIRCLE('',$ax,$(_sreal(C.r)))")
        return c, e.k > 0
    end
    if C isa Nurbs3     # as it is, running with the coedge if its parameter does
        ks = unique(C.U)
        c = _ent!(w, "(BOUNDED_CURVE() B_SPLINE_CURVE($(C.p),$(_slist([_spt!(w, q) for q in C.P])),.UNSPECIFIED.,.F.,.F.) " *
                     "B_SPLINE_CURVE_WITH_KNOTS($(_slist([count(==(k), C.U) for k in ks])),$(_slist(_sreal.(ks))),.UNSPECIFIED.) " *
                     "CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE($(_slist(_sreal.(C.W)))) REPRESENTATION_ITEM(''))")
        return c, C.dir * e.k > 0
    end
    pts = _samples(s, e, _Res(16, tol))
    push!(pts, b)
    _stepbspline!(w, pts), true
end

# A fillet's tube has no STEP surface type: a rational B-spline surface, quadratic around the
# tube (its cross sections exact arcs, in pieces of at most a quarter turn) and cubic along it
# (the arcs' control points interpolated through cross sections at u spaced as the domain is),
# over the face's range in its domain and a little beyond. The weights depend on the angle
# of the pieces only: the same for every cross section, so interpolating the points is
# interpolating the weighted points. Its normal is the parameters' cross product.
function _steppipe!(w, s::Solid, f::Face)
    S = f.surface::PipeSurface
    lps = _loops2d(s, f)
    qs = [_at(p, t) for l in lps for p in l for t in range(0.0, 1.0; length = 9)]
    (u0, u1), (v0, v1) = extrema(first, qs), extrema(last, qs)
    mu, mv = 0.01 * (u1 - u0) + 1e-6 * S.r, 0.02 * (v1 - v0) + 1e-6 * S.r
    us = range(u0 - mu, u1 + mu; length = clamp(ceil(Int, (u1 - u0) / (0.15 * S.r)), 16, 256))
    φ0, φ1 = (v0 - mv) / S.r, (v1 + mv) / S.r
    m = max(1, ceil(Int, (φ1 - φ0) / (π / 2) - 1e-9))     # arcs of at most a quarter turn
    δ = (φ1 - φ0) / m
    ws = [isodd(j) ? 1.0 : cos(δ / 2) for j in 1:2m+1]
    # each cross section's arc: the ends of the pieces and their tangents' meets
    function arc(u)
        c, _, d1, b1 = _pframe(S, u / S.ρ)
        e(φ, ρ) = _pworld(S, _add(c, _mul(_add(_mul(d1, cos(φ)), _mul(b1, sin(φ))), ρ)))
        [isodd(j) ? e(φ0 + (j - 1) ÷ 2 * δ, S.r) : e(φ0 + (j - 1) / 2 * δ, S.r / cos(δ / 2)) for j in 1:2m+1]
    end
    A = reduce(hcat, [arc(u) for u in us])                   # (2m + 1) × (number of sections)
    Uu, Pu = _interpgrid(length(us))
    C = [Pu * [A[j, i][k] for i in axes(A, 2)] for j in axes(A, 1), k in 1:3]
    rows = [_slist([_spt!(w, (C[j, 1][i], C[j, 2][i], C[j, 3][i])) for j in axes(A, 1)]) for i in axes(A, 2)]
    ku = unique(Uu)
    kv = [φ0 + δ * k for k in 0:m]
    mu_ = [count(==(k), Uu) for k in ku]
    mv_ = [3; fill(2, m - 1); 3]
    wrows = _slist([_slist(_sreal.(ws)) for _ in axes(A, 2)])
    surf = _ent!(w, "(BOUNDED_SURFACE() B_SPLINE_SURFACE(3,2,$(_slist(rows)),.UNSPECIFIED.,.F.,.F.,.F.) " *
                    "B_SPLINE_SURFACE_WITH_KNOTS($(_slist(mu_)),$(_slist(mv_)),$(_slist(_sreal.(ku))),$(_slist(_sreal.(kv))),.UNSPECIFIED.) " *
                    "GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE($wrows) REPRESENTATION_ITEM('') SURFACE())")
    x, n = _pjac(S, (u0 + u1) / 2, (v0 + v1) / 2)
    surf, _dot(n, _normal_at(S, x)) > 0
end
# cubic interpolation at n uniform parameters: the knots and the inverse of the matrix of
# basis functions there
function _interpgrid(n)
    p = 3
    ū = collect(range(0.0, 1.0; length = n))
    U = [zeros(p + 1); [sum(ū[j+1:j+p]) / p for j in 1:n-1-p]; ones(p + 1)]
    N = zeros(n, n)
    for (k, u) in enumerate(ū)
        span = _bspan(U, p, u, n - 1)
        N[k, span-p:span] = _bbasis(U, p, span, u)
    end
    U, inv(N)
end

# a cubic B-spline through the points (Piegl & Tiller, global interpolation with chord
# length parameters)
function _stepbspline!(w, pts::Vector{V3})
    n = length(pts) - 1
    p = min(3, n)
    d = [_norm(_sub(pts[k+1], pts[k])) for k in 1:n]
    L = sum(d)
    ū = [0.0; cumsum(d) ./ L]
    ū[end] = 1.0
    U = [zeros(p + 1); [sum(ū[j+1:j+p]) / p for j in 1:n-p]; ones(p + 1)]
    N = zeros(n + 1, n + 1)
    for (k, u) in enumerate(ū)
        span = _bspan(U, p, u, n)
        N[k, span-p:span] = _bbasis(U, p, span, u)
    end
    Q = [pts[k][j] for k in 1:n+1, j in 1:3]
    P = N \ Q
    knots = unique(U)
    mults = [count(==(k), U) for k in knots]
    cps = [_spt!(w, (P[k, 1], P[k, 2], P[k, 3])) for k in 1:n+1]
    _ent!(w, "B_SPLINE_CURVE_WITH_KNOTS('',$p,$(_slist(cps)),.UNSPECIFIED.,.F.,.F.,$(_slist(mults)),$(_slist(_sreal.(knots))),.UNSPECIFIED.)")
end
# the knot span of u (1-based index of the last basis function that is nonzero there)
function _bspan(U, p, u, n)
    u >= U[n+2] && return n + 1
    lo, hi = p + 1, n + 2
    while hi - lo > 1
        mid = (lo + hi) ÷ 2
        u < U[mid] ? (hi = mid) : (lo = mid)
    end
    lo
end
# the p + 1 basis functions nonzero at u in the span (Cox–de Boor)
function _bbasis(U, p, span, u)
    Nb = zeros(p + 1)
    Nb[1] = 1.0
    left, right = zeros(p + 1), zeros(p + 1)
    for j in 1:p
        left[j+1] = u - U[span+1-j]
        right[j+1] = U[span+j] - u
        saved = 0.0
        for r in 0:j-1
            t = Nb[r+1] / (right[r+2] + left[j-r+1])
            Nb[r+1] = saved + right[r+2] * t
            saved = left[j-r+1] * t
        end
        Nb[j+1] = saved
    end
    Nb
end

# --- topology ---------------------------------------------------------------------------------

_canonical(e::Coedge) = (e.a, e.b, e.k) <= (e.b, e.a, -e.k) ? e : reverse(e)
_degenerate(e::Coedge) = e.a == e.b && e.k == 0

function _stepbody!(w, s::Solid, name, tol)
    isempty(s.faces) && return String[]
    verts = Dict{Int,String}()
    vert!(i) = get!(() -> _ent!(w, "VERTEX_POINT('',$(_spt!(w, s.vertices[i])))"), verts, i)
    edges = Dict{Coedge,String}()
    function edge!(e)
        c = _canonical(e)
        get!(edges, c) do
            curve, same = _stepcurve!(w, s, c, tol)
            _ent!(w, "EDGE_CURVE('',$(vert!(c.a)),$(vert!(c.b)),$curve,$(_sbool(same)))")
        end
    end
    faces = map(s.faces) do f
        bounds = String[]
        for (k, l) in enumerate(f.loops)
            l = filter(!_degenerate, l)
            isempty(l) && continue
            oes = [_ent!(w, "ORIENTED_EDGE('',*,*,$(edge!(e)),$(_sbool(_canonical(e) == e)))") for e in l]
            loop = _ent!(w, "EDGE_LOOP('',$(_slist(oes)))")
            push!(bounds, _ent!(w, "$(k == 1 ? "FACE_OUTER_BOUND" : "FACE_BOUND")('',$loop,.T.)"))
        end
        isempty(bounds) && throw(ArgumentError("a face without edges can't be written to STEP"))
        surf, same = f.surface isa PipeSurface ? _steppipe!(w, s, f) : _stepsurface!(w, f.surface)
        _ent!(w, "ADVANCED_FACE($(_sstr(facename(f))),$(_slist(bounds)),$surf,$(_sbool(same)))")
    end
    # one solid per outer shell, with the voids inside it
    shs = shells(s)
    vols = [_volume(s, s.faces[sh]) for sh in shs]
    outer = findall(>(0), vols)
    boxes = [_shellbox(s, sh) for sh in shs]
    voids = Dict(k => Int[] for k in outer)
    for v in findall(<=(0), vols)
        inside = filter(k -> all(boxes[k][1] .<= boxes[v][1]) && all(boxes[v][2] .<= boxes[k][2]), outer)
        isempty(inside) && continue
        push!(voids[argmin(k -> vols[k], inside)], v)
    end
    shell!(sh) = _ent!(w, "CLOSED_SHELL('',$(_slist(faces[sh])))")
    map(enumerate(outer)) do (j, k)
        nm = _sstr(length(outer) == 1 ? name : "$name $j")
        if isempty(voids[k])
            _ent!(w, "MANIFOLD_SOLID_BREP($nm,$(shell!(shs[k])))")
        else
            # the voids' faces point into them (out of the solid), as an oriented shell
            vs = [_ent!(w, "ORIENTED_CLOSED_SHELL('',*,$(shell!(shs[v])),.T.)") for v in voids[k]]
            _ent!(w, "BREP_WITH_VOIDS($nm,$(shell!(shs[k])),$(_slist(vs)))")
        end
    end
end
function _shellbox(s::Solid, sh)
    ps = [p for f in s.faces[sh] for l in f.loops for e in l for p in _samples(s, e, 16)]
    (ntuple(k -> minimum(p -> p[k], ps), 3), ntuple(k -> maximum(p -> p[k], ps), 3))
end

function _stepfile(io::IO, w::_StepWriter, items, name)
    head = _StepWriter()
    e(s) = _ent!(head, s)
    app = e("APPLICATION_CONTEXT('core data for automotive mechanical design processes')")
    e("APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,$app)")
    pc = e("PRODUCT_CONTEXT('',$app,'mechanical')")
    prod = e("PRODUCT($(_sstr(name)),$(_sstr(name)),'',($pc))")
    e("PRODUCT_RELATED_PRODUCT_CATEGORY('part',\$,($prod))")
    pdf = e("PRODUCT_DEFINITION_FORMATION('','',$prod)")
    pdc = e("PRODUCT_DEFINITION_CONTEXT('part definition',$app,'design')")
    pd = e("PRODUCT_DEFINITION('design','',$pdf,$pdc)")
    pds = e("PRODUCT_DEFINITION_SHAPE('','',$pd)")
    len = e("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))")
    ang = e("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT(\$,.RADIAN.))")
    sol = e("(NAMED_UNIT(*)SI_UNIT(\$,.STERADIAN.)SOLID_ANGLE_UNIT())")
    unc = e("UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),$len,'distance_accuracy_value','confusion accuracy')")
    ctx = e("(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT(($unc))GLOBAL_UNIT_ASSIGNED_CONTEXT(($len,$ang,$sol))REPRESENTATION_CONTEXT('Context #1','3D Context with UNIT and UNCERTAINTY'))")
    nh = length(head.lines)
    # the geometry's entities follow the header's, renumbered
    shift(s) = replace(s, r"#(\d+)" => m -> "#$(parse(Int, m[2:end]) + nh + 2)")
    origin = "#$(nh + 1)"
    rep = "#$(nh + 2)"
    println(io, "ISO-10303-21;")
    println(io, "HEADER;")
    println(io, "FILE_DESCRIPTION(('Solids.jl model'),'2;1');")
    println(io, "FILE_NAME($(_sstr(name * ".step")),'',(''),(''),'Solids.jl','Solids.jl','');")
    println(io, "FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));")
    println(io, "ENDSEC;")
    println(io, "DATA;")
    for (k, l) in enumerate(head.lines)
        println(io, "#$k=", l, ";")
    end
    println(io, "#$(nh + 1)=AXIS2_PLACEMENT_3D('',#$(nh + 3 + length(w.lines)),#$(nh + 4 + length(w.lines)),#$(nh + 5 + length(w.lines)));")
    println(io, "#$(nh + 2)=ADVANCED_BREP_SHAPE_REPRESENTATION($(_sstr(name)),$(_slist([origin; shift.(items)])),$ctx);")
    for (k, l) in enumerate(w.lines)
        println(io, "#$(k + nh + 2)=", shift(l), ";")
    end
    m = nh + 2 + length(w.lines)
    println(io, "#$(m + 1)=CARTESIAN_POINT('',(0.,0.,0.));")
    println(io, "#$(m + 2)=DIRECTION('',(0.,0.,1.));")
    println(io, "#$(m + 3)=DIRECTION('',(1.,0.,0.));")
    println(io, "#$(m + 4)=SHAPE_DEFINITION_REPRESENTATION(#$(pds[2:end]),$rep);")
    println(io, "ENDSEC;")
    println(io, "END-ISO-10303-21;")
end
