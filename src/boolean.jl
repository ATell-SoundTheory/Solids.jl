# Booleans: split the faces of both solids where they meet, classify the pieces against
# the other solid and keep the ones the operation needs.

"""
    a ∪ b, union(a, b)
    a ∩ b, intersect(a, b)
    setdiff(a, b)

Union, intersection and difference of solids. The faces of each solid are cut along the
curves where they meet faces of the other (lines from PGA3D meets of planes, circles
where a cylinder crosses a plane at right angles, lines along cylinders), the pieces are
classified as inside, outside or on the other solid, and the result is stitched
together; coplanar neighboring faces are merged.

Supported so far: planes, and cylinders that meet planes at right angles or parallel to
their axis and other cylinders with parallel axes. Other configurations (elliptic or
quartic intersection curves) throw an `ArgumentError`.
"""
Base.union(a::Solid, b::Solid) = _boolean(a, b, :union)
Base.union(a::Solid, b::Solid, c::Solid...) = reduce(union, (a, b, c...))
Base.intersect(a::Solid, b::Solid) = _boolean(a, b, :intersection)
Base.setdiff(a::Solid, b::Solid) = _boolean(a, b, :difference)

# which pieces of each operand are kept, and whether the second one is turned inside out
const _KEEP = Dict(:union => ((:outside, :same), (:outside,), false),
                   :intersection => ((:inside, :same), (:inside,), false),
                   :difference => ((:outside, :opposite), (:inside,), true))

# per face: surface, loops in the 2D domain, bounding box and (cylinders) the range of u
struct _FaceData
    surface::Surface
    loops2::Vector{Vector{Piece}}
    lo::V3
    hi::V3
    urange::Tuple{Float64,Float64}
end
function _FaceData(s::Solid, f::Face)
    l2 = _loops2d(s, f)
    pts = [p for l in f.loops for e in l for p in _samples(s, e, 32)]
    # (a NURBS patch may bulge beyond its edges, but stays within its control points' hull)
    f.surface isa NurbsSurface && append!(pts, vec(f.surface.P))
    if f.surface isa NurbsOffset        # (within the base's hull, moved by up to d)
        a = abs(f.surface.d)
        append!(pts, [_add(q, (x, y, z)) for q in vec(f.surface.S.P) for x in (-a, a) for y in (-a, a) for z in (-a, a)])
    end
    # (a tube's face bulges beyond its edges by up to its radius)
    m = f.surface isa _RevSurface ? 0.01 * _uscale(f.surface) : f.surface isa PipeSurface ? f.surface.r : 0.0
    ur = f.surface isa _RevSurface ? extrema(p.a[1] for l in l2 for p in l) : (0.0, 0.0)
    if f.surface isa TorusSurface     # the tube may bulge beyond the face's edges
        S = f.surface
        e = S.R + S.r
        return _FaceData(S, l2, _sub(S.c, (e, e, e)), _add(S.c, (e, e, e)), ur)
    end
    if f.surface isa SphereSurface     # the face may bulge beyond its boundary
        S = f.surface
        return _FaceData(S, l2, _sub(S.c, (S.r, S.r, S.r)), _add(S.c, (S.r, S.r, S.r)), ur)
    end
    _FaceData(f.surface, l2, ntuple(k -> minimum(p -> p[k], pts) - m, 3), ntuple(k -> maximum(p -> p[k], pts) + m, 3), ur)
end
# whether the boxes of two faces' edges only meet in a thin slab (both faces wide across it)
function _abut(A::Solid, fa::Face, B::Solid, fb::Face, tol)
    box(s, f) = (pts = [p for l in f.loops for e in l for p in _samples(s, e, 64)]; (ntuple(k -> minimum(p -> p[k], pts), 3), ntuple(k -> maximum(p -> p[k], pts), 3)))
    (alo, ahi), (blo, bhi) = box(A, fa), box(B, fb)
    any(1:3) do k
        min(ahi[k], bhi[k]) - max(alo[k], blo[k]) <= 100tol && ahi[k] - alo[k] > 1e4tol && bhi[k] - blo[k] > 1e4tol
    end
end
_overlap(a::_FaceData, b::_FaceData, tol) = all(k -> a.lo[k] <= b.hi[k] + tol && b.lo[k] <= a.hi[k] + tol, 1:3)
# the box of one face lies strictly on one side of the other's plane
function _apart(a::_FaceData, b::_FaceData, tol)
    for (p, q) in ((a, b), (b, a))
        p.surface isa PlaneSurface || continue
        ds = [_sdist(p.surface, (x, y, z)) for x in (q.lo[1], q.hi[1]), y in (q.lo[2], q.hi[2]), z in (q.lo[3], q.hi[3])]
        (all(>(tol), ds) || all(<(-tol), ds)) && return true
    end
    false
end

# images of a point of a surface of revolution in the unrolled domain of a face (whole
# turns apart)
function _images(fd::_FaceData, p::V3, tol)
    S = fd.surface::_RevSurface
    u0, v = S.sense * _uscale(S) * _theta(S, p), _vpar(S, p)
    T = 2π * _uscale(S)
    lo, hi = fd.urange
    [(u0 + k * T, v) for k in floor(Int, (lo - u0) / T)-1:ceil(Int, (hi - u0) / T)+1 if lo - tol <= u0 + k * T <= hi + tol]
end

# where a point of the surface lies relative to the face: :inside, :on or :outside
function _locate3(fd::_FaceData, p::V3, tol)
    fd.surface isa PlaneSurface && return _locate(_to2d(_frame(fd.surface), p), fd.loops2, tol)
    fd.surface isa SphereSurface && return _locate(_proj(fd.surface, p), fd.loops2, tol)
    fd.surface isa PipeSurface && return _locate(_pipe2d(fd.surface, p), fd.loops2, tol)
    fd.surface isa _Patch && return _locate(_nurbs2d(fd.surface, p), fd.loops2, tol)
    best = :outside
    for q in _images(fd, p, tol)
        l = _locate(q, fd.loops2, tol)
        l == :inside && return :inside
        l == :on && (best = :on)
    end
    best
end

# --- curves where surfaces meet ----------------------------------------------------------

struct _Line
    p::V3
    d::V3          # unit
end
struct _Circ
    C::Circle3     # parameter: angle in the circle's frame, counterclockwise about C.n
end
_eval(L::_Line, s) = _add(L.p, _mul(L.d, s))
_par(L::_Line, x::V3) = _dot(_sub(x, L.p), L.d)
_eval(K::_Circ, θ) = _cpoint(K.C, θ)
_par(K::_Circ, x::V3) = _cangle(K.C, x)
_periodic(::_Line) = false
_periodic(::_Circ) = true

_unsupported(what) = throw(_Unsupported("not supported yet: $what"))

function _meet(P::PlaneSurface, Q::PlaneSurface, tol)
    _coincident(P, Q, tol) !== nothing && return :coincident
    L = PGA.coordinates(PGA.meet(P.plane, Q.plane))     # the PGA3D meet of the two planes
    d, m = _v3(L.direction), _v3(L.moment)
    _norm(d) < 1e-9 && return []
    [_Line(_mul(_cross(d, m), 1 / _dot(d, d)), _unit(d))]
end
function _meet(P::PlaneSurface, C::CylinderSurface, tol)
    n = _normal(P.plane)
    na = _dot(n, C.a)
    if abs(na) > 1 - 1e-12
        # the axis pierces the plane: a circle around the PGA3D meet of axis and plane
        c = _coords(PGA.meet(axis(C), P.plane))
        return [_Circ(Circle3(c, C.a, C.r))]
    elseif abs(na) < 1e-12
        d = _sdist(P, C.c)
        abs(d) > C.r + tol && return []
        foot = _sub(C.c, _mul(n, d))
        w = _unit(_cross(n, C.a))
        abs(abs(d) - C.r) <= tol && return [_Line(foot, C.a)]      # tangent
        h = sqrt(max(C.r^2 - d^2, 0.0))
        return [_Line(_add(foot, _mul(w, h)), C.a), _Line(_sub(foot, _mul(w, h)), C.a)]
    end
    # an ellipse around the meet of axis and plane: the semi-axis r across the axis, r/|n·a|
    # along the steepest line of the plane
    O = _coords(PGA.meet(axis(C), P.plane))
    w = _unit(_cross(C.a, n))
    [_Circ(Circle3(O, n, C.r / abs(na), _unit(_cross(n, w)), C.r))]
end
_meet(C::CylinderSurface, P::PlaneSurface, tol) = _meet(P, C, tol)
function _meet(A::CylinderSurface, B::CylinderSurface, tol)
    _coincident(A, B, tol) !== nothing && return :coincident
    _norm(_cross(A.a, B.a)) < 1e-12 || return _cylmeet(A, B, tol)
    Δ = _radial(A, B.c)
    D = _norm(Δ)
    (D < tol || D > A.r + B.r + tol || D < abs(A.r - B.r) - tol) && return []
    e = _mul(Δ, 1 / D)
    l = (D^2 + A.r^2 - B.r^2) / (2D)
    m = _add(A.c, _mul(e, l))
    w = _cross(A.a, e)
    (abs(D - A.r - B.r) <= tol || abs(D - abs(A.r - B.r)) <= tol) && return [_Line(m, A.a)]   # tangent
    h = sqrt(max(A.r^2 - l^2, 0.0))
    [_Line(_add(m, _mul(w, h)), A.a), _Line(_sub(m, _mul(w, h)), A.a)]
end

# --- curves in the domain of a face -----------------------------------------------------------

# the curve as a probe piece in the 2D domain of a face (one per image on cylinders),
# long enough to cross the whole face
function _probes(fd::_FaceData, K, tol)
    S = fd.surface
    R = _norm(_sub(fd.hi, fd.lo)) + 1
    K isa _TrK && return _trprobes(fd, K, R)
    if S isa SphereSurface
        K isa _Circ || error("internal: a line on a sphere")
        q = [_proj(S, _eval(K, t)) for t in (0.0, 2π / 3, 4π / 3)]
        p = _circle3pts(q...)
        isfinite(p.r) && p.r < 1e6 * S.r && return [p]
        # a circle through the pole: a line in the projection, across the face
        d = _sub(q[2], q[1])
        d = _mul(d, 1 / _norm(d))
        L = 4 * (maximum(abs(x) for l in fd.loops2 for pc in l for x in pc.a) + S.r)
        return [_seg(_sub(q[1], _mul(d, L)), _add(q[1], _mul(d, L)))]
    end
    if S isa PlaneSurface
        fr = _frame(S)
        K isa _Line || return [_isellipse(K.C) ? _ellpiece2d(fr, K.C, 0.0, 2π) : _arcpiece(_to2d(fr, K.C.c), K.C.r, 0.0, 2π)]
        sc = _par(K, _mul(_add(fd.lo, fd.hi), 0.5))
        return [_seg(_to2d(fr, _eval(K, sc - R)), _to2d(fr, _eval(K, sc + R)))]
    end
    lo, hi = fd.urange
    vlo, vhi = extrema(v for l in fd.loops2 for p in l for v in (p.a[2], p.b[2]))
    if K isa _Quart       # around the face (if it winds around it), or its images by turns
        g = _quart2(S, K.C)
        T = 2π * S.r
        if g.wind != 0     # enough turns to cross the face's range of u
            n = ceil(Int, (hi - lo + 2R) / T) + 1
            u0 = _q(g, 0.0)[1]
            c = (lo + hi) / 2 - u0
            tc = 2π * c / (T * S.sense * g.wind)
            return [_genpiece(g, tc - 2π * n, tc + 2π * n)]
        end
        umin, umax = extrema(_q(g, t)[1] for t in range(0.0, 2π; length = 129))
        return [_genpiece(_shift(g, k * T), 0.0, 2π) for k in floor(Int, (lo - R - umax) / T):ceil(Int, (hi + R - umin) / T)]
    end
    if K isa _Circ && _isellipse(K.C)     # a sine curve across the face
        x = _eval(K, 0.0)
        q = _ellsine(S, K.C, S.sense * _uscale(S) * _theta(S, x), 0.0, 1.0)
        ta, tb = minmax((lo - R - q.g.p0[1]) / q.g.l[1], (hi + R - q.g.p0[1]) / q.g.l[1])
        return [_genpiece(q.g, ta, tb)]
    end
    if _ismeridian(S, K, tol)     # vertical lines
        return [_seg((q[1], vlo - R), (q[1], vhi + R)) for q in _images(fd, _offaxis(S, K), tol)]
    end
    v = _vpar(S, _eval(K, 0.0))   # around the axis: a horizontal line
    [_seg((lo - R, v), (hi + R, v))]
end

# a curve along a meridian of a surface of revolution (a line, or a circle not about the axis)
_ismeridian(S::_RevSurface, K, tol) = K isa _Line || !_isparallel(S, K.C, tol)
# a point of such a curve off the axis (its images give the vertical line's u)
function _offaxis(S::_RevSurface, K)
    K isa _Circ && return _eval(K, 0.0)
    q = _eval(K, 0.0)
    _onaxis(S, q) ? _eval(K, _uscale(S)) : q
end

# 3D point of a point of the face's 2D domain
_lift(fd::_FaceData, q::V2) = _to3d(fd.surface, q)

# Points where a probe meets the loops of a face. A general probe is sampled once, and
# searched only along runs of samples that come near each piece (within the distance the
# curve can stray between samples).
function _probemeets(pr::Piece, lps, tol)
    _isgen(pr) || return [x for l in lps for p in l for x in _meetpoints(pr, p, tol)]
    N = clamp(ceil(Int, 64 * abs(pr.φ) / 2π) + 16, 32, 4096)
    ss = range(0.0, 1.0; length = N + 1)
    pts = [_at(pr, s) for s in ss]
    mg = _dqbound(pr.g, minmax(pr.g.t0, pr.g.t0 + pr.φ)...) * abs(pr.φ) / N + 10tol
    out = V2[]
    for l in lps, p in l
        lo, hi = _pbox(p)
        near(k) = all(j -> min(pts[k][j], pts[k+1][j]) - mg <= hi[j] && max(pts[k][j], pts[k+1][j]) + mg >= lo[j], 1:2)
        k = 1
        while k <= N
            near(k) || (k += 1; continue)
            a = k
            while k <= N && near(k)
                k += 1
            end
            sub = _subtrig(pr, pts[a], pts[k], ss[a], ss[k])
            # the local speed: twice the fastest chord of the run
            dq = min(4 * maximum(j -> _norm(_sub(pts[j+1], pts[j])), a:k-1) * N / abs(pr.φ), _dqbound(pr.g, 0.0, 0.0)) + 1e-9
            for x in _meetpoints(sub, p, tol; dq)
                any(y -> _norm(_sub(x, y)) <= 10tol, out) || push!(out, x)
            end
        end
    end
    out
end
# a bounding box of a piece (arcs: their whole circle)
function _pbox(p::Piece)
    _isarc(p) && return (_sub(p.c, (p.r, p.r)), _add(p.c, (p.r, p.r)))
    if _isgen(p)
        q = [_at(p, s) for s in range(0.0, 1.0; length = 65)]
        m = _dqbound(p.g, minmax(p.g.t0, p.g.t0 + p.φ)...) * abs(p.φ) / 64
        return ((minimum(first, q) - m, minimum(last, q) - m), (maximum(first, q) + m, maximum(last, q) + m))
    end
    (min.(p.a, p.b), max.(p.a, p.b))
end

# Parameter intervals of the curve inside or on the face (closed sets).
function _hits(fd::_FaceData, K, tol)
    ts = Float64[]
    for pr in _probes(fd, K, tol), x in _probemeets(pr, fd.loops2, tol)
        push!(ts, _par(K, _lift(fd, x)))
    end
    # an open curve may end inside the face (a traced one where it leaves the box of both faces)
    K isa _TrK && K.C isa Union{Traced3,Nurbs3,OffsetCurve3} && !_periodic(K) && append!(ts, minmax(_crange(K.C)[2:3]...))
    keep(a, b) = _locate3(fd, _eval(K, (a + b) / 2), tol) != :outside
    if _periodic(K)
        ts = sort!(unique!(map(t -> mod(t, 2π), ts)))
        isempty(ts) && return keep(0.0, 2π) ? [(0.0, 2π)] : Tuple{Float64,Float64}[]
        segs = [(ts[k], k < length(ts) ? ts[k+1] : ts[1] + 2π) for k in eachindex(ts)]
    else
        sort!(ts)
        segs = [(ts[k], ts[k+1]) for k in 1:length(ts)-1]
    end
    out = Tuple{Float64,Float64}[]
    for (a, b) in segs
        b - a > 1e-12 || continue
        keep(a, b) || continue
        if !isempty(out) && abs(out[end][2] - a) <= 1e-12
            out[end] = (out[end][1], b)
        else
            push!(out, (a, b))
        end
    end
    if _periodic(K) && length(out) > 1 && abs(out[end][2] - 2π - out[1][1]) <= 1e-12
        out[1] = (out[end][1] - 2π, out[1][2])
        pop!(out)
    end
    out
end

function _overlaps(I, J, periodic::Bool)
    out = Tuple{Float64,Float64}[]
    # (periodic intervals may start below 0 or end beyond 2π)
    for (a0, a1) in I, (b0, b1) in J, k in (periodic ? (-2:2) : (0:0))
        lo, hi = max(a0, b0 + 2π * k), min(a1, b1 + 2π * k)
        hi > lo + 1e-12 || continue
        any(o -> abs(mod(o[1] - lo + π, 2π) - π) < 1e-12 && abs(o[2] - o[1] - (hi - lo)) < 1e-12, out) && continue
        push!(out, (lo, hi))
    end
    out
end

# the piece of the curve between parameters s1 < s2 in the 2D domain of a face
function _cut2d(fd::_FaceData, K, s1, s2, tol)
    S = fd.surface
    K isa _TrK && return _trcut(fd, K, s1, s2, tol)
    a3, b3 = _eval(K, s1), _eval(K, s2)
    if S isa SphereSurface
        s2 - s1 >= 2π - 1e-12 && return _circle3pts((_proj(S, _eval(K, s1 + t)) for t in (0.0, 2π / 3, 4π / 3))...)
        return _arcproj(S, K.C, _proj(S, a3), _proj(S, _eval(K, (s1 + s2) / 2)), _proj(S, b3))
    end
    if S isa PlaneSurface
        fr = _frame(S)
        K isa _Line && return _seg(_to2d(fr, a3), _to2d(fr, b3))
        if _isellipse(K.C)
            q = _ellpiece2d(fr, K.C, s1, s2 - s1)
            return Piece(_to2d(fr, a3), _to2d(fr, b3), q.c, q.r, q.φ, q.g)
        end
        ccw = _dot(K.C.n, _normal(S.plane)) > 0
        return Piece(_to2d(fr, a3), _to2d(fr, b3), _to2d(fr, K.C.c), K.C.r, (ccw ? 1 : -1) * (s2 - s1))
    end
    m3 = _eval(K, (s1 + s2) / 2)
    k = _uscale(S)
    if K isa _Quart       # the image (by whole turns) inside the face
        return _imagecut(fd, _quart2(S, K.C), s1, s2, tol)
    end
    if K isa _Circ && _isellipse(K.C)
        us = [q[1] for q in _images(fd, a3, tol)]
        isempty(us) && (us = [S.sense * k * _theta(S, a3)])
        cands = [_ellsine(S, K.C, u, s1, s2) for u in us]
        i = something(findfirst(q -> _locate(_mid(q), fd.loops2, tol) != :outside, cands), 1)
        q = cands[i]
        return Piece((us[i], _vpar(S, a3)), (q.b[1], _vpar(S, b3)), q.c, q.r, q.φ, q.g)
    end
    if _ismeridian(S, K, tol)
        v1, v2 = _vpar(S, a3), _vpar(S, b3)
        us = [q[1] for q in _images(fd, m3, tol)]     # (the ends may be a cone's apex)
        isempty(us) && (us = [S.sense * k * _theta(S, m3)])
        u = something(findfirst(u -> _locate((u, (v1 + v2) / 2), fd.loops2, tol) != :outside, us), 1)
        return _seg((us[u], v1), (us[u], v2))
    end
    v = _vpar(S, a3)
    du = S.sense * k * (s2 - s1) * sign(_dot(K.C.n, S.a))
    us = [q[1] for q in _images(fd, a3, tol)]
    isempty(us) && (us = [S.sense * k * _theta(S, a3)])
    u = something(findfirst(u -> _locate((u + du / 2, v), fd.loops2, tol) != :outside, us), 1)
    _seg((us[u], v), (us[u] + du, v))
end

# The cut pieces of a curve in a face's domain: on a face around a whole turn of a surface
# of revolution, a piece running past the seam is split there and its part beyond the seam
# moved by a turn.
function _cutwrap(fd::_FaceData, K, s1, s2, tol)
    p = _cut2d(fd, K, s1, s2, tol)
    S = fd.surface
    S isa _RevSurface || return [p]
    T = 2π * _uscale(S)
    lo, hi = fd.urange
    abs(hi - lo - T) <= 1e3 * tol || return [p]
    ua, ub = p.a[1], p.b[1]
    out = Piece[]
    fr = if _isgen(p)
        [t for x in (lo, hi) for t in _roots(p, y -> y[1] - x, tol)]
    else
        [(x - ua) / (ub - ua) for x in (lo, hi) if min(ua, ub) + tol < x < max(ua, ub) - tol]
    end
    for q in _split(p, fr)
        m = _mid(q)[1]
        shift = m > hi ? -T : m < lo ? T : 0.0
        push!(out, shift == 0 ? q : _shiftu(q, shift))
    end
    out
end
function _shiftu(q::Piece, d)
    g = q.g
    Piece(_add(q.a, (d, 0.0)), _add(q.b, (d, 0.0)), q.c, q.r, q.φ, _isgen(q) ? _shift(g, d) : g)
end

# a coedge of a solid as a curve with a parameter range
function _curve(s::Solid, e::Coedge)
    a, b = s.vertices[e.a], s.vertices[e.b]
    e.k == 0 && return (_Line(a, _unit(_sub(b, a))), 0.0, _norm(_sub(b, a)))
    C = _circle(s, e)
    K = C isa Quartic3 ? _Quart(_oriented(s, e)) : C isa Union{Traced3,Contact3,Nurbs3,OffsetCurve3} ? _TrK(_oriented(s, e)) : _Circ(_withnormal(C, _arcnormal(s, e)))
    θ = _par(K, a)
    (K, θ, θ + _sweep(s, e))
end

# --- the operation -----------------------------------------------------------------------------

function _boolean(A::Solid, B::Solid, op::Symbol)
    isempty(A) && return op == :union ? B : Solid()
    isempty(B) && return op == :intersection ? Solid() : A
    tol = 1e-9 * _extent([A.vertices; B.vertices])
    A, B = _repole(A, B, tol), _repole(B, A, tol)
    FA, FB = [_FaceData(A, f) for f in A.faces], [_FaceData(B, f) for f in B.faces]
    cutsA, cutsB = [Piece[] for _ in FA], [Piece[] for _ in FB]
    for (i, fa) in enumerate(A.faces), (j, fb) in enumerate(B.faces)
        _overlap(FA[i], FB[j], tol) && !_apart(FA[i], FB[j], tol) || continue
        curves = try
            _meet(fa.surface, fb.surface, tol)
        catch e
            e isa _Unsupported || rethrow()
            # faces that only abut (their edges' boxes meet in a thin slab, as tools along a
            # tangent chain of edges do) can only meet on their boundaries: nothing to trace
            _abut(A, fa, B, fb, tol) ? [] : begin
                # no closed form: trace the curves within the boxes of both faces
                m = 1e-3 * _extent([A.vertices; B.vertices])
                lo = ntuple(k -> max(FA[i].lo[k], FB[j].lo[k]) - m, 3)
                hi = ntuple(k -> min(FA[i].hi[k], FB[j].hi[k]) + m, 3)
                try
                    _tracedmeet(fa.surface, fb.surface, lo, hi, tol)
                catch e2
                    e2 isa _Unsupported ? throw(ArgumentError(e2.msg)) : rethrow()
                end
            end
        end
        if curves === :coincident    # each face is split by the boundary of the other
            for l in fb.loops, e in l
                K, s1, s2 = _curve(B, e)
                append!(cutsA[i], _cutwrap(FA[i], K, s1, s2, tol))
            end
            for l in fa.loops, e in l
                K, s1, s2 = _curve(A, e)
                append!(cutsB[j], _cutwrap(FB[j], K, s1, s2, tol))
            end
            continue
        end
        for K in curves
            # a traced meet along an edge of one face (a seam of a patch in the other's
            # plane): that face is bounded there already, the other is cut by the edge
            if K isa _TrK && K.C isa Traced3
                ea, eb = _alongedges(A, fa, FA[i], K, tol), _alongedges(B, fb, FB[j], K, tol)
                if !isempty(ea) || !isempty(eb)
                    _cutbyedges!(cutsB[j], FB[j], A, ea, tol)
                    _cutbyedges!(cutsA[i], FA[i], B, eb, tol)
                    continue
                end
            end
            for (s1, s2) in _overlaps(_hits(FA[i], K, tol), _hits(FB[j], K, tol), _periodic(K))
                append!(cutsA[i], _cutwrap(FA[i], K, s1, s2, tol))
                append!(cutsB[j], _cutwrap(FB[j], K, s1, s2, tol))
            end
        end
    end
    keepA, keepB, flipB = _KEEP[op]
    out = Tuple{Surface,Vector{Vector{_E3}},String}[]
    _collect!(out, A, FA, cutsA, FB, keepA, false, tol)
    _collect!(out, B, FB, cutsB, FA, keepB, flipB, tol)
    _assemble(out, tol)
end

# the edges of a face along a traced curve, if the curve lies on the face's boundary
function _alongedges(s::Solid, f::Face, fd::_FaceData, K, tol)
    lo, hi = _periodic(K) ? (0.0, 2π) : minmax(K.C.dir * K.C.ref.lo, K.C.dir * K.C.ref.hi)
    # (on the boundary: no sample inside the face, three or more on it; most curves cross
    # faces, which the first sample inside shows)
    on = 0
    for w in (0.5, 0.25, 0.75, 0.02, 0.98, 0.125, 0.375, 0.625, 0.875)
        l = _locate3(fd, _eval(K, lo + (hi - lo) * w), tol)
        l == :inside && return Coedge[]
        on += l == :on
    end
    on >= 3 || return Coedge[]
    m = 1e3 * tol
    filter([e for l in f.loops for e in l]) do e
        C, s1, s2 = _curve(s, e)
        any(range(0.1, 0.9; length = 9)) do w
            x = _eval(C, s1 + w * (s2 - s1))
            _norm(_sub(_eval(K, _par(K, x)), x)) <= m
        end
    end
end
# cut a face by the parts of edges of another solid that lie in it
function _cutbyedges!(cuts, fd::_FaceData, s::Solid, es, tol)
    m = 1e3 * tol
    on(C, t) = abs(_sdist(fd.surface, _eval(C, t))) <= m
    for e in es
        C, s1, s2 = _curve(s, e)
        ts = collect(range(s1, s2; length = 33))
        oks = [on(C, t) for t in ts]
        # the runs of samples on the face's surface, their ends found by bisection
        runs = Tuple{Float64,Float64}[]
        k = 1
        while k <= length(ts)
            oks[k] || (k += 1; continue)
            k2 = k
            while k2 < length(ts) && oks[k2+1]
                k2 += 1
            end
            function edge(a, b)
                for _ in 1:50
                    c = (a + b) / 2
                    on(C, c) ? (a = c) : (b = c)
                end
                a
            end
            push!(runs, minmax(k == 1 ? ts[1] : edge(ts[k], ts[k-1]), k2 == length(ts) ? ts[end] : edge(ts[k2], ts[k2+1])))
            k = k2 + 1
        end
        for (a, b) in _overlaps(runs, _hits(fd, C, tol), _periodic(C))
            append!(cuts, _cutwrap(fd, C, a, b, tol))
        end
    end
end

# An edge of a result face in space: end points and, for arcs, the circle (counterclockwise
# about its normal from a to b; a full circle if a == b).
const _E3 = Tuple{V3,V3,Union{Nothing,_Curve3}}

_e3(s::Solid, e::Coedge) = (s.vertices[e.a], s.vertices[e.b], e.k == 0 ? nothing : _oriented(s, e))
_reverse3((a, b, C)) = (b, a, C === nothing ? nothing : _reversed(C))

function _lift(fd::_FaceData, p::Piece)
    S = fd.surface
    a, b = _lift(fd, p.a), _lift(fd, p.b)
    _isgen(p) && p.g isa Union{_Quart2,_Tr2} && return (a, b, p.φ > 0 ? p.g.C : _reversed(p.g.C))
    if S isa SphereSurface     # every curve on a sphere is a circle: the image of the whole 2D circle or line
        q = if _isarc(p)
            [_lift(fd, _polar(p.c, p.r, θ)) for θ in (0.0, 2π / 3, 4π / 3)]
        else                   # spread points (short arcs would give ill-conditioned circles)
            u = _unit(_sub(p.b, p.a))
            f = _sub(p.a, _mul(u, _dot(p.a, u)))
            [_lift(fd, _add(f, _mul(u, s * S.r))) for s in (-1.0, 0.0, 1.0)]
        end
        C = _circle3(q...)
        # orient the normal so that the piece runs counterclockwise about it
        t2, h = _tangent(p, 0.0), 1e-6 * S.r
        t3 = _sub(_lift(fd, _add(p.a, _mul(t2, h))), _lift(fd, _sub(p.a, _mul(t2, h))))
        _dot(_cross(_sub(a, C.c), t3), C.n) < 0 && (C = Circle3(C.c, _mul(C.n, -1), C.r))
        return (a, b, C)
    end
    if _isgen(p)       # an ellipse: in a plane from its axes, on a cylinder through the section plane
        if S isa PlaneSurface
            fr = _frame(S)
            O = _to3d(fr, p.g.p0)
            E1, E2 = _sub(_to3d(fr, _add(p.g.p0, p.g.u)), O), _sub(_to3d(fr, _add(p.g.p0, p.g.w)), O)
            C = Circle3(O, _unit(_cross(E1, E2)), _norm(E1), _unit(E1), _norm(E2))
        else
            q = [_lift(fd, _q(p.g, p.g.t0 + t)) for t in (0.0, 2π / 3, 4π / 3)]
            C = only(_meet(PlaneSurface(_plane(_unit(_cross(_sub(q[2], q[1]), _sub(q[3], q[1]))), q[1])), S, 0.0)).C
        end
        τ = p.g.t0
        h = 1e-6
        t3 = _sub(_lift(fd, _q(p.g, τ + h * sign(p.φ))), _lift(fd, _q(p.g, τ - h * sign(p.φ))))
        _dot(_cross(_sub(a, C.c), t3), C.n) < 0 && (C = _withnormal(C, _mul(C.n, -1)))
        return (a, b, C)
    end
    # straight on a patch: a loft's ruling or straight edge
    S isa _Patch && return (a, b, nothing)
    if S isa PipeSurface   # straight on a tube: a cross section (u constant)
        _, tn, d1, b1 = _pframe(S, p.a[1] / S.ρ)
        n = _unit(_matv(S.Q, _cross(d1, b1)))
        return (a, b, Circle3(_to3d(S, (p.a[1], 0.0)) |> x -> _sub(x, _mul(_matv(S.Q, d1), S.r)), p.b[2] > p.a[2] ? n : _mul(n, -1), S.r))
    end
    if S isa PlaneSurface
        _isarc(p) || return (a, b, nothing)
        n = _normal(S.plane)
        return (a, b, Circle3(_to3d(S, p.c), p.φ > 0 ? n : _mul(n, -1), p.r))
    end
    k = _uscale(S)
    t = 1e-9 * max(1.0, abs(p.a[1]), abs(p.a[2]), k)
    horizontal = abs(p.b[2] - p.a[2]) <= t
    horizontal || abs(p.b[1] - p.a[1]) <= t || error("internal: an oblique curve on a surface of revolution")
    if !horizontal         # a meridian: a segment, or an arc of the tube's circle
        S isa TorusSurface || return (a, b, nothing)
        θ = S.sense * p.a[1] / k
        n = _etheta(S, θ)
        return (a, b, Circle3(_add(S.c, _mul(_erho(S, θ), S.R)), p.b[2] > p.a[2] ? _mul(n, -1) : n, S.r))
    end
    ρ, h = _meridian(S, p.a[2])
    ρ <= 1e-9 * k && return (a, a, nothing)      # the degenerate parallel at an apex
    dθ = S.sense * (p.b[1] - p.a[1]) / k
    (a, b, Circle3(_add(S.c, _mul(S.a, h)), dθ > 0 ? S.a : _mul(S.a, -1), ρ))
end

function _collect!(out, S::Solid, FS, cuts, FO, keep, flip::Bool, tol)
    for (k, f) in enumerate(S.faces)
        fd = FS[k]
        regions = if isempty(cuts[k])
            [fd.loops2]
        else
            pieces = [p for l in fd.loops2 for p in l]
            append!(pieces, cuts[k])
            filter(r -> _locate(_interior(r), fd.loops2, tol) == :inside, _arrangement(pieces, tol))
        end
        for r in regions
            P = _lift(fd, _interior(r))
            _classify(P, _normal_at(f.surface, P), FO, tol) in keep || continue
            lps = isempty(cuts[k]) ? [[_e3(S, e) for e in l] for l in f.loops] : [[_lift(fd, p) for p in l] for l in r]
            push!(out, flip ? (_flip(f.surface), [reverse!(map(_reverse3, l)) for l in lps], f.name) : (f.surface, lps, f.name))
        end
    end
end

# directions for the inside/outside test, tried in turn when a ray grazes an edge
const _RAYS = map(_unit, ((0.5773, 0.6131, 0.5395), (-0.3517, 0.8127, 0.4648), (0.7219, -0.3141, 0.6164),
                          (-0.5521, -0.4637, 0.6931), (0.1013, 0.2203, -0.9701), (0.4417, -0.8021, -0.4019)))

# :same or :opposite if P lies on a face of O (with the same or opposite normal as n),
# otherwise :inside or :outside by the parity of ray crossings
function _classify(P::V3, n::V3, FO, tol)
    for fd in FO
        abs(_sdist(fd.surface, P)) <= tol || continue
        _locate3(fd, P, tol) == :outside && continue
        return _dot(n, _normal_at(fd.surface, P)) > 0 ? :same : :opposite
    end
    for d in _RAYS
        hits, clean = 0, true
        for fd in FO, t in _rayhits(fd.surface, P, d)
            isnan(t) && (clean = false; break)
            t > tol || continue
            loc = _locate3(fd, _add(P, _mul(d, t)), tol)
            loc == :on && (clean = false; break)
            loc == :inside && (hits += 1)
        end
        clean && return isodd(hits) ? :inside : :outside
    end
    :outside
end

# --- stitching the result ---------------------------------------------------------------

function _circleid!(cs::AbstractVector, C::Circle3, tol)
    for (k, D) in enumerate(cs)
        D isa Circle3 || continue
        abs(C.r - D.r) <= tol && abs(C.r2 - D.r2) <= tol && _norm(_sub(C.c, D.c)) <= tol || continue
        _isellipse(C) && abs(abs(_dot(C.e1, D.e1)) - 1) > 1e-9 && continue
        d = _dot(C.n, D.n)
        abs(d) > 1 - 1e-9 && return d > 0 ? k : -k
    end
    push!(cs, _withnormal(C, _unit(C.n)))
    length(cs)
end

function _assemble(pieces, tol)
    mt = 100 * tol
    ix = _PointIndex{V3}(mt)
    circles = _Curve3[]
    fs = Face[]
    for (S, lps, name) in pieces
        loops = Vector{Coedge}[]
        for l in lps
            ces = Coedge[]
            for (pa, pb, C) in l
                a, b = get!(ix, pa), get!(ix, pb)
                if C === nothing
                    a == b || push!(ces, Coedge(a, b, 0))
                elseif a != b || _norm(_sub(pa, pb)) <= tol     # equal ends: a full circle, unless tiny
                    push!(ces, Coedge(a, b, _circleid!(circles, C, mt)))
                end
            end
            isempty(ces) || push!(loops, ces)
        end
        isempty(loops) || push!(fs, Face(S, loops, name))
    end
    s = _simplify(_merge_coplanar(_heal(Solid(ix.pts, circles, fs), mt), mt))
    problems = check(s)
    isempty(problems) && return s
    # solids that touch only along an edge or at a corner give a non-manifold result,
    # which this boundary representation cannot hold
    _nonmanifold(s) && throw(ArgumentError("the result is not a manifold solid: the solids touch only along an edge, a line of tangency or at a corner"))
    error("the boolean produced an invalid solid: ", join(first(problems, 3), "; "))
end

function _nonmanifold(s::Solid)
    count = Dict{Coedge,Int}()
    for f in s.faces, l in f.loops, e in l
        count[e] = get(count, e, 0) + 1
    end
    any(>(1), values(count)) || isodd(euler_characteristic(s))
end

_renamed(f::Face, loops) = Face(f.surface, loops, f.name)

# split edges at vertices of other edges lying on them (T-junctions)
function _heal(s::Solid, tol)
    V = s.vertices
    used = unique(i for f in s.faces for l in f.loops for e in l for i in (e.a, e.b))
    fs = map(s.faces) do f
        _renamed(f, map(f.loops) do l
            out = Coedge[]
            for e in l
                mids = Tuple{Float64,Int}[]
                if e.k == 0
                    pa, ab = V[e.a], _sub(V[e.b], V[e.a])
                    L2 = _dot(ab, ab)
                    for v in used
                        (v == e.a || v == e.b) && continue
                        t = _dot(_sub(V[v], pa), ab) / L2
                        0 < t < 1 && _norm(_sub(V[v], _add(pa, _mul(ab, t)))) <= tol && push!(mids, (t, v))
                    end
                else
                    C = _circle(s, e)
                    φ = _sweep(s, e)
                    θa = _cangle(C, V[e.a])
                    for v in used
                        (v == e.a || v == e.b) && continue
                        _oncurve(C, V[v], tol) || continue
                        f = mod(sign(e.k) * (_cangle(C, V[v]) - θa), 2π) / φ
                        1e-12 < f < 1 - 1e-12 && push!(mids, (f, v))
                    end
                end
                sort!(mids)
                prev = e.a
                for (_, v) in mids
                    push!(out, Coedge(prev, v, e.k))
                    prev = v
                end
                push!(out, Coedge(prev, e.b, e.k))
            end
            out
        end)
    end
    Solid(V, s.circles, fs)
end

# merge neighboring faces on the same plane into one
function _merge_coplanar(s::Solid, tol)
    d = _directed(s)
    parent = collect(eachindex(s.faces))
    find(i) = parent[i] == i ? i : (parent[i] = find(parent[i]))
    for (e, k) in d
        j = get(d, reverse(e), 0)
        (j > 0 && j != k) || continue
        S, T = s.faces[k].surface, s.faces[j].surface
        S isa PlaneSurface && T isa PlaneSurface && _coincident(S, T, tol) === :same && (parent[find(k)] = find(j))
    end
    groups = Dict{Int,Vector{Int}}()
    for k in eachindex(s.faces)
        push!(get!(groups, find(k), Int[]), k)
    end
    fs = Face[]
    for k in sort!(collect(keys(groups)))
        g = groups[k]
        length(g) == 1 && (push!(fs, s.faces[g[1]]); continue)
        S = s.faces[g[1]].surface::PlaneSurface
        E = Set(e for j in g for l in s.faces[j].loops for e in l)
        bnd = [e for e in E if !(reverse(e) in E)]
        pieces = _planeloop(s, S, bnd)
        halves = [_Half(e.a, e.b, p, 0) for (e, p) in zip(bnd, pieces)]
        idx = _traceidx(halves)
        loops = [[bnd[i] for i in l] for l in idx]
        plps = [[pieces[i] for i in l] for l in idx]
        areas = map(_area2, plps)
        outers = [i for i in eachindex(loops) if areas[i] > 0]
        newfaces = [[loops[i]] for i in outers]
        for i in eachindex(loops)
            areas[i] > 0 && continue
            q = _leftof(plps[i], tol)
            r = findfirst(o -> _locate(q, [plps[o]], tol) == :inside, outers)
            r === nothing || push!(newfaces[r], loops[i])
        end
        nm = minimum(j -> s.faces[j].name, g)      # merged neighbors keep the first name
        append!(fs, Face(S, lp, nm) for lp in newfaces)
    end
    Solid(s.vertices, s.circles, fs)
end

# join edges at vertices where exactly two edges meet that continue each other (collinear
# segments, or arcs of the same circle)
function _simplify(s::Solid)
    V = s.vertices
    loops = [[copy(l) for l in f.loops] for f in s.faces]
    while true
        inc = Dict{Int,Set{Coedge}}()
        for fl in loops, l in fl, e in l
            c = min((e.a, e.b, e.k), (e.b, e.a, -e.k))
            ce = Coedge(c...)
            push!(get!(inc, e.a, Set{Coedge}()), ce)
            push!(get!(inc, e.b, Set{Coedge}()), ce)
        end
        target = 0
        for (v, es) in inc
            length(es) == 2 || continue
            e1, e2 = collect(es)
            (e1.a == e1.b || e2.a == e2.b) && continue
            x = e1.a == v ? e1.b : e1.a
            y = e2.a == v ? e2.b : e2.a
            if e1.k == 0 && e2.k == 0
                x == y && continue
                ab = _sub(V[y], V[x])
                t = _dot(_sub(V[v], V[x]), ab) / _dot(ab, ab)
                (0 < t < 1 && _norm(_sub(V[v], _add(V[x], _mul(ab, t)))) <= 1e-9 * _extent(V)) || continue
            elseif abs(e1.k) == abs(e2.k) && e1.k != 0
            else
                continue
            end
            target = v
            break
        end
        target == 0 && break
        for fl in loops, l in fl
            i = findfirst(e -> e.b == target, l)
            i === nothing && continue
            j = mod1(i + 1, length(l))
            l[i] = Coedge(l[i].a, l[j].b, l[i].k)
            deleteat!(l, j)
        end
    end
    Solid(V, s.circles, [Face(f.surface, loops[k], f.name) for (k, f) in enumerate(s.faces)])
end
