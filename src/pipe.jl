# Rolling-ball fillets of edges where curved faces cross. The ball of radius r touching both
# faces has its centre on the spine: the meet of the two surfaces moved by r into the solid
# (an outside edge) or out of it (an inside edge). The fillet is the tube of radius r about
# the spine (a canal surface) between the two contact curves, where the ball touches the
# faces: the spine moved by r along each face's normal.

# --- the spine ---------------------------------------------------------------------------------

# a curve (a quartic or traced meet, in the frame of what holds it) with its parameter range
# (a closed curve: one period) and samples for locating the nearest parameter
struct _Spine{K<:_Curve3}
    C::K
    closed::Bool
    a::Float64
    b::Float64
    ts::Vector{Float64}
    ps::Vector{V3}
    step::Float64                          # the largest distance between samples
    reach::Float64                         # within it of the spine, the nearest point is unique
    last::Base.RefValue{Tuple{V3,Float64}} # the last point located, and its parameter
    ds::Vector{V3}                         # the derivatives at the samples
    hs::Vector{V3}                         # finer samples (the spine between them: cubics)
    hd::Vector{V3}                         # and their derivatives
end
# (the spine is evaluated by cubic Hermite interpolation of exact samples, fine enough to be
# within rounding of the curve: exact points of traced curves cost Newton steps on both
# surfaces, each finding nearest points of patches)
const _SPINEFINE = 2048
function _Spine(C::K) where {K<:_Curve3}
    closed, a, b = _crange(C)
    N = 512
    ts = collect(range(a, b; length = N + 1))
    closed && pop!(ts)
    # (more along the meet of composite surfaces: its curvature jumps where their parts meet,
    # which the interpolation follows less closely)
    M = _kinked(C) ? 4_SPINEFINE : _SPINEFINE
    fs = collect(range(a, b; length = M + 1))
    closed && pop!(fs)
    h = (b - a) / M
    hs = [_cpoint(C, t) for t in fs]
    # derivatives: a traced meet's exactly (differences would be off where its curvature
    # jumps, as where a flat face runs into a rounded corner), others by fourth-order
    # differences of exact points (a quarter of the spacing)
    δ = h / 4
    hd = C isa Traced3 ? [_cpointd(C, t)[2] for t in fs] :
         [_mul(_sub(_mul(_sub(_cpoint(C, t + δ), _cpoint(C, t - δ)), 8.0), _sub(_cpoint(C, t + 2δ), _cpoint(C, t - 2δ))), 1 / 12δ) for t in fs]
    ps = hs[1:(M ÷ N):end]
    ds = hd[1:(M ÷ N):end]
    closed || (length(ps) == N + 1 || (ps = [ps; hs[end]]; ds = [ds; hd[end]]))
    step = maximum(k -> _norm(_sub(ps[k+1], ps[k])), 1:length(ps)-1)
    _Spine{K}(C, closed, a, b, ts, ps, step, _reach(ps, closed), Ref(((Inf, Inf, Inf), 0.0)), ds, hs, hd)
end
# a lower bound of the spine's reach (its tubular neighbourhood): the least radius of
# curvature, and half the least distance between parts of it more than half a turn of that
# radius apart along it (with a margin for the sampling)
function _reach(ps::Vector{V3}, closed::Bool)
    n = length(ps)
    R = Inf
    for k in (closed ? (1:n) : (2:n-1))
        a, b, c = ps[mod1(k - 1, n)], ps[k], ps[mod1(k + 1, n)]
        x, y, z = _norm(_sub(b, a)), _norm(_sub(c, b)), _norm(_sub(c, a))
        w = _norm(_cross(_sub(b, a), _sub(c, a)))
        w > 0 && (R = min(R, x * y * z / 2w))
    end
    arc = [0.0; cumsum([_norm(_sub(ps[mod1(k + 1, n)], ps[k])) for k in 1:n])]
    L = arc[end]
    D = Inf
    for i in 1:n, j in i+1:n
        along = arc[j] - arc[i]
        closed && (along = min(along, L - along))
        along > π * R / 2 || continue
        D = min(D, _norm(_sub(ps[i], ps[j])))
    end
    0.9 * min(R, D / 2)
end
_crange(C::Quartic3) = (true, 0.0, 2π)
_period(sp::_Spine) = sp.b - sp.a
function _spt(sp::_Spine, t)
    T = _period(sp)
    sp.closed && (t = sp.a + mod(t - sp.a, T))
    (sp.a <= t <= sp.b) || return _cpoint(sp.C, t)        # (beyond an open spine's ends)
    M = length(sp.hs) - (sp.closed ? 0 : 1)
    h = T / M
    u = (t - sp.a) / h
    k = clamp(floor(Int, u), 0, M - 1)
    s = u - k
    i, j = k + 1, sp.closed ? mod1(k + 2, M) : k + 2
    p0, p1, m0, m1 = sp.hs[i], sp.hs[j], _mul(sp.hd[i], h), _mul(sp.hd[j], h)
    s2, s3 = s^2, s^3
    _add(_add(_mul(p0, 2s3 - 3s2 + 1), _mul(m0, s3 - 2s2 + s)), _add(_mul(p1, -2s3 + 3s2), _mul(m1, s3 - s2)))
end
# the point, first and second derivatives (fourth-order central differences: the curves are
# smooth)
function _spd(sp::_Spine, t)
    h = 1e-3 * _period(sp) / 2π
    x = _spt(sp, t)
    p1, m1, p2, m2 = _spt(sp, t + h), _spt(sp, t - h), _spt(sp, t + 2h), _spt(sp, t - 2h)
    d = _mul(_sub(_mul(_sub(p1, m1), 8.0), _sub(p2, m2)), 1 / 12h)
    dd = _mul(_sub(_sub(_mul(_add(p1, m1), 16.0), _add(p2, m2)), _mul(x, 30.0)), 1 / 12h^2)
    x, d, dd
end
# f'(t) by the fourth-order central difference
_d4(f, t, h) = (8 * (f(t + h) - f(t - h)) - (f(t + 2h) - f(t - 2h))) / 12h
# the parameter of the spine's point nearest to x: by Newton from the last point located if
# x is next to it (kept if x is within the spine's reach, where a local nearest point is the
# nearest), else from the nearest sample (every 16th first, then those about it)
function _spnear(sp::_Spine, x::V3)
    # (distance and normal ask for the same point in turn)
    lx, lt = sp.last[]
    lx == x && return lt
    ts = _spsample(sp, x)
    if _norm(_sub(lx, x)) < 0.25 * sp.reach
        t = _spnewton(sp, x, lt)
        # (kept if no farther than the nearest sample: Newton from afar may stop at an end
        # of an open spine)
        d = _norm(_sub(_spt(sp, t), x))
        if d < sp.reach && d <= _norm(_sub(_spt(sp, ts), x)) + 1e-9 * (1 + sp.step)
            sp.last[] = (x, t)
            return t
        end
    end
    t = _spnewton(sp, x, ts)
    sp.last[] = (x, t)
    t
end
function _spsample(sp::_Spine, x::V3)
    begin
        n = length(sp.ps)
        d2(k) = (q = sp.ps[mod1(k, n)]; (q[1] - x[1])^2 + (q[2] - x[2])^2 + (q[3] - x[3])^2)
        best, kb = Inf, 1
        for k in 1:16:n
            v = d2(k)
            v < best && ((best, kb) = (v, k))
        end
        for k in kb-16:kb+16
            (sp.closed || 1 <= k <= n) || continue
            v = d2(k)
            v < best && ((best, kb) = (v, k))
        end
        k = mod1(kb, n)
        sp.ts[k]
    end
end
function _spnewton(sp::_Spine, x::V3, t)
    for _ in 1:30
        p, d, dd = _spd(sp, t)
        w = _sub(p, x)
        g, gp = _dot(w, d), _dot(d, d) + _dot(w, dd)
        gp > 0 || break
        dt = -g / gp
        t += dt
        sp.closed || (t = clamp(t, sp.a, sp.b))
        abs(dt) < 1e-14 * _period(sp) && break
    end
    t
end
_spmove(sp::_Spine, P, D, flip) = _Spine(_movecurve(sp.C, P, D, flip))

# --- contact curves ------------------------------------------------------------------------------

"""
    Contact3

Where a fillet's tube touches a face: the spine moved by `k` along the normal of the face's
surface `S` (its points `x + k n(x)` for spine points x), running the spine's way (`dir`).
`O` is the other face's surface moved by r (what the spine also lies on). Points are moved by
the isometry `x ↦ Q x + T`.
"""
struct Contact3 <: _Curve3
    sp::_Spine
    S::Surface
    O::Surface
    k::Float64
    dir::Int
    Q::NTuple{9,Float64}
    T::V3
end
_isellipse(::Contact3) = false
_apply(C::Contact3, x::V3) = _add(_matv(C.Q, x), C.T)
_unapply(C::Contact3, x::V3) = _mattv(C.Q, _sub(x, C.T))
_reversed(C::Contact3) = Contact3(C.sp, C.S, C.O, C.k, -C.dir, C.Q, C.T)
function _movecurve(C::Contact3, P, D, flip::Bool)
    cols = [D((C.Q[1], C.Q[4], C.Q[7])), D((C.Q[2], C.Q[5], C.Q[8])), D((C.Q[3], C.Q[6], C.Q[9]))]
    Q = (cols[1][1], cols[2][1], cols[3][1], cols[1][2], cols[2][2], cols[3][2], cols[1][3], cols[2][3], cols[3][3])
    Contact3(C.sp, C.S, C.O, C.k, C.dir, Q, P(C.T))
end
_clocal(C::Contact3, t) = (x = _spt(C.sp, t); _add(x, _mul(_normal_at(C.S, x), C.k)))
_cpoint(C::Contact3, s) = _apply(C, _clocal(C, C.dir * s))
# (normal lines of the kernel's surfaces are those of their offsets: back along the normal
# is the spine point)
function _cangle(C::Contact3, p::V3)
    x = _unapply(C, p)
    C.dir * _spnear(C.sp, _sub(x, _mul(_normal_at(C.S, x), C.k)))
end
# (the spine's derivative as interpolated, exactly, and the face normal's along it by a
# short difference: differences of the points over longer steps would smooth the spine's
# interpolated pieces, and their integrals then miss the points' changes)
function _cpointd(C::Contact3, s)
    t = C.dir * s
    x, d, _ = _spd(C.sp, t)
    h = 1e-6 * _period(C.sp) / 2π
    n(τ) = _normal_at(C.S, _spt(C.sp, τ))
    xd = _add(d, _mul(_sub(n(t + h), n(t - h)), C.k / 2h))
    _apply(C, _add(x, _mul(_normal_at(C.S, x), C.k))), _mul(_matv(C.Q, xd), C.dir)
end
_crange(C::Contact3) = C.sp.closed ? (true, 0.0 + C.sp.a, C.sp.b) : (false, minmax(C.dir * C.sp.a, C.dir * C.sp.b)...)
_oncurve(C::Contact3, p::V3, tol) = _norm(_sub(_cpoint(C, _cangle(C, p)), p)) <= tol
function _circleid!(cs::AbstractVector, C::Contact3, tol)
    for (k, D) in enumerate(cs)
        D isa Contact3 && D.sp === C.sp && D.S === C.S && D.k == C.k && D.Q == C.Q && D.T == C.T || continue
        return D.dir == C.dir ? k : -k
    end
    push!(cs, C)
    length(cs)
end

# --- the tube ------------------------------------------------------------------------------------------

"""
    PipeSurface

The tube of radius `r` about a spine (a fillet where curved faces cross); `sense` +1 has the
solid inside the tube. Its domain is (u, v) = (`ρ` times the spine's parameter, unwrapped
about `tref`, and r times the angle from the direction to the first contact curve, `σ` times
the normal of the first face's surface `S1`, toward the second's). Points are moved by the
isometry `x ↦ Q x + T`.
"""
struct PipeSurface <: Surface
    sp::_Spine
    r::Float64
    sense::Int
    S1::Surface
    S2::Surface
    σ::Int
    tref::Float64
    ρ::Float64
    Q::NTuple{9,Float64}
    T::V3
end
_plocal(S::PipeSurface, x::V3) = _mattv(S.Q, _sub(x, S.T))
_pworld(S::PipeSurface, x::V3) = _add(_matv(S.Q, x), S.T)
_flip(S::PipeSurface) = PipeSurface(S.sp, S.r, -S.sense, S.S1, S.S2, S.σ, S.tref, S.ρ, S.Q, S.T)
function _sdist(S::PipeSurface, p::V3)
    x = _plocal(S, p)
    S.sense * (_norm(_sub(x, _spt(S.sp, _spnear(S.sp, x)))) - S.r)
end
function _normal_at(S::PipeSurface, p::V3)
    x = _plocal(S, p)
    _matv(S.Q, _mul(_unit(_sub(x, _spt(S.sp, _spnear(S.sp, x)))), S.sense))
end
# the frame at spine parameter t: point, unit tangent, the direction to contact 1, and the
# one across toward contact 2
function _pframe(S::PipeSurface, t)
    x, d, _ = _spd(S.sp, t)
    tn = _unit(d)
    perp(v) = _sub(v, _mul(tn, _dot(v, tn)))
    d1 = _unit(perp(_mul(_normal_at(S.S1, x), S.σ)))
    d2 = perp(_mul(_normal_at(S.S2, x), S.σ))
    b1 = _unit(_sub(d2, _mul(d1, _dot(d2, d1))))
    x, tn, d1, b1
end
# the frame and its derivatives along the spine, by the chain rule through the projections
# and normalizations (the surfaces' normals differentiated along the spine's tangent: their
# normal fields are closed forms, so a tiny step is exact enough)
function _pframed(S::PipeSurface, t)
    c, cp, cpp = _spd(S.sp, t)
    L = _norm(cp)
    tn = _mul(cp, 1 / L)
    tnp = _mul(_sub(cpp, _mul(tn, _dot(tn, cpp))), 1 / L)
    ε = 1e-6 * (1 + _norm(c)) / L
    # n(x) σ, and its derivative along c'
    nd(T) = (v = _mul(_normal_at(T, c), S.σ);
             vp = _mul(_sub(_normal_at(T, _add(c, _mul(cp, ε))), _normal_at(T, _sub(c, _mul(cp, ε)))), S.σ / 2ε);
             (v, vp))
    # the part across the tangent, and its derivative
    across(v, vp) = (_sub(v, _mul(tn, _dot(v, tn))),
                     _sub(_sub(vp, _mul(tnp, _dot(v, tn))), _mul(tn, _dot(vp, tn) + _dot(v, tnp))))
    unitd(p, pp) = (n = _norm(p); u = _mul(p, 1 / n); (u, _mul(_sub(pp, _mul(u, _dot(u, pp))), 1 / n)))
    d1, d1p = unitd(across(nd(S.S1)...)...)
    q, qp = across(nd(S.S2)...)
    r = _sub(q, _mul(d1, _dot(q, d1)))
    rp = _sub(_sub(qp, _mul(d1p, _dot(q, d1))), _mul(d1, _dot(qp, d1) + _dot(q, d1p)))
    b1, b1p = unitd(r, rp)
    c, cp, cpp, d1, b1, d1p, b1p
end
function _unwrap(S::PipeSurface, t)
    S.sp.closed || return t
    T = _period(S.sp)
    S.tref + mod(t - S.tref + T / 2, T) - T / 2
end
function _pipe2d(S::PipeSurface, p::V3)
    x = _plocal(S, p)
    t = _spnear(S.sp, x)
    c, _, d1, b1 = _pframe(S, t)
    w = _sub(x, c)
    (S.ρ * _unwrap(S, t), S.r * atan(_dot(w, b1), _dot(w, d1)))
end
function _to3d(S::PipeSurface, q::V2)
    c, _, d1, b1 = _pframe(S, q[1] / S.ρ)
    φ = q[2] / S.r
    _pworld(S, _add(c, _mul(_add(_mul(d1, cos(φ)), _mul(b1, sin(φ))), S.r)))
end
# the angle between the contact directions at t (the band's width is r times it)
function _pangle(S::PipeSurface, t)
    c, _, d1, b1 = _pframe(S, t)
    d2 = _mul(_normal_at(S.S2, c), S.σ)
    atan(_dot(d2, b1), _dot(d2, d1))
end
function _transform(S::PipeSurface, M::PGA.Motor)
    Q, T = _composeiso(S.Q, S.T, p -> _move(M, p), d -> _dir(M, d))
    PipeSurface(S.sp, S.r, S.sense, S.S1, S.S2, S.σ, S.tref, S.ρ, Q, T)
end
function _reflect(S::PipeSurface, pl::PGA.Plane)
    Q, T = _composeiso(S.Q, S.T, p -> _move(pl, p), d -> _dir(pl, d))
    PipeSurface(S.sp, S.r, S.sense, S.S1, S.S2, S.σ, S.tref, S.ρ, Q, T)
end
function _composeiso(Q, T, P, D)
    cols = [D((Q[1], Q[4], Q[7])), D((Q[2], Q[5], Q[8])), D((Q[3], Q[6], Q[9]))]
    (cols[1][1], cols[2][1], cols[3][1], cols[1][2], cols[2][2], cols[3][2], cols[1][3], cols[2][3], cols[3][3]), P(T)
end
_offset(S::PipeSurface, d) = (r = S.r - S.sense * d; r > 0 || _thin(); PipeSurface(S.sp, r, S.sense, S.S1, S.S2, S.σ, S.tref, S.ρ, S.Q, S.T))
# (the two faces of one fillet are on one tube: the cross sections between them are seams)
_coincident(A::PipeSurface, B::PipeSurface, tol) =
    A.sp === B.sp && abs(A.r - B.r) <= tol && A.Q == B.Q && A.T == B.T ? (A.sense == B.sense ? :same : :opposite) : nothing
_meet(A::PipeSurface, B::Surface, tol) = _unsupported("a fillet tube")
# tubes about one spine (a fillet and its offset in a shell) do not meet, or are one
function _meet(A::PipeSurface, B::PipeSurface, tol)
    A.sp === B.sp && A.Q == B.Q && A.T == B.T || _unsupported("a fillet tube")
    abs(A.r - B.r) <= tol ? :coincident : []
end
_meet(B::Surface, A::PipeSurface, tol) = _unsupported("a fillet tube")

# where the ray p + s d meets the tube (s > 0 and not): sign changes of the distance to the
# spine less r, sampled at r/8 within the tube's box, refined by bisection
function _rayhits(S::PipeSurface, p::V3, d::V3)
    x0, dl = _plocal(S, p), _mattv(S.Q, d)
    lo = ntuple(k -> minimum(q[k] for q in S.sp.ps) - 2S.r, 3)
    hi = ntuple(k -> maximum(q[k] for q in S.sp.ps) + 2S.r, 3)
    s0, s1 = -Inf, Inf
    for k in 1:3
        if abs(dl[k]) < 1e-300
            lo[k] <= x0[k] <= hi[k] || return Float64[]
        else
            a, b = (lo[k] - x0[k]) / dl[k], (hi[k] - x0[k]) / dl[k]
            s0, s1 = max(s0, min(a, b)), min(s1, max(a, b))
        end
    end
    s0 < s1 || return Float64[]
    f(s) = (x = _add(x0, _mul(dl, s)); _norm(_sub(x, _spt(S.sp, _spnear(S.sp, x)))) - S.r)
    h = S.r / 8 / max(_norm(dl), 1e-300)
    n = max(2, ceil(Int, (s1 - s0) / h))
    out = Float64[]
    sa, fa = s0, f(s0)
    for i in 1:n
        sb = s0 + (s1 - s0) * i / n
        fb = f(sb)
        if (fa > 0) != (fb > 0)
            a, b, ga = sa, sb, fa
            for _ in 1:60
                m = (a + b) / 2
                gm = f(m)
                (gm > 0) == (ga > 0) ? ((a, ga) = (m, gm)) : (b = m)
            end
            push!(out, (a + b) / 2)
        end
        sa, fa = sb, fb
    end
    out
end

# --- rounding an edge where curved faces cross -------------------------------------------------

_crossedge(s::Solid, e::Coedge) = e.k != 0 && s.circles[abs(e.k)] isa Union{Quartic3,Traced3}

# The solid with the closed edge e (between faces whose surfaces cross) rounded with radius r:
# the faces end at the contact curves and the tube between them is two new faces (split by
# circular cross sections). Edges that end on e (seams of the faces) end on the contact
# curves instead, in their meridian planes.
function _crossfillet(s::Solid, e::Coedge, r::Float64)
    f1, f2, e = _edgefaces(s, e)
    e.a == e.b || throw(ArgumentError("only closed edges where curved faces cross can be rounded"))
    C = s.circles[abs(e.k)]
    S1, S2 = f1.surface, f2.surface
    scale = 1.0 + maximum(p -> maximum(abs, p), s.vertices; init = 0.0)
    s1 = sign(e.k)                      # f1 runs the edge the curve's way, or against it
    t0 = _cangle(C, s.vertices[e.a])
    p = _cpoint(C, t0 + 0.5)
    _, _, convex = _wedge(f1, f2, p, _mul(_ctan(C, t0 + 0.5), s1))
    σ = convex ? 1 : -1
    # the spine, running the curve's way
    D = try
        _offsetcurve(C, [_filletoffset(S1, σ * r), _filletoffset(S2, σ * r)], scale)
    catch err
        err isa ArgumentError || rethrow()
        throw(ArgumentError("the radius is too large for this edge"))
    end
    sp = _Spine(D)
    T = _period(sp)
    sp.closed || throw(ArgumentError("only closed edges where curved faces cross can be rounded"))
    ID = (1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0)
    O3 = (0.0, 0.0, 0.0)
    C1 = Contact3(sp, S1, _filletoffset(S2, σ * r), σ * r, 1, ID, O3)
    C2 = Contact3(sp, S2, _filletoffset(S1, σ * r), σ * r, 1, ID, O3)
    # the contact curves must lie inside their faces
    for (Ci, fi) in ((C1, f1), (C2, f2))
        fd = _FaceData(s, fi)
        # (points on a seam of the face are on it)
        all(t -> _locate3(fd, _cpoint(Ci, t), 1e-9 * scale) != :outside, range(sp.a, sp.b; length = 65)[1:end-1]) ||
            throw(ArgumentError("the radius is too large for this edge (the fillet would run off its faces)"))
    end
    # other edges at the edge's vertex: seams of the faces, moved to the contact curves
    v = e.a
    others = [(k, j, x) for (k, f) in enumerate(s.faces) for (j, l) in enumerate(f.loops) for x in l
              if x != e && x != reverse(e) && v in (x.a, x.b)]
    tv = Dict{Int,Float64}()             # face 1 or 2 => the contact parameter where its seam ends
    for (k, _, x) in others
        i = s.faces[k] === f1 ? 1 : s.faces[k] === f2 ? 2 : 0
        f = s.faces[k]
        (i != 0 && x.k == 0 && f.surface isa _RevSurface && _isseam(s, x)) ||
            throw(ArgumentError("can't round this edge: other edges end on it"))
        haskey(tv, i) && continue
        tv[i] = _meridiancross(i == 1 ? C1 : C2, f.surface, s.vertices[x.a == v ? x.b : x.a], sp)
    end
    ta = get(tv, 1, get(tv, 2, _spnear(sp, s.vertices[v])))
    tb = ta + T / 2
    norm_t(t) = sp.a + mod(t - sp.a, T)
    # the parameters of each contact curve's vertices
    near(x, y) = abs(mod(x - y + T / 2, T) - T / 2) < 1e-9T
    uniq(ts) = (out = Float64[]; foreach(t -> any(y -> near(t, y), out) || push!(out, t), norm_t.(ts)); sort!(out))
    P1 = uniq([ta, tb, get(tv, 1, ta)])
    P2 = uniq([ta, tb, get(tv, 2, ta)])
    verts = V3[]
    vmap = Dict{Int,Int}()
    for (k, x) in enumerate(s.vertices)
        k == v && continue
        push!(verts, x)
        vmap[k] = length(verts)
    end
    id1 = Dict(t => (push!(verts, _cpoint(C1, t)); length(verts)) for t in P1)
    id2 = Dict(t => (push!(verts, _cpoint(C2, t)); length(verts)) for t in P2)
    curves = Vector{_Curve3}(copy(s.circles))
    push!(curves, C1); k1 = length(curves)
    push!(curves, C2); k2 = length(curves)
    arc(t) = begin
        c = _spt(sp, t)
        d1, d2 = _mul(_normal_at(S1, c), σ), _mul(_normal_at(S2, c), σ)
        push!(curves, Circle3(c, _unit(_cross(d1, d2)), r))
        length(curves)
    end
    ka, kb = arc(norm_t(ta)), arc(norm_t(tb))
    # a vertex by its parameter (as near as rounding leaves it, across the period)
    look(ids, t) = ids[argmin(x -> abs(mod(x - t + T / 2, T) - T / 2), collect(keys(ids)))]
    # the contact curve's coedges from parameter p to q (the way dir runs, wrapping)
    function run(ids, Ps, kc, p, q, dir)
        p, q = norm_t(p), norm_t(q)
        if dir > 0
            span = mod(q - p, T); span < 1e-12T && (span = T)
            pts = sort!([t for t in Ps if 1e-12T < mod(t - p, T) < span - 1e-12T]; by = t -> mod(t - p, T))
            seq = [p; pts; q]
            return [Coedge(look(ids, seq[i]), look(ids, seq[i+1]), kc) for i in 1:length(seq)-1]
        else
            span = mod(p - q, T); span < 1e-12T && (span = T)
            pts = sort!([t for t in Ps if 1e-12T < mod(p - t, T) < span - 1e-12T]; by = t -> mod(p - t, T))
            seq = [p; pts; q]
            return [Coedge(look(ids, seq[i]), look(ids, seq[i+1]), -kc) for i in 1:length(seq)-1]
        end
    end
    mapv(x) = Coedge(get(vmap, x.a, 0), get(vmap, x.b, 0), x.k)
    seamend(i) = i == 1 ? look(id1, get(tv, 1, ta)) : look(id2, get(tv, 2, ta))
    newfaces = Face[]
    for f in s.faces
        loops = Vector{Coedge}[]
        i = f === f1 ? 1 : f === f2 ? 2 : 0
        for l in f.loops
            out = Coedge[]
            for x in l
                if i == 1 && x == e
                    st = get(tv, 1, ta)
                    append!(out, run(id1, P1, k1, st, st, s1))
                elseif i == 2 && x == reverse(e)
                    st = get(tv, 2, ta)
                    append!(out, run(id2, P2, k2, st, st, -s1))
                elseif v in (x.a, x.b)
                    a = x.a == v ? seamend(i) : vmap[x.a]
                    b = x.b == v ? seamend(i) : vmap[x.b]
                    push!(out, Coedge(a, b, x.k))
                else
                    push!(out, mapv(x))
                end
            end
            push!(loops, out)
        end
        push!(newfaces, Face(f.surface, loops, f.name))
    end
    # the tube's two faces, each between cross sections
    ρ = sum(_norm(_sub(sp.ps[mod1(k + 1, length(sp.ps))], sp.ps[k])) for k in eachindex(sp.ps)) / T
    for (p, q, kp, kq) in ((ta, tb, ka, kb), (tb, ta + T, kb, ka))
        loop = if s1 > 0
            [run(id1, P1, k1, q, p, -1); Coedge(look(id1, p), look(id2, p), kp); run(id2, P2, k2, p, q, 1); Coedge(look(id2, q), look(id1, q), -kq)]
        else
            [run(id1, P1, k1, p, q, 1); Coedge(look(id1, q), look(id2, q), kq); run(id2, P2, k2, q, p, -1); Coedge(look(id2, p), look(id1, p), -kp)]
        end
        S = PipeSurface(sp, r, convex ? 1 : -1, S1, S2, σ, (p + q) / 2, ρ, ID, O3)
        push!(newfaces, Face(S, [loop], "fillet"))
    end
    out = Solid(verts, curves, newfaces)
    problems = check(out)
    isempty(problems) || throw(ArgumentError("can't round this edge: " * join(first(problems, 3), "; ")))
    out
end

# the parameter of contact curve Ci where it crosses the meridian plane (of surface of
# revolution S) through the point m of a seam
function _meridiancross(Ci::Contact3, S::_RevSurface, m::V3, sp::_Spine)
    w = _sub(m, S.c)
    n = _unit(_cross(S.a, w))                      # the meridian plane's normal
    g(t) = _dot(_sub(_cpoint(Ci, t), S.c), n)
    side(t) = _dot(_sub(_cpoint(Ci, t), S.c), w) > 0  # on the seam's half of the plane
    ts = range(sp.a, sp.b; length = 257)
    for k in 1:length(ts)-1
        a, b = ts[k], ts[k+1]
        ga, gb = g(a), g(b)
        (ga > 0) == (gb > 0) && continue
        for _ in 1:80
            m = (a + b) / 2
            gm = g(m)
            (gm > 0) == (ga > 0) ? ((a, ga) = (m, gm)) : (b = m)
        end
        t = (a + b) / 2
        side(t) && return t
    end
    throw(ArgumentError("can't round this edge: its face's seam doesn't meet the fillet"))
end

# a contact curve in its tube's domain: at the spine's parameter, on the edge of the band
# (φ = 0 for the first face's, the band's angle for the second's)
function _contact2d(S::PipeSurface, C::Contact3, t)
    ts = C.dir * t
    (S.ρ * _unwrap(S, ts), C.S === S.S1 ? 0.0 : S.r * _pangle(S, ts))
end
function _contact2dd(S::PipeSurface, C::Contact3, t)
    C.S === S.S1 && return (S.ρ * C.dir, 0.0)
    ts = C.dir * t
    (S.ρ * C.dir, C.dir * S.r * _d4(x -> _pangle(S, x), ts, 1e-3 * _period(S.sp) / 2π))
end
# points of the tube within a box (seeds for tracing its meets): every 8th spine sample, at
# 8 angles about it
function _tubepoints(S::PipeSurface, lo::V3, hi::V3)
    out = V3[]
    m = S.r
    for k in 1:8:length(S.sp.ts)
        c, _, d1, b1 = _pframe(S, S.sp.ts[k])
        cw = _pworld(S, c)
        all(j -> lo[j] - 2m <= cw[j] <= hi[j] + 2m, 1:3) || continue
        for i in 0:7
            φ = 2π * i / 8
            push!(out, _pworld(S, _add(c, _mul(_add(_mul(d1, cos(φ)), _mul(b1, sin(φ))), S.r))))
        end
    end
    out
end

# --- tube faces in their domain: loops, measures, meshes ---------------------------------------------

function _loops2d(s::Solid, f::Face, S::PipeSurface)
    map(f.loops) do l
        pcs = map(l) do e
            pa, pb = s.vertices[e.a], s.vertices[e.b]
            C = e.k == 0 ? nothing : s.circles[abs(e.k)]
            if C isa Union{Traced3,Contact3,Nurbs3,OffsetCurve3}
                t0 = _cangle(C, pa)
                _genpiece(_tr2(S, C), t0, t0 + sign(e.k) * _sweep(s, e))
            else
                # straight in the domain: the cross sections (u constant)
                _seg(_pipe2d(S, pa), _pipe2d(S, pb))
            end
        end
        # (a cross section's ends where the curves along the tube put them: a point's place
        # along the spine, by its nearest spine point, is ill-conditioned where the spine's
        # interpolation tilts a little, as where a flat face runs into a rounded corner)
        n = length(pcs)
        for i in 1:n
            p = pcs[i]
            _isgen(p) && continue
            prev, next = pcs[mod1(i - 1, n)], pcs[mod1(i + 1, n)]
            a = _isgen(prev) ? prev.b : p.a
            b = _isgen(next) ? next.a : p.b
            pcs[i] = _seg(a, b)
        end
        pcs
    end
end

# the domain map's Jacobian |P_u × P_v| and the space point and outward normal at (u, v)
# P(u, v) = c(t) + r (cos φ d1 + sin φ b1) with t = u/ρ, φ = v/r
function _pjac(S::PipeSurface, u, v)
    c, cp, _, d1, b1, d1p, b1p = _pframed(S, u / S.ρ)
    φ = v / S.r
    cφ, sφ = cos(φ), sin(φ)
    x = _add(c, _mul(_add(_mul(d1, cφ), _mul(b1, sφ)), S.r))
    pu = _mul(_add(cp, _mul(_add(_mul(d1p, cφ), _mul(b1p, sφ)), S.r)), 1 / S.ρ)
    pv = _add(_mul(d1, -sφ), _mul(b1, cφ))
    _matv(S.Q, x) |> y -> _add(y, S.T), _matv(S.Q, _cross(pu, pv))
end
# ∫∫ F over a face's domain region, by Green: -∮ H du with H(u, v) = ∫₀ᵛ F(u, w) dw
# (signed by the loops' turning; composite Gauss on each piece). F(u) gives the integrand
# in v at u (so that what depends on u alone is computed once).
# (fixed composite rules: the integrands are smooth, 4 panels across the band and 128 per
# turn of a curve's parameter along it are well below 1e-10)
function _pipegreen(F, lps; ustep = Inf)
    H(u, v) = (f = F(u); v * _gaussn(w -> f(w * v), 0.0, 1.0, 4))
    -sum(lps; init = 0.0) do l
        sum(l; init = 0.0) do p
            if _isgen(p)
                f(t) = (τ = _tof(p, t); x = _q(p.g, τ); H(x[1], x[2]) * _dq(p.g, τ)[1])
                C = p.g isa _Tr2 ? p.g.C : nothing
                if C isa Contact3 && _kinked(C.sp)
                    # (a contact curve's speed changes at its spine's interpolated pieces:
                    # panels from knot to knot, of four pieces)
                    h = 4 * (C.sp.b - C.sp.a) / (length(C.sp.hs) - (C.sp.closed ? 0 : 1))
                    τ0 = _tof(p, 0.0)
                    lo, hi = minmax(C.dir * τ0, C.dir * _tof(p, 1.0))
                    ts = sort!([0.0; 1.0; [(C.dir * (C.sp.a + k * h) - τ0) / p.φ for k in ceil(Int, (lo - C.sp.a) / h):floor(Int, (hi - C.sp.a) / h)]])
                    return p.φ * sum(i -> ts[i+1] - ts[i] > 1e-12 ? _gauss(f, ts[i], ts[i+1]) : 0.0, 1:length(ts)-1)
                end
                return p.φ * _gaussn(f, 0.0, 1.0, max(8, ceil(Int, 128 * abs(p.φ) / 2π)))
            end
            du = p.b[1] - p.a[1]
            # (along u, panels no longer than the spine's samples: its parameter's speed
            # varies along it, e.g. from straight runs into the turns of a rounded corner)
            du == 0 ? 0.0 : du * _gaussn(t -> H(p.a[1] + t * du, p.a[2] + t * (p.b[2] - p.a[2])), 0.0, 1.0, max(8, min(4096, ceil(Int, abs(du) / ustep))))
        end
    end
end
# (the loops turn counterclockwise seen from outside: with P_u × P_v inward they run
# clockwise in the domain, and the integrals come out negated)
function _pipesign(S::PipeSurface, lps)
    q = first(first(lps)).a
    x, n = _pjac(S, q[1], q[2] + 1e-3 * S.r)
    _dot(n, _normal_at(S, x)) > 0 ? 1.0 : -1.0
end
# the point and P_u × P_v at (u, v) for all v, from the frame at u
function _pjacat(S::PipeSurface, u)
    c, cp, _, d1, b1, d1p, b1p = _pframed(S, u / S.ρ)
    v -> begin
        φ = v / S.r
        cφ, sφ = cos(φ), sin(φ)
        x = _add(c, _mul(_add(_mul(d1, cφ), _mul(b1, sφ)), S.r))
        pu = _mul(_add(cp, _mul(_add(_mul(d1p, cφ), _mul(b1p, sφ)), S.r)), 1 / S.ρ)
        pv = _add(_mul(d1, -sφ), _mul(b1, cφ))
        _pworld(S, x), _matv(S.Q, _cross(pu, pv))
    end
end
# (the spacing of the spine's interpolated pieces in the domain's u, where that matters:
# along the meet of composite surfaces, whose curvature jumps where their parts meet; other
# spines are smooth enough for the rules per turn)
_kinked(C) = C isa Traced3 && (C.S1 isa CompositeSurface || C.S2 isa CompositeSurface)
_kinked(sp::_Spine) = _kinked(sp.C)
_pustep(S::PipeSurface) = _kinked(S.sp) ? S.ρ * (S.sp.b - S.sp.a) / _SPINEFINE : Inf
_facearea(s::Solid, f::Face, S::PipeSurface) = (lps = _loops2d(s, f); _pipesign(S, lps) * _pipegreen(u -> (J = _pjacat(S, u); v -> _norm(J(v)[2])), lps; ustep = _pustep(S)))
function _facevolume(s::Solid, f::Face, S::PipeSurface)
    lps = _loops2d(s, f)
    σ = _pipesign(S, lps)
    σ * _pipegreen(u -> (J = _pjacat(S, u); v -> (xn = J(v); σ * _dot(xn[1], xn[2]))), lps; ustep = _pustep(S)) / 3
end

# vertical strips of the domain between the boundary pieces, as on surfaces of revolution
function _mesh!(tris, ix, s::Solid, f::Face, S::PipeSurface, lps, n)
    _stripmesh!(tris, ix, lps, (u, v) -> _to3d(S, (u, v)), 2π * S.ρ / _turns(n, S.ρ), 2π * S.r / _turns(n, S.r), _pipesign(S, lps) < 0; n = n isa _Res ? n.n : n)
end
# strips of a domain at steps su (across u), cut into quads between the boundary pieces (in
# steps of at most sv), mapped by P; flipped where the domain's normal points in
function _stripmesh!(tris, ix, lps, Pm, su, sv, flip; n = 0)
    pieces = [m for p in reduce(vcat, lps) for m in (_isgen(p) ? _gmonotone(p, 1) : Piece[p])]
    lo, hi = extrema(u for p in pieces for u in (p.a[1], p.b[1]))
    us = sort!(unique!([[u for p in pieces for u in (p.a[1], p.b[1])]; collect(range(lo, hi; length = max(2, ceil(Int, (hi - lo) / su) + 1)))]))
    # (a curved piece steep in the domain, as a tube's end cut by a plane, needs breaks along
    # it too: else a strip's chord across it cuts the surface)
    ends = Set(u for p in pieces for u in (p.a[1], p.b[1]))
    for p in pieces
        _isgen(p) || continue
        dv, du = abs(p.b[2] - p.a[2]) / sv, abs(p.b[1] - p.a[1]) / su
        dv > du || continue
        k = ceil(Int, dv)
        k > 1 && append!(us, (_at(p, t)[1] for t in range(0.0, 1.0; length = k + 1)[2:end-1]))
    end
    # (and a curved piece turning in space, as a tube's end cut by a curved face: a break
    # where it has turned another 2π/n, as arcs are divided)
    if n > 0
        for p in pieces
            _isgen(p) || continue
            xs = [Pm(_at(p, t)...) for t in range(0.0, 1.0; length = 17)]
            Θ = sum(i -> (a = _sub(xs[i], xs[i-1]); b = _sub(xs[i+1], xs[i]); _norm(a) * _norm(b) > 0 ? acos(clamp(_dot(_unit(a), _unit(b)), -1.0, 1.0)) : 0.0), 2:16)
            k = ceil(Int, Θ * n / 2π)
            k > 1 && append!(us, (_at(p, t)[1] for t in range(0.0, 1.0; length = k + 1)[2:end-1]))
        end
    end
    # (breaks crowding others dropped, but never a piece's end)
    sort!(unique!(us))
    kept = Float64[]
    for u in us
        if u in ends || isempty(kept) || u - kept[end] > 0.05 * su
            !(u in ends) || isempty(kept) || kept[end] in ends || u - kept[end] > 0.05 * su || pop!(kept)
            push!(kept, u)
        end
    end
    us = kept
    vat(p, u) = _isgen(p) ? _vatu(p, u) : p.a[1] == p.b[1] ? p.a[2] : p.a[2] + (u - p.a[1]) / (p.b[1] - p.a[1]) * (p.b[2] - p.a[2])
    P(u, v) = get!(ix, Pm(u, v))
    tri!(a, b, c) = (a != b && b != c && a != c) && push!(tris, flip ? (a, c, b) : (a, b, c))
    for k in 1:length(us)-1
        u0, u1 = us[k], us[k+1]
        u1 - u0 > 1e-12 * max(1.0, abs(u1)) || continue
        um = (u0 + u1) / 2
        cross = sort!([p for p in pieces if min(p.a[1], p.b[1]) < um < max(p.a[1], p.b[1])]; by = p -> vat(p, um))
        for j in 1:2:length(cross)-1
            l0, l1, h0, h1 = vat(cross[j], u0), vat(cross[j], u1), vat(cross[j+1], u0), vat(cross[j+1], u1)
            m = max(1, ceil(Int, max(h0 - l0, h1 - l1) / sv))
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
