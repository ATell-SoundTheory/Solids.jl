# Cylinders with crossing axes meet in quartic curves. A curve is parametrized on the
# cylinder B with the smaller radius: the point at angle θ about B's axis and height h
# along it lies on the other cylinder A where |P⊥ + h D|² = r_A², a quadratic in h
# (P⊥ and D are the parts of B's point at h = 0 and of B's axis across A's axis). Where
# its discriminant is positive for all θ (B passes through A), each root is a closed
# curve, a graph h(θ); otherwise each interval of θ with real roots carries an oval. In
# the unrolled plane of B, (x, y) = (rB(θ - θm), h - hm), an oval is parametrized by the
# arc length along a dense reference polyline of it: its point at τ is where the normal
# of the polyline there meets the oval. The polyline follows the oval within ~1e-8, so
# its normals do not cross near the oval: the map is well-conditioned at the turning
# points (where h(θ) is not) and for bent ovals alike.

"""
    Quartic3

A closed curve where two cylinders meet (an edge of solids whose cylinders cross). Its
parameter is an angle (for a branch through the cylinder of smaller radius, the angle
about its axis); points are moved by the isometry `x ↦ Q x + T`.
"""
struct Quartic3 <: _Curve3
    cA::V3
    aA::V3
    rA::Float64
    cB::V3
    aB::V3
    e1B::V3
    rB::Float64
    σ::Int            # ±1: the branch of a graph; 0: an oval
    θm::Float64
    Δ::Float64
    hm::Float64
    H::Float64
    ref::Any          # an oval's reference polyline (_OvalRef), or nothing
    dir::Int          # ±1: the parameter runs with τ or against it
    Q::NTuple{9,Float64}
    T::V3
end
const _ID3 = (1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0)

_isellipse(::Quartic3) = false
_matv(Q, x) = (Q[1] * x[1] + Q[2] * x[2] + Q[3] * x[3], Q[4] * x[1] + Q[5] * x[2] + Q[6] * x[3], Q[7] * x[1] + Q[8] * x[2] + Q[9] * x[3])
_mattv(Q, x) = (Q[1] * x[1] + Q[4] * x[2] + Q[7] * x[3], Q[2] * x[1] + Q[5] * x[2] + Q[8] * x[3], Q[3] * x[1] + Q[6] * x[2] + Q[9] * x[3])
_apply(C::Quartic3, x::V3) = _add(_matv(C.Q, x), C.T)
_unapply(C::Quartic3, x::V3) = _mattv(C.Q, _sub(x, C.T))
_reversed(C::Quartic3) = Quartic3(C.cA, C.aA, C.rA, C.cB, C.aB, C.e1B, C.rB, C.σ, C.θm, C.Δ, C.hm, C.H, C.ref, -C.dir, C.Q, C.T)
function _movecurve(C::Quartic3, P, D, flip::Bool)
    cols = [D((C.Q[1], C.Q[4], C.Q[7])), D((C.Q[2], C.Q[5], C.Q[8])), D((C.Q[3], C.Q[6], C.Q[9]))]
    Q = (cols[1][1], cols[2][1], cols[3][1], cols[1][2], cols[2][2], cols[3][2], cols[1][3], cols[2][3], cols[3][3])
    Quartic3(C.cA, C.aA, C.rA, C.cB, C.aB, C.e1B, C.rB, C.σ, C.θm, C.Δ, C.hm, C.H, C.ref, C.dir, Q, P(C.T))
end

# (P⊥·D, D·D, discriminant/4) at the angle θ about B's axis (in the construction frame)
function _qparts(C::Quartic3, θ)
    e2 = _cross(C.aB, C.e1B)
    p = _sub(_add(C.cB, _mul(_add(_mul(C.e1B, cos(θ)), _mul(e2, sin(θ))), C.rB)), C.cA)
    Pp = _sub(p, _mul(C.aA, _dot(p, C.aA)))
    D = _sub(C.aB, _mul(C.aA, _dot(C.aB, C.aA)))
    b, dd = _dot(Pp, D), _dot(D, D)
    b, dd, b^2 - dd * (_dot(Pp, Pp) - C.rA^2)
end
# |P⊥ + h D|² - r_A² at (θ, h): negative inside A
function _qF(C::Quartic3, θ, h)
    b, dd, disc = _qparts(C, θ)
    (dd * h^2 + 2b * h) + (b^2 - disc) / dd
end
function _qlocal(C::Quartic3, τ)
    if C.σ != 0
        θ = τ
        b, dd, disc = _qparts(C, θ)
        h = (-b + C.σ * sqrt(max(disc, 0.0))) / dd
    else
        θ, h = _ovalpoint(C, τ)
    end
    e2 = _cross(C.aB, C.e1B)
    _add(C.cB, _add(_mul(C.aB, h), _mul(_add(_mul(C.e1B, cos(θ)), _mul(e2, sin(θ))), C.rB)))
end
_cpoint(C::Quartic3, s) = _apply(C, _qlocal(C, C.dir * s))
function _cangle(C::Quartic3, p::V3)
    x = _sub(_unapply(C, p), C.cB)
    e2 = _cross(C.aB, C.e1B)
    θ = atan(_dot(x, e2), _dot(x, C.e1B))
    C.σ != 0 && return C.dir * θ
    C.dir * _ovalparam(C, C.rB * (mod(θ - C.θm + π, 2π) - π), _dot(x, C.aB) - C.hm)
end

# A smooth reference curve of an oval in (x, y): the truncated Fourier series of the
# oval resampled uniformly by arc length, with enough modes to stay much closer to it than
# its smallest radius of curvature (so that the reference normals cannot cross near it);
# and those samples, for locating points.
mutable struct _OvalRef
    ax::Vector{Float64}
    bx::Vector{Float64}
    ay::Vector{Float64}
    by::Vector{Float64}
    pts::Vector{V2}
end
function _ovalref(C::Quartic3; N = 2048)
    raw = V2[]
    for k in 0:4N-1           # dense samples from θ = θm + Δ cos σ (joined at the turning points)
        σ = 2π * k / 4N
        θ = C.θm + C.Δ * cos(σ)
        b, dd, disc = _qparts(C, θ)
        push!(raw, (C.rB * (θ - C.θm), (-b + sign(sin(σ)) * sqrt(max(disc, 0.0))) / dd - C.hm))
    end
    M4 = length(raw)
    len = [0.0]
    for k in 1:M4
        push!(len, len[end] + _norm(_sub(raw[mod1(k + 1, M4)], raw[k])))
    end
    L = len[end]
    pts = map(0:N-1) do j            # resampled uniformly by arc length
        s = L * j / N
        k = clamp(searchsortedlast(len, s), 1, M4)
        w = (s - len[k]) / max(len[k+1] - len[k], 1e-300)
        _add(raw[k], _mul(_sub(raw[mod1(k + 1, M4)], raw[k]), w))
    end
    # the smallest radius of curvature (circumradii of sample triples)
    ρmin = minimum(1:N) do j
        a, b, c = pts[mod1(j - 1, N)], pts[j], pts[mod1(j + 1, N)]
        w = abs(_wedge(_sub(b, a), _sub(c, a)))
        w < 1e-300 ? Inf : _norm(_sub(b, a)) * _norm(_sub(c, b)) * _norm(_sub(a, c)) / (2w)
    end
    δ = min(1e-3 * L, 0.05 * ρmin)
    τs = [2π * j / N for j in 0:N-1]
    local R
    for M in (16, 32, 64, 128, 256, 512)
        coef(f, k) = (k == 0 ? 1 / N : 2 / N) * sum(f(j) for j in 1:N)
        ax = [coef(j -> pts[j][1] * cos(k * τs[j]), k) for k in 0:M]
        bx = [coef(j -> pts[j][1] * sin(k * τs[j]), k) for k in 0:M]
        ay = [coef(j -> pts[j][2] * cos(k * τs[j]), k) for k in 0:M]
        by = [coef(j -> pts[j][2] * sin(k * τs[j]), k) for k in 0:M]
        R = _OvalRef(ax, bx, ay, by, pts)
        maximum(j -> _norm(_sub(_refpoint(R, τs[j])[1], pts[j])), 1:N) < δ && break
    end
    R
end
# the reference point and its derivative at τ
function _refpoint(R::_OvalRef, τ)
    c1, s1 = cos(τ), sin(τ)
    c, s = 1.0, 0.0
    x, y, dx, dy = R.ax[1], R.ay[1], 0.0, 0.0
    for k in 1:length(R.ax)-1
        c, s = c * c1 - s * s1, s * c1 + c * s1          # cos kτ, sin kτ
        x += R.ax[k+1] * c + R.bx[k+1] * s
        y += R.ay[k+1] * c + R.by[k+1] * s
        dx += k * (R.bx[k+1] * c - R.ax[k+1] * s)
        dy += k * (R.by[k+1] * c - R.ay[k+1] * s)
    end
    (x, y), (dx, dy)
end
function _refat(R::_OvalRef, f)
    P, d = _refpoint(R, 2π * f)
    P, _unit2((d[2], -d[1]))
end

# the oval's point at τ: where the reference normal there meets the oval (F changes sign)
function _ovalpoint(C::Quartic3, τ)
    R = C.ref::_OvalRef
    P, n = _refat(R, τ / 2π)
    G(λ) = _qF(C, C.θm + (P[1] + λ * n[1]) / C.rB, C.hm + P[2] + λ * n[2])
    g0 = G(0.0)
    g0 == 0 && return C.θm + P[1] / C.rB, C.hm + P[2]
    # the nearest crossing: widen the search on both sides together
    step = 1e-9 * (maximum(p -> _norm(p), R.pts) + 1)
    lo = 0.0
    for _ in 1:50
        for d in (1.0, -1.0)
            gh = G(d * step)
            if (gh > 0) != (g0 > 0)
                λ = _illinois(G, d * lo, d * step, d * lo == 0 ? g0 : G(d * lo), gh)
                return C.θm + (P[1] + λ * n[1]) / C.rB, C.hm + P[2] + λ * n[2]
            end
        end
        lo, step = step, 2step
    end
    error("internal: no oval point along the reference normal")
end

# the parameter of a point of the oval: the nearest reference segment, then the fraction
# where the reference normal passes through the point
function _ovalparam(C::Quartic3, x, y)
    R = C.ref::_OvalRef
    N = length(R.pts)
    q = (x, y)
    j = argmin(j -> _norm(_sub(q, R.pts[j])), 1:N)
    function w(τ)               # q - ref(τ) along the reference normal: its tangent part vanishes
        P, d = _refpoint(R, τ)
        _dot(_sub(q, P), d)
    end
    τ0, h = 2π * (j - 1) / N, 2π / N
    for m in (2, 4, 8, 16)
        a, b = τ0 - m * h, τ0 + m * h
        wa, wb = w(a), w(b)
        (wa > 0) != (wb > 0) && return mod(_illinois(w, a, b, wa, wb), 2π)
    end
    mod(τ0, 2π)
end

_oncurve(C::Quartic3, p::V3, tol) = _norm(_sub(_cpoint(C, _cangle(C, p)), p)) <= tol

# 0 if two quartics differ, else ±1 for the same or the opposite direction
function _samequartic(C::Quartic3, D::Quartic3, tol)
    all(t -> _oncurve(D, _cpoint(C, t), tol), (0.0, 2π / 3, 4π / 3)) || return 0
    all(t -> _oncurve(C, _cpoint(D, t), tol), (0.0, 2π / 3, 4π / 3)) || return 0
    x, h = _cpoint(C, 0.0), 1e-6
    s = _cangle(D, x)
    _dot(_sub(_cpoint(C, h), _cpoint(C, -h)), _sub(_cpoint(D, s + h), _cpoint(D, s - h))) > 0 ? 1 : -1
end

# the index of a quartic in a curve registry (added if new), signed by direction
function _circleid!(cs::AbstractVector, C::Quartic3, tol)
    for (k, D) in enumerate(cs)
        D isa Quartic3 || continue
        σ = _samequartic(C, D, tol)
        σ == 0 || return σ * k
    end
    push!(cs, C)
    length(cs)
end

# the world cylinders of a quartic (the parameter cylinder B second)
function _qcylinders(C::Quartic3)
    aA, aB = _unit(_matv(C.Q, C.aA)), _unit(_matv(C.Q, C.aB))
    (CylinderSurface(_apply(C, C.cA), aA, _perp(aA), C.rA, 1), CylinderSurface(_apply(C, C.cB), aB, _perp(aB), C.rB, 1))
end

# --- where cylinders cross -----------------------------------------------------------------------

struct _Quart
    C::Quartic3
end
_eval(K::_Quart, s) = _cpoint(K.C, s)
_par(K::_Quart, x::V3) = _cangle(K.C, x)
_periodic(::_Quart) = true

function _cylmeet(A::CylinderSurface, B::CylinderSurface, tol)
    # equal radii with meeting axes: (x·a)² = (x·b)², two plane sections through the meet
    w = _cross(A.a, B.a)
    if abs(A.r - B.r) <= tol && abs(_dot(_sub(B.c, A.c), w)) <= tol * _norm(w)
        d = _sub(B.c, A.c)       # the meet of the axes: A.c + s a = B.c + t b
        ab = _dot(A.a, B.a)
        s = (_dot(d, A.a) - ab * _dot(d, B.a)) / (1 - ab^2)
        M = _add(A.c, _mul(A.a, s))
        return [only(_meet(PlaneSurface(_plane(_unit(n), M)), A, tol)) for n in (_sub(A.a, B.a), _add(A.a, B.a))]
    end
    O, P = A.r >= B.r ? (A, B) : (B, A)
    function mk(σ, θm, Δ)
        C = Quartic3(O.c, O.a, O.r, P.c, P.a, P.e1, P.r, σ, θm, Δ, 0.0, 0.0, nothing, 1, _ID3, (0.0, 0.0, 0.0))
        σ != 0 && return C
        b, dd, disc = _qparts(C, θm)
        C = Quartic3(O.c, O.a, O.r, P.c, P.a, P.e1, P.r, σ, θm, Δ, -b / dd, sqrt(max(disc, 0.0)) / dd, nothing, 1, _ID3, (0.0, 0.0, 0.0))
        Quartic3(O.c, O.a, O.r, P.c, P.a, P.e1, P.r, σ, θm, Δ, C.hm, C.H, _ovalref(C), 1, _ID3, (0.0, 0.0, 0.0))
    end
    C0 = mk(1, 0.0, 0.0)
    disc(θ) = _qparts(C0, θ)[3]
    N = 1440
    θs = [2π * (k - 1) / N for k in 1:N]
    ds = disc.(θs)
    scale = (O.r + P.r)^2
    # touching cylinders, or equal ones with meeting axes, have curves with singular points
    for k in 1:N
        d0, d1, d2 = ds[mod1(k - 1, N)], ds[k], ds[mod1(k + 1, N)]
        (abs(d1) <= abs(d0) && abs(d1) <= abs(d2) && abs(d1) < 1e-6 * scale && (d0 > 0) == (d2 > 0)) &&
            _unsupported("cylinders that touch, or of equal radii with meeting axes (singular intersection curves)")
    end
    all(<(0), ds) && return _Quart[]
    all(>(0), ds) && return [_Quart(mk(1, 0.0, 0.0)), _Quart(mk(-1, 0.0, 0.0))]
    roots = Tuple{Float64,Int}[]       # angle, +1 where disc turns positive
    for k in 1:N
        d1, d2 = ds[k], ds[mod1(k + 1, N)]
        (d1 > 0) == (d2 > 0) && continue
        a, b = θs[k], θs[k] + 2π / N
        da = d1
        for _ in 1:60
            m = (a + b) / 2
            dm = disc(m)
            (dm > 0) == (da > 0) ? ((a, da) = (m, dm)) : (b = m)
        end
        push!(roots, ((a + b) / 2, d2 > 0 ? 1 : -1))
    end
    out = _Quart[]
    for (i, (θ1, s)) in enumerate(roots)
        s == 1 || continue
        θ2 = roots[mod1(i + 1, length(roots))][1]
        θ2 <= θ1 && (θ2 += 2π)
        push!(out, _Quart(mk(0, (θ1 + θ2) / 2, (θ2 - θ1) / 2)))
    end
    out
end

# --- quartics in the unrolled domain of a cylinder ----------------------------------------

# The image of a quartic on a cylinder face: u from the angle about the face's axis,
# unwrapped against samples of it over a period (continued by wind turns per period if
# the curve winds around this cylinder), v the height.
struct _Quart2 <: _Curve2
    S::CylinderSurface
    C::Quartic3
    other::CylinderSurface
    wind::Int
    θref::Float64
    shift::Float64
    t0::Float64
    dqmax::Float64     # max |Q'| over a period
    ref::Vector{Float64}   # the unwrapped angle at t = 2πk/N, k = 0..N
end
const _QN = 512
function _qbase(g::_Quart2, t)
    n = fld(t, 2π)
    x = (t - 2π * n) / (2π / _QN)
    k = min(floor(Int, x), _QN - 1)
    f = x - k
    (1 - f) * g.ref[k+1] + f * g.ref[k+2] + 2π * g.wind * n
end
# (memoized: domain images are asked for again and again during a boolean)
const _Q2CACHE = Dict{Tuple{CylinderSurface,Quartic3},_Quart2}()
function _quart2(S::CylinderSurface, C::Quartic3)
    length(_Q2CACHE) > 10_000 && empty!(_Q2CACHE)
    get!(() -> _quart2new(S, C), _Q2CACHE, (S, C))
end
function _quart2new(S::CylinderSurface, C::Quartic3)
    A, B = _qcylinders(C)
    same(X) = abs(abs(_dot(X.a, S.a)) - 1) < 1e-9 && abs(X.r - S.r) <= 1e-9 * S.r && _norm(_radial(S, X.c)) <= 1e-9 * S.r
    other = same(B) ? A : B
    ts = range(0.0, 2π; length = _QN + 1)
    θs = [_theta(S, _cpoint(C, t)) for t in ts]
    for k in 2:length(θs)
        θs[k] = θs[k-1] + mod(θs[k] - θs[k-1] + π, 2π) - π
    end
    w = round(Int, (θs[end] - θs[1]) / 2π)
    g = _Quart2(S, C, other, w, θs[1], 0.0, 0.0, 0.0, θs)
    m = maximum(t -> _norm(_dq(g, t)), range(0.0, 2π; length = 257))
    _Quart2(S, C, other, w, θs[1], 0.0, 0.0, m, θs)
end
function _q(g::_Quart2, t)
    X = _cpoint(g.C, t)
    θ = _theta(g.S, X)
    base = _qbase(g, t)
    (g.S.sense * g.S.r * (base + mod(θ - base + π, 2π) - π) + g.shift, _height(g.S, X))
end
# derivatives by fourth-order central differences
function _dq(g::_Quart2, t)
    h = 1e-3
    a, b, c, d = _q(g, t + 2h), _q(g, t + h), _q(g, t - h), _q(g, t - 2h)
    ((8 * (b[1] - c[1]) - (a[1] - d[1])) / (12h), (8 * (b[2] - c[2]) - (a[2] - d[2])) / (12h))
end
function _ddq(g::_Quart2, t)
    h = 1e-3
    a, b, m, c, d = _q(g, t + 2h), _q(g, t + h), _q(g, t), _q(g, t - h), _q(g, t - 2h)
    ((16 * (b[1] + c[1]) - 30 * m[1] - a[1] - d[1]) / (12h^2), (16 * (b[2] + c[2]) - 30 * m[2] - a[2] - d[2]) / (12h^2))
end
_retime(g::_Quart2, t0) = _Quart2(g.S, g.C, g.other, g.wind, g.θref, g.shift, Float64(t0), g.dqmax, g.ref)
_shift(g::_Quart2, d) = _Quart2(g.S, g.C, g.other, g.wind, g.θref, g.shift + d, g.t0, g.dqmax, g.ref)
_implicit(g::_Quart2) = x -> _sdist(g.other, _revpoint(g.S, x[1], x[2]))
_dqbound(g::_Quart2, lo, hi) = 1.5 * g.dqmax + 1e-9
