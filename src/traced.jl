# Meets of surfaces with no closed form here (oblique planes and cones, cones and tori with
# surfaces about other axes, spheres off axes): traced curves. Components are found from
# seeds (grid points in the box of two faces, projected onto both surfaces) and traced by
# predictor–corrector steps; each gets a smooth reference curve (Fourier series if closed,
# Chebyshev if it leaves the box), and its exact point at τ solves F₁ = F₂ = 0 in the
# plane normal to the reference at τ (F the signed distances to the surfaces).

struct _Unsupported <: Exception
    msg::String
end
Base.showerror(io::IO, e::_Unsupported) = print(io, e.msg)

mutable struct _TraceRef
    closed::Bool
    c::Vector{V3}          # Fourier (a₀, a₁, b₁, a₂, b₂, …) or Chebyshev coefficients
    τs::Vector{Float64}    # sample parameters and points, for locating
    pts::Vector{V3}
    lo::Float64            # parameter range of an open curve
    hi::Float64
end

"""
    Traced3

An intersection curve of two surfaces computed numerically (an edge of solids whose
surfaces meet in a curve without a closed form here), moved by the isometry `x ↦ Q x + T`.
"""
struct Traced3 <: _Curve3
    S1::Surface
    S2::Surface
    ref::_TraceRef
    dir::Int
    Q::NTuple{9,Float64}
    T::V3
end
_isellipse(::Traced3) = false
_apply(C::Traced3, x::V3) = _add(_matv(C.Q, x), C.T)
_unapply(C::Traced3, x::V3) = _mattv(C.Q, _sub(x, C.T))
_reversed(C::Traced3) = Traced3(C.S1, C.S2, C.ref, -C.dir, C.Q, C.T)
function _movecurve(C::Traced3, P, D, flip::Bool)
    cols = [D((C.Q[1], C.Q[4], C.Q[7])), D((C.Q[2], C.Q[5], C.Q[8])), D((C.Q[3], C.Q[6], C.Q[9]))]
    Q = (cols[1][1], cols[2][1], cols[3][1], cols[1][2], cols[2][2], cols[3][2], cols[1][3], cols[2][3], cols[3][3])
    Traced3(C.S1, C.S2, C.ref, C.dir, Q, P(C.T))
end

# the reference point and derivative at τ
# the reference point, first and second derivative at τ
function _refeval2(R::_TraceRef, τ)
    if R.closed
        c1, s1 = cos(τ), sin(τ)
        c, s = 1.0, 0.0
        x, d, dd = R.c[1], (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)
        for k in 1:(length(R.c)-1)÷2
            c, s = c * c1 - s * s1, s * c1 + c * s1
            a, b = R.c[2k], R.c[2k+1]
            x = _add(x, _add(_mul(a, c), _mul(b, s)))
            d = _add(d, _mul(_sub(_mul(b, c), _mul(a, s)), k))
            dd = _sub(dd, _mul(_add(_mul(a, c), _mul(b, s)), k^2))
        end
        return x, d, dd
    end
    x, d = _refeval(R, τ)
    h = 1e-4 * (R.hi - R.lo)
    x, d, _mul(_sub(_refeval(R, τ + h)[2], _refeval(R, τ - h)[2]), 1 / 2h)
end
function _refeval(R::_TraceRef, τ)
    if R.closed
        c1, s1 = cos(τ), sin(τ)
        c, s = 1.0, 0.0
        x, d = R.c[1], (0.0, 0.0, 0.0)
        for k in 1:(length(R.c)-1)÷2
            c, s = c * c1 - s * s1, s * c1 + c * s1
            a, b = R.c[2k], R.c[2k+1]
            x = _add(x, _add(_mul(a, c), _mul(b, s)))
            d = _add(d, _mul(_sub(_mul(b, c), _mul(a, s)), k))
        end
        return x, d
    end
    z = clamp((2τ - R.lo - R.hi) / (R.hi - R.lo), -1.0, 1.0)
    # Chebyshev series and its derivative (Clenshaw-free recurrences)
    T0, T1 = 1.0, z
    U0, U1 = 1.0, 2z               # U_{k-1} for T_k' = k U_{k-1}
    x = R.c[1]
    d = (0.0, 0.0, 0.0)
    length(R.c) > 1 && (x = _add(x, _mul(R.c[2], z)); d = _add(d, R.c[2]))
    Tm, Tk = T0, T1
    Um, Uk = U0, U1
    for k in 2:length(R.c)-1
        Tm, Tk = Tk, 2z * Tk - Tm
        x = _add(x, _mul(R.c[k+1], Tk))
        d = _add(d, _mul(R.c[k+1], k * Uk))
        Um, Uk = Uk, 2z * Uk - Um
    end
    x, _mul(d, 2 / (R.hi - R.lo))
end

# the exact point at τ: F₁ = F₂ = 0 and (x - R(τ))·R'(τ) = 0, by Newton from R(τ)
function _tpoint(S1::Surface, S2::Surface, R::_TraceRef, τ)
    P, d = _refeval(R, τ)
    x = P
    for _ in 1:30
        n1, n2 = _normal_at(S1, x), _normal_at(S2, x)
        F = (_sdist(S1, x), _sdist(S2, x), _dot(_sub(x, P), d))
        Δ = _solve3((n1, n2, d), F)
        x = _sub(x, Δ)
        _norm(Δ) <= 1e-15 * (1 + _norm(x)) && break
    end
    x
end
# the solution y of the rows r₁·y = f₁, r₂·y = f₂, r₃·y = f₃
function _solve3((r1, r2, r3), f)
    c23, c31, c12 = _cross(r2, r3), _cross(r3, r1), _cross(r1, r2)
    det = _dot(r1, c23)
    _mul(_add(_mul(c23, f[1]), _add(_mul(c31, f[2]), _mul(c12, f[3]))), 1 / det)
end

# the point and its derivative by s
function _cpointd(C::Traced3, s)
    τ = C.dir * s
    C.ref.closed && (τ = mod(τ, 2π))
    x = _tpoint(C.S1, C.S2, C.ref, τ)
    P, d, dd = _refeval2(C.ref, τ)
    xd = _solve3((_normal_at(C.S1, x), _normal_at(C.S2, x), d), (0.0, 0.0, _dot(d, d) - _dot(_sub(x, P), dd)))
    _apply(C, x), _mul(_matv(C.Q, xd), C.dir)
end
_crange(C::Traced3) = C.ref.closed ? (true, 0.0, 2π) : (false, minmax(C.dir * C.ref.lo, C.dir * C.ref.hi)...)
_cpoint(C::Traced3, s) = (τ = C.dir * s; _apply(C, _tpoint(C.S1, C.S2, C.ref, C.ref.closed ? mod(τ, 2π) : τ)))
function _cangle(C::Traced3, p::V3)
    R = C.ref
    x = _unapply(C, p)
    j = argmin(j -> _norm(_sub(x, R.pts[j])), eachindex(R.pts))
    function w(τ)
        P, d = _refeval(R, τ)
        _dot(_sub(x, P), d)
    end
    h = R.τs[2] - R.τs[1]
    τ0 = R.τs[j]
    for m in (1, 2, 4, 8)
        a, b = τ0 - m * h, τ0 + m * h
        R.closed || (a = max(a, R.lo); b = min(b, R.hi))
        wa, wb = w(a), w(b)
        if (wa > 0) != (wb > 0)
            τ = _illinois(w, a, b, wa, wb)
            return C.dir * (R.closed ? mod(τ, 2π) : τ)
        end
    end
    C.dir * τ0
end
_oncurve(C::Traced3, p::V3, tol) = _norm(_sub(_cpoint(C, _cangle(C, p)), p)) <= tol

# 0 if two traced curves differ, else ±1 for the same or the opposite direction
function _sametraced(C::Traced3, D::Traced3, tol)
    C.ref.closed == D.ref.closed || return 0
    a, b = C.ref.closed ? (0.0, 2π) : (C.dir * C.ref.lo, C.dir * C.ref.hi)
    ts = [a + (b - a) * f for f in (0.3, 0.5, 0.7)]
    all(t -> _oncurve(D, _cpoint(C, t), tol), ts) || return 0
    x, h = _cpoint(C, ts[2]), 1e-6
    s = _cangle(D, x)
    _dot(_sub(_cpoint(C, ts[2] + h), _cpoint(C, ts[2] - h)), _sub(_cpoint(D, s + h), _cpoint(D, s - h))) > 0 ? 1 : -1
end
function _circleid!(cs::AbstractVector, C::Traced3, tol)
    for (k, D) in enumerate(cs)
        D isa Traced3 || continue
        σ = _sametraced(C, D, tol)
        σ == 0 || return σ * k
    end
    push!(cs, C)
    length(cs)
end

# --- finding and tracing components ----------------------------------------------------------

# a point of both surfaces near x (Gauss–Newton with minimal steps), or nothing
function _ontoboth(S1, S2, x, tol)
    for _ in 1:40
        n1, n2 = _normal_at(S1, x), _normal_at(S2, x)
        f1, f2 = _sdist(S1, x), _sdist(S2, x)
        abs(f1) <= tol && abs(f2) <= tol && return x
        # minimal-norm step in the span of n1, n2
        a, b, c = _dot(n1, n1), _dot(n1, n2), _dot(n2, n2)
        det = a * c - b^2
        det < 1e-12 && return nothing
        α, β = (c * f1 - b * f2) / det, (a * f2 - b * f1) / det
        x = _sub(x, _add(_mul(n1, α), _mul(n2, β)))
    end
    nothing
end

# a patch's samples near the other surface (the meet passes within a sample's spacing of
# some sample: no need to start from the far ones)
_nearother(Nb, other, pts) = (g = _gstep(Nb); g > 0 ? filter(x -> abs(_sdist(other, x)) <= 2g, pts) : pts)
_gstep(S::Union{NurbsSurface,NurbsOffset}) = S.gstep
_gstep(S) = 0.0

# whether a point is on a patch's part of its surface (patches are evaluated a little beyond
# their edges, where they may fold)
_inpatch(S::Surface, x::V3) = true

# Components of S1 ∩ S2 in the box: polylines, closed or ending at the box.
function _tracecurves(S1, S2, lo::V3, hi::V3, tol)
    diag = _norm(_sub(hi, lo))
    inbox(x, m = 0.0) = all(k -> lo[k] - m <= x[k] <= hi[k] + m, 1:3)
    seeds = V3[]
    # (a patch is evaluated a little beyond its edges, where it may fold: the curves end there)
    inpatch(x) = _inpatch(S1, x) && _inpatch(S2, x)
    n = 14
    # (on a fillet's tube the meet is near points of the tube: those, not a grid of the box)
    P = S1 isa PipeSurface ? S1 : S2 isa PipeSurface ? S2 : nothing
    Nb = S1 isa Union{NurbsSurface,NurbsOffset,CompositeSurface} ? S1 : S2 isa Union{NurbsSurface,NurbsOffset,CompositeSurface} ? S2 : nothing
    starts = Nb !== nothing ? _nearother(Nb, Nb === S1 ? S2 : S1, _nurbspoints(Nb, lo, hi)) : P === nothing ? [_add(lo, (i / n * (hi[1] - lo[1]), j / n * (hi[2] - lo[2]), k / n * (hi[3] - lo[3]))) for k in 0:n, j in 0:n, i in 0:n] :
             _tubepoints(P, lo, hi)     # (the grid in the order it always had: i slowest)
    for x in starts
        y = _ontoboth(S1, S2, x, 1e-12 * diag)
        # (where the surfaces are tangent they touch without crossing, as fillets and
        # chamfers do along a tangent chain: no curve divides the faces there)
        y !== nothing && inbox(y, 0.01diag) && inpatch(y) && _norm(_cross(_normal_at(S1, y), _normal_at(S2, y))) >= 1e-4 && push!(seeds, y)
    end
    comps = Tuple{Vector{V3},Bool}[]
    h0 = diag / 300
    near(x) = any(c -> any(p -> _norm(_sub(p, x)) <= 2h0, c[1]), comps)
    for s in seeds
        near(s) && continue
        pts, closed = _traceone(S1, S2, s, h0, x -> inbox(x, 0.02diag) && inpatch(x), diag)
        push!(comps, (pts, closed))
    end
    comps
end

function _tangent3(S1, S2, x)
    t = _cross(_normal_at(S1, x), _normal_at(S2, x))
    _norm(t) < 1e-7 && throw(_Unsupported("not supported yet: surfaces that touch (a singular intersection curve)"))
    _unit(t)
end

# trace from a point both ways until the box ends the curve or it closes
function _traceone(S1, S2, x0, h0, inbox, diag)
    function walk(sgn)
        out = V3[]
        x, t = x0, _mul(_tangent3(S1, S2, x0), sgn)
        h = h0
        for _ in 1:100_000
            y = nothing
            while true
                p = _add(x, _mul(t, h))
                # corrector: on both surfaces, in the plane through p normal to t
                for _ in 1:30
                    n1, n2 = _normal_at(S1, p), _normal_at(S2, p)
                    Δ = _solve3((n1, n2, t), (_sdist(S1, p), _sdist(S2, p), _dot(_sub(p, _add(x, _mul(t, h))), t)))
                    p = _sub(p, Δ)
                    _norm(Δ) <= 1e-14 * diag && break
                end
                t2 = _mul(_tangent3(S1, S2, p), sign(_dot(_tangent3(S1, S2, p), t)))
                if _dot(t, t2) < cos(0.05) && h > 1e-6 * h0      # turning too fast: smaller steps
                    h /= 2
                    continue
                end
                y = (p, t2)
                break
            end
            x, t = y
            push!(out, x)
            inbox(x) || return out, false
            length(out) > 3 && _norm(_sub(x, x0)) < 0.75h && return out, true
            h = min(h0, 1.5h)
        end
        out, false
    end
    fwd, closed = walk(1.0)
    closed && return [x0; fwd[1:end-1]], true
    bwd, _ = walk(-1.0)
    [reverse(bwd); x0; fwd], false
end

# a smooth reference of a polyline: Fourier (closed, parameter 2π s/L) or Chebyshev (open,
# parameter in [0.5, 5.5] by arc length), with enough terms to stay close
function _traceref(pts::Vector{V3}, closed::Bool)
    n = length(pts)
    len = [0.0]
    for k in 1:(closed ? n : n - 1)
        push!(len, len[end] + _norm(_sub(pts[mod1(k + 1, n)], pts[k])))
    end
    L = len[end]
    function at(s)
        k = clamp(searchsortedlast(len, s), 1, length(len) - 1)
        w = (s - len[k]) / max(len[k+1] - len[k], 1e-300)
        _add(pts[k], _mul(_sub(pts[mod1(k + 1, n)], pts[k]), w))
    end
    N = 1024
    local R
    if closed
        τs = [2π * j / N for j in 0:N-1]
        S = [at(L * j / N) for j in 0:N-1]
        for M in (16, 32, 64, 128, 256)
            c = V3[_mul(reduce(_add, S), 1 / N)]
            for k in 1:M
                push!(c, _mul(reduce(_add, (_mul(S[j], cos(k * τs[j])) for j in 1:N)), 2 / N))
                push!(c, _mul(reduce(_add, (_mul(S[j], sin(k * τs[j])) for j in 1:N)), 2 / N))
            end
            R = _TraceRef(true, c, τs, S, 0.0, 2π)
            maximum(j -> _norm(_sub(_refeval(R, τs[j])[1], S[j])), 1:N) < 1e-4 * L && break
        end
    else
        lo, hi = 0.5, 5.5
        # Chebyshev points in arc length
        zs = [cos(π * (j + 0.5) / N) for j in 0:N-1]
        S = [at(L * (1 + z) / 2) for z in zs]
        for M in (16, 32, 64, 128, 256)
            c = [_mul(reduce(_add, (_mul(S[j], cos(k * π * (j - 0.5) / N)) for j in 1:N)), (k == 0 ? 1 : 2) / N) for k in 0:M]
            τs = [lo + (hi - lo) * j / N for j in 0:N]
            R = _TraceRef(false, c, τs, [_refeval(_TraceRef(false, c, [0.0, 1.0], V3[], lo, hi), τ)[1] for τ in τs], lo, hi)
            maximum(j -> _norm(_sub(_refeval(R, lo + (hi - lo) * (1 + zs[j]) / 2)[1], S[j])), 1:N) < 1e-4 * L && break
        end
    end
    R
end

struct _TrK
    C::_Curve3              # traced, or a fillet's contact curve
end
_eval(K::_TrK, s) = _cpoint(K.C, s)
_par(K::_TrK, x::V3) = _cangle(K.C, x)
_periodic(K::_TrK) = _crange(K.C)[1]

# the traced meet of two surfaces within a box
function _tracedmeet(S1::Surface, S2::Surface, lo::V3, hi::V3, tol)
    [_TrK(Traced3(S1, S2, _traceref(pts, closed), 1, _ID3, (0.0, 0.0, 0.0))) for (pts, closed) in _tracecurves(S1, S2, lo, hi, tol)]
end

# --- traced curves in the 2D domains of faces -------------------------------------------------

struct _Tr2 <: _Curve2
    S::Surface
    C::_Curve3              # traced, or a fillet's contact curve
    imp::Function           # a space point -> zero on the curve, changing sign across it
    closed::Bool
    wind::Int
    ref::Vector{Float64}    # unwrapped angles (surfaces of revolution) at parameter samples
    rlo::Float64
    rhi::Float64
    shift::Float64
    t0::Float64
    dqmax::Float64
    memo::Dict{Float64,V2}  # domain points by parameter (unshifted), shared by all copies
    dmemo::Dict{Float64,V2} # and derivatives
end
const _T2CACHE = Dict{Tuple{Surface,_Curve3},_Tr2}()
function _tr2(S::Surface, C::_Curve3)
    length(_T2CACHE) > 10_000 && empty!(_T2CACHE)
    get!(() -> _tr2new(S, C), _T2CACHE, (S, C))
end
# a function of space points that is zero on the curve and changes sign across it, on S
function _crossing(S::Surface, C::Traced3)
    # the other surface (in the curve's frame): the one whose normal is not the face's
    closed, a, b = _crange(C)
    X = _cpoint(C, closed ? 0.0 : (a + b) / 2)
    x, n = _unapply(C, X), _mattv(C.Q, _normal_at(S, X))
    other = abs(_dot(n, _normal_at(C.S1, x))) > abs(_dot(n, _normal_at(C.S2, x))) ? C.S2 : C.S1
    p -> _sdist(other, _unapply(C, p))
end
function _crossing(S::Surface, C::Contact3)
    # on the tube: the angle from the contact direction; on the face: the other face's
    # surface moved by r, at the point moved back to where the spine would be
    if S isa PipeSurface
        first = C.S === S.S1
        return p -> begin
            x = _plocal(S, p)
            t = _spnear(S.sp, x)
            c, _, d1, b1 = _pframe(S, t)
            w = _sub(x, c)
            φ = atan(_dot(w, b1), _dot(w, d1))
            S.r * (first ? φ : _pangle(S, t) - φ)
        end
    end
    p -> (x = _unapply(C, p); _sdist(C.O, _sub(x, _mul(_normal_at(C.S, x), C.k))))
end
function _tr2new(S::Surface, C::_Curve3)
    imp = _crossing(S, C)
    closed, a, b = _crange(C)
    N = 512
    ts = range(a, b; length = N + 1)
    θs = zeros(N + 1)
    w = 0
    if S isa _RevSurface
        θs = [_theta(S, _cpoint(C, t)) for t in ts]
        for k in 2:N+1
            θs[k] = θs[k-1] + mod(θs[k] - θs[k-1] + π, 2π) - π
        end
        closed && (w = round(Int, (θs[end] - θs[1]) / 2π))
    end
    g = _Tr2(S, C, imp, closed, w, θs, a, b, 0.0, 0.0, 0.0, Dict{Float64,V2}(), Dict{Float64,V2}())
    m = maximum(t -> _norm(_dq(g, t)), range(a, b; length = 257))
    _Tr2(S, C, imp, closed, w, θs, a, b, 0.0, 0.0, m, g.memo, g.dmemo)
end

function _trbase(g::_Tr2, t)
    N = length(g.ref) - 1
    a, b = g.rlo, g.rhi
    n = g.closed ? fld(t - a, b - a) : 0.0
    x = clamp((t - a - n * (b - a)) / ((b - a) / N), 0.0, N - 1e-12)
    k = min(floor(Int, x), N - 1)
    f = x - k
    (1 - f) * g.ref[k+1] + f * g.ref[k+2] + 2π * g.wind * n
end
# (exact points cost a Newton solve, and root searches revisit the same parameters for
# every probe: they are remembered)
function _q(g::_Tr2, t)
    q = get(g.memo, t, nothing)
    if q === nothing
        q = _q0(g, t)
        length(g.memo) < 100_000 && (g.memo[t] = q)
    end
    g.S isa _RevSurface ? (q[1] + g.shift, q[2]) : q
end
function _q0(g::_Tr2, t)
    S = g.S
    S isa PipeSurface && g.C isa Contact3 && g.C.sp === S.sp && return _contact2d(S, g.C, t)
    X = _cpoint(g.C, t)
    S isa PlaneSurface && return _to2d(_frame(S), X)
    S isa SphereSurface && return _proj(S, X)
    S isa PipeSurface && return _pipe2d(S, X)
    S isa _Patch && return _nurbs2d(S, X)
    θ = _theta(S, X)
    base = _trbase(g, t)
    (S.sense * _uscale(S) * (base + mod(θ - base + π, 2π) - π), _vpar(S, X))
end
# the domain point of a space point near the curve (u unwrapped about base)
function _tmap(g::_Tr2, X::V3, base)
    S = g.S
    S isa PlaneSurface && return _to2d(_frame(S), X)
    S isa SphereSurface && return _proj(S, X)
    S isa PipeSurface && return _pipe2d(S, X)
    S isa _Patch && return _nurbs2d(S, X)
    θ = _theta(S, X)
    (S.sense * _uscale(S) * (base + mod(θ - base + π, 2π) - π) + g.shift, _vpar(S, X))
end
# Q' by the chain rule: the space derivative through the derivative of the domain map
function _dq(g::_Tr2, t)
    d = get(g.dmemo, t, nothing)
    d === nothing || return d
    if g.S isa PipeSurface && g.C isa Contact3 && g.C.sp === g.S.sp
        d = _contact2dd(g.S, g.C, t)
        length(g.dmemo) < 100_000 && (g.dmemo[t] = d)
        return d
    end
    X, Xd = _cpointd(g.C, t)
    d = _dmap(g.S, X, Xd)
    length(g.dmemo) < 100_000 && (g.dmemo[t] = d)
    d
end
_dmap(S::PlaneSurface, X, Xd) = _dir2d(_frame(S), Xd)
# t from the foot condition (c(t) - x)·c'(t) = 0, φ from the frame (which turns with t)
function _dmap(S::PipeSurface, X, Xd)
    x, xd = _plocal(S, X), _mattv(S.Q, Xd)
    t = _spnear(S.sp, x)
    c, cp, cpp, d1, b1, d1p, b1p = _pframed(S, t)
    w = _sub(x, c)
    dt = _dot(xd, cp) / (_dot(cp, cp) - _dot(w, cpp))
    dw = _sub(xd, _mul(cp, dt))
    a, b = _dot(w, d1), _dot(w, b1)
    ad = _dot(dw, d1) + _dot(w, d1p) * dt
    bd = _dot(dw, b1) + _dot(w, b1p) * dt
    (S.ρ * dt, S.r * (a * bd - b * ad) / (a^2 + b^2))
end
function _dmap(S::_RevSurface, X, Xd)
    w = _radial(S, X)
    wd = _sub(Xd, _mul(S.a, _dot(Xd, S.a)))
    ρ = _norm(w)
    θd = _dot(_cross(w, wd), S.a) / ρ^2
    ρd, hd = _dot(w, wd) / ρ, _dot(Xd, S.a)
    vd = if S isa CylinderSurface
        hd
    elseif S isa ConeSurface
        ρd * sin(S.β) + hd * cos(S.β)
    else
        h = _height(S, X)
        S.r * ((ρ - S.R) * hd - h * ρd) / ((ρ - S.R)^2 + h^2)
    end
    (S.sense * _uscale(S) * θd, vd)
end
function _dmap(S::SphereSurface, X, Xd)
    x, xd = _mul(_sub(X, S.c), 1 / S.r), _mul(Xd, 1 / S.r)
    t, td = _dot(x, S.d), _dot(xd, S.d)
    y = _sub(x, _mul(S.d, t))
    yd = _add(_mul(_sub(xd, _mul(S.d, td)), 1 / (1 - t)), _mul(y, td / (1 - t)^2))
    e1, e2 = _sframe(S)
    (S.r * _dot(yd, e1), S.r * _dot(yd, e2))
end
function _ddq(g::_Tr2, t)
    h = 1e-3
    a, b, m, c, d = _q(g, t + 2h), _q(g, t + h), _q(g, t), _q(g, t - h), _q(g, t - 2h)
    ((16 * (b[1] + c[1]) - 30 * m[1] - a[1] - d[1]) / (12h^2), (16 * (b[2] + c[2]) - 30 * m[2] - a[2] - d[2]) / (12h^2))
end
_retime(g::_Tr2, t0) = _Tr2(g.S, g.C, g.imp, g.closed, g.wind, g.ref, g.rlo, g.rhi, g.shift, Float64(t0), g.dqmax, g.memo, g.dmemo)
_shift(g::_Tr2, d) = _Tr2(g.S, g.C, g.imp, g.closed, g.wind, g.ref, g.rlo, g.rhi, g.shift + d, g.t0, g.dqmax, g.memo, g.dmemo)
_implicit(g::_Tr2) = x -> g.imp(_to3d(g.S, x))
_dqbound(g::_Tr2, lo, hi) = 1.5 * g.dqmax + 1e-9

# probes of a traced curve in a face's domain: the whole curve, by turns on surfaces of
# revolution (as many as cross the face)
# pieces of the image of g over [a, b], split where it jumps (a torus's v wraps at the
# back of the tube, which no face contains)
function _nojumps(g::_Tr2, a, b)
    g.S isa TorusSurface || return [_genpiece(g, a, b)]
    N = 512
    ts = range(a, b; length = N + 1)
    vs = [_q(g, t)[2] for t in ts]
    J = π * g.S.r
    cuts = Float64[]
    for k in 1:N
        abs(vs[k+1] - vs[k]) > J || continue
        lo, hi = ts[k], ts[k+1]
        for _ in 1:60
            m = (lo + hi) / 2
            abs(_q(g, m)[2] - vs[k]) > J ? (hi = m) : (lo = m)
        end
        push!(cuts, lo, hi)
    end
    isempty(cuts) && return [_genpiece(g, a, b)]
    ends = [a; cuts; b]
    [_genpiece(g, ends[i], ends[i+1]) for i in 1:2:length(ends)-1 if ends[i+1] > ends[i]]
end

function _trprobes(fd, K::_TrK, R)
    S = fd.surface
    g = _tr2(S, K.C)
    a, b = g.rlo, g.rhi
    S isa _RevSurface || return [_genpiece(g, a, b)]
    lo, hi = fd.urange
    T = 2π * _uscale(S)
    if g.wind != 0
        n = ceil(Int, (hi - lo + 2R) / T) + 1
        c = (lo + hi) / 2 - _q(g, a)[1]
        tc = a + 2π * c / (T * S.sense * g.wind)
        return _nojumps(g, tc - 2π * n, tc + 2π * n)
    end
    umin, umax = extrema(_q(g, t)[1] for t in range(a, b; length = 129))
    [p for k in floor(Int, (lo - R - umax) / T):ceil(Int, (hi + R - umin) / T) for p in _nojumps(_shift(g, k * T), a, b)]
end
function _trcut(fd, K::_TrK, s1, s2, tol)
    S = fd.surface
    g = _tr2(S, K.C)
    S isa _RevSurface || return _genpiece(g, s1, s2)
    _imagecut(fd, g, s1, s2, tol)
end

# the image (by whole turns) of a cut on a surface of revolution whose middle is in the face
function _imagecut(fd, g, s1, s2, tol)
    T = 2π * _uscale(fd.surface)
    lo, hi = fd.urange
    j0 = round(Int, ((lo + hi) / 2 - _q(g, (s1 + s2) / 2)[1]) / T)
    cands = [_genpiece(_shift(g, j * T), s1, s2) for j in (j0, j0 - 1, j0 + 1, j0 - 2, j0 + 2)]
    something(findfirst(q -> _locate(_mid(q), fd.loops2, tol) != :outside, cands) |> i -> i === nothing ? nothing : cands[i], cands[1])
end
