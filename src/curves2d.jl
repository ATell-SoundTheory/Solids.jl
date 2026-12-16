# Curves in the 2D domain of a face (the plane's frame, or an unrolled cylinder):
# segments and circular arcs, point location, areas and the arrangement that splits a
# face along cut curves.

# Curves of trigonometric pieces in a 2D domain, with the parameter t0 where a piece
# starts: _q, _dq, _ddq (point and derivatives at t), _retime (the same curve from another
# start), _shift (moved along u), _implicit (a function vanishing on the curve, about a
# distance) and _dqbound (a bound of |Q'|).
abstract type _Curve2 end

# A curve Q(t) = p0 + u cos t + w sin t + l t: an ellipse (l = 0) in a plane, or the sine
# curve of an ellipse on an unrolled cylinder (u, w vertical, l horizontal).
struct _Trig <: _Curve2
    p0::V2
    u::V2
    w::V2
    l::V2
    t0::Float64
end
const _NOTRIG = _Trig((0.0, 0.0), (0.0, 0.0), (0.0, 0.0), (0.0, 0.0), 0.0)

"""
A directed segment (`r == 0`), circular arc (center `c`, radius `r > 0`, signed sweep
`φ`, counterclockwise if positive) or trigonometric curve (`r < 0`: the curve `g` from
parameter `g.t0` to `g.t0 + φ`) from `a` to `b`.
"""
struct Piece
    a::V2
    b::V2
    c::V2
    r::Float64
    φ::Float64
    g::_Curve2
end
Piece(a::V2, b::V2, c::V2, r::Real, φ::Real) = Piece(a, b, c, Float64(r), Float64(φ), _NOTRIG)
_seg(a::V2, b::V2) = Piece(a, b, (0.0, 0.0), 0.0, 0.0)
_isarc(p::Piece) = p.r > 0
_isgen(p::Piece) = p.r < 0

_q(g::_Trig, t) = _add(g.p0, _add(_mul(g.u, cos(t)), _add(_mul(g.w, sin(t)), _mul(g.l, t))))
_dq(g::_Trig, t) = _add(_mul(g.u, -sin(t)), _add(_mul(g.w, cos(t)), g.l))
_ddq(g::_Trig, t) = _add(_mul(g.u, -cos(t)), _mul(g.w, -sin(t)))
_retime(g::_Trig, t0) = _Trig(g.p0, g.u, g.w, g.l, Float64(t0))
_shift(g::_Trig, d) = _Trig(_add(g.p0, (d, 0.0)), g.u, g.w, g.l, g.t0)
_dqbound(g::_Trig, lo, hi) = _norm(g.u) + _norm(g.w) + _norm(g.l)
_tof(p::Piece, s) = p.g.t0 + p.φ * s
# the trigonometric piece of Q from t0 to t1
function _trigpiece(p0::V2, u::V2, w::V2, l::V2, t0, t1)
    g = _Trig(p0, u, w, l, Float64(t0))
    Piece(_q(g, t0), _q(g, t1), (0.0, 0.0), -1.0, Float64(t1 - t0), g)
end
_subtrig(p::Piece, a::V2, b::V2, s0, s1) = Piece(a, b, (0.0, 0.0), -1.0, p.φ * (s1 - s0), _retime(p.g, _tof(p, s0)))
# a piece of a curve from parameter t0 to t1
_genpiece(g::_Curve2, t0, t1) = (h = _retime(g, t0); Piece(_q(h, t0), _q(h, t1), (0.0, 0.0), -1.0, Float64(t1 - t0), h))
_ang(c::V2, p::V2) = atan(p[2] - c[2], p[1] - c[1])
_θa(p::Piece) = _ang(p.c, p.a)
_polar(c::V2, r, θ) = (c[1] + r * cos(θ), c[2] + r * sin(θ))
_rev(p::Piece) = _isgen(p) ? Piece(p.b, p.a, p.c, p.r, -p.φ, _retime(p.g, p.g.t0 + p.φ)) : Piece(p.b, p.a, p.c, p.r, -p.φ)

# the arc of the circle (c, r) from angle θ over the signed sweep φ
_arcpiece(c::V2, r, θ, φ) = Piece(_polar(c, r, θ), _polar(c, r, θ + φ), c, r, φ)

function _at(p::Piece, t)
    _isgen(p) && return t == 0 ? p.a : t == 1 ? p.b : _q(p.g, _tof(p, t))
    _isarc(p) ? _polar(p.c, p.r, _θa(p) + p.φ * t) : _add(p.a, _mul(_sub(p.b, p.a), t))
end
_mid(p::Piece) = _at(p, 0.5)

function _tangent(p::Piece, t)
    _isgen(p) && return _mul(_unit2(_dq(p.g, _tof(p, t))), sign(p.φ))
    _isarc(p) || return (d = _sub(p.b, p.a); _mul(d, 1 / _norm(d)))
    θ = _θa(p) + p.φ * t
    s = sign(p.φ)
    (-sin(θ) * s, cos(θ) * s)
end
# signed curvature (positive turning left) at the fraction t
function _curvature(p::Piece, t = 0.0)
    if _isgen(p)
        τ = _tof(p, t)
        d1, d2 = _dq(p.g, τ), _ddq(p.g, τ)
        return sign(p.φ) * _wedge(d1, d2) / _norm(d1)^3
    end
    _isarc(p) ? sign(p.φ) / p.r : 0.0
end
_unit2(v::V2) = _mul(v, 1 / _norm(v))
# composite Gauss over the fraction of a trigonometric piece
_trigint(f, p::Piece) = _gaussconv(f, 0.0, 1.0, max(4, ceil(Int, abs(p.φ) / (π / 8))))

# signed area contribution ½∮(x dy - y dx)
function _areapart(p::Piece; fast = false)
    if _isgen(p) && p.g isa _Trig && p.g.l == (0.0, 0.0)      # an ellipse: in closed form
        g = p.g
        t0, t1 = g.t0, g.t0 + p.φ
        return (_wedge(g.p0, g.u) * (cos(t1) - cos(t0)) + _wedge(g.p0, g.w) * (sin(t1) - sin(t0)) + _wedge(g.u, g.w) * p.φ) / 2
    end
    if _isgen(p)
        f = s -> (τ = _tof(p, s); x = _q(p.g, τ); d = _dq(p.g, τ); x[1] * d[2] - x[2] * d[1])
        n = max(4, ceil(Int, abs(p.φ) / (π / 8)))
        return p.φ / 2 * (fast ? _gaussn(f, 0.0, 1.0, n) : _gaussconv(f, 0.0, 1.0, n))
    end
    _isarc(p) || return (p.a[1] * p.b[2] - p.b[1] * p.a[2]) / 2
    θ1 = _θa(p)
    θ2 = θ1 + p.φ
    (p.r * p.c[1] * (sin(θ2) - sin(θ1)) - p.r * p.c[2] * (cos(θ2) - cos(θ1)) + p.r^2 * p.φ) / 2
end
_area2(loop::AbstractVector{Piece}; fast = false) = sum(p -> _areapart(p; fast), loop; init = 0.0)

# fraction along an arc of the point x on its circle (may be outside [0, 1])
function _frac(p::Piece, x::V2)
    δ = mod(sign(p.φ) * (_ang(p.c, x) - _θa(p)), 2π)
    δ / abs(p.φ)
end
# the fraction of the point of a trigonometric piece nearest to x
function _nearest(p::Piece, x::V2)
    N = max(16, ceil(Int, abs(p.φ) * 8))
    s = argmin(s -> _norm(_sub(_at(p, s), x)), range(0.0, 1.0; length = N + 1))
    for _ in 1:8      # Newton on (Q - x)·Q' = 0 in t
        τ = _tof(p, s)
        q, d1, d2 = _sub(_q(p.g, τ), x), _dq(p.g, τ), _ddq(p.g, τ)
        f, df = _dot(q, d1), _dot(d1, d1) + _dot(q, d2)
        df <= 0 && break
        s = clamp(s - f / df / p.φ, 0.0, 1.0)
    end
    s
end
function _onpiece(p::Piece, x::V2, tol)
    _isgen(p) && return _pdist(x, p) <= tol
    _isarc(p) || return _segdist(x, p.a, p.b) <= tol
    abs(_norm(_sub(x, p.c)) - p.r) <= tol || return false
    f = _frac(p, x)
    f <= 1 + tol / p.r || f >= 2π / abs(p.φ) - tol / p.r
end
function _segdist(q::V2, a::V2, b::V2)
    ab = _sub(b, a)
    t = clamp(_dot(_sub(q, a), ab) / max(_dot(ab, ab), 1e-300), 0.0, 1.0)
    _norm(_sub(q, _add(a, _mul(ab, t))))
end
function _pdist(q::V2, p::Piece)
    _isgen(p) && return _norm(_sub(_at(p, _nearest(p, q)), q))
    _isarc(p) || return _segdist(q, p.a, p.b)
    _frac(p, q) <= 1 ? abs(_norm(_sub(q, p.c)) - p.r) : min(_norm(_sub(q, p.a)), _norm(_sub(q, p.b)))
end

# y-monotone parts of a piece, as pieces (arcs are split at their top and bottom points)
function _monotone(p::Piece)
    _isgen(p) && !(p.g isa _Trig) && return _gmonotone(p, 2)
    if _isgen(p)      # split where y'(t) = w₂ cos t - u₂ sin t + l₂ = 0
        g = p.g
        A, B = g.w[2], -g.u[2]
        R = hypot(A, B)
        cuts = Float64[]
        if R > 1e-14 && abs(g.l[2]) <= R
            δ, α = atan(B, A), acos(clamp(-g.l[2] / R, -1.0, 1.0))
            lo, hi = minmax(g.t0, g.t0 + p.φ)
            for base in (δ + α, δ - α), k in floor(Int, (lo - base) / 2π):ceil(Int, (hi - base) / 2π)
                f = (base + 2π * k - g.t0) / p.φ
                1e-12 < f < 1 - 1e-12 && push!(cuts, f)
            end
        end
        isempty(cuts) && return (p,)
        ts = [0.0; sort!(unique!(cuts)); 1.0]
        ends = [p.a; [_at(p, t) for t in ts[2:end-1]]; p.b]
        return Tuple(_subtrig(p, ends[k], ends[k+1], ts[k], ts[k+1]) for k in 1:length(ts)-1)
    end
    _isarc(p) || return (p,)
    θ1, φ = _θa(p), p.φ
    cuts = Float64[]
    for e in (π / 2, -π / 2)
        f = mod(sign(φ) * (e - θ1), 2π) / abs(φ)
        1e-12 < f < 1 - 1e-12 && push!(cuts, f)
    end
    isempty(cuts) && return (p,)
    ts = [0.0; sort!(cuts); 1.0]
    # the ends are the piece's own (a full circle's end at 2π must not drift from its start),
    # so that crossings at nodes count consistently
    ends = [p.a; [_at(p, t) for t in ts[2:end-1]]; p.b]
    Tuple(Piece(ends[k], ends[k+1], p.c, p.r, φ * (ts[k+1] - ts[k])) for k in 1:length(ts)-1)
end
# x where a monotone piece crosses the height y
function _xat(m::Piece, y)
    if _isgen(m)      # monotone in y: bisection
        lo, hi = 0.0, 1.0
        up = m.b[2] > m.a[2]
        for _ in 1:60
            s = (lo + hi) / 2
            (_at(m, s)[2] < y) == up ? (lo = s) : (hi = s)
        end
        return _at(m, (lo + hi) / 2)[1]
    end
    _isarc(m) || return m.a[1] + (y - m.a[2]) / (m.b[2] - m.a[2]) * (m.b[1] - m.a[1])
    h = sqrt(max(m.r^2 - (y - m.c[2])^2, 0.0))
    cos(_θa(m) + m.φ / 2) >= 0 ? m.c[1] + h : m.c[1] - h
end

"""
    _locate(q, loops, tol) -> :inside, :outside or :on

Where a point is relative to a region bounded by loops of pieces (holes included).
"""
function _locate(q::V2, lps, tol)
    inside = false
    for l in lps, p in l
        _pdist(q, p) <= tol && return :on
        for m in _monotone(p)
            (m.a[2] > q[2]) != (m.b[2] > q[2]) || continue
            _xat(m, q[2]) > q[1] && (inside = !inside)
        end
    end
    inside ? :inside : :outside
end

# A point well inside a region: on the horizontal line through the widest gap between
# critical heights, the middle of the widest stretch inside the region.
function _interior(lps)
    ys = Float64[]
    for l in lps, p in l, m in _monotone(p)
        push!(ys, m.a[2], m.b[2])
    end
    sort!(unique!(ys))
    length(ys) < 2 && return lps[1][1].a
    k = argmax(i -> ys[i+1] - ys[i], 1:length(ys)-1)
    y = (ys[k] + ys[k+1]) / 2
    xs = Float64[]
    for l in lps, p in l, m in _monotone(p)
        (m.a[2] > y) != (m.b[2] > y) && push!(xs, _xat(m, y))
    end
    sort!(xs)
    length(xs) < 2 && return (lps[1][1].a[1], y)
    j = argmax(i -> xs[i+1] - xs[i], 1:2:length(xs)-1)
    ((xs[j] + xs[j+1]) / 2, y)
end

# --- intersections and splitting ----------------------------------------------------------

# points where two pieces meet (proper crossings and touching points)
function _meetpoints(p::Piece, q::Piece, tol; dq = nothing)
    out = V2[]
    for x in (q.a, q.b)
        _onpiece(p, x, tol) && push!(out, x)
    end
    for x in (p.a, p.b)
        _onpiece(q, x, tol) && push!(out, x)
    end
    if _isgen(p) || _isgen(q)
        g, o = _isgen(p) ? (p, q) : (q, p)
        for x in _rootpoints(g, _implicit(o), tol; lip = _lipschitz(o), dq = g === p ? dq : nothing)
            # (x is on g by construction); roots next to ends already found are the ends
            _onpiece(o, x, tol) && !any(y -> _norm(_sub(x, y)) <= 100tol, out) && push!(out, x)
        end
    elseif !_isarc(p) && !_isarc(q)
        r, s = _sub(p.b, p.a), _sub(q.b, q.a)
        den = _wedge(r, s)
        if abs(den) > 1e-14 * _norm(r) * _norm(s)
            t = _wedge(_sub(q.a, p.a), s) / den
            u = _wedge(_sub(q.a, p.a), r) / den
            -1e-12 <= t <= 1 + 1e-12 && -1e-12 <= u <= 1 + 1e-12 && push!(out, _add(p.a, _mul(r, t)))
        end
    elseif _isarc(p) != _isarc(q)
        sg, ar = _isarc(p) ? (q, p) : (p, q)
        d = _sub(sg.b, sg.a)
        L = _norm(d)
        u = _mul(d, 1 / L)
        t0 = _dot(_sub(ar.c, sg.a), u)                 # foot of the center on the line
        foot = _add(sg.a, _mul(u, t0))
        δ = _norm(_sub(foot, ar.c))
        # within tol of touching counts as tangent: one point (a square root would
        # spread rounding errors into two far apart points)
        hs = abs(δ - ar.r) <= tol ? (0.0,) : δ < ar.r ? (-sqrt(ar.r^2 - δ^2), sqrt(ar.r^2 - δ^2)) : ()
        for h in hs
            t = (t0 + h) / L
            x = _add(sg.a, _mul(u, t0 + h))
            -1e-12 <= t <= 1 + 1e-12 && _onpiece(ar, x, tol) && push!(out, x)
        end
    else
        d = _norm(_sub(q.c, p.c))
        if d > tol && d <= p.r + q.r + tol && d >= abs(p.r - q.r) - tol
            # circle–circle: the radical line meets the line of centers at distance l
            l = (d^2 + p.r^2 - q.r^2) / (2d)
            tangent = abs(d - p.r - q.r) <= tol || abs(d - abs(p.r - q.r)) <= tol
            h = tangent ? 0.0 : sqrt(max(p.r^2 - l^2, 0.0))
            e = _mul(_sub(q.c, p.c), 1 / d)
            m = _add(p.c, _mul(e, l))
            for s in (-1, 1)
                x = _add(m, _mul((-e[2], e[1]), s * h))
                _onpiece(p, x, tol) && _onpiece(q, x, tol) && push!(out, x)
            end
        end
    end
    out
end

# An implicit function of a piece's curve, about the distance near it: the line of a
# segment, the circle of an arc, an ellipse, or the graph of a sine curve.
function _implicit(o::Piece)
    _isgen(o) && !(o.g isa _Trig) && return _implicit(o.g)
    if _isgen(o)
        g = o.g
        if g.l == (0.0, 0.0)
            det = _wedge(g.u, g.w)
            m = min(_norm(g.u), _norm(g.w))
            return x -> (d = _sub(x, g.p0); m * (hypot(_wedge(d, g.w) / det, _wedge(g.u, d) / det) - 1))
        end
        (g.u[1] == 0 && g.w[1] == 0 && g.l[2] == 0) || error("internal: an unsupported trigonometric curve")
        return x -> (t = (x[1] - g.p0[1]) / g.l[1]; x[2] - g.p0[2] - g.u[2] * cos(t) - g.w[2] * sin(t))
    end
    _isarc(o) && return x -> _norm(_sub(x, o.c)) - o.r
    d = _unit2(_sub(o.b, o.a))
    x -> _wedge(d, _sub(x, o.a))
end

# a root of f between a and b with f(a), f(b) of opposite signs (regula falsi, Illinois)
function _illinois(f, a, b, fa, fb)
    fa == 0 && return a
    fb == 0 && return b
    side = 0
    c = a
    for _ in 1:100
        c = (a * fb - b * fa) / (fb - fa)
        fc = f(c)
        (fc == 0 || abs(b - a) <= 1e-15 * max(1.0, abs(a), abs(b))) && return c
        if (fc > 0) == (fb > 0)
            b, fb = c, fc
            side == -1 && (fa /= 2)
            side = -1
        else
            a, fa = c, fc
            side == 1 && (fb /= 2)
            side = 1
        end
    end
    c
end

# A Lipschitz bound of the implicit function of a piece (all are about a distance).
function _lipschitz(o::Piece)
    _isgen(o) || return 1.0
    g = o.g
    g isa _Trig || return 1.0
    g.l == (0.0, 0.0) && return 1.0
    sqrt(1 + ((abs(g.u[2]) + abs(g.w[2])) / abs(g.l[1]))^2)
end

# Points of a trigonometric piece where F vanishes. Intervals are subdivided until F
# changes sign (a root, by bisection) or cannot vanish: with |F'| ≤ M, a root (or two)
# within an interval needs |F(a)| + |F(b)| ≤ M (b - a). Tiny intervals left over are
# touching points if F is within tol there.
_rootpoints(g::Piece, F, tol; lip = 1.0, dq = nothing) = [_at(g, s) for s in _roots(g, F, tol; lip, dq)]
# (dq: a bound of |Q'| over the piece, if known better than the curve's)
function _roots(g::Piece, F, tol; lip = 1.0, dq = nothing)
    M = lip * something(dq, _dqbound(g.g, minmax(g.g.t0, g.g.t0 + g.φ)...)) * abs(g.φ) * 1.01
    h(s) = F(_at(g, s))
    roots = Tuple{Float64,Float64}[]          # (s, |F|)
    hs = Dict{Float64,Float64}()
    H(s) = get!(() -> h(s), hs, s)
    function search!(stack, coarse)
        while !isempty(stack)
            s0, s1 = pop!(stack)
            h0, h1 = H(s0), H(s1)
            # the curves run together here (an edge on the curve): its ends are found elsewhere
            abs(h0) <= tol && abs(h1) <= tol && abs(H((s0 + s1) / 2)) <= tol && continue
            if h0 == 0 || h1 == 0 || (h0 > 0) != (h1 > 0)
                if h0 == 0
                    push!(roots, (s0, 0.0))
                elseif h1 == 0
                    push!(roots, (s1, 0.0))
                else
                    push!(roots, (_illinois(h, s0, s1, h0, h1), 0.0))
                end
                # an interval with a sign change may hold three roots: keep looking unless excluded
                (s1 - s0) > 1e-6 && abs(h0) + abs(h1) < M * (s1 - s0) && abs(h0) > tol && abs(h1) > tol &&
                    push!(stack, ((s0 + s1) / 2, s1), (s0, (s0 + s1) / 2))
            elseif abs(h0) + abs(h1) <= M * (s1 - s0)
                if coarse && s1 - s0 <= 1 / 1024 && min(abs(h0), abs(h1)) > tol
                    # where curves come close or touch without crossing (fillets are tangent
                    # to their neighbors), bisecting until the bound excludes would take
                    # millions of evaluations. F has one sign at the ends of this (short)
                    # interval: unless its extreme towards zero (golden sections) is past zero,
                    # the curves do not cross here, as a full search would find (touching
                    # within tol is not a meeting point), else the interval is searched
                    σ = h0 > 0 ? 1.0 : -1.0
                    _goldenmin(x -> σ * h(x), s0, s1) >= -1e-3tol || search!([(s0, s1)], false)
                elseif s1 - s0 < 1e-9
                    m = abs(h0) < abs(h1) ? s0 : s1
                    min(abs(h0), abs(h1)) <= tol && push!(roots, (m, min(abs(h0), abs(h1))))
                else
                    m = (s0 + s1) / 2
                    push!(stack, (m, s1), (s0, m))
                end
            end
        end
    end
    N = 16
    search!([(Float64(k - 1) / N, Float64(k) / N) for k in N:-1:1], true)
    # roots found more than once (bisected, and as nearby touching candidates): keep the
    # most exact of each cluster
    sort!(roots)
    out = Float64[]
    i = 1
    while i <= length(roots)
        j = i
        while j < length(roots) && roots[j+1][1] - roots[j][1] <= 1e-7
            j += 1
        end
        push!(out, argmin(last, roots[i:j])[1])
        i = j + 1
    end
    out
end

# the smallest value of f on [a, b] (golden section search)
function _goldenmin(f, a, b)
    γ = (sqrt(5) - 1) / 2
    x1, x2 = b - γ * (b - a), a + γ * (b - a)
    f1, f2 = f(x1), f(x2)
    m = min(f(a), f(b))
    for _ in 1:60
        b - a <= 1e-12 && break
        if f1 < f2
            b, x2, f2 = x2, x1, f1
            x1 = b - γ * (b - a)
            f1 = f(x1)
        else
            a, x1, f1 = x1, x2, f2
            x2 = a + γ * (b - a)
            f2 = f(x2)
        end
    end
    min(m, f1, f2)
end

# Monotone parts in the coordinate k of a piece of a general curve: split where the
# derivative vanishes (sign changes on a fine sampling, refined by bisection).
function _gmonotone(p::Piece, k::Int)
    N = max(64, ceil(Int, abs(p.φ) * 64))
    # (a derivative within rounding of nought is nought: a piece square to the axis, as a
    # loft's seam in its patch's domain, has noise there, not turns)
    dd(s) = _dq(p.g, _tof(p, s))
    ε = 1e-9 * maximum(i -> _norm(dd(i / 16)), 0:16)
    d(s) = (x = dd(s)[k] * sign(p.φ); abs(x) <= ε ? 0.0 : x)
    cuts = Float64[]
    prev = d(0.0)
    for i in 1:N
        s1 = i / N
        cur = d(s1)
        if cur == 0           # a sample on a turning point
            i < N && push!(cuts, s1)
        elseif prev != 0 && (prev > 0) != (cur > 0)
            a, b, da = (i - 1) / N, s1, prev
            for _ in 1:50
                m = (a + b) / 2
                dm = d(m)
                (dm > 0) == (da > 0) ? ((a, da) = (m, dm)) : (b = m)
            end
            m = (a + b) / 2
            1e-12 < m < 1 - 1e-12 && push!(cuts, m)
        end
        prev = cur
    end
    isempty(cuts) && return Piece[p]
    ts = [0.0; cuts; 1.0]
    ends = [p.a; [_at(p, t) for t in ts[2:end-1]]; p.b]
    Piece[_subtrig(p, ends[i], ends[i+1], ts[i], ts[i+1]) for i in 1:length(ts)-1]
end

# parameter of a point on a piece, in [0, 1]
_param(p::Piece, x::V2) = _isgen(p) ? _nearest(p, x) : _isarc(p) ? clamp(_frac(p, x), 0.0, 1.0) :
                          clamp(_dot(_sub(x, p.a), _sub(p.b, p.a)) / _dot(_sub(p.b, p.a), _sub(p.b, p.a)), 0.0, 1.0)

function _split(p::Piece, ts)
    ts = sort!(unique!([0.0; filter(t -> 1e-12 < t < 1 - 1e-12, ts); 1.0]))
    _isgen(p) && return [_subtrig(p, _at(p, ts[k]), _at(p, ts[k+1]), ts[k], ts[k+1]) for k in 1:length(ts)-1]
    _isarc(p) || return [_seg(_at(p, ts[k]), _at(p, ts[k+1])) for k in 1:length(ts)-1]
    θ1 = _θa(p)
    [_arcpiece(p.c, p.r, θ1 + p.φ * ts[k], p.φ * (ts[k+1] - ts[k])) for k in 1:length(ts)-1]
end

_length(p::Piece) = _isgen(p) ? abs(p.φ) * _trigint(s -> _norm(_dq(p.g, _tof(p, s))), p) : _isarc(p) ? p.r * abs(p.φ) : _norm(_sub(p.b, p.a))

# --- tracing loops ---------------------------------------------------------------------------

# A directed piece between merged nodes.
struct _Half
    from::Int
    to::Int
    p::Piece
    twin::Int     # index of the reverse half, or 0
end

# Trace closed loops through directed pieces, keeping the face on the left: at each node
# take the outgoing piece that comes first clockwise after the reversed incoming one.
_trace(halves::Vector{_Half}) = [[halves[k].p for k in l] for l in _traceidx(halves)]

function _traceidx(halves::Vector{_Half})
    out = Dict{Int,Vector{Int}}()
    for (k, h) in enumerate(halves)
        push!(get!(out, h.from, Int[]), k)
    end
    used = falses(length(halves))
    loops = Vector{Int}[]
    for s in eachindex(halves)
        used[s] && continue
        loop = Int[]
        k = s
        while !used[k]
            used[k] = true
            h = halves[k]
            push!(loop, k)
            cands = get(out, h.to, Int[])
            isempty(cands) && break
            ref = _mul(_tangent(h.p, 1.0), -1)
            κref = -_curvature(h.p, 1.0)
            # the first piece clockwise; pieces leaving in the same direction (tangent, as
            # at fillets) are ordered by curvature: one turning left comes first
            best, bα, bκ = 0, Inf, Inf
            for c in cands
                g = halves[c]
                t = _tangent(g.p, 0.0)
                α = mod(-atan(_wedge(ref, t), _dot(ref, t)), 2π)
                if α < 1e-9 || α > 2π - 1e-9
                    α = c == h.twin ? 2π : _curvature(g.p, 0.0) < κref ? 0.0 : 2π - 1e-12
                end
                κ = _curvature(g.p, 0.0)
                better = abs(α - bα) <= 1e-9 ? κ > bκ : α < bα
                better && ((best, bα, bκ) = (c, α, κ))
            end
            k = best
            k == s && break
        end
        push!(loops, loop)
    end
    loops
end

# a point just to the left of a loop (inside a counterclockwise loop, outside a clockwise
# one), off its boundary so that point location is unambiguous
# (lengths roughly, through a few points of curved pieces, which suffice to pick the longest:
# integrating traced pieces' speeds is costly)
_roughlength(p::Piece) = _isgen(p) ? sum(k -> _norm(_sub(_at(p, k / 8), _at(p, (k - 1) / 8))), 1:8) : _length(p)
function _leftof(loop::Vector{Piece}, tol)
    p = argmax(_roughlength, loop)
    t = _tangent(p, 0.5)
    _add(_mid(p), _mul((-t[2], t[1]), 100tol))
end

# Group loops into regions: counterclockwise loops are outer boundaries, each clockwise
# loop is a hole of the smallest outer loop around it (or bounds the outside).
function _regions(loops::Vector{Vector{Piece}}, tol)
    areas = map(l -> _area2(l; fast = true), loops)       # (signs and sizes suffice here)
    outer = [k for k in eachindex(loops) if areas[k] > tol^2]
    regions = [[loops[k]] for k in outer]
    for k in eachindex(loops)
        areas[k] < -tol^2 || continue
        q = _leftof(loops[k], tol)
        best, besta = 0, Inf
        for (r, o) in enumerate(outer)
            areas[o] < besta && _locate(q, [loops[o]], tol) == :inside && ((best, besta) = (r, areas[o]))
        end
        best > 0 && push!(regions[best], loops[k])
    end
    regions
end

"""
    _arrangement(pieces, tol) -> regions

Split the plane along pieces (segments and arcs) and return the bounded regions as
vectors of loops: the outer loop counterclockwise, then the holes clockwise.
"""
function _arrangement(pieces::Vector{Piece}, tol)
    # boxes (and for general pieces a bound of their speed from samples), to skip far pairs
    function boxd(p)
        _isgen(p) || return (_pbox(p)..., nothing)
        q = [_at(p, s) for s in range(0.0, 1.0; length = 65)]
        v = min(4 * maximum(k -> _norm(_sub(q[k+1], q[k])), 1:64) * 64 / abs(p.φ), _dqbound(p.g, minmax(p.g.t0, p.g.t0 + p.φ)...)) + 1e-9
        m = v * abs(p.φ) / 64
        ((minimum(first, q) - m, minimum(last, q) - m), (maximum(first, q) + m, maximum(last, q) + m), v)
    end
    B = map(boxd, pieces)
    keep = [_isgen(p) ? (_norm(_sub(B[i][2], B[i][1])) > tol && _norm(_sub(p.a, p.b)) + abs(p.φ) > tol) : _length(p) > tol for (i, p) in enumerate(pieces)]
    pieces, B = pieces[keep], B[keep]
    ts = [Float64[] for _ in pieces]
    for i in eachindex(pieces), j in i+1:length(pieces)
        all(k -> B[i][1][k] <= B[j][2][k] + 10tol && B[j][1][k] <= B[i][2][k] + 10tol, 1:2) || continue
        p, q = pieces[i], pieces[j]
        xs = _isgen(p) ? _meetpoints(p, q, tol; dq = B[i][3]) : _meetpoints(q, p, tol; dq = B[j][3])
        for x in xs
            push!(ts[i], _param(p, x))
            push!(ts[j], _param(q, x))
        end
    end
    atoms = Piece[]
    for (i, p) in enumerate(pieces)
        append!(atoms, _split(p, ts[i]))
    end
    ix = _PointIndex{V2}(tol)
    seen = Dict{Tuple{Int,Int},Vector{V2}}()     # node pair => midpoints of pieces so far
    edges = Tuple{Int,Int,Piece}[]
    for p in atoms
        i, j = get!(ix, p.a), get!(ix, p.b)
        (i == j && abs(p.φ) < π) && continue
        m = _mid(p)
        mids = get!(seen, minmax(i, j), V2[])
        any(q -> _norm(_sub(q, m)) <= 10tol, mids) && continue    # the same piece twice
        push!(mids, m)
        # pieces meeting at a node share its exact coordinates, so that point location
        # (ray crossings through nodes) counts consistently
        push!(edges, (i, j, Piece(ix.pts[i], ix.pts[j], p.c, p.r, p.φ, p.g)))
    end
    # drop dangling pieces
    while true
        deg = Dict{Int,Int}()
        for (i, j, _) in edges
            deg[i] = get(deg, i, 0) + 1
            deg[j] = get(deg, j, 0) + 1
        end
        keep = [e for e in edges if deg[e[1]] > 1 && deg[e[2]] > 1]
        length(keep) == length(edges) && break
        edges = keep
    end
    halves = _Half[]
    for (i, j, p) in edges
        n = length(halves)
        push!(halves, _Half(i, j, p, n + 2), _Half(j, i, _rev(p), n + 1))
    end
    _regions(_trace(halves), tol)
end
