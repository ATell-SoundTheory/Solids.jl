# Cones and tori: surfaces of revolution with a straight or circular meridian.

"""
    ConeSurface(c, a, e1, ρ0, β, sense, k)

A face on the cone about the axis through `c` along the unit vector `a`, whose meridian is
the line through distance `ρ0` from the axis at `c`, at the angle `β` from the axis
(`ρ = ρ0 + s sin β`, `h = s cos β` with `s` the arc length along it). Angles are measured
from `e1 ⟂ a`, and `k > 0` scales them in the unrolled domain. With `sense = +1` the
normal points away from the axis side of the meridian line (the solid is inside).
"""
struct ConeSurface <: _RevSurface
    c::V3
    a::V3
    e1::V3
    ρ0::Float64
    β::Float64
    sense::Int
    k::Float64
end

"""
    TorusSurface(c, a, e1, R, r, ψ0, sense)

A face on the torus about the axis through `c` along `a`: the tube of radius `r` around
the circle of radius `R` about the axis. Points are `ρ = R + r cos ψ`, `h = r sin ψ`; the
face lies within `ψ0 ± π` (its domain is cut at `ψ0 + π`). With `sense = +1` the solid is
inside the tube.
"""
struct TorusSurface <: _RevSurface
    c::V3
    a::V3
    e1::V3
    R::Float64
    r::Float64
    ψ0::Float64
    sense::Int
end

_uscale(s::ConeSurface) = s.k
_meridian(s::ConeSurface, v) = (s.ρ0 + v * sin(s.β), v * cos(s.β))
_mnormal(s::ConeSurface, v) = (cos(s.β), -sin(s.β))
_vstep(s::ConeSurface, n) = Inf
_vpar(s::ConeSurface, p::V3) = (_norm(_radial(s, p)) - s.ρ0) * sin(s.β) + _height(s, p) * cos(s.β)
_sdist(s::ConeSurface, p::V3) = s.sense * ((_norm(_radial(s, p)) - s.ρ0) * cos(s.β) - _height(s, p) * sin(s.β))
function _normal_at(s::ConeSurface, p::V3)
    w = _radial(s, p)
    _mul(_add(_mul(_unit(w), cos(s.β)), _mul(s.a, -sin(s.β))), s.sense)
end
# the apex, where ρ = 0 (if the meridian is not parallel to the axis)
_apex(s::ConeSurface) = _add(s.c, _mul(s.a, -s.ρ0 / tan(s.β)))

_uscale(s::TorusSurface) = s.R + s.r
_psi(s::TorusSurface, v) = s.ψ0 + v / s.r
_meridian(s::TorusSurface, v) = (ψ = _psi(s, v); (s.R + s.r * cos(ψ), s.r * sin(ψ)))
_mnormal(s::TorusSurface, v) = (ψ = _psi(s, v); (cos(ψ), sin(ψ)))
_vstep(s::TorusSurface, n) = 2π * s.r / n
_vpar(s::TorusSurface, p::V3) = s.r * (mod(atan(_height(s, p), _norm(_radial(s, p)) - s.R) - s.ψ0 + π, 2π) - π)
_tube(s::TorusSurface, p::V3) = (w = _radial(s, p); _sub(_sub(p, s.c), _mul(_unit(w), s.R)))
_sdist(s::TorusSurface, p::V3) = s.sense * (_norm(_tube(s, p)) - s.r)
_normal_at(s::TorusSurface, p::V3) = _mul(_unit(_tube(s, p)), s.sense)

_flip(s::TorusSurface) = TorusSurface(s.c, s.a, s.e1, s.R, s.r, s.ψ0, -s.sense)
_flip(s::ConeSurface) = ConeSurface(s.c, s.a, s.e1, s.ρ0, s.β, -s.sense, s.k)

_transform(s::ConeSurface, M::PGA.Motor) = ConeSurface(_move(M, s.c), _unit(_dir(M, s.a)), _unit(_dir(M, s.e1)), s.ρ0, s.β, s.sense, s.k)
_reflect(s::ConeSurface, pl::PGA.Plane) = ConeSurface(_move(pl, s.c), _unit(_dir(pl, s.a)), _unit(_dir(pl, s.e1)), s.ρ0, s.β, s.sense, s.k)
_transform(s::TorusSurface, M::PGA.Motor) = TorusSurface(_move(M, s.c), _unit(_dir(M, s.a)), _unit(_dir(M, s.e1)), s.R, s.r, s.ψ0, s.sense)
_reflect(s::TorusSurface, pl::PGA.Plane) = TorusSurface(_move(pl, s.c), _unit(_dir(pl, s.a)), _unit(_dir(pl, s.e1)), s.R, s.r, s.ψ0, s.sense)

# two surfaces of the same kind about the same axis with the same meridian
function _coaxial(A::_RevSurface, B, tol)
    abs(abs(_dot(A.a, B.a)) - 1) < 1e-12 && _norm(_radial(A, B.c)) <= tol
end
function _coincident(A::T, B::T, tol) where {T<:Union{ConeSurface,TorusSurface}}
    _coaxial(A, B, tol) || return nothing
    vs = T === TorusSurface ? (-B.r, 0.0, B.r) : (-B.k, 0.0, B.k)
    all(v -> abs(_sdist(A, _revpoint(B, 0.0, v))) <= tol, vs) || return nothing
    p = _revpoint(B, 0.0, 0.0)
    _dot(_normal_at(A, p), _normal_at(B, p)) > 0 ? :same : :opposite
end

# ray p + t d (|d| = 1): both nappes of the cone solve a quadratic; keep the meridian's own
function _rayhits(s::ConeSurface, p::V3, d::V3)
    w = _sub(p, s.c)
    wa, da = _dot(w, s.a), _dot(d, s.a)
    wr, dr = _sub(w, _mul(s.a, wa)), _sub(d, _mul(s.a, da))
    tb = tan(s.β)
    L0 = s.ρ0 + wa * tb
    A = _dot(dr, dr) - (tb * da)^2
    B = 2 * (_dot(wr, dr) - L0 * tb * da)
    C = _dot(wr, wr) - L0^2
    ts = if abs(A) < 1e-12
        abs(B) < 1e-14 ? Float64[] : [-C / B]
    else
        disc = B^2 - 4A * C
        disc < 0 && return Float64[]
        disc < 1e-14 * max(1.0, B^2) && return [NaN]
        q = sqrt(disc)
        [(-B - q) / (2A), (-B + q) / (2A)]
    end
    scale = max(1.0, abs(s.ρ0), s.k)
    filter(t -> L0 + t * tb * da >= -1e-9 * scale, ts)
end

# a quartic in t; real roots from the companion matrix, polished by Newton steps
function _rayhits(s::TorusSurface, p::V3, d::V3)
    w = _sub(p, s.c)
    wd, ww, wa, da = _dot(w, d), _dot(w, w), _dot(w, s.a), _dot(d, s.a)
    K = ww + s.R^2 - s.r^2
    # (t² + 2 wd t + K)² - 4R² ((1 - da²) t² + 2 (wd - wa da) t + ww - wa²)
    c4, c3 = 1.0, 4wd
    c2 = 4wd^2 + 2K - 4s.R^2 * (1 - da^2)
    c1 = 4wd * K - 8s.R^2 * (wd - wa * da)
    c0 = K^2 - 4s.R^2 * (ww - wa^2)
    M = zeros(4, 4)
    M[2, 1] = M[3, 2] = M[4, 3] = 1.0
    M[:, 4] = [-c0, -c1, -c2, -c3]
    f(t) = (((c4 * t + c3) * t + c2) * t + c1) * t + c0
    df(t) = ((4c4 * t + 3c3) * t + 2c2) * t + c1
    scale = s.R + s.r + sqrt(ww)
    ts = Float64[]
    for z in eigvals(M)
        abs(imag(z)) <= 1e-6 * scale || continue
        abs(imag(z)) > 1e-12 * scale && return [NaN]      # nearly a double root: grazing
        t = real(z)
        for _ in 1:3
            g = df(t)
            g == 0 && break
            t -= f(t) / g
        end
        push!(ts, t)
    end
    sort!(ts)
    any(k -> ts[k+1] - ts[k] < 1e-7 * scale, 1:length(ts)-1) && return [NaN]
    # a spindle torus (r > R) has a second sheet, the tube circle swept on the far side of
    # the axis, which the quartic includes: keep the hits on the torus itself
    s.r > s.R || return ts
    filter(ts) do t
        q = _add(w, _mul(d, t))
        h = _dot(q, s.a)
        ρ = _norm(_sub(q, _mul(s.a, h)))
        abs(hypot(ρ - s.R, h) - s.r) <= abs(hypot(ρ + s.R, h) - s.r)
    end
end
