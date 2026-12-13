# Surfaces carrying faces: planes and surfaces of revolution (cylinders here; cones and tori
# in revolved.jl, spheres in sphere.jl).

"""
    Surface

The geometry under a [`Face`](@ref): a [`PlaneSurface`](@ref), [`CylinderSurface`](@ref),
[`ConeSurface`](@ref), [`SphereSurface`](@ref) or [`TorusSurface`](@ref). Its normal points
out of the solid.
"""
abstract type Surface end

# Surfaces of revolution about an axis through `c` along `a`, with angles θ measured from
# `e1`, unrolled to the plane (u, v) = (sense k θ, s): k = _uscale(S) > 0, and s the arc
# length along the meridian curve (ρ(s), h(s)) in the half-plane of distance ρ from the axis
# and height h along it. Parallels (circles about the axis) are horizontal lines, meridians
# vertical ones, and the loops of faces are counterclockwise.
abstract type _RevSurface <: Surface end

"""
    PlaneSurface(plane)

A face on a PGA3D plane whose normal points out of the solid.
"""
struct PlaneSurface <: Surface
    plane::PGA.Plane{Float64}
end

"""
    CylinderSurface(c, a, e1, r, sense)

A face on the cylinder of radius `r` around the axis through `c` with unit direction `a`
(the PGA3D line `axis(s)`). Angles are measured counterclockwise about `a` from the unit
vector `e1 ⟂ a`. With `sense = +1` the solid is inside the cylinder (normals point away
from the axis), with `sense = -1` outside (a hole).

Faces are unrolled to the plane `(u, v) = (sense r θ, (p - c)·a)`, an isometry in which
their loops are counterclockwise.
"""
struct CylinderSurface <: _RevSurface
    c::V3
    a::V3
    e1::V3
    r::Float64
    sense::Int
end

_e2(s::_RevSurface) = _cross(s.a, s.e1)
axis(s::_RevSurface) = PGA.Line(_point(s.c), _point(_add(s.c, s.a)))
plane(s::PlaneSurface) = s.plane

# an orthonormal frame for a unit vector: e1 ⟂ n, deterministic
function _perp(n::V3)
    a = abs(n[1]) <= abs(n[2]) && abs(n[1]) <= abs(n[3]) ? (1.0, 0.0, 0.0) : abs(n[2]) <= abs(n[3]) ? (0.0, 1.0, 0.0) : (0.0, 0.0, 1.0)
    _unit(_cross(a, n))
end

_flip(s::PlaneSurface) = PlaneSurface(_flip(s.plane))
_flip(s::CylinderSurface) = CylinderSurface(s.c, s.a, s.e1, s.r, -s.sense)

# signed distance (positive outside the solid) and the outward normal at a point
_sdist(s::PlaneSurface, p::V3) = _sd(_abcd(s.plane), p)
_normal_at(s::PlaneSurface, p::V3) = _normal(s.plane)
_radial(s::_RevSurface, p::V3) = (d = _sub(p, s.c); _sub(d, _mul(s.a, _dot(d, s.a))))
_sdist(s::CylinderSurface, p::V3) = s.sense * (_norm(_radial(s, p)) - s.r)
_vstep(s::CylinderSurface, n) = Inf
_normal_at(s::CylinderSurface, p::V3) = _mul(_unit(_radial(s, p)), s.sense)

_theta(s::_RevSurface, p::V3) = (d = _sub(p, s.c); atan(_dot(d, _e2(s)), _dot(d, s.e1)))
_height(s::_RevSurface, p::V3) = _dot(_sub(p, s.c), s.a)
_erho(s::_RevSurface, θ) = _add(_mul(s.e1, cos(θ)), _mul(_e2(s), sin(θ)))
_etheta(s::_RevSurface, θ) = _add(_mul(s.e1, -sin(θ)), _mul(_e2(s), cos(θ)))
# the point at (u, v) of the unrolled domain
function _revpoint(s::_RevSurface, u::Real, v::Real)
    ρ, h = _meridian(s, v)
    _add(s.c, _add(_mul(s.a, h), _mul(_erho(s, s.sense * u / _uscale(s)), ρ)))
end
# the angle-independent part of the domain map: for a cylinder ρ = r, h = v, the meridian
# normal (pointing away from the axis for sense = +1) is (1, 0), and ∫ρ dv = r v
_uscale(s::CylinderSurface) = s.r
_vpar(s::CylinderSurface, p::V3) = _height(s, p)
_meridian(s::CylinderSurface, v) = (s.r, Float64(v))
_mnormal(s::CylinderSurface, v) = (1.0, 0.0)

# :same or :opposite if two surfaces coincide (as sets), else nothing
function _coincident(p::PlaneSurface, q::PlaneSurface, tol)
    a, b = _abcd(p.plane), _abcd(q.plane)
    d = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
    abs(d) > 1 - 1e-12 || return nothing
    σ = d > 0 ? 1 : -1
    abs(a[4] - σ * b[4]) <= tol ? (σ > 0 ? :same : :opposite) : nothing
end
function _coincident(p::CylinderSurface, q::CylinderSurface, tol)
    _norm(_cross(p.a, q.a)) < 1e-12 || return nothing
    abs(p.r - q.r) <= tol || return nothing
    _norm(_radial(p, q.c)) <= tol || return nothing
    p.sense == q.sense ? :same : :opposite
end
_coincident(::Surface, ::Surface, tol) = nothing

# motions: points and directions through the PGA3D motor (directions are ideal points)
_dir(M::PGA.Motor, v::V3) = _v3(PGA.coordinates(M(PGA.Direction(v...)); homogeneous = true)[1:3])
_dir(pl::PGA.Plane, v::V3) = _v3(PGA.coordinates(PGA.reflect(PGA.Direction(v...), pl); homogeneous = true)[1:3])
_move(M::PGA.Motor, p::V3) = _coords(M(_point(p)))
_move(pl::PGA.Plane, p::V3) = _coords(PGA.reflect(_point(p), pl))

_transform(s::PlaneSurface, M::PGA.Motor) = PlaneSurface(PGA.normalize(M(s.plane)))
_transform(s::CylinderSurface, M::PGA.Motor) = CylinderSurface(_move(M, s.c), _unit(_dir(M, s.a)), _unit(_dir(M, s.e1)), s.r, s.sense)
_reflect(s::PlaneSurface, pl::PGA.Plane) = PlaneSurface(_flip(PGA.normalize(PGA.reflect(s.plane, pl))))
_reflect(s::CylinderSurface, pl::PGA.Plane) = CylinderSurface(_move(pl, s.c), _unit(_dir(pl, s.a)), _unit(_dir(pl, s.e1)), s.r, s.sense)

# ray p + t d against a surface: parameters t of the hits
function _rayhits(s::PlaneSurface, p::V3, d::V3)
    c = _abcd(s.plane)
    den = c[1] * d[1] + c[2] * d[2] + c[3] * d[3]
    abs(den) < 1e-12 ? Float64[] : [-_sd(c, p) / den]
end
function _rayhits(s::CylinderSurface, p::V3, d::V3)
    w = _radial(s, p)
    dp = _sub(d, _mul(s.a, _dot(d, s.a)))
    A, B, C = _dot(dp, dp), 2 * _dot(w, dp), _dot(w, w) - s.r^2
    A < 1e-14 && return Float64[]
    disc = B^2 - 4A * C
    disc < 0 && return Float64[]
    disc < 1e-14 * max(1.0, B^2) && return [NaN]     # grazing: retry with another ray
    q = sqrt(disc)
    [(-B - q) / (2A), (-B + q) / (2A)]
end
