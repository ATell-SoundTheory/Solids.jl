# Small vector helpers on tuples, and the bridge to PGA3D objects.

const V3 = NTuple{3,Float64}
const V2 = NTuple{2,Float64}

_add(a::V3, b::V3) = (a[1] + b[1], a[2] + b[2], a[3] + b[3])
_sub(a::V3, b::V3) = (a[1] - b[1], a[2] - b[2], a[3] - b[3])
_mul(a::V3, s::Real) = (a[1] * s, a[2] * s, a[3] * s)
_dot(a::V3, b::V3) = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
_cross(a::V3, b::V3) = (a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])
_norm(a::V3) = sqrt(_dot(a, a))
_unit(a::V3) = _mul(a, 1 / _norm(a))

_add(a::V2, b::V2) = (a[1] + b[1], a[2] + b[2])
_sub(a::V2, b::V2) = (a[1] - b[1], a[2] - b[2])
_mul(a::V2, s::Real) = (a[1] * s, a[2] * s)
_dot(a::V2, b::V2) = a[1] * b[1] + a[2] * b[2]
_wedge(a::V2, b::V2) = a[1] * b[2] - a[2] * b[1]
_norm(a::V2) = sqrt(_dot(a, a))

_v3(p) = (Float64(p[1]), Float64(p[2]), Float64(p[3]))

# PGA3D objects from and to plain coordinates
_point(p::V3) = PGA.Point(p...)
_coords(P::PGA.Point) = _v3(PGA.coordinates(P))

# the plane through `p` with outward normal `n`, as a normalized PGA3D plane
_plane(n::V3, p::V3) = (u = _unit(n); PGA.Plane(u..., -_dot(u, p)))
_abcd(pl::PGA.Plane) = Float64.(PGA.coordinates(pl))
_normal(pl::PGA.Plane) = (c = _abcd(pl); (c[1], c[2], c[3]))
_offset(pl::PGA.Plane) = _abcd(pl)[4]
_sd(c::NTuple{4,Float64}, p::V3) = c[1] * p[1] + c[2] * p[2] + c[3] * p[3] + c[4]
_flip(pl::PGA.Plane) = PGA.Plane(.-_abcd(pl)...)

# Newell's normal of a closed loop of points (length = twice the enclosed area)
function _newell(pts)
    n = (0.0, 0.0, 0.0)
    for i in eachindex(pts)
        p, q = pts[i], pts[mod1(i + 1, length(pts))]
        n = _add(n, ((p[2] - q[2]) * (p[3] + q[3]), (p[3] - q[3]) * (p[1] + q[1]), (p[1] - q[1]) * (p[2] + q[2])))
    end
    n
end

# An orthonormal frame (o, u, v) in a plane with u × v = n; coplanar faces share it.
function _frame(pl::PGA.Plane)
    c = _abcd(pl)
    n = (c[1], c[2], c[3])
    o = _mul(n, -c[4])
    a = abs(n[1]) <= abs(n[2]) && abs(n[1]) <= abs(n[3]) ? (1.0, 0.0, 0.0) : abs(n[2]) <= abs(n[3]) ? (0.0, 1.0, 0.0) : (0.0, 0.0, 1.0)
    u = _unit(_cross(a, n))
    o, u, _cross(n, u)
end
_to2d((o, u, v), p::V3) = (d = _sub(p, o); (_dot(d, u), _dot(d, v)))
_to3d((o, u, v), q::V2) = _add(o, _add(_mul(u, q[1]), _mul(v, q[2])))

# Merging nearby points (within `tol`) into one index, with a hash grid.
struct _PointIndex{P}
    tol::Float64
    pts::Vector{P}
    grid::Dict{Any,Vector{Int}}
end
_PointIndex{P}(tol) where {P} = _PointIndex{P}(tol, P[], Dict{Any,Vector{Int}}())
_cell(ix::_PointIndex, p) = map(x -> floor(Int, x / (4 * ix.tol)), p)
function Base.get!(ix::_PointIndex{P}, p::P) where {P}
    c = _cell(ix, p)
    for off in Iterators.product(ntuple(_ -> -1:1, length(p))...)
        for i in get(ix.grid, c .+ off, Int[])
            maximum(abs.(ix.pts[i] .- p)) <= ix.tol && return i
        end
    end
    push!(ix.pts, p)
    push!(get!(ix.grid, c, Int[]), length(ix.pts))
    length(ix.pts)
end
