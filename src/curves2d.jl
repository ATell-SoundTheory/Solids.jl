# Curves in the 2D domain of a face (the plane's frame, or an unrolled cylinder):
# segments and circular arcs, point location, areas and the arrangement that splits a
# face along cut curves.

"""
A directed segment (`r == 0`) or circular arc (center `c`, radius `r`, signed sweep
`φ`, counterclockwise if positive) from `a` to `b`.
"""
struct Piece
    a::V2
    b::V2
    c::V2
    r::Float64
    φ::Float64
end
_seg(a::V2, b::V2) = Piece(a, b, (0.0, 0.0), 0.0, 0.0)
_isarc(p::Piece) = p.r > 0
_ang(c::V2, p::V2) = atan(p[2] - c[2], p[1] - c[1])
_θa(p::Piece) = _ang(p.c, p.a)
_polar(c::V2, r, θ) = (c[1] + r * cos(θ), c[2] + r * sin(θ))
_rev(p::Piece) = Piece(p.b, p.a, p.c, p.r, -p.φ)

# the arc of the circle (c, r) from angle θ over the signed sweep φ
_arcpiece(c::V2, r, θ, φ) = Piece(_polar(c, r, θ), _polar(c, r, θ + φ), c, r, φ)

_at(p::Piece, t) = _isarc(p) ? _polar(p.c, p.r, _θa(p) + p.φ * t) : _add(p.a, _mul(_sub(p.b, p.a), t))
_mid(p::Piece) = _at(p, 0.5)

function _tangent(p::Piece, t)
    _isarc(p) || return (d = _sub(p.b, p.a); _mul(d, 1 / _norm(d)))
    θ = _θa(p) + p.φ * t
    s = sign(p.φ)
    (-sin(θ) * s, cos(θ) * s)
end
_curvature(p::Piece) = _isarc(p) ? sign(p.φ) / p.r : 0.0

# signed area contribution ½∮(x dy - y dx)
function _areapart(p::Piece)
    _isarc(p) || return (p.a[1] * p.b[2] - p.b[1] * p.a[2]) / 2
    θ1 = _θa(p)
    θ2 = θ1 + p.φ
    (p.r * p.c[1] * (sin(θ2) - sin(θ1)) - p.r * p.c[2] * (cos(θ2) - cos(θ1)) + p.r^2 * p.φ) / 2
end
_area2(loop::AbstractVector{Piece}) = sum(_areapart, loop; init = 0.0)

# fraction along an arc of the point x on its circle (may be outside [0, 1])
function _frac(p::Piece, x::V2)
    δ = mod(sign(p.φ) * (_ang(p.c, x) - _θa(p)), 2π)
    δ / abs(p.φ)
end
function _onpiece(p::Piece, x::V2, tol)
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
    _isarc(p) || return _segdist(q, p.a, p.b)
    _frac(p, q) <= 1 ? abs(_norm(_sub(q, p.c)) - p.r) : min(_norm(_sub(q, p.a)), _norm(_sub(q, p.b)))
end

# y-monotone parts of a piece, as pieces (arcs are split at their top and bottom points)
function _monotone(p::Piece)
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
function _meetpoints(p::Piece, q::Piece, tol)
    out = V2[]
    for x in (q.a, q.b)
        _onpiece(p, x, tol) && push!(out, x)
    end
    for x in (p.a, p.b)
        _onpiece(q, x, tol) && push!(out, x)
    end
    if !_isarc(p) && !_isarc(q)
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

# parameter of a point on a piece, in [0, 1]
_param(p::Piece, x::V2) = _isarc(p) ? clamp(_frac(p, x), 0.0, 1.0) :
                          clamp(_dot(_sub(x, p.a), _sub(p.b, p.a)) / _dot(_sub(p.b, p.a), _sub(p.b, p.a)), 0.0, 1.0)

function _split(p::Piece, ts)
    ts = sort!(unique!([0.0; filter(t -> 1e-12 < t < 1 - 1e-12, ts); 1.0]))
    _isarc(p) || return [_seg(_at(p, ts[k]), _at(p, ts[k+1])) for k in 1:length(ts)-1]
    θ1 = _θa(p)
    [_arcpiece(p.c, p.r, θ1 + p.φ * ts[k], p.φ * (ts[k+1] - ts[k])) for k in 1:length(ts)-1]
end

_length(p::Piece) = _isarc(p) ? p.r * abs(p.φ) : _norm(_sub(p.b, p.a))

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
            κref = -_curvature(h.p)
            # the first piece clockwise; pieces leaving in the same direction (tangent, as
            # at fillets) are ordered by curvature: one turning left comes first
            best, bα, bκ = 0, Inf, Inf
            for c in cands
                g = halves[c]
                t = _tangent(g.p, 0.0)
                α = mod(-atan(_wedge(ref, t), _dot(ref, t)), 2π)
                if α < 1e-9 || α > 2π - 1e-9
                    α = c == h.twin ? 2π : _curvature(g.p) < κref ? 0.0 : 2π - 1e-12
                end
                κ = _curvature(g.p)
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
function _leftof(loop::Vector{Piece}, tol)
    p = argmax(_length, loop)
    t = _tangent(p, 0.5)
    _add(_mid(p), _mul((-t[2], t[1]), 100tol))
end

# Group loops into regions: counterclockwise loops are outer boundaries, each clockwise
# loop is a hole of the smallest outer loop around it (or bounds the outside).
function _regions(loops::Vector{Vector{Piece}}, tol)
    areas = map(_area2, loops)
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
    pieces = filter(p -> _length(p) > tol, pieces)
    atoms = Piece[]
    for (i, p) in enumerate(pieces)
        ts = Float64[]
        for (j, q) in enumerate(pieces)
            i == j && continue
            for x in _meetpoints(p, q, tol)
                push!(ts, _param(p, x))
            end
        end
        append!(atoms, _split(p, ts))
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
        push!(edges, (i, j, Piece(ix.pts[i], ix.pts[j], p.c, p.r, p.φ)))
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
