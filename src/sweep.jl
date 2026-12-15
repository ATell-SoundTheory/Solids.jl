# Sweeps of profiles along paths of lines and arcs: built exactly from extrusions (along the
# lines) and revolutions (about the arcs' axes), joined where the path runs on smoothly and
# mitred where it turns at a corner.

"""
    sweep(outer, path; holes = [], at = nothing, tags = nothing) -> Solid

Sweep a closed profile of segments and arcs (with optional holes, as for [`extrude`](@ref),
in the `xy` plane of the PGA3D motor `at`) along a path of pieces end to end, each
`(:line, a, b)` from point `a` to `b`, or `(:arc, c, n, a, θ)` turning from `a` about the
axis through `c` along the unit vector `n` by the angle `θ > 0` (counterclockwise about `n`).

The path starts on the profile's plane, at right angles to it. The profile keeps its
orientation to the path: carried along lines, turned about the arcs' axes, and at a corner
between two lines turned the least way to the new direction, where the lines' pieces meet
in the mitre plane (which halves the angle); arcs must join their neighbours smoothly. The faces are named `start` and `end` and `side:k` (or `side:tag`) along
the profile's pieces.
"""
function sweep(outer::AbstractVector{Piece}, path::AbstractVector; holes = Vector{Piece}[], at::Union{Nothing,PGA.Motor} = nothing,
               tags = nothing)
    isempty(path) && throw(ArgumentError("the path is empty"))
    pieces = [_pathpiece(p) for p in path]
    M = at === nothing ? PGA.translation(0.0, 0.0, 0.0) : at
    o0 = _move(M, (0.0, 0.0, 0.0))
    u0, v0, n0 = _dir(M, (1.0, 0.0, 0.0)), _dir(M, (0.0, 1.0, 0.0)), _dir(M, (0.0, 0.0, 1.0))
    p0, t0 = _pathstart(pieces[1])
    size = 1.0 + maximum(abs, (x for p in pieces for q in _pathpoints(p) for x in q))
    tol = 1e-9 * size
    abs(_dot(_sub(p0, o0), n0)) <= 1e-7 * size || throw(ArgumentError("the path must start on the profile's plane"))
    abs(abs(_dot(t0, n0)) - 1) <= 1e-7 || throw(ArgumentError("the path must start at right angles to the profile's plane"))
    # the profile in the frame at the path's start (mirrored if the path leaves the plane on
    # its back)
    s = _dot(t0, n0) > 0 ? 1.0 : -1.0
    x0, y0 = _dot(_sub(p0, o0), u0), _dot(_sub(p0, o0), v0)
    tr(q) = (q[1] - x0, s * (q[2] - y0))
    prof = [[_map2d(p, tr, s < 0) for p in l] for l in [[outer]; holes]]
    ext = maximum(_norm(q) for l in prof for p in l for q in (p.a, p.b, _isarc(p) ? _add(p.c, (p.r, 0.0)) : p.a, _isarc(p) ? _sub(p.c, (p.r, 0.0)) : p.a))
    # the frame along the path: origin, u, v (the profile's axes), tangent u × v
    o, u, v = p0, u0, _mul(v0, s)
    n = length(pieces)
    starts = [_pathstart(p) for p in pieces]
    ends = [_pathend(p) for p in pieces]
    closed = _norm(_sub(ends[end][1], p0)) <= tol
    for k in 1:n-1
        _norm(_sub(ends[k][1], starts[k+1][1])) <= tol || throw(ArgumentError("the path's pieces must join end to end"))
    end
    # mitres: at each joint where the direction turns, the plane halving the turn
    turn(k) = (t1 = ends[k][2]; t2 = starts[k == n ? 1 : k + 1][2]; acos(clamp(_dot(t1, t2), -1.0, 1.0)))
    joints = [k < n || closed ? turn(k) : 0.0 for k in 1:n]
    for k in 1:n
        joints[k] > deg2rad(170) && throw(ArgumentError("the path turns back too sharply"))
        # (a mitre between a line and an arc would join different sections)
        nxt = k == n ? 1 : k + 1
        joints[k] > 1e-7 && (pieces[k][1] == :arc || pieces[nxt][1] == :arc) &&
            throw(ArgumentError("the path must run on smoothly into and out of arcs (corners are mitred between lines only)"))
    end
    sharp(k) = joints[k] > 1e-7
    margin(k) = ext * tan(min(joints[k], deg2rad(170)) / 2) * 1.5 + 10tol
    solids = Solid[]
    for (k, p) in enumerate(pieces)
        # the frame turns the least way into the piece's direction
        t = _cross(u, v)
        ts = starts[k][2]
        if _norm(_sub(t, ts)) > 1e-12
            ax = _cross(t, ts)
            θ = atan(_norm(ax), _dot(t, ts))
            if _norm(ax) > 1e-15
                ax = _unit(ax)
                u, v = _rot(u, ax, θ), _rot(v, ax, θ)
            end
        end
        o = starts[k][1]
        before = k > 1 || closed ? (k == 1 ? n : k - 1) : 0
        m0 = before > 0 && sharp(before) ? margin(before) : 0.0
        m1 = sharp(k) ? margin(k) : 0.0
        sol, (o, u, v) = _sweeppiece(p, prof, o, u, v, m0, m1, tags)
        # cut at the mitre planes
        if m0 > 0
            sol = sol ∩ _halfspace(starts[k][1], _unit(_add(ends[before][2], starts[k][2])), true, size)
        end
        if m1 > 0
            sol = sol ∩ _halfspace(ends[k][1], _unit(_add(ends[k][2], starts[k == n ? 1 : k + 1][2])), false, size)
        end
        first, last = k == 1 && !closed, k == n && !closed
        push!(solids, _rename(sol, Dict("bottom" => first ? "start" : "joint", "top" => last ? "end" : "joint",
                                        "start" => first ? "start" : "joint", "end" => last ? "end" : "joint")))
    end
    out = reduce(∪, solids)
    _rename(out, Dict(nm => "side:" * nm[5:end] for nm in facenames(out) if startswith(nm, "rev:")))
end

# a path piece as (kind, data...) with Float64 points
function _pathpiece(p)
    p[1] == :line && return (:line, _v3(p[2]), _v3(p[3]))
    p[1] == :arc || throw(ArgumentError("a path piece is (:line, a, b) or (:arc, c, n, a, θ)"))
    θ = Float64(p[5])
    θ > 0 || throw(ArgumentError("an arc of the path needs a positive angle"))
    (:arc, _v3(p[2]), _unit(_v3(p[3])), _v3(p[4]), θ)
end
_pathpoints(p) = p[1] == :line ? (p[2], p[3]) : (p[2], p[4])
function _pathstart(p)
    p[1] == :line && return p[2], _unit(_sub(p[3], p[2]))
    _, c, nn, a, _ = p
    a, _unit(_cross(nn, _sub(a, c)))
end
function _pathend(p)
    p[1] == :line && return p[3], _unit(_sub(p[3], p[2]))
    _, c, nn, a, θ = p
    e = _add(c, _rot(_sub(a, c), nn, θ))
    e, _unit(_cross(nn, _sub(e, c)))
end
# v turned by θ about the unit axis k (Rodrigues)
_rot(v, k, θ) = _add(_add(_mul(v, cos(θ)), _mul(_cross(k, v), sin(θ))), _mul(k, _dot(k, v) * (1 - cos(θ))))

# a 2D piece moved by a rigid map (mirrored: arcs turn the other way)
function _map2d(p::Piece, f, mirrored::Bool)
    _isarc(p) || return _seg(f(p.a), f(p.b))
    Piece(f(p.a), f(p.b), f(p.c), p.r, mirrored ? -p.φ : p.φ)
end

# One piece of the sweep, reaching m0 before and m1 beyond its ends (for mitres), and the
# frame at its end.
function _sweeppiece(p, prof, o, u, v, m0, m1, tags)
    outer, holes = prof[1], prof[2:end]
    t = _cross(u, v)
    if p[1] == :line
        L = _norm(_sub(p[3], p[2]))
        s = extrude(outer, L + m0 + m1; holes, tags, at = _framemotor(_sub(o, _mul(t, m0)), u, v))
        return s, (_add(o, _mul(t, L)), u, v)
    end
    _, c, nn, a, θ = p
    R = _norm(_sub(a, c))
    er = _mul(_sub(a, c), 1 / R)
    # the profile in the revolution's half plane: x from the axis, y along it
    g(q) = (R + q[1] * _dot(u, er) + q[2] * _dot(v, er), q[1] * _dot(u, nn) + q[2] * _dot(v, nn))
    # (u, v → er, n keeps or reverses the turning sense)
    mirrored = _dot(_cross(u, v), _cross(er, nn)) < 0
    rp = [[_map2d(q, g, mirrored) for q in l] for l in prof]
    minimum(q[1] for l in rp for pc in l for q in (pc.a, pc.b, _isarc(pc) ? _sub(pc.c, (pc.r, 0.0)) : pc.a)) > 1e-9 * (1 + R) ||
        throw(ArgumentError("the path bends too tightly for the profile"))
    δ0, δ1 = min(π / 2, 2m0 / R), min(π / 2, 2m1 / R)
    θ + δ0 + δ1 < 2π - 1e-9 || throw(ArgumentError("an arc of the path is too long to mitre"))
    e0 = _rot(er, nn, -δ0)
    s = revolve(rp[1], θ + δ0 + δ1; holes = rp[2:end], tags, at = _framemotor(c, e0, _cross(nn, e0)))
    e = _add(c, _rot(_sub(a, c), nn, θ))
    s, (e, _rot(u, nn, θ), _rot(v, nn, θ))
end

# the half of space on the side of the plane through o where n points (or the other side)
function _halfspace(o, n, along::Bool, size)
    L = 100 * size
    w = _perp(n)
    B = box((-L, -L, along ? 0.0 : -L), (L, L, along ? L : 0.0))
    transform(B, _framemotor(o, w, _cross(n, w)))
end
