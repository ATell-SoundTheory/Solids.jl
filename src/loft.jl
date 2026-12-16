# Lofts: solids through profiles in different places, their sides NURBS surfaces through the
# profiles' pieces (stage 1: ruled between two profiles with the same number of pieces).

"""
    loft(sections; guides = [], rails = []) -> Solid

The solid through closed profiles, each a pair `(pieces, at)` of segments and arcs (as for
[`extrude`](@ref)) in the `xy` plane of the PGA3D motor `at`, in order, or `(pieces, at,
holes)` with loops inside it: every profile the same number, each hole lofted through the
nearest holes of the others (its sides named `hole1:side:k` and so on). The profiles are
matched piece to piece: each turning as the one before it does and starting where they
correspond, all split at each other's corners (by fractions of their lengths). Two
profiles are joined by ruled faces (straight between them); more by smooth faces through
all of them (cubic between them, quadratic through three). The profiles' pieces are exact;
where pieces of different kinds or angles meet smoothly, the sides are cubic by arc length
there (arcs within 1e-10 of their circles), so that they meet tangentially, as the profiles
do.
The faces are named `start`, `end` (the first and last profiles) and `side:k`.

`guides` pin the correspondence: each a list of points in space, one on each profile (in
the profiles' order), that are joined. The profiles then start at the first guide and are
matched by fractions of length between consecutive guides only; the guides must come in the
same order around every profile.

`rails` are curves the sides follow between the profiles: each a path of pieces end to end
(as for [`sweep`](@ref)) from the first profile to the last, meeting each profile (where it
is a guide). Between the profiles each section of the sides is turned, scaled and moved
along the loft so that its point at a rail is on the rail, blended between rails around the
profile (one rail: the whole section). The sides are cubic along the loft then, through the
profiles exactly and along the rails within a small fraction of their size.
"""
function loft(sections::AbstractVector; guides = [], rails = [])
    length(sections) >= 2 || throw(ArgumentError("a loft needs two profiles or more"))
    at0(at) = at === nothing ? PGA.translation(0.0, 0.0, 0.0) : at
    profs = [([p for p in sec[1]], at0(sec[2])) for sec in sections]
    holes = [length(sec) >= 3 ? [collect(h) for h in sec[3]] : Vector{Piece}[] for sec in sections]
    all(h -> length(h) == length(holes[1]), holes) || throw(ArgumentError("every profile needs the same number of holes"))
    # rails: where each meets the profiles' planes (guides there)
    rl = [_rail(r, profs, k) for (k, r) in enumerate(rails)]
    names = [["guide $k" for k in eachindex(guides)]; ["rail $k" for k in eachindex(rl)]]
    guides = [collect(guides); [r.points for r in rl]]
    profs = isempty(guides) ? _matchprofiles(profs) : _guidedprofiles(profs, guides; names)
    verts = V3[]
    curves = _Curve3[]
    faces = Face[]
    E1, EN, n1, nN = _loftsides!(verts, curves, faces, profs, rl, "side", false)
    # each hole lofted on its own (matched to the nearest hole of the profile before), its
    # sides facing into it
    holeloops = map(enumerate(_holechains(holes, profs))) do (h, chain)
        hp = _matchprofiles([(chain[j], profs[j][2]) for j in eachindex(profs)])
        e1, en, _, _ = _loftsides!(verts, curves, faces, hp, [], "hole$h:side", true)
        e1, en
    end
    push!(faces, Face(PlaneSurface(_plane(n1, verts[E1[1].a])), Vector{Coedge}[reverse!([reverse(e) for e in E1]), (h[1] for h in holeloops)...], "start"))
    push!(faces, Face(PlaneSurface(_plane(nN, verts[EN[1].a])), Vector{Coedge}[EN, (reverse!([reverse(e) for e in h[2]]) for h in holeloops)...], "end"))
    s = Solid(verts, curves, faces)
    problems = check(s)
    isempty(problems) || throw(ArgumentError("can't loft these profiles: " * join(first(problems, 3), "; ")))
    volume(s) > 0 || throw(ArgumentError("can't loft these profiles (the sides cross)"))
    s
end

# The sides of a loft through matched profiles (one loop each), added to the faces: the edges
# of the first and last profiles and the caps' outward normals. `flip`: the sides of a hole
# (facing into it, their edges the other way round in the caps).
function _loftsides!(verts, curves, faces, profs, rl, name, flip::Bool)
    # (a whole circle as two halves: patches that close on themselves would need a periodic
    # domain)
    halves(pcs) = length(pcs) == 1 && _isarc(pcs[1]) && abs(pcs[1].φ) >= 2π - 1e-9 ?
                  (p = pcs[1]; θ = atan(p.a[2] - p.c[2], p.a[1] - p.c[1]); [_arcpiece(p.c, p.r, θ, p.φ / 2), _arcpiece(p.c, p.r, θ + p.φ / 2, p.φ / 2)]) : pcs
    profs = [(halves(pcs), at) for (pcs, at) in profs]
    N = length(profs)
    n = length(profs[1][1])
    all(p -> length(p[1]) == n, profs) || throw(ArgumentError("the profiles need the same number of pieces"))
    W(M, q) = _move(M, (q[1], q[2], 0.0))
    cen(pr) = _mul(reduce(_add, (W(pr[2], _at(p, t)) for p in pr[1] for t in (0.0, 0.5))), 1 / (2n))
    cs = [cen(pr) for pr in profs]
    for k in 1:N-1
        _norm(_sub(cs[k+1], cs[k])) > 1e-9 || throw(ArgumentError("the profiles must be apart"))
    end
    D = _sub(cs[2], cs[1])
    turning(pr) = sign(_dot(_dir(pr[2], (0.0, 0.0, 1.0)), D)) * sign(_area2(pr[1]))
    rev(pcs) = [Piece(p.b, p.a, p.c, p.r, -p.φ) for p in reverse(pcs)]
    # all turning counterclockwise about the way from the first (the end cap facing on)
    turning(profs[1]) < 0 && (profs = [(rev(pr[1]), pr[2]) for pr in profs])
    # spans: quadratic, enough for the widest arc's quarter turns
    m = maximum(_isarc(p) ? ceil(Int, abs(p.φ) / (π / 2) - 1e-9) : 1 for pr in profs for p in pr[1])
    U = [0.0, 0.0, 0.0]
    for k in 1:m-1
        push!(U, k / m, k / m)
    end
    append!(U, [1.0, 1.0, 1.0])
    # through the profiles: at chord lengths of their centres, degree up to 3
    q = min(3, N - 1)
    vs = [0.0; cumsum([_norm(_sub(cs[k+1], cs[k])) for k in 1:N-1])]
    vs ./= vs[end]
    V, Vinv = _interpknots(vs, q)
    vid(x) = (k = findfirst(y -> _norm(_sub(x, y)) <= 1e-9 * (1 + _norm(x)), verts); k === nothing ? (push!(verts, x); length(verts)) : k)
    # a profile's piece as an edge (a line, or an arc counterclockwise about its normal)
    function edge(pr, p)
        M = pr[2]
        a, b = vid(W(M, p.a)), vid(W(M, p.b))
        _isarc(p) || return Coedge(a, b, 0)
        nz = _dir(M, (0.0, 0.0, 1.0))
        push!(curves, Circle3(W(M, p.c), p.φ > 0 ? nz : _mul(nz, -1.0), p.r))
        Coedge(a, b, length(curves))
    end
    # (where pieces of different kinds or angles meet smoothly, quadratic pieces' speeds
    # don't keep one ratio across the profiles at the seam, and the patches would crease
    # there: then each piece as a cubic by arc length, whose speed at its ends is its length)
    smooth = isempty(rl) && _creased(profs, m)
    rows = smooth ? [_cubicrows([(pr[1][k], pr[2]) for pr in profs]) for k in 1:n] : nothing
    # (an arc's edge then the patch's row: the cubic, not the circle)
    function rowedge(k, j)
        p = profs[j][1][k]
        a, b = vid(W(profs[j][2], p.a)), vid(W(profs[j][2], p.b))
        push!(curves, Nurbs3(3, rows[k][1], rows[k][2][j], ones(length(rows[k][2][j])), 1))
        Coedge(a, b, length(curves))
    end
    E1 = [smooth && _isarc(profs[1][1][k]) ? rowedge(k, 1) : edge(profs[1], profs[1][1][k]) for k in 1:n]
    EN = [smooth && _isarc(profs[N][1][k]) ? rowedge(k, N) : edge(profs[N], profs[N][1][k]) for k in 1:n]
    # each piece's patch: the profiles' curves (homogeneous) interpolated across
    patches = map(1:n) do k
        cws = smooth ? [(rows[k][2][j], ones(length(rows[k][2][j]))) for j in 1:N] : [_quadpiece(pr[1][k], pr[2], m) for pr in profs]
        Uk, pu = smooth ? (rows[k][1], 3) : (U, 2)
        N == 2 && isempty(rl) && return NurbsSurface(pu, 1, Uk, [0.0, 0.0, 1.0, 1.0], [cws[1][1] cws[2][1]], [cws[1][2] cws[2][2]])
        nu = length(cws[1][1])
        P = Matrix{V3}(undef, nu, N)
        Wt = zeros(nu, N)
        for i in 1:nu
            H = [cws[s][2][i] .* [cws[s][1][i]...; 1.0] for s in 1:N]       # (w x, w y, w z, w)
            C = Vinv * reduce(vcat, (h' for h in H))
            for j in 1:N
                Wt[i, j] = C[j, 4]
                Wt[i, j] > 1e-9 || throw(ArgumentError("can't loft smoothly through these profiles"))
                P[i, j] = (C[j, 1] / C[j, 4], C[j, 2] / C[j, 4], C[j, 3] / C[j, 4])
            end
        end
        NurbsSurface(pu, q, Uk, V, P, Wt)
    end
    if !isempty(rl)
        ns = [_dir(pr[2], (0.0, 0.0, 1.0)) for pr in profs]
        ns = [_mul(ns[j], sign(_dot(ns[j], _sub(cs[min(j + 1, N)], cs[max(j - 1, 1)])))) for j in 1:N]
        # each rail at the start of a piece (the guide's corner on the first profile)
        ks = map(rl) do r
            k = findfirst(p -> _norm(_sub(W(profs[1][2], p.a), r.points[1])) <= 1e-6 * (1 + _norm(r.points[1])), profs[1][1])
            k === nothing && throw(ArgumentError("a rail must start at a corner of the first profile"))
            k
        end
        patches, q, V = _railpatches(patches, rl, ks, U, q, V, vs, cs, ns)
    end
    # the edges along the loft: straight between two profiles, else the patches' first
    # columns (shared by the neighbouring patches)
    along = map(1:n) do k
        a, b = E1[k].a, EN[k].a
        N == 2 && isempty(rl) && return Coedge(a, b, 0)
        S = patches[k]
        push!(curves, Nurbs3(q, V, S.P[1, :], S.W[1, :], 1))
        Coedge(a, b, length(curves))
    end
    for k in 1:n
        e1, e2 = E1[k], EN[k]
        loop = [e1, reverse(along[mod1(k + 1, n)]), reverse(e2), along[k]]
        loop[2] = Coedge(e1.b, e2.b, along[mod1(k + 1, n)].k)
        loop[4] = Coedge(e2.a, e1.a, -along[k].k)
        push!(faces, flip ? Face(_flip(patches[k]), [reverse!([reverse(e) for e in loop])], "$name:$k") : Face(patches[k], [loop], "$name:$k"))
    end
    n1, nN = _dir(profs[1][2], (0.0, 0.0, 1.0)), _dir(profs[N][2], (0.0, 0.0, 1.0))
    _dot(n1, D) > 0 && (n1 = _mul(n1, -1.0))
    _dot(nN, _sub(cs[N], cs[N-1])) < 0 && (nN = _mul(nN, -1.0))
    E1, EN, n1, nN
end
# the holes of the profiles as chains through them: each to the nearest hole (by centre) of
# the next profile
function _holechains(holes, profs)
    cen(pcs, M) = _mul(reduce(_add, (_move(M, (q[1], q[2], 0.0)) for p in pcs for q in (_at(p, 0.0), _at(p, 0.5)))), 1 / (2length(pcs)))
    chains = [[h] for h in holes[1]]
    for j in 2:length(profs)
        left = collect(eachindex(holes[j]))
        for ch in chains
            c = cen(ch[end], profs[j-1][2])
            k = argmin(i -> _norm(_sub(cen(holes[j][i], profs[j][2]), c)), left)
            push!(ch, holes[j][k])
            deleteat!(left, findfirst(==(k), left))
        end
    end
    chains
end

# --- rails ---------------------------------------------------------------------------------------

# a rail: its pieces, their lengths, and where it meets each profile's plane (arc length along
# it and the point), in order
function _rail(path, profs, k)
    pcs = [_pathpiece(p) for p in path]
    isempty(pcs) && throw(ArgumentError("rail $k is empty"))
    lens = [p[1] == :line ? _norm(_sub(p[3], p[2])) : _norm(_sub(p[4], p[2])) * p[5] for p in pcs]
    R = (pcs = pcs, lens = lens, L = sum(lens))
    ss = Float64[]
    lo = 0.0
    for (j, pr) in enumerate(profs)
        o, n = _move(pr[2], (0.0, 0.0, 0.0)), _dir(pr[2], (0.0, 0.0, 1.0))
        s = _railcross(R, x -> _dot(_sub(x, o), n), lo, R.L)
        s === nothing && throw(ArgumentError("rail $k doesn't meet profile $j"))
        push!(ss, s)
        lo = s
    end
    (pcs = pcs, lens = lens, L = R.L, s = ss, points = [_railpoint(R, s) for s in ss])
end
# the point at arc length s along a rail
function _railpoint(R, s)
    k = 1
    while k < length(R.pcs) && s > R.lens[k]
        s -= R.lens[k]
        k += 1
    end
    p = R.pcs[k]
    t = clamp(s / R.lens[k], 0.0, 1.0)
    p[1] == :line && return _add(p[2], _mul(_sub(p[3], p[2]), t))
    c, n, a, θ = p[2], p[3], p[4], p[5]
    d = _sub(a, c)
    _add(c, _add(_mul(d, cos(t * θ)), _mul(_cross(n, d), sin(t * θ))))
end
# the first arc length in [lo, hi] where f (of points on the rail) is zero, or nothing
function _railcross(R, f, lo, hi)
    tol = 1e-9 * (1 + R.L)
    abs(f(_railpoint(R, lo))) <= 1e3 * tol && return lo
    ts = range(lo, hi; length = 257)
    vals = [f(_railpoint(R, t)) for t in ts]
    for i in 2:length(ts)
        abs(vals[i]) <= 1e3 * tol && return ts[i]
        if sign(vals[i]) != sign(vals[i-1])
            a, b, fa = ts[i-1], ts[i], vals[i-1]
            for _ in 1:80
                m = (a + b) / 2
                fm = f(_railpoint(R, m))
                sign(fm) == sign(fa) ? ((a, fa) = (m, fm)) : (b = m)
            end
            return (a + b) / 2
        end
    end
    nothing
end
# The patches made to follow the rails: sections between the profiles (at their parameters
# and K more in each gap), each turned about the loft's direction there, scaled and moved
# along it so that its point at each rail is on the rail (blended around the profile between
# rails), then the sections interpolated by cubics along the loft.
function _railpatches(patches, rl, ks, U, q, V, vs, cs, ns; K = 12)
    n, N = length(patches), length(vs)
    nu = size(patches[1].P, 1)
    H(S, i, j) = (w = S.W[i, j]; [w .* collect(S.P[i, j]); w])
    # a section: each patch's row of homogeneous control points at v
    function section(v)
        span = _nspan(V, q, v)
        Nb, _ = _nbasisd(V, q, span, v)
        [[sum(Nb[a+1] .* H(S, i, span - q + a) for a in 0:q) for i in 1:nu] for S in patches]
    end
    pt(h) = (h[1] / h[4], h[2] / h[4], h[3] / h[4])
    vsamp = Float64[]
    for j in 1:N-1, l in 0:K-1
        push!(vsamp, vs[j] + (vs[j+1] - vs[j]) * l / K)
    end
    push!(vsamp, 1.0)
    # the rails around the profile (in pieces), sorted
    order = sortperm(ks)
    tr = Float64.(ks[order] .- 1)
    secs = map(vsamp) do v
        sec = section(v)
        j = clamp(searchsortedlast(vs, v), 1, N - 1)
        f = (v - vs[j]) / (vs[j+1] - vs[j])
        nv = _unit(_add(_mul(ns[j], 1 - f), _mul(ns[j+1], f)))
        c = _mul(reduce(_add, (pt(sec[k][i]) for k in 1:n for i in (1, (nu + 1) ÷ 2))), 1 / (2n))
        # each rail's map: scale and turn in the section's plane, and a move along nv
        maps = map(order) do r
            R, k = rl[r], ks[r]
            a = pt(sec[k][1])
            s = _railcross(R, x -> _dot(_sub(x, c), nv), R.s[j], R.s[j+1])
            s === nothing && throw(ArgumentError("rail $r doesn't cross the sections between profiles $j and $(j + 1)"))
            b = _railpoint(R, s)
            ai, bi = _sub(_sub(a, c), _mul(nv, _dot(_sub(a, c), nv))), _sub(_sub(b, c), _mul(nv, _dot(_sub(b, c), nv)))
            _norm(ai) > 1e-9 * (1 + _norm(c)) || throw(ArgumentError("rail $r passes through the middle of a section"))
            (_norm(bi) / _norm(ai), atan(_dot(_cross(ai, bi), nv), _dot(ai, bi)), _dot(_sub(b, c), nv) - _dot(_sub(a, c), nv))
        end
        map(1:n) do k
            map(1:nu) do i
                t = (k - 1) + (i - 1) / (nu - 1)
                sc, φ, h = _railblend(maps, tr, t, n)
                x = pt(sec[k][i])
                d = _sub(x, c)
                dn = _dot(d, nv)
                di = _sub(d, _mul(nv, dn))
                y = _add(c, _add(_mul(_add(_mul(di, cos(φ)), _mul(_cross(nv, di), sin(φ))), sc), _mul(nv, dn + h)))
                [sec[k][i][4] .* collect(y); sec[k][i][4]]
            end
        end
    end
    V2, Vinv = _interpknots(vsamp, 3)
    newp = map(1:n) do k
        P = Matrix{V3}(undef, nu, length(vsamp))
        Wt = zeros(nu, length(vsamp))
        for i in 1:nu
            C = Vinv * reduce(vcat, (secs[l][k][i]' for l in eachindex(vsamp)))
            for j in axes(C, 1)
                C[j, 4] > 1e-9 || throw(ArgumentError("can't loft along these rails"))
                Wt[i, j] = C[j, 4]
                P[i, j] = (C[j, 1] / C[j, 4], C[j, 2] / C[j, 4], C[j, 3] / C[j, 4])
            end
        end
        NurbsSurface(2, 3, U, V2, P, Wt)
    end
    newp, 3, V2
end
# the rails' maps blended at t around the profile (in pieces, n of them): linearly between
# the rails before and after (cyclically)
function _railblend(maps, tr, t, n)
    length(maps) == 1 && return maps[1]
    i = searchsortedlast(tr, t)
    i1, i2 = i == 0 ? (length(tr), 1) : (i, i == length(tr) ? 1 : i + 1)
    t1, t2 = tr[i1], tr[i2]
    span = mod(t2 - t1, n)
    span == 0 && (span = n)
    w = mod(t - t1, n) / span
    (s1, φ1, h1), (s2, φ2, h2) = maps[i1], maps[i2]
    dφ = mod(φ2 - φ1 + π, 2π) - π
    (s1 + w * (s2 - s1), φ1 + w * dφ, h1 + w * (h2 - h1))
end

# interpolation at the parameters vs by degree q: the knots (averaged) and the inverse of
# the matrix of basis functions there
function _interpknots(vs, q)
    n = length(vs)
    V = [zeros(q + 1); [sum(vs[j+1:j+q]) / q for j in 1:n-1-q]; ones(q + 1)]
    A = zeros(n, n)
    for (k, v) in enumerate(vs)
        i = _nspan(V, q, v)
        Nb, _ = _nbasisd(V, q, i, v)
        A[k, i-q:i] = Nb
    end
    V, inv(A)
end

# Profiles made to correspond piece to piece: each turning as the one before it does and
# starting at the corner where points at the same fractions of their lengths are nearest
# (a whole circle starting toward the other's first corner, whichever comes first), then all
# split at each other's corners (by fractions of length), so that they have the same pieces.
function _matchprofiles(profs)
    profs = copy(profs)
    # whole circles before the first profile with corners start toward its first corner
    j = findfirst(!_whole, profs)
    if j !== nothing
        d = _sub(_lw(profs[j], profs[j][1][1].a), _lcen(profs[j]))
        for k in 1:j-1
            profs[k] = _aim(profs[k], d)
        end
    end
    for k in 2:length(profs)
        profs[k] = _matchto(profs[k-1], profs[k])
    end
    all = sort!(unique!(round.(reduce(vcat, (_fractions(pr[1]) for pr in profs)); digits = 12)))
    [(_splitat(pr[1], all), pr[2]) for pr in profs]
end
_lw(pr, q) = _move(pr[2], (q[1], q[2], 0.0))
_lcen(pr) = _mul(reduce(_add, (_lw(pr, _at(p, t)) for p in pr[1] for t in (0.0, 0.5))), 1 / (2length(pr[1])))
_whole(pr) = length(pr[1]) == 1 && _isarc(pr[1][1]) && abs(pr[1][1].φ) >= 2π - 1e-9
# a whole circle starting in the direction d (in space) from its centre
function _aim(pr, d::V3)
    p = pr[1][1]
    M = pr[2]
    x, y = _dot(d, _dir(M, (1.0, 0.0, 0.0))), _dot(d, _dir(M, (0.0, 1.0, 0.0)))
    hypot(x, y) < 1e-12 && return pr
    ([_arcpiece(p.c, p.r, atan(y, x), p.φ)], M)
end
# p2 matched to p1: turning the same way, starting where it fits best (or where it starts)
function _matchto(p1, p2; start = true)
    W(M, q) = _move(M, (q[1], q[2], 0.0))
    D = _sub(_lcen(p2), _lcen(p1))
    turning(pr) = sign(_dot(_dir(pr[2], (0.0, 0.0, 1.0)), D)) * sign(_area2(pr[1]))
    rev(pcs) = [Piece(p.b, p.a, p.c, p.r, -p.φ) for p in reverse(pcs)]
    turning(p2) == turning(p1) || (p2 = (rev(p2[1]), p2[2]))
    start || return p2
    # a whole circle starts the way the other profile's start lies from its centre
    _whole(p2) && return _aim(p2, _sub(W(p1[2], p1[1][1].a), _lcen(p1)))
    # (the start of p2 whose points at the same fractions of length are nearest)
    pts(pr, k) = (pcs = circshift(pr[1], -k); [W(pr[2], q) for q in _fracpoints(pcs, 48)])
    q1 = pts(p1, 0)
    k = argmin(k -> sum(_norm(_sub(a, b)) for (a, b) in zip(q1, pts(p2, k))), 0:length(p2[1])-1)
    (circshift(p2[1], -k), p2[2])
end
# profiles turned as the first turns and split at guides (points in space, one on each
# profile), then between guides at each other's corners (by fractions of length there)
function _guidedprofiles(profs, guides; names = ["guide $k" for k in eachindex(guides)])
    N = length(profs)
    G = [collect(g) for g in guides]
    all(g -> length(g) == N, G) || throw(ArgumentError("each guide needs one point on each of the $N profiles"))
    profs = copy(profs)
    for k in 2:N
        profs[k] = _matchto(profs[k-1], profs[k]; start = false)
    end
    # each guide's place along each profile (arc length from its start)
    pos = [_alongloop(profs[j], G[k][j], names[k], j) for j in 1:N, k in eachindex(G)]
    Ls = [sum(_plen, pr[1]) for pr in profs]
    order = sortperm(pos[1, :])
    for j in 2:N
        rel = [mod(pos[j, k] - pos[j, order[1]], Ls[j]) for k in order]
        issorted(rel) && allunique(round.(rel; digits = 9)) || throw(ArgumentError("the guides must come in the same order around every profile"))
    end
    out = []
    # the stretches between consecutive guides (each profile's, as fractions of its length
    # from the first guide), and the corners in them
    rels = [[mod(pos[j, k] - pos[j, order[1]], Ls[j]) / Ls[j] for k in order] for j in 1:N]
    starts = [[r; 1.0] for r in rels]
    loops = map(1:N) do j
        # (a whole circle starts there instead: its own start is no corner)
        if _whole(profs[j])
            p = profs[j][1][1]
            θa = atan(p.a[2] - p.c[2], p.a[1] - p.c[1])
            return [_arcpiece(p.c, p.r, θa + sign(p.φ) * pos[j, order[1]] / p.r, p.φ)]
        end
        pcs = _splitat(profs[j][1], [pos[j, order[1]] / Ls[j]])
        # start at the first guide
        acc = cumsum([0.0; [_plen(p) for p in pcs]])
        i0 = findfirst(a -> abs(a - pos[j, order[1]]) <= 1e-9 * Ls[j], acc)
        i0 === nothing && (i0 = 1)
        circshift(pcs, -(mod(i0 - 1, length(pcs))))
    end
    local_fracs = map(1:length(order)) do i
        us = Float64[0.0]
        for j in 1:N
            a, b = starts[j][i], starts[j][i+1]
            for f in _fractions(loops[j])
                a + 1e-12 < f < b - 1e-12 && push!(us, (f - a) / (b - a))
            end
        end
        sort!(unique!(round.(us; digits = 12)))
    end
    for j in 1:N
        fr = [starts[j][i] + u * (starts[j][i+1] - starts[j][i]) for i in eachindex(order) for u in local_fracs[i]]
        push!(out, (_splitat(loops[j], fr), profs[j][2]))
    end
    out
end
# where a point in space lies along a profile (arc length from its start)
function _alongloop(pr, x, name, j)
    pcs, M = pr
    o, ex, ey, ez = _move(M, (0.0, 0.0, 0.0)), _dir(M, (1.0, 0.0, 0.0)), _dir(M, (0.0, 1.0, 0.0)), _dir(M, (0.0, 0.0, 1.0))
    d = _sub(x, o)
    q = (_dot(d, ex), _dot(d, ey))
    L = sum(_plen, pcs)
    best, at, acc = Inf, 0.0, 0.0
    for p in pcs
        t = if _isarc(p)
            θa = atan(p.a[2] - p.c[2], p.a[1] - p.c[1])
            clamp(mod(sign(p.φ) * (atan(q[2] - p.c[2], q[1] - p.c[1]) - θa), 2π) / abs(p.φ), 0.0, 1.0)
        else
            v = _sub(p.b, p.a)
            clamp(_dot(_sub(q, p.a), v) / _dot(v, v), 0.0, 1.0)
        end
        dist = _norm(_sub(_at(p, t), q))
        dist < best && ((best, at) = (dist, acc + t * _plen(p)))
        acc += _plen(p)
    end
    tol = 1e-6 * max(1.0, L)
    (best <= tol && abs(_dot(d, ez)) <= tol) ||
        throw(ArgumentError(startswith(string(name), "rail") ? "$name doesn't meet profile $j on its outline" : "point $j of $name isn't on profile $j"))
    mod(at, L)
end
_plen(p::Piece) = _isarc(p) ? p.r * abs(p.φ) : _norm(_sub(p.b, p.a))
# where a loop's pieces start, as fractions of its length
function _fractions(pcs)
    L = sum(_plen, pcs)
    acc = cumsum([0.0; [_plen(p) for p in pcs[1:end-1]]])
    acc ./ L
end
# points at n equal fractions of a loop's length
function _fracpoints(pcs, n)
    L = sum(_plen, pcs)
    out = V2[]
    acc, k = 0.0, 1
    for j in 0:n-1
        f = j / n * L
        while k < length(pcs) && acc + _plen(pcs[k]) < f
            acc += _plen(pcs[k]); k += 1
        end
        push!(out, _at(pcs[k], clamp((f - acc) / _plen(pcs[k]), 0.0, 1.0)))
    end
    out
end
# a loop split at fractions of its length (at the corners already there, nothing new)
function _splitat(pcs, fracs)
    L = sum(_plen, pcs)
    out = Piece[]
    acc = 0.0
    for p in pcs
        l = _plen(p)
        a, b = acc / L, (acc + l) / L
        cuts = [(f - a) / (b - a) for f in fracs if a + 1e-9 < f < b - 1e-9]
        ts = [0.0; cuts; 1.0]
        for i in 1:length(ts)-1
            push!(out, _subpiece(p, ts[i], ts[i+1]))
        end
        acc += l
    end
    out
end
function _subpiece(p::Piece, t0, t1)
    _isarc(p) || return _seg(_at(p, t0), _at(p, t1))
    θa = atan(p.a[2] - p.c[2], p.a[1] - p.c[1])
    _arcpiece(p.c, p.r, θa + p.φ * t0, p.φ * (t1 - t0))
end

# a sketch's profile for lofting: its one closed region's outer loop, and with its holes (in
# the Sketch2D extension)
function _sketchloop end
function _sketchloops end

# the signed area of a closed 2D loop of pieces (positive counterclockwise)
_area2(pcs) = sum(pcs; init = 0.0) do p
    seg = (p.a[1] * p.b[2] - p.b[1] * p.a[2]) / 2
    _isarc(p) || return seg
    # the circular segment between the chord and the arc
    seg + sign(p.φ) * p.r^2 * (abs(p.φ) - sin(abs(p.φ))) / 2
end

# whether quadratic pieces of m spans would crease the sides: at a seam smooth in every
# profile, the ratio of the pieces' speeds there differing between the profiles
function _creased(profs, m)
    n = length(profs[1][1])
    speed(p) = _isarc(p) ? 2m * p.r * sin(abs(p.φ) / 2m) : _norm(_sub(p.b, p.a))
    for k in 1:n
        k2 = mod1(k + 1, n)
        all(pr -> (a = _tangent(pr[1][k], 1.0); b = _tangent(pr[1][k2], 0.0); abs(a[1] * b[2] - a[2] * b[1]) < 1e-9 && a[1] * b[1] + a[2] * b[2] > 0), profs) || continue
        λs = [speed(pr[1][k]) / speed(pr[1][k2]) for pr in profs]
        maximum(λs) > minimum(λs) * (1 + 1e-12) && return true
    end
    false
end
# The pieces at one place of the profiles as cubic B-splines by arc length, on knots shared
# by them (as many uniform spans as keep the arcs within 1e-10 of their circles): the knots,
# and each one's control points in space. At its ends each runs at its length (its speed),
# so that neighbouring patches meet tangentially wherever the profiles are smooth.
function _cubicrows(pcs)
    W(M, q) = _move(M, (q[1], q[2], 0.0))
    D(M, d) = _dir(M, (d[1], d[2], 0.0))
    scale = 1 + maximum(pm -> maximum(abs, W(pm[2], pm[1].a)), pcs)
    deriv(p, t) = _isarc(p) ? _mul((-sin(_θa(p) + p.φ * t), cos(_θa(p) + p.φ * t)), p.φ * p.r) : _sub(p.b, p.a)
    local U, Ps
    for ns in (4, 8, 16, 32, 64, 128, 256)
        U = [0.0, 0.0, 0.0, 0.0, (k / ns for k in 1:ns-1)..., 1.0, 1.0, 1.0, 1.0]
        nc = ns + 3
        # interpolation at the knots, with the ends' derivatives
        A = zeros(nc, nc)
        A[1, 1] = 1.0
        A[2, 1], A[2, 2] = -3ns, 3ns
        for i in 1:ns-1
            t = i / ns
            sp = _nspan(U, 3, t)
            Nb, _ = _nbasisd(U, 3, sp, t)
            for j in 0:3
                A[i+2, sp-3+j] += Nb[j+1]
            end
        end
        A[nc-1, nc-1], A[nc-1, nc] = -3ns, 3ns
        A[nc, nc] = 1.0
        F = lu(A)
        Ps = map(pcs) do (p, M)
            B = zeros(nc, 3)
            f(t) = W(M, _at(p, t))
            rowof(x) = [x[1] x[2] x[3]]
            B[1, :] = rowof(f(0.0))
            B[2, :] = rowof(D(M, deriv(p, 0.0)))
            for i in 1:ns-1
                B[i+2, :] = rowof(f(i / ns))
            end
            B[nc-1, :] = rowof(D(M, deriv(p, 1.0)))
            B[nc, :] = rowof(f(1.0))
            X = F \ B
            [(X[i, 1], X[i, 2], X[i, 3]) for i in 1:nc]
        end
        # (the cubics' distance from the arcs halfway between knots)
        function C(k, t)
            sp = _nspan(U, 3, t)
            Nb, _ = _nbasisd(U, 3, sp, t)
            reduce(_add, (_mul(Ps[k][sp-3+j], Nb[j+1]) for j in 0:3))
        end
        err = maximum(_norm(_sub(C(k, (i - 0.5) / ns), W(pcs[k][2], _at(pcs[k][1], (i - 0.5) / ns)))) for k in eachindex(pcs) for i in 1:ns)
        err <= 1e-10 * scale && break
    end
    U, Ps
end
# a piece as a quadratic rational curve of m spans in space: control points and weights
function _quadpiece(p::Piece, M, m)
    W(q) = _move(M, (q[1], q[2], 0.0))
    P, w = V3[], Float64[]
    if !_isarc(p)
        for j in 0:2m
            push!(P, W(_add(p.a, _mul(_sub(p.b, p.a), j / 2m))))
            push!(w, 1.0)
        end
        return P, w
    end
    θa = atan(p.a[2] - p.c[2], p.a[1] - p.c[1])
    δ = p.φ / m
    for j in 0:m-1
        t0 = θa + j * δ
        j == 0 && (push!(P, W(_polar(p.c, p.r, t0))); push!(w, 1.0))
        push!(P, W(_polar(p.c, p.r / cos(δ / 2), t0 + δ / 2)))
        push!(w, cos(δ / 2))
        push!(P, W(_polar(p.c, p.r, t0 + δ)))
        push!(w, 1.0)
    end
    P, w
end
