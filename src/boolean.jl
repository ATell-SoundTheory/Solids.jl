# Booleans: split the faces of both solids where they meet, classify the pieces against
# the other solid and keep the ones the operation needs.

"""
    a ∪ b, union(a, b)
    a ∩ b, intersect(a, b)
    setdiff(a, b)

Union, intersection and difference of solids. The faces of each solid are cut along
the lines where they meet faces of the other (the meet of two PGA3D planes, clipped to
both faces), the pieces are classified as inside, outside or on the other solid, and
the result is stitched together; coplanar neighboring faces are merged.
"""
Base.union(a::Solid, b::Solid) = _boolean(a, b, :union)
Base.union(a::Solid, b::Solid, c::Solid...) = reduce(union, (a, b, c...))
Base.intersect(a::Solid, b::Solid) = _boolean(a, b, :intersection)
Base.setdiff(a::Solid, b::Solid) = _boolean(a, b, :difference)

# which pieces of each operand are kept, and whether the second one is turned inside out
const _KEEP = Dict(:union => ((:outside, :same), (:outside,), false),
                   :intersection => ((:inside, :same), (:inside,), false),
                   :difference => ((:outside, :opposite), (:inside,), true))

# per face: plane coefficients, 2D frame, loops in that frame and bounding box
struct _FaceData
    abcd::NTuple{4,Float64}
    frame::Tuple{V3,V3,V3}
    loops2::Vector{Vector{V2}}
    lo::V3
    hi::V3
end
function _FaceData(s::Solid, f::Face)
    fr = _frame(f.plane)
    lps = loops(s, f)
    pts = reduce(vcat, lps)
    _FaceData(_abcd(f.plane), fr, [[_to2d(fr, p) for p in l] for l in lps],
              ntuple(k -> minimum(p -> p[k], pts), 3), ntuple(k -> maximum(p -> p[k], pts), 3))
end
_overlap(a::_FaceData, b::_FaceData, tol) = all(k -> a.lo[k] <= b.hi[k] + tol && b.lo[k] <= a.hi[k] + tol, 1:3)
_nrm(fd::_FaceData) = (fd.abcd[1], fd.abcd[2], fd.abcd[3])

_edges(s::Solid, f::Face) = [(s.vertices[l[i]], s.vertices[l[mod1(i + 1, length(l))]]) for l in f.loops for i in eachindex(l)]

function _boolean(A::Solid, B::Solid, op::Symbol)
    isempty(A) && return op == :union ? B : Solid()
    isempty(B) && return op == :intersection ? Solid() : A
    tol = 1e-9 * _extent([A.vertices; B.vertices])
    FA, FB = [_FaceData(A, f) for f in A.faces], [_FaceData(B, f) for f in B.faces]
    cutsA, cutsB = [Tuple{V3,V3}[] for _ in FA], [Tuple{V3,V3}[] for _ in FB]
    for (i, fa) in enumerate(A.faces), (j, fb) in enumerate(B.faces)
        _overlap(FA[i], FB[j], tol) || continue
        # the line where the planes meet: PGA3D meet of the two planes
        L = PGA.coordinates(PGA.meet(fa.plane, fb.plane))
        d, m = _v3(L.direction), _v3(L.moment)
        if _norm(d) < 1e-9
            σ = sign(_dot(_nrm(FA[i]), _nrm(FB[j])))
            if abs(FA[i].abcd[4] - σ * FB[j].abcd[4]) <= tol   # coplanar: each splits the other
                append!(cutsA[i], _edges(B, fb))
                append!(cutsB[j], _edges(A, fa))
            end
            continue
        end
        p0 = _mul(_cross(d, m), 1 / _dot(d, d))     # the point of the line closest to the origin
        for (t0, t1) in _overlaps(_intervals(A, fa, FB[j].abcd, p0, d, tol), _intervals(B, fb, FA[i].abcd, p0, d, tol))
            (t1 - t0) * _norm(d) > tol || continue
            seg = (_add(p0, _mul(d, t0)), _add(p0, _mul(d, t1)))
            push!(cutsA[i], seg)
            push!(cutsB[j], seg)
        end
    end
    keepA, keepB, flipB = _KEEP[op]
    out = Tuple{PGA.Plane{Float64},Vector{Vector{V3}}}[]
    _collect!(out, A, FA, cutsA, B, FB, keepA, false, tol)
    _collect!(out, B, FB, cutsB, A, FA, keepB, flipB, tol)
    _assemble(out, tol)
end

# Parameter intervals of the line p0 + t d inside a face, found where its edges cross the
# other plane `c`. Vertices on the plane count as above it, so that touching contacts
# give no (or empty) intervals.
function _intervals(s::Solid, f::Face, c::NTuple{4,Float64}, p0::V3, d::V3, tol)
    ts = Float64[]
    for l in f.loops, i in eachindex(l)
        p, q = s.vertices[l[i]], s.vertices[l[mod1(i + 1, length(l))]]
        sp, sq = _sd(c, p), _sd(c, q)
        (sp >= -tol) == (sq >= -tol) && continue
        x = abs(sp) <= tol ? p : abs(sq) <= tol ? q : _add(p, _mul(_sub(q, p), sp / (sp - sq)))
        push!(ts, _dot(_sub(x, p0), d) / _dot(d, d))
    end
    sort!(ts)
    [(ts[k], ts[k+1]) for k in 1:2:length(ts)-1]
end

function _overlaps(I, J)
    out = Tuple{Float64,Float64}[]
    for (a0, a1) in I, (b0, b1) in J
        lo, hi = max(a0, b0), min(a1, b1)
        hi > lo && push!(out, (lo, hi))
    end
    out
end

# Split the faces of S along their cuts, classify the pieces against O and collect the kept ones.
function _collect!(out, S::Solid, FS, cuts, O::Solid, FO, keep, flip::Bool, tol)
    for (k, f) in enumerate(S.faces)
        fd = FS[k]
        regions = if isempty(cuts[k])
            [fd.loops2]
        else
            segs = [(l[i], l[mod1(i + 1, length(l))]) for l in fd.loops2 for i in eachindex(l)]
            append!(segs, [(_to2d(fd.frame, a), _to2d(fd.frame, b)) for (a, b) in cuts[k]])
            filter(r -> _locate(_interior(r), fd.loops2, tol) == :inside, _arrangement(segs, tol))
        end
        n = _nrm(fd)
        for r in regions
            _classify(_to3d(fd.frame, _interior(r)), n, FO, tol) in keep || continue
            lps = isempty(cuts[k]) ? loops(S, f) : [[_to3d(fd.frame, q) for q in l] for l in r]
            push!(out, flip ? (_flip(f.plane), [reverse(l) for l in lps]) : (f.plane, lps))
        end
    end
end

# directions for the inside/outside test, tried in turn when a ray grazes an edge
const _RAYS = map(_unit, ((0.5773, 0.6131, 0.5395), (-0.3517, 0.8127, 0.4648), (0.7219, -0.3141, 0.6164),
                          (-0.5521, -0.4637, 0.6931), (0.1013, 0.2203, -0.9701)))

# :same or :opposite if P lies on a face of O (with the same or opposite normal as n),
# otherwise :inside or :outside by the parity of ray crossings
function _classify(P::V3, n::V3, FO, tol)
    for fd in FO
        abs(_sd(fd.abcd, P)) <= tol || continue
        _locate(_to2d(fd.frame, P), fd.loops2, tol) == :outside && continue
        return _dot(n, _nrm(fd)) > 0 ? :same : :opposite
    end
    for d in _RAYS
        hits, clean = 0, true
        for fd in FO
            den = _dot(_nrm(fd), d)
            abs(den) < 1e-9 && continue
            t = -_sd(fd.abcd, P) / den
            t > tol || continue
            loc = _locate(_to2d(fd.frame, _add(P, _mul(d, t))), fd.loops2, tol)
            loc == :on && (clean = false; break)
            loc == :inside && (hits += 1)
        end
        clean && return isodd(hits) ? :inside : :outside
    end
    :outside
end

# --- stitching the result ---------------------------------------------------------------

function _assemble(pieces, tol)
    mt = 100 * tol
    ix = _PointIndex{V3}(mt)
    fs = Face[]
    for (pl, lps) in pieces
        idx = filter(l -> length(l) >= 3, [_dedup([get!(ix, p) for p in l]) for l in lps])
        isempty(idx) || push!(fs, Face(pl, idx))
    end
    s = _simplify(_merge_coplanar(_heal(Solid(ix.pts, fs), mt), mt), mt)
    problems = check(s)
    isempty(problems) && return s
    # solids that touch only along an edge or at a corner give a non-manifold result,
    # which this boundary representation cannot hold
    _nonmanifold(s) && throw(ArgumentError("the result is not a manifold solid: the solids touch only along an edge or at a corner"))
    error("the boolean produced an invalid solid: ", join(first(problems, 3), "; "))
end

function _nonmanifold(s::Solid)
    count = Dict{Tuple{Int,Int},Int}()
    for f in s.faces, l in f.loops, i in eachindex(l)
        e = (l[i], l[mod1(i + 1, length(l))])
        count[e] = get(count, e, 0) + 1
    end
    any(>(1), values(count)) || isodd(euler_characteristic(s))
end

# insert vertices that lie on an edge of another face's loop (T-junctions)
function _heal(s::Solid, tol)
    V = s.vertices
    used = unique(i for f in s.faces for l in f.loops for i in l)
    fs = map(s.faces) do f
        Face(f.plane, map(f.loops) do l
            out = Int[]
            for i in eachindex(l)
                a, b = l[i], l[mod1(i + 1, length(l))]
                push!(out, a)
                pa, ab = V[a], _sub(V[b], V[a])
                L2 = _dot(ab, ab)
                mids = Tuple{Float64,Int}[]
                for v in used
                    (v == a || v == b) && continue
                    t = _dot(_sub(V[v], pa), ab) / L2
                    0 < t < 1 && _norm(_sub(V[v], _add(pa, _mul(ab, t)))) <= tol && push!(mids, (t, v))
                end
                append!(out, last.(sort!(mids)))
            end
            out
        end)
    end
    Solid(V, fs)
end

_sameplane(p::PGA.Plane, q::PGA.Plane, tol) = (a = _abcd(p); b = _abcd(q); a[1] * b[1] + a[2] * b[2] + a[3] * b[3] > 1 - 1e-9 && abs(a[4] - b[4]) <= tol)

# merge neighboring faces in the same plane into one
function _merge_coplanar(s::Solid, tol)
    d = _directed(s)
    parent = collect(eachindex(s.faces))
    find(i) = parent[i] == i ? i : (parent[i] = find(parent[i]))
    for ((a, b), k) in d
        j = get(d, (b, a), 0)
        j > 0 && j != k && _sameplane(s.faces[k].plane, s.faces[j].plane, tol) && (parent[find(k)] = find(j))
    end
    groups = Dict{Int,Vector{Int}}()
    for k in eachindex(s.faces)
        push!(get!(groups, find(k), Int[]), k)
    end
    fs = Face[]
    for k in sort!(collect(keys(groups)))
        g = groups[k]
        length(g) == 1 && (push!(fs, s.faces[g[1]]); continue)
        pl = s.faces[g[1]].plane
        fr = _frame(pl)
        E = Set((l[i], l[mod1(i + 1, length(l))]) for j in g for l in s.faces[j].loops for i in eachindex(l))
        nxt = Dict{Int,Vector{Int}}()
        for (a, b) in E
            (b, a) in E || push!(get!(nxt, a, Int[]), b)
        end
        q(i) = _to2d(fr, s.vertices[i])
        lps = Vector{Int}[]
        while !isempty(nxt)
            a = first(keys(nxt))
            l = [a]
            prev, cur = a, popfirst!(nxt[a])
            isempty(nxt[a]) && delete!(nxt, a)
            while cur != a
                push!(l, cur)
                cands = nxt[cur]
                # at a pinch vertex take the turn that keeps the face on the left
                back = _sub(q(prev), q(cur))
                k2 = argmin(c -> mod(-atan(_wedge(back, _sub(q(cands[c]), q(cur))), _dot(back, _sub(q(cands[c]), q(cur)))), 2π), eachindex(cands))
                prev, cur = cur, cands[k2]
                deleteat!(cands, k2)
                isempty(cands) && delete!(nxt, prev)
            end
            push!(lps, l)
        end
        outers = [l for l in lps if _area2(q.(l)) > 0]
        holes = [l for l in lps if _area2(q.(l)) <= 0]
        faces_g = [[o] for o in outers]
        for h in holes
            r = findfirst(o -> _locate(q(h[1]), [q.(o)], tol) == :inside, outers)
            r === nothing || push!(faces_g[r], h)
        end
        append!(fs, Face(pl, lp) for lp in faces_g)
    end
    Solid(s.vertices, fs)
end

# drop vertices in the middle of straight edges (exactly two neighbors, collinear)
function _simplify(s::Solid, tol)
    nb = Dict{Int,Set{Int}}()
    for f in s.faces, l in f.loops, i in eachindex(l)
        a, b = l[i], l[mod1(i + 1, length(l))]
        push!(get!(nb, a, Set{Int}()), b)
        push!(get!(nb, b, Set{Int}()), a)
    end
    V = s.vertices
    drop = Set{Int}()
    for (v, n) in nb
        length(n) == 2 || continue
        a, b = collect(n)
        ab = _sub(V[b], V[a])
        t = _dot(_sub(V[v], V[a]), ab) / _dot(ab, ab)
        0 < t < 1 && _norm(_sub(V[v], _add(V[a], _mul(ab, t)))) <= tol && push!(drop, v)
    end
    isempty(drop) && return s
    Solid(V, [Face(f.plane, [filter(i -> !(i in drop), l) for l in f.loops]) for f in s.faces])
end
