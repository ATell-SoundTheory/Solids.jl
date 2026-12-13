# Planar algorithms in the 2D frame of a face: point location, triangulation and the
# arrangement that splits a face along cut segments.

_area2(loop::AbstractVector{V2}) = sum(i -> _wedge(loop[i], loop[mod1(i + 1, length(loop))]), eachindex(loop); init = 0.0) / 2

# distance from q to the segment ab
function _segdist(q::V2, a::V2, b::V2)
    ab = _sub(b, a)
    t = clamp(_dot(_sub(q, a), ab) / max(_dot(ab, ab), 1e-300), 0.0, 1.0)
    _norm(_sub(q, _add(a, _mul(ab, t))))
end

# :inside, :outside or :on (within tol of the boundary) for a region with holes
function _locate(q::V2, lps::AbstractVector{<:AbstractVector{V2}}, tol)
    inside = false
    for l in lps, i in eachindex(l)
        a, b = l[i], l[mod1(i + 1, length(l))]
        _segdist(q, a, b) <= tol && return :on
        if (a[2] > q[2]) != (b[2] > q[2])
            x = a[1] + (q[2] - a[2]) / (b[2] - a[2]) * (b[1] - a[1])
            x > q[1] && (inside = !inside)
        end
    end
    inside ? :inside : :outside
end

# A point well inside a region: on the horizontal line through the widest gap between
# vertex heights, the middle of the widest stretch inside the region.
function _interior(lps::Vector{Vector{V2}})
    ys = sort!(unique(p[2] for l in lps for p in l))
    length(ys) < 2 && return lps[1][1]
    k = argmax(i -> ys[i+1] - ys[i], 1:length(ys)-1)
    y = (ys[k] + ys[k+1]) / 2
    xs = Float64[]
    for l in lps, i in eachindex(l)
        a, b = l[i], l[mod1(i + 1, length(l))]
        (a[2] > y) != (b[2] > y) && push!(xs, a[1] + (y - a[2]) / (b[2] - a[2]) * (b[1] - a[1]))
    end
    sort!(xs)
    length(xs) < 2 && return (sum(p -> p[1], lps[1]) / length(lps[1]), y)
    j = argmax(i -> xs[i+1] - xs[i], 1:2:length(xs)-1)
    ((xs[j] + xs[j+1]) / 2, y)
end

# --- arrangement ---------------------------------------------------------------------------

"""
    _arrangement(segments, tol) -> regions

Split the plane along segments (pairs of 2D points) and return the bounded regions as
vectors of loops: the outer loop counterclockwise, then the holes clockwise. Segments
are cut at their intersections, nearby points are merged, and dangling pieces dropped.
"""
function _arrangement(segs::Vector{Tuple{V2,V2}}, tol)
    # split every segment at the points where others cross or touch it
    pieces = Tuple{V2,V2}[]
    for (i, (a, b)) in enumerate(segs)
        ab = _sub(b, a)
        L2 = _dot(ab, ab)
        L2 <= tol^2 && continue
        ts = [0.0, 1.0]
        for (j, (c, d)) in enumerate(segs)
            i == j && continue
            for q in (c, d)   # endpoints of others on this segment
                t = _dot(_sub(q, a), ab) / L2
                0 < t < 1 && _segdist(q, a, b) <= tol && push!(ts, t)
            end
            cd = _sub(d, c)
            den = _wedge(ab, cd)
            abs(den) <= 1e-14 * sqrt(L2 * _dot(cd, cd)) && continue
            t = _wedge(_sub(c, a), cd) / den
            u = _wedge(_sub(c, a), ab) / den
            0 < t < 1 && -1e-12 <= u <= 1 + 1e-12 && push!(ts, t)
        end
        sort!(ts)
        for k in 1:length(ts)-1
            push!(pieces, (_add(a, _mul(ab, ts[k])), _add(a, _mul(ab, ts[k+1]))))
        end
    end
    # a graph on merged points
    ix = _PointIndex{V2}(tol)
    adj = Dict{Int,Set{Int}}()
    for (p, q) in pieces
        i, j = get!(ix, p), get!(ix, q)
        i == j && continue
        push!(get!(adj, i, Set{Int}()), j)
        push!(get!(adj, j, Set{Int}()), i)
    end
    # drop dangling edges
    changed = true
    while changed
        changed = false
        for (i, nb) in collect(adj)
            if length(nb) <= 1
                for j in nb
                    delete!(adj[j], i)
                end
                delete!(adj, i)
                changed = true
            end
        end
    end
    pts = ix.pts
    # neighbors counterclockwise by angle; trace cycles with the face on the left
    order = Dict(i => sort!(collect(nb); by = j -> atan(pts[j][2] - pts[i][2], pts[j][1] - pts[i][1])) for (i, nb) in adj)
    used = Set{Tuple{Int,Int}}()
    cycles = Vector{Int}[]
    for (i, nb) in order, j in nb
        (i, j) in used && continue
        cyc = Int[]
        a, b = i, j
        while !((a, b) in used)
            push!(used, (a, b))
            push!(cyc, a)
            nbb = order[b]
            k = findfirst(==(a), nbb)
            a, b = b, nbb[mod1(k - 1, length(nbb))]
        end
        push!(cycles, cyc)
    end
    loops2 = [[pts[i] for i in c] for c in cycles]
    areas = map(_area2, loops2)
    outer = [k for k in eachindex(loops2) if areas[k] > tol^2]
    regions = [[loops2[k]] for k in outer]
    # each clockwise cycle bounds a component from outside: a hole of the smallest
    # region around it (or the unbounded outside)
    for k in eachindex(loops2)
        areas[k] < -tol^2 || continue
        q = loops2[k][1]
        best, besta = 0, Inf
        for (r, o) in enumerate(outer)
            areas[o] < besta && _locate(q, [loops2[o]], tol) == :inside && ((best, besta) = (r, areas[o]))
        end
        best > 0 && push!(regions[best], loops2[k])
    end
    regions
end
