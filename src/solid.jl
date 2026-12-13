# The boundary representation: vertices and planar faces bounded by loops.

"""
    Face

A planar face of a [`Solid`](@ref): its supporting plane (a PGA3D plane whose normal
points out of the solid) and its boundary loops as vertex indices, the outer loop first
(counterclockwise seen from outside) followed by the holes (clockwise).
"""
struct Face
    plane::PGA.Plane{Float64}
    loops::Vector{Vector{Int}}
end

"""
    Solid(vertices, faces)
    Solid(polygons)

A solid bounded by planar faces. `vertices` are `(x, y, z)` tuples and `faces` are
[`Face`](@ref)s referring to them. The second form takes each face as a vector of loops
of points (outer loop first, counterclockwise seen from outside), merges coincident
points and computes the planes.

The edges are implicit: each directed edge `(a, b)` of a loop must be matched by
exactly one `(b, a)` in another loop for the solid to be closed, see [`check`](@ref).
"""
struct Solid
    vertices::Vector{V3}
    faces::Vector{Face}
end

Solid() = Solid(V3[], Face[])

function Solid(polygons::AbstractVector; tol = nothing)
    pts = [_v3(p) for poly in polygons for loop in poly for p in loop]
    tol = something(tol, _tol(pts))
    ix = _PointIndex{V3}(tol)
    faces = Face[]
    for poly in polygons
        lps = [_dedup([get!(ix, _v3(p)) for p in loop]) for loop in poly]
        filter!(l -> length(l) >= 3, lps)
        isempty(lps) && continue
        n = _newell([ix.pts[i] for i in lps[1]])
        _norm(n) > 0 || continue
        push!(faces, Face(_plane(n, ix.pts[lps[1][1]]), lps))
    end
    Solid(ix.pts, faces)
end

# drop repeated consecutive indices (also across the end of the loop)
function _dedup(l::Vector{Int})
    out = Int[]
    for i in l
        (isempty(out) || out[end] != i) && push!(out, i)
    end
    while length(out) > 1 && out[1] == out[end]
        pop!(out)
    end
    out
end

# a length scale for tolerances
_extent(pts) = isempty(pts) ? 1.0 : max(1.0, maximum(p -> maximum(abs, p), pts))
_tol(pts) = 1e-9 * _extent(pts)
_tol(s::Solid) = _tol(s.vertices)

Base.isempty(s::Solid) = isempty(s.faces)
faces(s::Solid) = s.faces
nfaces(s::Solid) = length(s.faces)
nvertices(s::Solid) = length(unique(i for f in s.faces for l in f.loops for i in l))
nedges(s::Solid) = length(_directed(s)) ÷ 2

"""
    plane(f::Face) -> PGA3D plane
    loops(s, f::Face) -> vector of loops of points
    points(s, f::Face) -> the points of the outer loop
"""
plane(f::Face) = f.plane
loops(s::Solid, f::Face) = [[s.vertices[i] for i in l] for l in f.loops]
points(s::Solid, f::Face) = [s.vertices[i] for i in f.loops[1]]

function Base.show(io::IO, s::Solid)
    isempty(s) && return print(io, "Solid(empty)")
    print(io, "Solid(", nfaces(s), " faces, ", nedges(s), " edges, ", nvertices(s), " vertices")
    ns = length(shells(s))
    ns > 1 && print(io, ", ", ns, " shells")
    print(io, ")")
end

# --- topology ----------------------------------------------------------------------------

# directed edge (a, b) => face index
function _directed(s::Solid)
    d = Dict{Tuple{Int,Int},Int}()
    for (k, f) in enumerate(s.faces), l in f.loops, i in eachindex(l)
        d[(l[i], l[mod1(i + 1, length(l))])] = k
    end
    d
end

"""
    shells(s) -> Vector{Vector{Int}}

The face indices of each connected shell (faces connected through shared edges).
"""
function shells(s::Solid)
    parent = collect(eachindex(s.faces))
    find(i) = parent[i] == i ? i : (parent[i] = find(parent[i]))
    d = _directed(s)
    for ((a, b), k) in d
        j = get(d, (b, a), 0)
        j > 0 && (parent[find(k)] = find(j))
    end
    groups = Dict{Int,Vector{Int}}()
    for k in eachindex(s.faces)
        push!(get!(groups, find(k), Int[]), k)
    end
    sort!(collect(values(groups)); by = first)
end

"""
    euler_characteristic(s) -> Int
    genus(s) -> Int

`V - E + F - H` with `H` the number of hole loops in faces (Euler–Poincaré), which is
`2(S - G)` for `S` shells of total genus `G`; `genus` returns `G`.
"""
euler_characteristic(s::Solid) = nvertices(s) - nedges(s) + nfaces(s) - sum(f -> length(f.loops) - 1, s.faces; init = 0)
genus(s::Solid) = (2 * length(shells(s)) - euler_characteristic(s)) ÷ 2

"""
    check(s; tol) -> Vector{String}

Problems that keep `s` from being a valid closed solid, or an empty vector: every
directed edge must appear once and be matched by its reverse (closed, edge-manifold),
faces must be planar, and the Euler–Poincaré formula must hold.
"""
function check(s::Solid; tol = 1e3 * _tol(s))
    problems = String[]
    seen = Dict{Tuple{Int,Int},Int}()
    for f in s.faces, l in f.loops, i in eachindex(l)
        e = (l[i], l[mod1(i + 1, length(l))])
        seen[e] = get(seen, e, 0) + 1
    end
    for (e, n) in seen
        n > 1 && push!(problems, "edge $e is used $n times")
        haskey(seen, reverse(e)) || push!(problems, "edge $e has no matching reverse edge")
    end
    for (k, f) in enumerate(s.faces)
        c = _abcd(f.plane)
        for l in f.loops, i in l
            abs(_sd(c, s.vertices[i])) > tol && (push!(problems, "face $k is not planar"); break)
        end
    end
    isempty(problems) && isodd(euler_characteristic(s)) && push!(problems, "odd Euler characteristic")
    problems
end
Base.isvalid(s::Solid) = isempty(check(s))

# --- measures --------------------------------------------------------------------------

"""
    area(s) -> surface area
    volume(s) -> enclosed volume (positive for outward-facing planes)
    centroid(s) -> center of mass (x, y, z)
"""
area(s::Solid) = sum(f -> _facearea(s, f), s.faces; init = 0.0)
_facearea(s::Solid, f::Face) = _dot(_normal(f.plane), reduce(_add, (_newell(l) for l in loops(s, f)))) / 2

function volume(s::Solid)
    # divergence theorem: V = 1/3 Σ (n·p) A over faces
    sum(f -> -_offset(f.plane) * _facearea(s, f), s.faces; init = 0.0) / 3
end

function centroid(s::Solid)
    pts, tris = triangulate(s)
    v, c = 0.0, (0.0, 0.0, 0.0)
    for (i, j, k) in tris
        p, q, r = pts[i], pts[j], pts[k]
        w = _dot(p, _cross(q, r)) / 6
        v += w
        c = _add(c, _mul(_add(p, _add(q, r)), w / 4))
    end
    _mul(c, 1 / v)
end

"""
    boundingbox(s) -> ((xmin, ymin, zmin), (xmax, ymax, zmax))
"""
function boundingbox(s::Solid)
    used = unique(i for f in s.faces for l in f.loops for i in l)
    isempty(used) && return ((0.0, 0.0, 0.0), (0.0, 0.0, 0.0))
    ps = s.vertices[used]
    (ntuple(k -> minimum(p -> p[k], ps), 3), ntuple(k -> maximum(p -> p[k], ps), 3))
end

# --- rigid motions and reflections --------------------------------------------------------

"""
    transform(s, M::PGA3D.Motor) -> Solid
    M(s)

Move a solid by a PGA3D motor (any composition of rotations and translations): the
vertices and face planes are transformed by the sandwich product.
"""
transform(s::Solid, M::PGA.Motor) = Solid([_coords(M(_point(p))) for p in s.vertices],
                                          [Face(PGA.normalize(M(f.plane)), f.loops) for f in s.faces])
(M::PGA.Motor)(s::Solid) = transform(s, M)

"""
    translate(s, dx, dy, dz)
    rotate(s, axis::PGA3D.Line, θ)
    mirror(s, pl::PGA3D.Plane)

Translations and rotations are motors; a mirror image is the sandwich with the plane
(a reflection), which also reverses the loops so that faces keep facing outward.
"""
translate(s::Solid, dx, dy, dz) = transform(s, PGA.translation(dx, dy, dz))
rotate(s::Solid, axis::PGA.Line, θ) = transform(s, PGA.rotation(axis, θ))
function mirror(s::Solid, pl::PGA.Plane)
    Solid([_coords(PGA.reflect(_point(p), pl)) for p in s.vertices],
          [Face(_flip(PGA.normalize(PGA.reflect(f.plane, pl))), [reverse(l) for l in f.loops]) for f in s.faces])
end
