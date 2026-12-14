# Solids from profiles.

"""
    prism(outer, height; holes = [], at = nothing) -> Solid

Extrude a polygon (`(x, y)` points, in either orientation) with optional polygonal
holes along `+z` by `height`. `at` is a PGA3D motor that places the result, e.g. a
workplane; by default the profile lies in the `xy` plane.
"""
function prism(outer, height::Real; holes = Vector{NTuple{2,Float64}}[], at::Union{Nothing,PGA.Motor} = nothing)
    height > 0 || throw(ArgumentError("height must be positive"))
    o = [(Float64(p[1]), Float64(p[2])) for p in outer]
    _area2([_seg(o[i], o[mod1(i + 1, length(o))]) for i in eachindex(o)]) < 0 && reverse!(o)
    hs = [[(Float64(p[1]), Float64(p[2])) for p in h] for h in holes]
    for h in hs
        _area2([_seg(h[i], h[mod1(i + 1, length(h))]) for i in eachindex(h)]) > 0 && reverse!(h)
    end
    b(p) = (p[1], p[2], 0.0)
    t(p) = (p[1], p[2], Float64(height))
    polys = Vector{Vector{V3}}[]
    push!(polys, [[reverse(b.(o))]; [reverse(b.(h)) for h in hs]])   # bottom, facing -z
    push!(polys, [[t.(o)]; [t.(h) for h in hs]])                     # top, facing +z
    names = ["bottom", "top"]
    for (j, l) in enumerate((o, hs...)), i in eachindex(l)
        p, q = l[i], l[mod1(i + 1, length(l))]
        push!(polys, [[b(p), b(q), t(q), t(p)]])
        push!(names, j == 1 ? "side:$i" : "hole$(j-1):$i")
    end
    s = Solid(polys; names)
    at === nothing ? s : transform(s, at)
end

"""
    box(lo, hi) -> Solid

The axis-aligned box with opposite corners `lo = (x0, y0, z0)` and `hi = (x1, y1, z1)`.
"""
function box(lo, hi)
    (x0, y0, z0), (x1, y1, z1) = _v3(lo), _v3(hi)
    (x1 > x0 && y1 > y0 && z1 > z0) || throw(ArgumentError("the box needs hi > lo in every coordinate"))
    s = prism([(x0, y0), (x1, y0), (x1, y1), (x0, y1)], z1 - z0; at = PGA.translation(0, 0, z0))
    _rename(s, Dict("bottom" => "-z", "top" => "+z", "side:1" => "-y", "side:2" => "+x", "side:3" => "+y", "side:4" => "-x"))
end

"""
    cylinder(r, height; at = nothing) -> Solid
    cylinder(center, r, height)

The cylinder of radius `r` standing on the `xy` plane around the `z` axis (or around
the vertical axis through `center = (x, y, z)`), placed by the PGA3D motor `at`. Its side
face has a seam edge along the axis direction.
"""
function cylinder(r::Real, height::Real; at::Union{Nothing,PGA.Motor} = nothing)
    (r > 0 && height > 0) || throw(ArgumentError("radius and height must be positive"))
    r, h = Float64(r), Float64(height)
    vs = [(r, 0.0, 0.0), (r, 0.0, h)]
    cs = [Circle3((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), r), Circle3((0.0, 0.0, h), (0.0, 0.0, 1.0), r)]
    z = (0.0, 0.0, 1.0)
    faces = [Face(PlaneSurface(_plane((0.0, 0.0, -1.0), (0.0, 0.0, 0.0))), [[Coedge(1, 1, -1)]], "bottom"),
             Face(PlaneSurface(_plane(z, (0.0, 0.0, h))), [[Coedge(2, 2, 2)]], "top"),
             Face(CylinderSurface((0.0, 0.0, 0.0), z, (1.0, 0.0, 0.0), r, 1),
                  [[Coedge(1, 1, 1), Coedge(1, 2, 0), Coedge(2, 2, -2), Coedge(2, 1, 0)]], "side")]
    s = Solid(vs, cs, faces)
    at === nothing ? s : transform(s, at)
end
cylinder(center, r::Real, height::Real) = cylinder(r, height; at = PGA.translation(_v3(center)...))

# --- extrusions of profiles with arcs ------------------------------------------------------

"""
    segment2d((x1, y1), (x2, y2))
    arc2d((cx, cy), r, start, sweep)
    circle2d((cx, cy), r)

Pieces of a 2D profile for [`extrude`](@ref): a segment, an arc of the circle around
`(cx, cy)` from angle `start` over `sweep` (counterclockwise if positive), or a full circle.
"""
segment2d(a, b) = _seg((Float64(a[1]), Float64(a[2])), (Float64(b[1]), Float64(b[2])))
arc2d(c, r::Real, start::Real, sweep::Real) = _arcpiece((Float64(c[1]), Float64(c[2])), Float64(r), Float64(start), Float64(sweep))
circle2d(c, r::Real) = arc2d(c, r, 0.0, 2π)

"""
    extrude(outer, height; holes = [], at = nothing) -> Solid

Extrude a closed profile of segments and arcs (see [`segment2d`](@ref), [`arc2d`](@ref),
[`circle2d`](@ref); in either orientation) with optional holes along `+z` by `height`,
placed by the PGA3D motor `at`. The faces are named `top`, `bottom` and `side:k` (or
`side:tag`, with `tags` a vector of names for the pieces of the outer loop and each hole). Straight pieces give planar side faces, arcs give
cylindrical ones: convex arcs become rounds, concave ones fillets.

With Sketch2D.jl loaded, `extrude` also takes a `Sketch2D.Region` or a closed
`Sketch2D.Profile` (in the sketch unit), or a whole sketch, whose regions are extruded
together.
"""
function extrude(outer::AbstractVector{Piece}, height::Real; holes = Vector{Piece}[], at::Union{Nothing,PGA.Motor} = nothing, tags = nothing)
    height > 0 || throw(ArgumentError("height must be positive"))
    h = Float64(height)
    loops, tgs = _profileloops(outer, holes, tags)
    tol = _tol([p for l in loops for q in l for p in ((q.a..., 0.0), (q.b..., h))])
    ix = _PointIndex{V3}(1e3 * tol)
    circles = Circle3[]
    V(p, z) = get!(ix, (p[1], p[2], z))
    # arcs run counterclockwise (k > 0) or clockwise about +z on the circle at height z
    K(p, z) = sign(p.φ) * _circleid!(circles, Circle3((p.c[1], p.c[2], z), (0.0, 0.0, 1.0), p.r), 1e3 * tol)
    ring(l, z) = [Coedge(V(p.a, z), V(p.b, z), _isarc(p) ? K(p, z) : 0) for p in l]
    faces = Face[Face(PlaneSurface(_plane((0.0, 0.0, 1.0), (0.0, 0.0, h))), [ring(l, h) for l in loops], "top"),
                 Face(PlaneSurface(_plane((0.0, 0.0, -1.0), (0.0, 0.0, 0.0))), [reverse!(map(reverse, ring(l, 0.0))) for l in loops], "bottom")]
    for (j, l) in enumerate(loops), (i, p) in enumerate(l)
        nm = _piecename("side", j, i, tgs[j][i])
        a, b, ta, tb = V(p.a, 0.0), V(p.b, 0.0), V(p.a, h), V(p.b, h)
        if _isarc(p)
            # material is on the left of every loop: counterclockwise arcs bound it from outside
            S = CylinderSurface((p.c[1], p.c[2], 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0), p.r, p.φ > 0 ? 1 : -1)
            push!(faces, Face(S, [[Coedge(a, b, K(p, 0.0)), Coedge(b, tb, 0), Coedge(tb, ta, -K(p, h)), Coedge(ta, a, 0)]], nm))
        else
            n = _cross(_sub((p.b..., 0.0), (p.a..., 0.0)), (0.0, 0.0, 1.0))
            push!(faces, Face(PlaneSurface(_plane(n, (p.a..., 0.0))), [[Coedge(a, b, 0), Coedge(b, tb, 0), Coedge(tb, ta, 0), Coedge(ta, a, 0)]], nm))
        end
    end
    s = Solid(ix.pts, circles, faces)
    at === nothing ? s : transform(s, at)
end

# a closed loop of pieces, counterclockwise for the outer loop and clockwise for holes
# the loops of a profile (outer counterclockwise, holes clockwise) and the tag of each piece
function _profileloops(outer, holes, tags)
    raw = [[collect(outer)]; [collect(l) for l in holes]]
    tg = tags === nothing ? [fill("", length(l)) for l in raw] : [collect(String, t) for t in tags]
    length(tg) == length(raw) && all(k -> length(tg[k]) == length(raw[k]), eachindex(raw)) ||
        throw(ArgumentError("tags must match the pieces of the outer loop and the holes"))
    loops = [_profileloop(l, j == 1) for (j, l) in enumerate(raw)]
    loops, [loops[j] === raw[j] ? tg[j] : reverse(tg[j]) for j in eachindex(raw)]
end
# the name of the face made from piece i of loop j: from its tag, or numbered
_piecename(prefix, j, i, tag) = !isempty(tag) ? "$prefix:$tag" : j == 1 ? "$prefix:$i" : "hole$(j-1):$i"

function _profileloop(l::Vector{Piece}, outer::Bool)
    isempty(l) && throw(ArgumentError("empty profile"))
    scale = maximum(p -> max(maximum(abs, p.a), maximum(abs, p.b)), l) + 1
    for i in eachindex(l)
        _norm(_sub(l[i].b, l[mod1(i + 1, length(l))].a)) <= 1e-7 * scale ||
            throw(ArgumentError("the profile is not closed: pieces $i and $(mod1(i + 1, length(l))) do not meet"))
    end
    (_area2(l) > 0) == outer ? l : reverse!(map(_rev, l))
end
