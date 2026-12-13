# Triangle meshes for display and STL export.

"""
    triangulate(s) -> (points, triangles)

A triangle mesh of the boundary: `points` are the vertices of `s` and `triangles` index
triples, counterclockwise seen from outside.
"""
function triangulate(s::Solid)
    tris = NTuple{3,Int}[]
    for f in s.faces
        fr = _frame(f.plane)
        ids = reduce(vcat, f.loops)
        pts = [_to2d(fr, s.vertices[i]) for i in ids]
        idx, k = Vector{Int}[], 0
        for l in f.loops
            push!(idx, collect(k+1:k+length(l)))
            k += length(l)
        end
        for (a, b, c) in _triangulate2d(pts, idx[1], idx[2:end])
            push!(tris, (ids[a], ids[b], ids[c]))
        end
    end
    s.vertices, tris
end

"""
    write_stl(io_or_path, s)

Write the boundary of `s` as an ASCII STL file.
"""
function write_stl(io::IO, s::Solid; name = "solid")
    pts, tris = triangulate(s)
    println(io, "solid ", name)
    for (i, j, k) in tris
        n = _cross(_sub(pts[j], pts[i]), _sub(pts[k], pts[i]))
        n = _norm(n) > 0 ? _unit(n) : n
        println(io, "  facet normal ", join(n, " "))
        println(io, "    outer loop")
        for v in (i, j, k)
            println(io, "      vertex ", join(pts[v], " "))
        end
        println(io, "    endloop")
        println(io, "  endfacet")
    end
    println(io, "endsolid ", name)
    nothing
end
write_stl(path::AbstractString, s::Solid; kw...) = open(io -> write_stl(io, s; kw...), path, "w")
