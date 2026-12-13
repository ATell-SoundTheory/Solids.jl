using Solids
using Test
import Gmsh: gmsh

const P3 = Solids.PGA
zaxis = P3.Line(P3.Point(0, 0, 0), P3.Point(0, 0, 1))

# --- helpers for comparing with OpenCASCADE (via Gmsh) ---------------------------------------

# a box with corners lo and hi, rotated by θ about the axis through p along u, then moved by t
struct Spec
    lo::NTuple{3,Float64}
    hi::NTuple{3,Float64}
    p::NTuple{3,Float64}
    u::NTuple{3,Float64}
    θ::Float64
    t::NTuple{3,Float64}
end

function ours(s::Spec)
    b = box(s.lo, s.hi)
    b = rotate(b, P3.Line(P3.Point(s.p...), P3.Point((s.p .+ s.u)...)), s.θ)
    translate(b, s.t...)
end

function occt(s::Spec)
    tag = gmsh.model.occ.addBox(s.lo..., (s.hi .- s.lo)...)
    gmsh.model.occ.rotate([(3, tag)], s.p..., s.u..., s.θ)
    gmsh.model.occ.translate([(3, tag)], s.t...)
    tag
end

function occt_result(op, a::Spec, b::Spec)
    gmsh.model.add("case")
    ta, tb = occt(a), occt(b)
    out, _ = op == :union ? gmsh.model.occ.fuse([(3, ta)], [(3, tb)]) :
             op == :intersection ? gmsh.model.occ.intersect([(3, ta)], [(3, tb)]) : gmsh.model.occ.cut([(3, ta)], [(3, tb)])
    gmsh.model.occ.synchronize()
    vols = [t for (d, t) in out if d == 3]
    V = sum(t -> gmsh.model.occ.getMass(3, t), vols; init = 0.0)
    surfs = isempty(vols) ? [] : gmsh.model.getBoundary([(3, t) for t in vols], false, false, false)
    A = sum(st -> gmsh.model.occ.getMass(2, abs(st[2])), surfs; init = 0.0)
    gmsh.model.remove()
    V, A, length(vols)
end

# a small deterministic generator, so that the cases are the same everywhere
mutable struct LCG
    x::UInt64
end
next!(g::LCG) = (g.x = g.x * 6364136223846793005 + 1442695040888963407; Float64(g.x >> 11) / 2.0^53)
rnd(g, a, b) = a + (b - a) * next!(g)
function randspec(g)
    lo = (rnd(g, -1, 0), rnd(g, -1, 0), rnd(g, -1, 0))
    hi = lo .+ (rnd(g, 0.5, 2), rnd(g, 0.5, 2), rnd(g, 0.5, 2))
    u = (rnd(g, -1, 1), rnd(g, -1, 1), rnd(g, -1, 1))
    Spec(lo, hi, (0.0, 0.0, 0.0), u, rnd(g, 0, 2π), (rnd(g, -0.6, 0.6), rnd(g, -0.6, 0.6), rnd(g, -0.6, 0.6)))
end

@testset "Solids" begin

@testset "primitives and measures" begin
    b = box((0, 0, 0), (2, 3, 4))
    @test isvalid(b) && nfaces(b) == 6 && nedges(b) == 12 && nvertices(b) == 8
    @test volume(b) ≈ 24 && area(b) ≈ 52 && all(centroid(b) .≈ (1, 1.5, 2))
    @test boundingbox(b) == ((0, 0, 0), (2, 3, 4))
    @test euler_characteristic(b) == 2 && genus(b) == 0 && length(shells(b)) == 1
    # profiles in either orientation, with holes
    L = prism(reverse([(0, 0), (4, 0), (4, 1), (1, 1), (1, 3), (0, 3)]), 2)
    @test isvalid(L) && volume(L) ≈ 12 && area(L) ≈ 40
    ring = prism([(0, 0), (4, 0), (4, 4), (0, 4)], 1; holes = [[(1, 1), (1, 3), (3, 3), (3, 1)]])
    @test isvalid(ring) && volume(ring) ≈ 12 && genus(ring) == 1
    # every face plane faces outward: just behind the middle of each face is inside
    FL = [Solids._FaceData(L, f) for f in faces(L)]
    behind(fd) = Solids._add(Solids._to3d(fd.frame, Solids._interior(fd.loops2)), Solids._mul(Solids._nrm(fd), -1e-3))
    @test all(fd -> Solids._classify(behind(fd), (0.0, 0.0, 1.0), FL, 1e-9) == :inside, FL)
    @test_throws ArgumentError box((0, 0, 0), (1, -1, 1))
    @test_throws ArgumentError prism([(0, 0), (1, 0), (0, 1)], 0)
end

@testset "validity" begin
    b = box((0, 0, 0), (1, 1, 1))
    open = Solid(b.vertices, b.faces[2:end])
    @test !isvalid(open) && any(contains("no matching reverse"), check(open))
    @test isempty(Solid()) && isvalid(Solid()) && volume(Solid()) == 0
end

@testset "motions" begin
    b = box((0, 0, 0), (2, 1, 1))
    r = rotate(b, zaxis, π / 2)                      # right-handed about +z
    @test isvalid(r) && volume(r) ≈ 2 && all(isapprox.(boundingbox(r)[1], (-1, 0, 0); atol = 1e-12))
    t = translate(b, 1, 2, 3)
    @test all(centroid(t) .≈ (2, 2.5, 3.5)) && isvalid(t)
    M = P3.translation(0, 0, 5) * P3.rotation(zaxis, 0.3)
    @test all(isapprox.(centroid(M(b)), centroid(transform(b, M)); atol = 1e-12))
    m = mirror(prism([(0, 0), (4, 0), (4, 1), (1, 1), (1, 3), (0, 3)], 2), P3.Plane(1, 0, 0, -5))
    @test isvalid(m) && volume(m) ≈ 12 && boundingbox(m)[1][1] ≈ 6
end

@testset "booleans" begin
    a, b = box((0, 0, 0), (2, 2, 2)), box((1, 1, 1), (3, 3, 3))
    @test volume(a ∪ b) ≈ 15 && area(a ∪ b) ≈ 42 && nfaces(a ∪ b) == 12
    @test volume(a ∩ b) ≈ 1 && nfaces(a ∩ b) == 6
    @test volume(setdiff(a, b)) ≈ 7 && area(setdiff(a, b)) ≈ 24 && nfaces(setdiff(a, b)) == 9
    # coplanar faces merge
    @test nfaces(box((0, 0, 0), (2, 2, 1)) ∪ box((0, 0, 1), (2, 2, 2))) == 6
    @test nfaces(box((0, 0, 0), (1, 1, 1)) ∪ box((1, 0, 0), (2, 1, 1))) == 6
    plate = box((0, 0, 0), (10, 10, 2))
    for cutter in (box((4, 4, -1), (6, 6, 3)), box((4, 4, 0), (6, 6, 2)))   # through, and flush
        h = setdiff(plate, cutter)
        @test isvalid(h) && volume(h) ≈ 192 && genus(h) == 1 && nfaces(h) == 10
    end
    pocket = setdiff(plate, box((4, 4, 1), (6, 6, 3)))
    @test volume(pocket) ≈ 196 && genus(pocket) == 0 && nfaces(pocket) == 11
    cross = box((-3, -1, -1), (3, 1, 1)) ∪ box((-1, -3, -1), (1, 3, 1)) ∪ box((-1, -1, -3), (1, 1, 3))
    @test isvalid(cross) && volume(cross) ≈ 56 && nfaces(cross) == 30
    # disjoint and identical operands
    far = box((3, 3, 3), (4, 4, 4))
    @test length(shells(a ∪ far)) == 2 && volume(a ∪ far) ≈ 9
    @test isempty(a ∩ far) && volume(setdiff(a, far)) ≈ 8
    @test nfaces(plate ∪ plate) == 6 && isempty(setdiff(plate, plate)) && volume(plate ∩ plate) ≈ 200
    # touching only along an edge or at a corner: not a manifold solid
    @test_throws ArgumentError box((0, 0, 0), (1, 1, 1)) ∪ box((1, 1, 0), (2, 2, 1))
    @test_throws ArgumentError box((0, 0, 0), (1, 1, 1)) ∪ box((1, 1, 1), (2, 2, 2))
    @test volume(setdiff(box((0, 0, 0), (1, 1, 1)), box((1, 1, 0), (2, 2, 1)))) ≈ 1
    # rotated operands
    r = rotate(box((-1, -1, -1), (1, 1, 1)), zaxis, π / 4)
    c = box((-1, -1, -1), (1, 1, 1))
    @test volume(c ∩ r) ≈ 8 * (2 * sqrt(2) - 2) && volume(c ∪ r) ≈ 16 - volume(c ∩ r)
    @test isvalid(c ∪ r) && isvalid(setdiff(r, c))
end

@testset "mesh" begin
    s = setdiff(box((0, 0, 0), (10, 10, 2)), box((4, 4, -1), (6, 6, 3)))
    pts, tris = triangulate(s)
    vol = sum(t -> Solids._dot(pts[t[1]], Solids._cross(pts[t[2]], pts[t[3]])), tris) / 6
    @test vol ≈ volume(s)
    @test all(t -> Solids._norm(Solids._cross(Solids._sub(pts[t[2]], pts[t[1]]), Solids._sub(pts[t[3]], pts[t[1]]))) > 0, tris)
    # many aligned holes (degenerate for naive ear clipping)
    grid = setdiff(box((0, 0, 0), (60, 60, 5)), reduce(∪, [box((x, y, -1), (x + 4, y + 4, 6)) for x in 5:11:49, y in 5:11:49]))
    @test isvalid(grid) && genus(grid) == 25 && volume(grid) ≈ 16000
    gp, gt = triangulate(grid)
    @test sum(t -> Solids._dot(gp[t[1]], Solids._cross(gp[t[2]], gp[t[3]])), gt) / 6 ≈ 16000
    str = sprint(write_stl, s)
    @test startswith(str, "solid") && count("facet normal", str) == length(tris)
end

@testset "against OpenCASCADE" begin
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    try
        g = LCG(0x5eed)
        axis = Spec((0, 0, 0), (2, 2, 2), (0, 0, 0), (0, 0, 1), 0.0, (0, 0, 0))
        cases = [(axis, Spec((1, 1, 1), (3, 3, 3), (0, 0, 0), (0, 0, 1), 0.0, (0, 0, 0))),
                 (axis, Spec((0.5, 0.5, -1), (1.5, 1.5, 3), (1, 1, 0), (0, 0, 1), 0.4, (0, 0, 0))),
                 (axis, Spec((-1, -1, -1), (1, 1, 1), (0, 0, 0), (1, 1, 1), 0.7, (1.8, 1.3, 1.2)))]
        append!(cases, [(randspec(g), randspec(g)) for _ in 1:20])
        for (k, (a, b)) in enumerate(cases), op in (:union, :intersection, :difference)
            V, A, n = occt_result(op, a, b)
            sa, sb = ours(a), ours(b)
            r = op == :union ? sa ∪ sb : op == :intersection ? sa ∩ sb : setdiff(sa, sb)
            ok = isvalid(r) && isapprox(volume(r), V; rtol = 1e-8, atol = 1e-10) &&
                 isapprox(area(r), A; rtol = 1e-8, atol = 1e-10) && length(shells(r)) == n
            ok || @info "mismatch" k op volume(r) V area(r) A length(shells(r)) n
            @test ok
        end
    finally
        gmsh.finalize()
    end
end

end
