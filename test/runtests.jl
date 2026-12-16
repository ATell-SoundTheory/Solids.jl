using Solids
using Test
import Gmsh: gmsh
import Sketch2D

const P3 = Solids.PGA
zaxis = P3.Line(P3.Point(0, 0, 0), P3.Point(0, 0, 1))

# --- helpers for comparing with OpenCASCADE (via Gmsh) ---------------------------------------

# A box (corners lo, hi), a vertical cylinder (base center lo, radius hi[1], height hi[2])
# a sphere (center lo, radius hi[1]), a cone (base center lo, radii hi[1], hi[2], height
# hi[3]), a torus (center lo, radii hi[1] > hi[2]) or a tilted box (corners lo, hi, turned
# by θ about the axis along p through its center: kind :tbox),
# turned by θ about the vertical axis through p, moved by t, then turned about the axis
# through the origin along u by φ (the same for both operands, so that cylinder axes stay
# parallel and planes meet them at right angles or in parallel).
struct Spec
    kind::Symbol
    lo::NTuple{3,Float64}
    hi::NTuple{3,Float64}
    p::NTuple{3,Float64}
    θ::Float64
    t::NTuple{3,Float64}
    u::NTuple{3,Float64}
    φ::Float64
end

function ours(s::Spec)
    s.kind in (:tbox, :tcyl, :tcone, :ttorus, :tsph) && return tbox(s)
    b = s.kind == :box ? box(s.lo, s.hi) : s.kind == :cyl ? cylinder(s.lo, s.hi[1], s.hi[2]) :
        s.kind == :sph ? sphere(s.lo, s.hi[1]) : s.kind == :cone ? cone(s.hi...; at = P3.translation(s.lo...)) :
        s.kind == :torus ? torus(s.hi[1], s.hi[2]; at = P3.translation(s.lo...)) : rrect(s)
    s.kind == :rrect || (b = rotate(b, P3.Line(P3.Point(s.p...), P3.Point((s.p .+ (0, 0, 1))...)), s.θ))
    b = translate(b, s.t...)
    s.φ == 0 ? b : rotate(b, P3.Line(P3.Point(0, 0, 0), P3.Point(s.u...)), s.φ)
end

# a tilted box, or a tilted cylinder (:tcyl, base center lo, radius hi[1], height hi[2],
# turned about the axis along p through its center)
function tbox(s::Spec)
    m = s.kind == :tbox ? (s.lo .+ s.hi) ./ 2 : s.kind in (:ttorus, :tsph) ? s.lo : s.lo .+ (0, 0, (s.kind == :tcone ? s.hi[3] : s.hi[2]) / 2)
    b0 = s.kind == :tbox ? box(s.lo, s.hi) : s.kind == :tcyl ? cylinder(s.lo, s.hi[1], s.hi[2]) :
         s.kind == :tcone ? cone(s.hi...; at = P3.translation(s.lo...)) : s.kind == :tsph ? sphere(s.lo, s.hi[1]) :
         torus(s.hi[1], s.hi[2]; at = P3.translation(s.lo...))
    b = translate(rotate(b0, P3.Line(P3.Point(m...), P3.Point((m .+ s.p)...)), s.θ), s.t...)
    s.φ == 0 ? b : rotate(b, P3.Line(P3.Point(0, 0, 0), P3.Point(s.u...)), s.φ)
end

# a rounded rectangle extruded along z (size = (w, h, depth), corner radius p[1])
function rrect(s::Spec)
    (x, y, z), (w, h, d), r = s.lo, s.hi, s.p[1]
    l = [segment2d((r, 0), (w - r, 0)), arc2d((w - r, r), r, -π / 2, π / 2), segment2d((w, r), (w, h - r)),
         arc2d((w - r, h - r), r, 0, π / 2), segment2d((w - r, h), (r, h)), arc2d((r, h - r), r, π / 2, π / 2),
         segment2d((0, h - r), (0, r)), arc2d((r, r), r, π, π / 2)]
    extrude(l, d; at = P3.translation(x, y, z))
end

function occt(s::Spec)
    if s.kind in (:tbox, :tcyl)
        tag = s.kind == :tbox ? gmsh.model.occ.addBox(s.lo..., (s.hi .- s.lo)...) : gmsh.model.occ.addCylinder(s.lo..., 0, 0, s.hi[2], s.hi[1])
        m = s.kind == :tbox ? (s.lo .+ s.hi) ./ 2 : s.lo .+ (0, 0, s.hi[2] / 2)
        gmsh.model.occ.rotate([(3, tag)], m..., s.p..., s.θ)
        gmsh.model.occ.translate([(3, tag)], s.t...)
        s.φ == 0 || gmsh.model.occ.rotate([(3, tag)], 0, 0, 0, s.u..., s.φ)
        return tag
    end
    tag = if s.kind == :box
        gmsh.model.occ.addBox(s.lo..., (s.hi .- s.lo)...)
    elseif s.kind == :cyl
        gmsh.model.occ.addCylinder(s.lo..., 0, 0, s.hi[2], s.hi[1])
    elseif s.kind == :sph
        gmsh.model.occ.addSphere(s.lo..., s.hi[1])
    elseif s.kind == :cone
        gmsh.model.occ.addCone(s.lo..., 0, 0, s.hi[3], s.hi[1], s.hi[2])
    elseif s.kind == :torus
        gmsh.model.occ.addTorus(s.lo..., s.hi[1], s.hi[2])
    else
        rect = gmsh.model.occ.addRectangle(s.lo..., s.hi[1], s.hi[2], -1, s.p[1])
        out = gmsh.model.occ.extrude([(2, rect)], 0, 0, s.hi[3])
        first(t for (d, t) in out if d == 3)
    end
    s.kind == :rrect || gmsh.model.occ.rotate([(3, tag)], s.p..., 0, 0, 1, s.θ)
    gmsh.model.occ.translate([(3, tag)], s.t...)
    s.φ == 0 || gmsh.model.occ.rotate([(3, tag)], 0, 0, 0, s.u..., s.φ)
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
rvec(g, a, b) = (rnd(g, a, b), rnd(g, a, b), rnd(g, a, b))

# two operands with the same overall rotation: boxes or cylinders turned about vertical axes
function randpair(g; cylinders = true)
    u, φ = rvec(g, -1, 1), rnd(g, 0, 2π)
    one() = if cylinders && next!(g) < 0.5
        Spec(:cyl, rvec(g, -0.5, 0.5) .- (0, 0, 1), (rnd(g, 0.3, 1.2), rnd(g, 0.5, 2.5), 0.0), (0.0, 0.0, 0.0), 0.0, rvec(g, -0.5, 0.5), u, φ)
    else
        lo = rvec(g, -1, 0)
        Spec(:box, lo, lo .+ rvec(g, 0.5, 2), (0.0, 0.0, 0.0), rnd(g, 0, 2π), rvec(g, -0.5, 0.5), u, φ)
    end
    one(), one()
end

# two operands among spheres and boxes, with the same overall rotation
function randsphpair(g)
    u, φ = rvec(g, -1, 1), rnd(g, 0, 2π)
    one() = if next!(g) < 0.6
        Spec(:sph, rvec(g, -0.7, 0.7), (rnd(g, 0.4, 1.5), 0.0, 0.0), (0.0, 0.0, 0.0), 0.0, (0.0, 0.0, 0.0), u, φ)
    else
        lo = rvec(g, -1, 0)
        Spec(:box, lo, lo .+ rvec(g, 0.5, 2), (0.0, 0.0, 0.0), rnd(g, 0, 2π), rvec(g, -0.5, 0.5), u, φ)
    end
    one(), one()
end

# a cylinder and a box at any angle (cut in ellipses), or two parallel cylinders, or two boxes
function randoblpair(g)
    u, φ = rvec(g, -1, 1), rnd(g, 0, 2π)
    cyl() = Spec(:cyl, rvec(g, -0.5, 0.5) .- (0, 0, 1), (rnd(g, 0.3, 1.2), rnd(g, 0.5, 2.5), 0.0), (0.0, 0.0, 0.0), 0.0, rvec(g, -0.5, 0.5), u, φ)
    tb() = (lo = rvec(g, -1, 0); Spec(:tbox, lo, lo .+ rvec(g, 0.5, 2), rvec(g, -1, 1), rnd(g, 0, 2π), rvec(g, -0.5, 0.5), u, φ))
    x = next!(g)
    x < 0.4 ? (cyl(), tb()) : x < 0.8 ? (tb(), cyl()) : x < 0.9 ? (cyl(), cyl()) : (tb(), tb())
end

# cylinders at any angle to each other (quartic meets) or to boxes (ellipses)
function randcylpair(g)
    u, φ = rvec(g, -1, 1), rnd(g, 0, 2π)
    cyl() = Spec(:tcyl, rvec(g, -0.5, 0.5) .- (0, 0, 1), (rnd(g, 0.3, 1.2), rnd(g, 0.5, 2.5), 0.0), rvec(g, -1, 1), rnd(g, 0, 2π), rvec(g, -0.3, 0.3), u, φ)
    tb() = (lo = rvec(g, -1, 0); Spec(:tbox, lo, lo .+ rvec(g, 0.5, 2), rvec(g, -1, 1), rnd(g, 0, 2π), rvec(g, -0.5, 0.5), u, φ))
    x = next!(g)
    x < 0.7 ? (cyl(), cyl()) : x < 0.85 ? (cyl(), tb()) : (tb(), cyl())
end

# any two of cylinders, cones, tori, spheres and boxes at any angles (traced meets)
function randanypair(g)
    u, φ = rvec(g, -1, 1), rnd(g, 0, 2π)
    one() = begin
        x = next!(g)
        k = x < 0.25 ? :tcyl : x < 0.45 ? :tcone : x < 0.6 ? :ttorus : x < 0.75 ? :tsph : :tbox
        lo = rvec(g, -0.5, 0.5) .- (0, 0, k in (:tcyl, :tcone) ? 1 : 0)
        hi = k == :tcyl ? (rnd(g, 0.3, 1.2), rnd(g, 0.5, 2.5), 0.0) :
             k == :tcone ? (rnd(g, 0.4, 1.5), next!(g) < 0.4 ? 0.0 : rnd(g, 0.2, 1.0), rnd(g, 0.8, 2.5)) :
             k == :ttorus ? (r = rnd(g, 0.2, 0.6); (rnd(g, r + 0.3, 1.5), r, 0.0)) :
             k == :tsph ? (rnd(g, 0.4, 1.3), 0.0, 0.0) : (lo = rvec(g, -1, 0); lo .+ rvec(g, 0.5, 2))
        k == :tbox && (lo = hi .- rvec(g, 0.5, 2))
        Spec(k, lo, hi, rvec(g, -1, 1), rnd(g, 0, 2π), rvec(g, -0.3, 0.3), u, φ)
    end
    one(), one()
end

# two operands about the z axis (cylinders, cones, spheres, tori; boxes whose side faces
# contain the axis or lie beyond the other solids), with the same overall rotation
function randrevpair(g)
    u, φ = rvec(g, -1, 1), rnd(g, 0, 2π)
    one() = begin
        x, z = next!(g), rnd(g, -1, 1)
        if x < 0.2
            Spec(:cyl, (0.0, 0.0, z - 1), (rnd(g, 0.3, 2), rnd(g, 0.5, 2.5), 0.0), (0.0, 0.0, 0.0), 0.0, (0.0, 0.0, 0.0), u, φ)
        elseif x < 0.45
            r1, r2 = next!(g) < 0.3 ? (0.0, rnd(g, 0.5, 2.5)) : (rnd(g, 0.3, 2.5), next!(g) < 0.3 ? 0.0 : rnd(g, 0.3, 2.5))
            Spec(:cone, (0.0, 0.0, z - 1), (r1, r2, rnd(g, 0.5, 2.5)), (0.0, 0.0, 0.0), 0.0, (0.0, 0.0, 0.0), u, φ)
        elseif x < 0.6
            Spec(:sph, (0.0, 0.0, z), (rnd(g, 0.5, 2.5), 0.0, 0.0), (0.0, 0.0, 0.0), 0.0, (0.0, 0.0, 0.0), u, φ)
        elseif x < 0.85
            r = rnd(g, 0.3, 1)
            Spec(:torus, (0.0, 0.0, z), (rnd(g, r + 0.2, 3), r, 0.0), (0.0, 0.0, 0.0), 0.0, (0.0, 0.0, 0.0), u, φ)
        else
            z0 = z - rnd(g, 0, 2)
            lo = next!(g) < 0.5 ? (0.0, 0.0, z0) : (0.0, -10.0, z0)
            Spec(:box, lo, (10.0, 10.0, z0 + rnd(g, 0.3, 3)), (0.0, 0.0, 0.0), rnd(g, 0, 2π), (0.0, 0.0, 0.0), u, φ)
        end
    end
    one(), one()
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
    function behind(fd)
        P = Solids._lift(fd, Solids._interior(fd.loops2))
        Solids._add(P, Solids._mul(Solids._normal_at(fd.surface, P), -1e-3))
    end
    @test all(fd -> Solids._classify(behind(fd), (0.0, 0.0, 1.0), FL, 1e-9) == :inside, FL)
    @test_throws ArgumentError box((0, 0, 0), (1, -1, 1))
    @test_throws ArgumentError prism([(0, 0), (1, 0), (0, 1)], 0)
end

@testset "validity" begin
    b = box((0, 0, 0), (1, 1, 1))
    open = Solid(b.vertices, b.circles, b.faces[2:end])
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

@testset "cylinders" begin
    c = cylinder((1, 2, 3), 1, 2)
    @test isvalid(c) && volume(c) ≈ 2π && area(c) ≈ 6π && all(isapprox.(centroid(c), (1, 2, 4); atol = 1e-3))
    @test all(isapprox.(boundingbox(c)[1], (0, 1, 3); atol = 1e-9)) && nfaces(c) == 3 && genus(c) == 0
    @test surface(faces(c)[3]) isa CylinderSurface
    plate = box((-3, -3, 0), (3, 3, 1))
    drilled = setdiff(plate, cylinder((0, 0, -1), 1, 3))
    @test isvalid(drilled) && volume(drilled) ≈ 36 - π && area(drilled) ≈ 96 && genus(drilled) == 1
    @test volume(setdiff(plate, cylinder((0, 0, 0), 1, 1))) ≈ 36 - π                 # flush
    @test volume(setdiff(plate, cylinder((0, 0, 0.5), 1, 1))) ≈ 36 - π / 2           # blind
    @test volume(plate ∪ cylinder((0, 0, 1), 1, 2)) ≈ 36 + 2π                       # boss
    @test volume(setdiff(plate, cylinder((3, 3, -1), 1, 3))) ≈ 36 - π / 4           # corner
    slot = box((-2, -1, 0), (2, 1, 1)) ∪ cylinder((-2, 0, 0), 1, 1) ∪ cylinder((2, 0, 0), 1, 1)
    @test isvalid(slot) && volume(slot) ≈ 8 + π                                    # tangent faces
    tube = setdiff(cylinder((0, 0, 0), 2, 3), cylinder((0, 0, -1), 1, 5))
    @test isvalid(tube) && volume(tube) ≈ 9π && genus(tube) == 1
    lens = cylinder((0, 0, 0), 1, 2) ∩ cylinder((1, 0, 0), 1, 2)
    @test isvalid(lens) && volume(lens) ≈ 2 * (2π / 3 - sqrt(3) / 2)
    @test volume(cylinder((0, 0, 0), 1, 1) ∪ cylinder((0, 0, 1), 1, 1)) ≈ 2π        # stacked
    # in any orientation, and mirrored
    M = P3.translation(0.3, -0.2, 0.7) * P3.rotation(P3.Line(P3.Point(0, 0, 0), P3.Point(1, 2, 3)), 0.8)
    @test volume(setdiff(M(plate), M(cylinder((0, 0, -1), 1, 3)))) ≈ 36 - π
    m = mirror(drilled, P3.Plane(1, 1, 0, -2))
    @test isvalid(m) && volume(m) ≈ 36 - π
    # a tilted hole: elliptic edges (removing π r² / cos α)
    tilt = rotate(cylinder((0, 0, -1), 1, 3), P3.Line(P3.Point(0, 0, 0), P3.Point(1, 0, 0)), 0.3)
    @test volume(setdiff(plate, tilt)) ≈ 36 - π / cos(0.3)
    # crossing cylinders (quartic edges): the overlap is ∫ 2√(r² - x²) 2√(R² - x²) dx, here
    # with x = r sin φ
    cross = rotate(cylinder((0, 0, -2), 0.5, 4), P3.Line(P3.Point(0, 0, 0), P3.Point(1, 0, 0)), π / 2)
    overlap = Solids._gaussn(φ -> cos(φ)^2 * sqrt(1 - 0.25 * sin(φ)^2), -π / 2, π / 2, 16)
    @test volume(cylinder((0, 0, -2), 1, 4) ∪ cross) ≈ 4π + π - overlap
    # meshes follow the surfaces
    pts, tris = triangulate(drilled; n = 256)
    @test isapprox(sum(t -> Solids._dot(pts[t[1]], Solids._cross(pts[t[2]], pts[t[3]])), tris) / 6, 36 - π; rtol = 1e-3)
end

@testset "extrusions" begin
    # a rounded rectangle: segments and quarter arcs
    rr(w, h, r) = [segment2d((r, 0), (w - r, 0)), arc2d((w - r, r), r, -π / 2, π / 2), segment2d((w, r), (w, h - r)),
                   arc2d((w - r, h - r), r, 0, π / 2), segment2d((w - r, h), (r, h)), arc2d((r, h - r), r, π / 2, π / 2),
                   segment2d((0, h - r), (0, r)), arc2d((r, r), r, π, π / 2)]
    s = extrude(rr(10, 6, 2), 3)
    @test isvalid(s) && nfaces(s) == 10 && volume(s) ≈ (60 - (4 - π) * 4) * 3
    @test volume(extrude(reverse(map(Solids._rev, rr(10, 6, 2))), 3)) ≈ volume(s)        # either orientation
    tube = extrude([circle2d((0, 0), 2)], 1; holes = [[circle2d((0, 0), 1)]])
    @test isvalid(tube) && volume(tube) ≈ 3π && genus(tube) == 1
    # a concave fillet becomes a cylinder face with the solid outside it
    L = [segment2d((0, 0), (6, 0)), segment2d((6, 0), (6, 2)), segment2d((6, 2), (3, 2)), arc2d((3, 3), 1, -π / 2, -π / 2),
         segment2d((2, 3), (2, 6)), segment2d((2, 6), (0, 6)), segment2d((0, 6), (0, 0))]
    l = extrude(L, 1)
    @test isvalid(l) && volume(l) ≈ 21 - π / 4 && count(f -> surface(f) isa CylinderSurface && surface(f).sense == -1, faces(l)) == 1
    pocket = setdiff(box((-1, -1, -1), (11, 7, 2)), extrude(rr(10, 6, 2), 3))
    @test isvalid(pocket) && volume(pocket) ≈ 288 - (60 - (4 - π) * 4) * 2
    @test_throws ArgumentError extrude([segment2d((0, 0), (1, 0)), segment2d((1, 0), (1, 1))], 1)
    # from a Sketch2D sketch: a filleted rectangle with a round hole
    sk = Sketch2D.Sketch()
    p = [Sketch2D.point!(sk, x, y) for (x, y) in ((0, 0), (40, 0), (40, 20), (0, 20))]
    e = [Sketch2D.segment!(sk, p[i], p[mod1(i + 1, 4)]) for i in 1:4]
    Sketch2D.fillet!(sk, e[1], e[2]; radius = 5)
    Sketch2D.circle!(sk, (10, 10), 3)
    part = extrude(sk, 4)
    # faces are named after the sketch entities (stable across edits of the sketch)
    @test "side:$(e[1].n)" in facenames(part) && "top" in facenames(part)
    @test "bottom|side:$(e[1].n)" in edgenames(part) && length(edges(part, "bottom|side:$(e[1].n)")) == 1
    @test length(edgenames(part)) == nedges(part)
    @test isvalid(part) && genus(part) == 1 && volume(part) ≈ 4 * (800 - (25 - 25π / 4) - 9π)
    r = only(Sketch2D.regions(sk))
    @test volume(extrude(r, 4; at = P3.translation(0, 0, 10))) ≈ volume(part)
    @test boundingbox(extrude(r.outer, 4; at = P3.translation(0, 0, 10)))[1][3] ≈ 10
end

@testset "mesh" begin
    s = setdiff(box((0, 0, 0), (10, 10, 2)), box((4, 4, -1), (6, 6, 3)))
    pts, tris = triangulate(s)
    vol = sum(t -> Solids._dot(pts[t[1]], Solids._cross(pts[t[2]], pts[t[3]])), tris) / 6
    @test vol ≈ volume(s)
    @test all(t -> Solids._norm(Solids._cross(Solids._sub(pts[t[2]], pts[t[1]]), Solids._sub(pts[t[3]], pts[t[1]]))) > 0, tris)
    _, ftris, fidx = facetriangles(s)
    @test ftris == tris && sort(unique(fidx)) == 1:length(s.faces)
    w = wireframe(s)
    @test length(w) == 24 && all(e -> length(e[2]) == 2 && occursin('|', e[1]), w)
    @test length(wireframe(s; seams = false)) == 24
    # seams: of a cylinder, and between the halves of a sphere
    @test length(wireframe(cylinder((0, 0, 0), 1.0, 2.0))) - length(wireframe(cylinder((0, 0, 0), 1.0, 2.0); seams = false)) >= 1
    @test length(wireframe(cylinder((0, 0, 0), 1.0, 2.0); seams = false)) == 2      # the rims
    @test isempty(wireframe(sphere((0, 0, 0), 1.0); seams = false))
    # many aligned holes (degenerate for naive ear clipping)
    grid = setdiff(box((0, 0, 0), (60, 60, 5)), reduce(∪, [box((x, y, -1), (x + 4, y + 4, 6)) for x in 5:11:49, y in 5:11:49]))
    @test isvalid(grid) && genus(grid) == 25 && volume(grid) ≈ 16000
    gp, gt = triangulate(grid)
    @test sum(t -> Solids._dot(gp[t[1]], Solids._cross(gp[t[2]], gp[t[3]])), gt) / 6 ≈ 16000
    str = sprint(write_stl, s)
    @test startswith(str, "solid") && count("facet normal", str) == length(tris)
    cy = cylinder((0, 0, 0), 2.0, 3.0)
    side = only(f for f in cy.faces if f.surface isa CylinderSurface)
    @test all(all(facenormal(side, (2cos(t), 2sin(t), 1.0)) .≈ (cos(t), sin(t), 0.0)) for t in (0.3, 2.0))
    @test facenormal(only(f for f in setdiff(box((0, 0, 0), (4, 4, 4)), cy).faces if f.surface isa CylinderSurface), (2.0, 0.0, 1.0)) == (-1.0, 0.0, 0.0)
    # with a chord tolerance, large radii get more steps, small ones keep n per turn
    c = setdiff(cylinder((0, 0, 0), 100.0, 10.0), cylinder((0, 0, -1), 2.0, 12.0))
    dev(pts, tris) = maximum(t -> (m = sum(collect.(pts[collect(t)])) / 3; abs(m[3] - 5) < 4 && hypot(m[1], m[2]) > 50 ? 100 - hypot(m[1], m[2]) : 0.0), tris)
    cp, ct = triangulate(c; n = 48)
    tp, tt = triangulate(c; n = 48, tol = 0.01)
    @test dev(cp, ct) > 0.1 && dev(tp, tt) < 0.01
    edgepoints(w, r) = sum(length(p) for (_, p) in w if all(q -> abs(hypot(q[1], q[2]) - r) < 1e-6, p))
    @test edgepoints(wireframe(c; n = 48, tol = 0.01), 2.0) == edgepoints(wireframe(c; n = 48), 2.0)
    @test edgepoints(wireframe(c; n = 48, tol = 0.01), 100.0) > 4edgepoints(wireframe(c; n = 48), 100.0)
    sp, st = triangulate(sphere((0, 0, 0), 50.0); tol = 0.01)
    @test maximum(t -> 50 - hypot((sum(collect.(sp[collect(t)])) / 3)...), st) < 0.03
end

@testset "spheres" begin
    cap(r, h) = π * h^2 * (3r - h) / 3
    function lens(r1, r2, d)
        d >= r1 + r2 && return 0.0
        d <= abs(r1 - r2) && return 4π / 3 * min(r1, r2)^3
        π * (r1 + r2 - d)^2 * (d^2 + 2d * r2 - 3r2^2 + 2d * r1 + 6r1 * r2 - 3r1^2) / (12d)
    end
    s = sphere((1, 2, 3), 2)
    @test isvalid(s) && volume(s) ≈ 32π / 3 && area(s) ≈ 16π && nfaces(s) == 2
    @test all(isapprox.(centroid(s), (1, 2, 3); atol = 1e-4)) && all(boundingbox(s)[1] .≈ (-1, 0, 1))
    pts, tris = triangulate(s; n = 48)
    @test length(tris) == 2length(pts) - 4                  # a closed mesh of a sphere
    @test isapprox(sum(t -> Solids._dot(pts[t[1]], Solids._cross(pts[t[2]], pts[t[3]])), tris) / 6, 32π / 3; rtol = 0.01)
    u = sphere((0, 0, 0), 1)
    half = u ∩ box((-2, -2, 0), (2, 2, 2))
    @test isvalid(half) && volume(half) ≈ 2π / 3 && area(half) ≈ 3π
    @test volume(setdiff(u, box((-2, -2, -2), (2, 2, 0.5)))) ≈ cap(1, 0.5)        # a cap
    ring = u ∩ box((-2, -2, -2), (2, 2, 0.5))                                         # an annular face
    @test isvalid(ring) && volume(ring) ≈ 4π / 3 - cap(1, 0.5)
    dimple = setdiff(box((-2, -2, -1), (2, 2, 0)), sphere((0, 0, 0.5), 1))
    @test isvalid(dimple) && volume(dimple) ≈ 16 - cap(1, 0.5) && genus(dimple) == 0
    @test volume(u ∪ sphere((1, 0, 0), 1)) ≈ 8π / 3 - lens(1, 1, 1)
    capsule = sphere((0, 0, 0), 1) ∪ cylinder((0, 0, 0), 1, 2) ∪ sphere((0, 0, 2), 1)
    @test isvalid(capsule) && volume(capsule) ≈ 4π / 3 + 2π && area(capsule) ≈ 8π
    @test volume(setdiff(cylinder((0, 0, 0), 1, 2), sphere((0, 0, 2), 0.5))) ≈ 2π - π / 12
    split = setdiff(u, box((-0.2, -2, -2), (0.2, 2, 2)))
    @test nsolids(split) == 2 && volume(split) ≈ 4π / 3 - (0.4π - 2π * 0.2^3 / 3)
    @test volume(rotate(half, zaxis, 1.0)) ≈ 2π / 3
    # random pairs of spheres against the lens volume
    g = LCG(0x5b4e)
    for _ in 1:15
        (c1, c2), (r1, r2) = (rvec(g, -0.7, 0.7), rvec(g, -0.7, 0.7)), (rnd(g, 0.4, 1.5), rnd(g, 0.4, 1.5))
        a, b = rotate(sphere(c1, r1), P3.Line(P3.Point(c1...), P3.Point((c1 .+ rvec(g, -1, 1))...)), rnd(g, 0, 2π)), sphere(c2, r2)
        I = lens(r1, r2, sqrt(sum(abs2, c1 .- c2)))
        Va, Vb = 4π / 3 * r1^3, 4π / 3 * r2^3
        @test isapprox(volume(a ∩ b), I; atol = 1e-10) && isapprox(volume(a ∪ b), Va + Vb - I; rtol = 1e-10) &&
              isapprox(volume(setdiff(a, b)), Va - I; atol = 1e-10)
    end
    # regressions: a plane through both projection poles; parallel equators that nearly
    # coincide (short arcs between them); an annulus around a projected hole
    sp = Spec(:sph, (0.6266810593342613, -0.3369917452429215, 0.6603547862493924), (0.7321978472736024, 0.0, 0.0), (0.0, 0.0, 0.0), 0.0, (0.0, 0.0, 0.0), (0.5051815600829515, 0.08326087773185642, -0.4689423412164144), 6.272274191929688)
    bx = Spec(:box, (-0.8863803073954607, -0.38132051939167344, -0.5917654392229941), (0.6285126128326909, 0.8999690265952459, 1.1514440345861108), (0.0, 0.0, 0.0), 1.0450561294368204, (0.3920971034077595, 0.018435712299558316, 0.22534889147031678), (0.5051815600829515, 0.08326087773185642, -0.4689423412164144), 6.272274191929688)
    @test isvalid(setdiff(ours(bx), ours(sp)))
    u, φ = (-0.5635703063773474, 0.988405902679848, -0.7564876426328027), 1.1371462421139868
    s1 = Spec(:sph, (0.4713511976138838, 0.38781467185671836, 0.516961433091834), (1.242582630551731, 0.0, 0.0), (0.0, 0.0, 0.0), 0.0, (0.0, 0.0, 0.0), u, φ)
    s2 = Spec(:sph, (0.6760036854286782, -0.12324709211994433, 0.5168280100483771), (1.20764607869331, 0.0, 0.0), (0.0, 0.0, 0.0), 0.0, (0.0, 0.0, 0.0), u, φ)
    I = lens(1.242582630551731, 1.20764607869331, sqrt(sum(abs2, s1.lo .- s2.lo)))
    @test volume(ours(s1) ∩ ours(s2)) ≈ I
    @test volume(ours(s1) ∪ ours(s2)) ≈ 4π / 3 * (1.242582630551731^3 + 1.20764607869331^3) - I
end

@testset "ellipses" begin
    X(y, z) = P3.Line(P3.Point(0, y, z), P3.Point(1, y, z))
    cut(α) = rotate(box((-3, -3, -2), (3, 3, 2)), X(0, 2), α)        # below a plane through (0, 0, 2)
    c = cylinder((0, 0, 0), 1, 4)
    h = c ∩ cut(0.5)
    @test isvalid(h) && volume(h) ≈ 2π && area(h) ≈ 5π + π / cos(0.5)
    @test count(C -> C.r2 != C.r, h.circles) == 1                      # one ellipse edge
    pts, tris = triangulate(h)
    @test isapprox(sum(t -> Solids._dot(pts[t[1]], Solids._cross(pts[t[2]], pts[t[3]])), tris) / 6, 2π; rtol = 0.01)
    steep = c ∩ cut(1.2)                                                 # the ellipse leaves through the caps
    @test isvalid(steep) && volume(steep) ≈ 2π
    @test volume(setdiff(c, cut(0.5))) ≈ 2π
    plate(α) = rotate(box((-3, -3, -0.5), (3, 3, 0.5)), X(0, 0), α)
    @test volume(setdiff(plate(0.4), cylinder((0, 0, -3), 0.8, 6))) ≈ 36 - 0.64π / cos(0.4)
    @test volume(plate(0.4) ∪ cylinder((0, 0, -3), 0.8, 6)) ≈ 36 + 0.64π * (6 - 1 / cos(0.4))
    tube = setdiff(cylinder((0, 0, 0), 1, 4), cylinder((0, 0, -1), 0.5, 6))
    @test volume(setdiff(tube, cut(0.5))) ≈ 1.5π
    m = rotate(translate(h, 1, 2, 3), P3.Line(P3.Point(0, 0, 0), P3.Point(1, 2, 3)), 1.1)
    @test isvalid(m) && volume(m) ≈ 2π && volume(mirror(h, P3.Plane(1, 1, 0, -2))) ≈ 2π
    # random tilted boxes and cylinders: inclusion–exclusion (U + I = A + B, D + I = A)
    g = LCG(0x0b11)
    for _ in 1:25
        a, b = randoblpair(g)
        sa, sb = ours(a), ours(b)
        U, I, D = sa ∪ sb, sa ∩ sb, setdiff(sa, sb)
        A, B = volume(sa), volume(sb)
        @test isvalid(U) && isvalid(I) && isvalid(D)
        @test isapprox(volume(U) + volume(I), A + B; rtol = 1e-9) && isapprox(volume(D) + volume(I), A; rtol = 1e-9, atol = 1e-12)
    end
end

@testset "crossing cylinders" begin
    Xax = P3.Line(P3.Point(0, 0, 0), P3.Point(1, 0, 0))
    big = cylinder((0, 0, -3), 2, 6)
    bar(r; off = 0.0, ang = π / 2) = translate(rotate(cylinder((0, 0, -4), r, 8), Xax, ang), off, 0, 0)
    d = setdiff(big, bar(0.5))                                         # a cross-drilled hole
    @test isvalid(d) && genus(d) == 1 && isapprox(volume(d), 72.2813703237335; rtol = 1e-11)
    @test count(C -> C isa Solids.Quartic3, d.circles) == 2
    chip = setdiff(big, bar(0.5; off = 1.8))                           # one oval, across the seam
    @test isvalid(chip) && genus(chip) == 0 && isapprox(volume(chip), 74.22819607033817; rtol = 1e-11)
    pts, tris = triangulate(chip; n = 128)
    @test isapprox(sum(t -> Solids._dot(pts[t[1]], Solids._cross(pts[t[2]], pts[t[3]])), tris) / 6, volume(chip); rtol = 1e-3)
    pipe = setdiff(big, cylinder((0, 0, -4), 1.6, 8))
    cross4 = setdiff(pipe ∪ bar(1.0), bar(0.8))                       # a four-way pipe cross
    @test isvalid(cross4) && genus(cross4) == 3
    m = mirror(translate(setdiff(big, bar(0.5; off = 1.0)), 1, 2, 3), P3.Plane(1, 1, 0, -2))
    @test isvalid(m) && volume(m) ≈ volume(setdiff(big, bar(0.5; off = 1.0)))
    @test isvalid(setdiff(m, box((-10, -10, -10), (10, 10, 3))))
    # equal radii, meeting axes: two ellipses crossing at singular points (Steinmetz)
    @test volume(big ∩ bar(2.0)) ≈ 128 / 3 && isvalid(big ∪ bar(2.0)) && volume(setdiff(big, bar(2.0))) ≈ 24π - 128 / 3
    @test_throws ArgumentError big ∪ bar(0.5; off = 1.5)               # touching at a point
    # random pairs at any angle: inclusion–exclusion
    g = LCG(0xc7c7)
    for _ in 1:12
        a, b = randcylpair(g)
        sa, sb = ours(a), ours(b)
        U, I, D = sa ∪ sb, sa ∩ sb, setdiff(sa, sb)
        A, B = volume(sa), volume(sb)
        @test isvalid(U) && isvalid(I) && isvalid(D)
        @test isapprox(volume(U) + volume(I), A + B; rtol = 1e-7) && isapprox(volume(D) + volume(I), A; rtol = 1e-7, atol = 1e-10)
    end
end

@testset "traced meets" begin
    X = P3.Line(P3.Point(0, 0, 0), P3.Point(1, 0, 0))
    # an oblique plane through a cone: the apex piece is π a b h / 3 (a, b semi-axes, h height)
    k = cone(2, 0, 3)
    top = setdiff(k, rotate(box((-4, -4, -4), (4, 4, 1.5)), P3.Line(P3.Point(0, 0, 1.5), P3.Point(1, 0, 1.5)), 0.4))
    @test isvalid(top) && isapprox(volume(top), 1.7784684425801818; rtol = 1e-10)
    @test any(C -> C isa Solids.Traced3, top.circles)
    # a plane parallel to the axis: a hyperbola (an open traced curve)
    @test isapprox(volume(k ∩ box((0.5, -5, -1), (5, 5, 5))), 3.4649374303135363; rtol = 1e-10)
    # a sphere and a cylinder off its center
    @test isapprox(volume(sphere((0, 0, 0), 2) ∩ cylinder((1, 0, -3), 0.8, 6)), 6.494620634246408; rtol = 1e-10)
    # a torus and a tilted plate (the reference integrates in torus coordinates)
    plate = torus(3, 1) ∩ rotate(box((-5, -5, -0.3), (5, 5, 0.3)), X, 0.3)
    @test isvalid(plate) && isapprox(volume(plate), 15.786852134125205; rtol = 1e-7)
    # random pairs of cylinders, cones, tori, spheres and boxes at any angles
    g = LCG(0xa11)
    for _ in 1:8
        a, b = randanypair(g)
        sa, sb = ours(a), ours(b)
        U, I, D = sa ∪ sb, sa ∩ sb, setdiff(sa, sb)
        A, B = volume(sa), volume(sb)
        @test isvalid(U) && isvalid(I) && isvalid(D)
        @test isapprox(volume(U) + volume(I), A + B; rtol = 1e-8) && isapprox(volume(D) + volume(I), A; rtol = 1e-8, atol = 1e-10)
    end
end

@testset "CAD configurations" begin
    B = box
    # coplanar, flush and coincident faces, as in feature-based modelling
    @test volume(B((0, 0, 0), (10, 10, 5)) ∪ B((5, 0, 0), (15, 10, 5))) ≈ 750
    @test volume(B((0, 0, 0), (10, 10, 5)) ∪ B((2, 2, 5), (8, 8, 9))) ≈ 644
    @test volume(setdiff(B((0, 0, 0), (10, 10, 5)), B((2, 2, 0), (8, 8, 5)))) ≈ 320
    @test volume(setdiff(B((0, 0, 0), (10, 10, 5)), B((2, 2, 3), (8, 8, 5)))) ≈ 428
    @test volume(B((0, 0, 0), (1, 1, 1)) ∪ B((1, 0, 0), (2, 1, 1))) ≈ 2
    @test volume(B((0, 0, 0), (3, 3, 3)) ∪ B((0, 0, 0), (3, 3, 3))) ≈ 27
    @test volume(setdiff(B((0, 0, 0), (10, 10, 5)), cylinder((5, 5, 0), 2, 5))) ≈ 500 - 20π
    @test volume(setdiff(B((0, 0, 0), (10, 10, 5)), cylinder((0, 5, -1), 2, 7))) ≈ 500 - 10π
    @test volume(cylinder((0, 0, 0), 3, 5) ∪ cylinder((0, 0, 5), 3, 5)) ≈ 90π
    @test volume(B((0, 0, 0), (10, 10, 2)) ∪ cylinder((8, 5, 2), 2, 3)) ≈ 200 + 12π
    @test volume(setdiff(B((0, 0, 0), (10, 10, 4)), sphere((5, 5, 4), 3))) ≈ 400 - 18π
    h = cylinder((5, 5, -1), 2, 7)
    @test volume(setdiff(setdiff(B((0, 0, 0), (10, 10, 5)), h), h)) ≈ 500 - 20π
    # a dome from an arc centered off the axis with a larger radius: a spindle torus, whose
    # quartic also holds the far sheet, which ray tests must not count (knob grip flutes)
    knob = revolve([segment2d((3, 0), (15, 0)), segment2d((15, 0), (15, 12)),
                    arc2d((3, 3), 15, atan(9, 12), π / 2 - atan(9, 12)), segment2d((3, 18), (3, 0))])
    flute(k) = cylinder((16.5cos(k * π / 4), 16.5sin(k * π / 4), 0), 2.5, 30)
    one = volume(knob) - volume(setdiff(knob, flute(0)))
    @test all(k -> volume(setdiff(knob, flute(k))) ≈ volume(knob) - one, 1:7)
    @test volume(setdiff(knob, reduce(∪, flute.(0:7)))) ≈ volume(knob) - 8one
    # results that touch themselves along an edge, a line or at a point are refused
    @test_throws ArgumentError B((0, 0, 0), (1, 1, 1)) ∪ B((1, 1, 0), (2, 2, 1))
    @test_throws ArgumentError setdiff(B((0, 0, 0), (10, 10, 5)), cylinder((2, 5, -1), 2, 7))
    @test_throws ArgumentError B((0, 0, 0), (10, 10, 2)) ∪ sphere((5, 5, 5), 3)
end

@testset "fillets and chamfers" begin
    spandrel(r, φ) = r^2 * (cot(φ / 2) - (π - φ) / 2)       # between a corner of angle φ and the fillet
    k = (10 - 3π) / (3 * (4 - π))                            # its centroid from a right corner, per radius
    b = box((0, 0, 0), (10, 10, 10))
    f = fillet(b, "+x|+y", 2)
    @test isvalid(f) && volume(f) ≈ 1000 - 10 * spandrel(2, π / 2)
    @test volume(chamfer(b, "+x|+y", 2)) ≈ 980
    @test_throws ArgumentError fillet(b, "+x|-x", 1)
    @test_throws "run off its faces" fillet(box((0, 0, 0), (20, 20, 10)), "+x|+z", 15)
    # where three edges rounded together meet, the ball touching all three faces: a box's
    # corner (the octant of the ball in the cube of side r there), and Steiner's formula for
    # whole parallel bodies (a box, a prism over a triangle: V(Q) + A(Q) r + M(Q) r² + 4πr³/3
    # for the body Q moved in by r, M half the edges' lengths times their exterior angles)
    bc = fillet(b, ["+x|+y", "+y|+z", "+x|+z"], 2.0)
    @test isvalid(bc) && volume(bc) ≈ 1000 - 3 * 8 * (4 - π) - (8 - π * 8 / 6) && count(f -> f.surface isa SphereSurface, bc.faces) == 1
    bb = box((0, 0, 0), (10, 8, 6))
    rb = fillet(bb, edgenames(bb), 1.0)
    @test isvalid(rb) && volume(rb) ≈ 8 * 6 * 4 + 2 * (8 * 6 + 6 * 4 + 8 * 4) + 18π + 4π / 3 && length(rb.faces) == 26
    # the same rounded in separate steps (in any order): the fillets overlap where an edge
    # runs into an earlier one, and the corner is the ball again
    for steps in ([["+x|+y"], ["+y|+z", "+x|+z"]], [["+y|+z", "+x|+z"], ["+x|+y"]], [["+x|+y"], ["+y|+z"], ["+x|+z"]])
        sc = foldl((x, es) -> fillet(x, es, 2.0), steps; init = b)
        @test isvalid(sc) && volume(sc) ≈ volume(bc) && count(f -> f.surface isa SphereSurface, sc.faces) == 1
    end
    # unequal radii, the larger first: the smaller ones go on round its rim (a torus at the
    # corner, by Pappus: the spandrel along the straight runs and round at 2 - k from the axis)
    ub = fillet(fillet(b, ["+x|+y"], 2.0), ["+y|+z", "+x|+z"], 1.0)
    @test isvalid(ub) && volume(ub) ≈ 1000 - 10 * (4 - π) - (1 - π / 4) * (16 + π / 2 * (2 - k)) && count(f -> f.surface isa TorusSurface, ub.faces) == 1
    nx = filter(e -> !occursin("x", e), edgenames(bb))
    r2 = fillet(fillet(bb, nx, 1.0), [e for e in edgenames(fillet(bb, nx, 1.0)) if occursin("x", e) && !occursin("fillet", e)], 1.0)
    @test isvalid(r2) && volume(r2) ≈ volume(rb) && count(f -> f.surface isa SphereSurface, r2.faces) == 8
    tri = [segment2d((0, 0), (12, 0)), segment2d((12, 0), (6, 6√3)), segment2d((6, 6√3), (0, 0))]
    tp = extrude(tri, 6.0)
    rt = fillet(tp, edgenames(tp), 1.0)
    a, h = 12 - 2√3, 4.0
    @test isvalid(rt) && count(f -> f.surface isa SphereSurface, rt.faces) == 6 &&
          volume(rt) ≈ √3 / 4 * a^2 * h + (√3 / 2 * a^2 + 3a * h) + (3π * a + 2π * h) / 2 + 4π / 3
    # a 60° edge of a triangular prism
    tri = prism([(0, 0), (10, 0), (5, 5sqrt(3))], 4)
    e60 = first(filter(n -> occursin("|", n) && !occursin("bottom", n) && !occursin("top", n), edgenames(tri)))
    @test volume(fillet(tri, e60, 1)) ≈ volume(tri) - 4 * spandrel(1, π / 3)
    # inside edges are filled
    m = Model()
    feature!(m, "Base", p -> box((0, 0, 0), (10, 10, 2)))
    feature!(m, "Wall", p -> box((0, 0, 0), (2, 10, 10)); op = :join)
    L = body(m)
    @test volume(fillet(L, "Base:+z|Wall:+x", 1)) ≈ volume(L) + 10 * spandrel(1, π / 2)
    @test volume(chamfer(L, "Base:+z|Wall:+x", 1)) ≈ volume(L) + 5
    # circular edges: rims of cylinders, holes and bosses (Pappus)
    c = cylinder((0, 0, 0), 5, 10)
    @test volume(fillet(c, "side|top", 1)) ≈ volume(c) - 2π * (5 - k) * spandrel(1, π / 2)
    m = Model()
    feature!(m, "Plate", p -> box((-10, -10, 0), (10, 10, 4)))
    feature!(m, "Hole", p -> cylinder((0, 0, -1), 3, 6); op = :cut)
    feature!(m, "Boss", p -> cylinder((5, 5, 4), 2, 3); op = :join)
    P = body(m)
    fh = fillet(P, ["Hole:side|Plate:+z", "Boss:side|Plate:+z"], 0.5)
    @test isvalid(fh) && volume(fh) ≈ volume(P) - 2π * (3 + 0.5k) * spandrel(0.5, π / 2) + 2π * (2 + 0.5k) * spandrel(0.5, π / 2)
    @test isvalid(fillet(P, ["Plate:+x|Plate:+y", "Plate:+x|Plate:+z", "Plate:+y|Plate:+z"], 1))
    # arcs of circles, and circles between any coaxial surfaces of revolution: the fillets
    # are tangent to both faces
    half = setdiff(cylinder((0, 0, 0), 5, 10), box((-6, -6, -1), (6, 0, 11)))
    @test volume(fillet(half, "side|top", 1)) ≈ volume(half) - π * (5 - k) * spandrel(1, π / 2)
    function tangent(s)
        d = Solids._directed(s)
        all(Solids._edgelist(s)) do e
            f1, f2 = s.faces[d[e]], s.faces[get(d, reverse(e), d[e])]
            (f1.name == "fillet") ⊻ (f2.name == "fillet") || return true
            all(p -> Solids._dot(Solids._normal_at(f1.surface, p), Solids._normal_at(f2.surface, p)) > 1 - 1e-9, Solids._samples(s, e, 16))
        end
    end
    knob = revolve([segment2d((3, 0), (15, 0)), segment2d((15, 0), (15, 12)), arc2d((3, 3), 15, atan(9, 12), π / 2 - atan(9, 12)), segment2d((3, 18), (3, 0))])
    for (s, e, r) in ((knob, "rev:2|rev:3", 1), (cone(5, 2, 6), "side|top", 0.5), (cone(5, 2, 6), "bottom|side", 0.5),
                      (box((-10, -10, -2), (10, 10, 0)) ∪ sphere((0, 0, 3), 5), "+z|south", 1),
                      (box((-12, -12, -2), (12, 12, 0)) ∪ torus(6, 2), "+z|outer", 0.5))
        f = fillet(s, e, r)
        @test isvalid(f) && tangent(f)
    end
    @test volume(fillet(knob, "rev:1|rev:2", 1)) ≈ volume(knob) - 2π * (15 - k) * spandrel(1, π / 2)
    # a tangent chain: straight edges running on into rounded corners, all the way round;
    # the section times the path, the corners by Pappus
    rr = fillet(box((0, 0, 0), (80, 50, 15)), ["+x|+y", "+y|-x", "-x|-y", "+x|-y"], 6)
    top = filter(n -> occursin("+z", n), edgenames(rr))
    path(c) = 2(80 - 12) + 2(50 - 12) + 2π * (6 - c)
    @test volume(chamfer(rr, top, 1)) ≈ volume(rr) - 0.5 * path(1 / 3)
    @test volume(fillet(rr, top, 1)) ≈ volume(rr) - spandrel(1, π / 2) * path(k)
    # an edge running into a wall is rounded exactly up to it (no notch in the wall)
    mw = Model()
    feature!(mw, "Base", p -> box((0, 0, 0), (20, 10, 2)))
    feature!(mw, "Wall", p -> box((0, 0, 0), (2, 10, 10)); op = :join)
    Lw = body(mw)
    @test volume(fillet(Lw, "Base:+z|Base:-y", 1)) ≈ volume(Lw) - 18 * spandrel(1, π / 2)
    # arcs running into the sides of flutes: rounded up to the flute walls (no flat ends)
    fluted = setdiff(knob, reduce(∪, [cylinder((16.5cos(j * π / 4), 16.5sin(j * π / 4), 0), 2.5, 30) for j in 0:7]))
    fr = fillet(fluted, "rev:1|rev:2", 0.8)
    arcs = sum(Solids._sweep(fluted, e) for e in edges(fluted, "rev:1|rev:2")) / 2π
    removed = volume(fluted) - volume(fr)
    @test isvalid(fr) && !any(f -> f.name == "fillet" && f.surface isa Solids.PlaneSurface, fr.faces)
    @test arcs < removed / (2π * (15 - 0.8k) * spandrel(0.8, π / 2)) < 1
    # in a model: the fillet modifies the body, keeping the other faces' names
    feature!(m, "Round", (p, m) -> fillet(body(m), "Hole:side|Plate:+z", 0.5); op = :modify)
    @test isempty(m.errors) && "Round:fillet" in facenames(body(m)) && "Hole:side" in facenames(body(m))
    @test volume(body(m)) ≈ volume(P) - 2π * (3 + 0.5k) * spandrel(0.5, π / 2)
    @test "Plate:+z|Round:fillet" in edgenames(body(m))
end

@testset "models" begin
    @test sort(facenames(box((0, 0, 0), (1, 2, 3)))) == ["+x", "+y", "+z", "-x", "-y", "-z"]
    @test sort(facenames(cone(2, 1, 3))) == ["bottom", "side", "top"] && sort(facenames(torus(3, 1))) == ["inner", "outer"]
    m = Model()
    param!(m, :w, 40)
    feature!(m, "Base", p -> box((0, 0, 0), (p.w, 20, 5)))
    feature!(m, "Hole", p -> cylinder((p.w / 4, 10, -1), 3, 7); op = :cut)
    # a boss on the top face, placed through its persistent name
    feature!(m, "Boss", (p, m) -> transform(cylinder(4, 6), placement(body(m), "Base:+z")); op = :join)
    b = body(m)
    @test isempty(m.errors) && isvalid(b) && volume(b) ≈ 4000 - 45π + 96π
    feature!(m, "Plane", p -> nothing)          # no geometry (a sketch, a work plane)
    @test isempty(m.errors) && length(bodies(m)) == 1 && volume(body(m)) ≈ volume(b)
    remove!(m, "Plane")
    @test "Hole:side" in facenames(b) && "Boss:top" in facenames(b) && length(faces(b, "Base:+z")) == 1
    # the top face keeps its name through the join (minus the boss's footprint)
    @test area(Solid(b.vertices, b.circles, faces(b, "Base:+z"))) ≈ 800 - 9π - 16π
    param!(m, :w, 60)
    @test volume(body(m)) ≈ 6000 - 45π + 96π
    # the boss stands on the centroid of the top face (a 60 × 20 rectangle less the hole)
    x̄ = (1200 * 30 - 9π * 15) / (1200 - 9π)
    @test all(isapprox.(Solids._move(placement(body(m), "Boss:top"), (0.0, 0.0, 0.0)), (x̄, 10, 11); atol = 1e-6))
    suppress!(m, "Hole")
    @test volume(body(m)) ≈ 6000 + 96π
    suppress!(m, "Hole", false)
    edit!(m, "Hole"; op = :join)
    @test volume(body(m)) ≈ 6000 + 9π * 2 + 96π
    feature!(m, "Bad", p -> box((0, 0, 0), (p.w, -1, 1)))         # fails: lo > hi
    @test haskey(m.errors, "Bad") && length(bodies(m)) == 1
    remove!(m, "Bad")
    @test isempty(m.errors)
    # placements follow faces of any orientation
    s = rotate(box((1, 2, 3), (4, 6, 8)), P3.Line(P3.Point(0, 0, 0), P3.Point(1, 1, 1)), 0.7)
    for nm in ("+x", "-x", "+y", "-y", "+z", "-z")
        M = placement(s, nm)
        f = only(faces(s, nm))
        z = Solids._sub(Solids._move(M, (0.0, 0.0, 1.0)), Solids._move(M, (0.0, 0.0, 0.0)))
        @test all(isapprox.(z, Solids._normal(f.surface.plane); atol = 1e-12))
    end
end

@testset "revolutions" begin
    frustum(r1, r2, h) = π * h * (r1^2 + r1 * r2 + r2^2) / 3
    k = cone(2, 1, 3)
    @test isvalid(k) && volume(k) ≈ frustum(2, 1, 3) && area(k) ≈ 5π + 3π * sqrt(10) && count(f -> surface(f) isa ConeSurface, faces(k)) == 1
    tip = cone(2, 0, 3)
    @test isvalid(tip) && volume(tip) ≈ 4π && area(tip) ≈ 4π + 2π * sqrt(13)
    t = torus(3, 1)
    @test isvalid(t) && volume(t) ≈ 6π^2 && area(t) ≈ 12π^2 && genus(t) == 1
    pts, tris = triangulate(t; n = 96)
    @test isapprox(sum(tr -> Solids._dot(pts[tr[1]], Solids._cross(pts[tr[2]], pts[tr[3]])), tris) / 6, 6π^2; rtol = 0.01)
    @test all(isapprox.(boundingbox(t)[2], (4, 4, 1); atol = 1e-3))
    # a profile with a fillet against Pappus: V = 2π x̄ A
    prof = [segment2d((1, 0), (3, 0)), segment2d((3, 0), (3, 3)), arc2d((2, 3), 1, 0, π / 2), segment2d((2, 4), (1, 4)), segment2d((1, 4), (1, 0))]
    Ac, xr = 1 - π / 4, 3 - (10 - 3π) / (12 - 3π)
    r = revolve(prof)
    @test isvalid(r) && volume(r) ≈ 2π * (16 - Ac * xr) && genus(r) == 1
    # partial revolutions: caps in the planes through the axis
    q = revolve(prof, π / 2)
    @test isvalid(q) && volume(q) ≈ volume(r) / 4
    @test volume(r ∩ box((0, 0, -1), (5, 5, 5))) ≈ volume(q)
    @test volume(revolve([circle2d((3, 0), 1)], 2π / 3)) ≈ 2π^2 && volume(revolve([segment2d((0, 0), (1, 0)), arc2d((0, 0), 1, 0, π / 2), segment2d((0, 1), (0, 0))], π)) ≈ π / 3
    # booleans: coaxial meets in parallels, planes through the axis in meridians
    @test volume(tip ∩ box((-3, -3, -1), (3, 3, 1.5))) ≈ frustum(2, 1, 1.5)
    @test volume(tip ∩ box((0, -3, -1), (3, 3, 4))) ≈ 2π                # cut through the apex
    @test volume(setdiff(cone(2, 1, 3), cylinder((0, 0, -1), 0.5, 5))) ≈ frustum(2, 1, 3) - 0.75π
    @test volume(sphere((0, 0, 0), 2) ∩ cone(0, 2, 2)) ≈ 16π / 3 * (1 - cos(π / 4))   # a spherical sector
    @test volume(t ∩ box((-5, -5, 0), (5, 5, 2))) ≈ 3π^2
    lens = 2 * acos(0.5) - sqrt(3) / 2
    @test volume(t ∪ torus(4, 1)) ≈ 14π^2 - 2π * 3.5 * lens
    @test volume(cone(2, 0, 2) ∩ cone(0, 2, 2)) ≈ 2π / 3
    L = P3.Line(P3.Point(0, 0, 0), P3.Point(1, 1, 0))
    @test volume(rotate(tip, L, 0.7) ∩ rotate(box((0, -3, -1), (3, 3, 4)), L, 0.7)) ≈ 2π
    @test_throws ArgumentError revolve([segment2d((-1, 0), (1, 0)), segment2d((1, 0), (1, 1)), segment2d((1, 1), (-1, 1)), segment2d((-1, 1), (-1, 0))])
    @test_throws ArgumentError revolve([circle2d((1, 0), 1)])           # a horn torus
    @test_throws ArgumentError t ∪ box((2, -1, -1), (4, 0, 1))         # planes tangent to the tube
    sk = Sketch2D.Sketch()
    p = [Sketch2D.point!(sk, x, y) for (x, y) in ((1, 0), (3, 0), (3, 4), (1, 4))]
    e = [Sketch2D.segment!(sk, p[i], p[mod1(i + 1, 4)]) for i in 1:4]
    Sketch2D.fillet!(sk, e[2], e[3]; radius = 1)
    @test volume(revolve(sk)) ≈ volume(r) && volume(revolve(sk, π)) ≈ volume(r) / 2
    # about other axes of the profile plane: the profile stays where it is
    rect = [segment2d((2, 0), (4, 0)), segment2d((4, 0), (4, 3)), segment2d((4, 3), (2, 3)), segment2d((2, 3), (2, 0))]
    a = revolve(rect; axis = ((0, 0), (0, 1)))
    @test volume(a) ≈ 36π && all(isapprox.(boundingbox(a)[1], (-4, -4, 0); atol = 1e-9))
    b = revolve(rect; axis = ((0, 0), (1, 0)))                       # the profile on the left: reversed
    @test isvalid(b) && volume(b) ≈ 18π && all(isapprox.(boundingbox(b)[1], (2, -3, -3); atol = 1e-9))
    c = revolve(rect; axis = ((1, 5), (0, -2)))
    @test volume(c) ≈ 24π && all(isapprox.(boundingbox(c)[2], (4, 3, 3); atol = 1e-9))
    h = revolve(rect, π / 2; axis = ((0, 0), (1, 0)))
    @test volume(h) ≈ 4.5π && boundingbox(h)[1][2] > -1e-9      # a quarter turn, to +y
    @test_throws ArgumentError revolve(rect; axis = ((3, 0), (0, 1)))   # through the profile
    @test volume(revolve(sk; axis = ((0, -1), (1, 0)))) > 0
end

@testset "NURBS surfaces and lofts" begin
    up(h) = P3.translation(0.0, 0.0, h)
    sq(a) = [segment2d((-a, -a), (a, -a)), segment2d((a, -a), (a, a)), segment2d((a, a), (-a, a)), segment2d((-a, a), (-a, -a))]
    rr(a, b, r) = [segment2d((-a + r, -b), (a - r, -b)), arc2d((a - r, -b + r), r, -π / 2, π / 2), segment2d((a, -b + r), (a, b - r)), arc2d((a - r, b - r), r, 0, π / 2),
                   segment2d((a - r, b), (-a + r, b)), arc2d((-a + r, b - r), r, π / 2, π / 2), segment2d((-a, b - r), (-a, -b + r)), arc2d((-a + r, -b + r), r, π, π / 2)]
    Ar(a, b, r) = 4a * b - (4 - π) * r^2
    prismoid(A1, Am, A2, h) = h / 6 * (A1 + 4Am + A2)       # exact for ruled sides between parallel planes
    L = loft([(sq(2), nothing), (sq(1), up(5))])
    @test isvalid(L) && volume(L) ≈ prismoid(16, 9, 4, 5) && sort(unique(facenames(L))) == ["end", "side:1", "side:2", "side:3", "side:4", "start"]
    @test count(f -> f.surface isa NurbsSurface, L.faces) == 4
    # whole circles (a frustum, an oblique cylinder): exact
    F = loft([([circle2d((0, 0), 3)], nothing), ([circle2d((0, 0), 1)], up(6))])
    @test isvalid(F) && volume(F) ≈ π * 6 / 3 * 13 && area(F) ≈ π * 4 * sqrt(40) + 10π
    @test volume(loft([([circle2d((0, 0), 2)], nothing), ([circle2d((3, 1), 2)], up(4))])) ≈ 16π
    R = loft([(rr(4, 3, 1), nothing), (rr(2, 1.5, 0.5), up(6))])
    @test isvalid(R) && volume(R) ≈ prismoid(Ar(4, 3, 1), Ar(3, 2.25, 0.75), Ar(2, 1.5, 0.5), 6)
    # turned 45°: the sides twist (the mid section a square of the halfway corners)
    T = loft([(sq(2), nothing), (sq(2), up(5) * P3.rotation(P3.Line(P3.Point(0, 0, 0), P3.Point(0, 0, 1)), π / 4))])
    @test isvalid(T) && volume(T) ≈ prismoid(16, 16cos(π / 8)^2, 16, 5)
    # the second profile turning the other way, starting elsewhere: matched
    @test volume(loft([(sq(2), nothing), (circshift(reverse([segment2d(p.b, p.a) for p in sq(1)]), 2), up(5))])) ≈ prismoid(16, 9, 4, 5)
    # booleans, transforms, meshes and STEP
    @test volume(setdiff(R, box((-10, -10, -1), (0, 10, 10)))) ≈ volume(R) / 2
    @test volume(R ∪ box((-1, -1, 5), (1, 1, 8))) ≈ volume(R) + 8
    drilled = setdiff(R, translate(rotate(cylinder((0, 0, -10), 0.5, 20.0), P3.Line(P3.Point(0, 0, 0), P3.Point(1, 0, 0)), π / 2), 0, 0, 3))
    pts, tris = triangulate(drilled; n = 512)
    @test isvalid(drilled) && isapprox(volume(drilled), sum(Solids._dot(pts[i], Solids._cross(pts[j], pts[k])) for (i, j, k) in tris) / 6; rtol = 1e-4)
    @test volume(mirror(R, P3.Plane(1, 0, 0, -5))) ≈ volume(R) && volume(rotate(R, P3.Line(P3.Point(0, 0, 0), P3.Point(1, 1, 0)), 0.7)) ≈ volume(R)
    st = sprint(io -> write_step(io, ["R" => R]))
    @test count("RATIONAL_B_SPLINE_SURFACE", st) == 8
    # different pieces: split at each other's corners (a circle aimed at the square's first)
    for (a, b) in ((([circle2d((0, 0), 2)], nothing), (sq(2), up(5))),
                   (([segment2d((0, 0), (4, 0)), segment2d((4, 0), (2, 3)), segment2d((2, 3), (0, 0))], nothing), (sq(1), up(4))))
        X = loft([a, b])
        pts, tris = triangulate(X; n = 512)
        @test isvalid(X) && isapprox(volume(X), sum(Solids._dot(pts[i], Solids._cross(pts[j], pts[k])) for (i, j, k) in tris) / 6; rtol = 1e-5)
    end
    @test_throws "two profiles or more" loft([(sq(2), nothing)])
    # a circle first starts toward the other profile's first corner: the same solid either way
    rect = [segment2d((-25, -12), (25, -12)), segment2d((25, -12), (25, 12)), segment2d((25, 12), (-25, 12)), segment2d((-25, 12), (-25, -12))]
    rr = loft([([circle2d((0, 0), 20)], nothing), (rect, up(40))])
    tr = loft([(rect, nothing), ([circle2d((0, 0), 20)], up(40))])
    @test sort([round.((v[1], v[2]); digits = 9) for v in rr.vertices]) == sort([round.((v[1], v[2]); digits = 9) for v in tr.vertices])
    @test isapprox(volume(rr), volume(tr); rtol = 1e-5)
    # guides: points joined exactly; a quarter turn between circles makes a hyperboloid
    cs = [(25.0, -12.0), (25.0, 12.0), (-25.0, 12.0), (-25.0, -12.0)]
    oncircle(c) = (θ = atan(c[2], c[1]); (20cos(θ), 20sin(θ), 0.0))
    gd = loft([([circle2d((0, 0), 20)], nothing), (rect, up(40))]; guides = [[oncircle(c), (c[1], c[2], 40.0)] for c in cs])
    along = [(gd.vertices[e.a], gd.vertices[e.b]) for f in gd.faces for l in f.loops for e in l if e.k == 0 && abs(gd.vertices[e.a][3] - gd.vertices[e.b][3]) > 1]
    @test isvalid(gd) && length(along) == 8 && all(((a, b),) -> abs(mod(atan(b[2], b[1]) - atan(a[2], a[1]) + π, 2π) - π) < 1e-9, along)
    hyp = loft([([circle2d((0, 0), 10)], nothing), ([circle2d((0, 0), 10)], up(30))]; guides = [[(10.0, 0.0, 0.0), (0.0, 10.0, 30.0)]])
    @test isvalid(hyp) && volume(hyp) ≈ 2000π
    # a loft's edges from cap to cap: the tube cut off by the caps' planes (a prism's
    # corner exactly; all four of a twisted tower's)
    prism = loft([(sq(1), nothing), (sq(1), up(3))])
    @test volume(prism) - volume(fillet(prism, "side:1|side:2", 0.2)) ≈ 0.04 * (4 - π) / 4 * 3
    twisted = loft([(sq(2), nothing), (sq(1.2), up(6))]; guides = [[(-2.0, -2.0, 0.0), (1.2, -1.2, 6.0)]])
    corners = fillet(twisted, ["side:1|side:2", "side:2|side:3", "side:3|side:4", "side:1|side:4"], 0.2)
    @test isvalid(corners) && count(f -> f.name == "fillet", corners.faces) == 4 && volume(corners) < volume(twisted)
    # (meshes keep to the tubes up to their ends, which planes cut aslant)
    pts, tris, fi = facetriangles(corners; n = 96, tol = 0.001)
    tubes = [k for (k, f) in enumerate(corners.faces) if f.name == "fillet"]
    @test maximum(abs(Solids._sdist(corners.faces[fi[i]].surface, Solids._mul(Solids._add(Solids._add(pts[t[1]], pts[t[2]]), pts[t[3]]), 1 / 3)))
                  for (i, t) in enumerate(tris) if fi[i] in tubes) < 0.003
    # (where its faces meet smoothly at one end, the fillet narrows to nothing there)
    rt = loft([([circle2d((0, 0), 2)], nothing), ([segment2d((-2.5, -1.2), (2.5, -1.2)), segment2d((2.5, -1.2), (2.5, 1.2)), segment2d((2.5, 1.2), (-2.5, 1.2)), segment2d((-2.5, 1.2), (-2.5, -1.2))], up(4))])
    @test isvalid(fillet(rt, "side:1|side:2", 0.2))
    # holes: lofted on their own, the caps with holes (a tube; outer minus hole)
    tube = loft([([circle2d((0, 0), 20)], nothing, [[circle2d((0, 0), 10)]]), ([circle2d((0, 0), 20)], up(40), [[circle2d((0, 0), 10)]])])
    @test isvalid(tube) && volume(tube) ≈ π * 300 * 40 && count(f -> startswith(f.name, "hole1:side"), tube.faces) == 2
    cwsq(a) = reverse([segment2d(p.b, p.a) for p in sq(a)])
    holed = loft([(sq(20), nothing, [[circle2d((0, 0), 8)]]), ([circle2d((0, 0), 22)], up(40), [cwsq(6)])])
    @test isvalid(holed) && volume(holed) ≈ volume(loft([(sq(20), nothing), ([circle2d((0, 0), 22)], up(40))])) - volume(loft([([circle2d((0, 0), 8)], nothing), (sq(6), up(40))]))
    @test_throws "same number of holes" loft([(sq(20), nothing, [[circle2d((0, 0), 8)]]), (sq(20), up(40))])
    # rails: one scales whole sections (a solid of revolution with the rail as its outline)
    rail = [(:arc, (-10.0, 0.0, 15.0), (0.0, -1.0, 0.0), (10.0, 0.0, 0.0), acos(0.28))]
    bowl = loft([([circle2d((0, 0), 10)], nothing), ([circle2d((0, 0), 10)], up(30))]; rails = [rail])
    xr(z) = -10 + sqrt(625 - (z - 15)^2)
    Sb = [f.surface for f in bowl.faces if f.surface isa NurbsSurface]
    @test isvalid(bowl) && isapprox(volume(bowl), π * sum(xr(z)^2 for z in range(0, 30; length = 3001)[1:end-1] .+ 0.005) * 0.01; rtol = 1e-4)
    @test all(z -> all(φ -> minimum(T -> abs(Solids._sdist(T, (xr(z) * cos(φ), xr(z) * sin(φ), z))), Sb) < 1e-5, (0.0, 2.0, π)), (7.5, 15.0, 22.5))
    lo, hi = boundingbox(bowl)     # (the sides bulge beyond the edges)
    @test isapprox(hi[1], 15; atol = 1e-6) && isapprox(hi[2], 15; atol = 0.1) && isapprox(lo[2], -15; atol = 0.1)
    straight = [(:line, (-10.0, 0.0, 0.0), (-10.0, 0.0, 40.0))]
    two = loft([(sq(10), nothing), (sq(10), up(40))]; rails = [[(:arc, (-38.0, 0.0, 20.0), (0.0, -1.0, 0.0), (10.0, 0.0, 0.0), 2asin(20 / 52))], straight])
    S2 = [f.surface for f in two.faces if f.surface isa NurbsSurface]
    @test isvalid(two) && all(p -> minimum(T -> abs(Solids._sdist(T, p)), S2) < 1e-6, ((14.0, 0.0, 20.0), (-10.0, 0.0, 20.0)))
    cut = box((-20, -20, 15), (20, 20, 25))
    @test isvalid(setdiff(two, cut)) && volume(setdiff(two, cut)) + volume(intersect(two, cut)) ≈ volume(two)
    @test_throws "rail 1 doesn't meet profile 2" loft([(sq(10), nothing), (sq(10), up(40))]; rails = [[(:line, (10.0, 0.0, 0.0), (10.0, 0.0, 20.0))]])
    @test_throws "rail 1 doesn't meet profile 1 on its outline" loft([(sq(10), nothing), (sq(10), up(40))]; rails = [[(:line, (30.0, 0.0, 0.0), (30.0, 0.0, 40.0))]])
    @test_throws "isn't on profile 1" loft([([circle2d((0, 0), 10)], nothing), ([circle2d((0, 0), 10)], up(30))]; guides = [[(10.0, 1.0, 0.0), (0.0, 10.0, 30.0)]])
    @test_throws "same order" loft([([circle2d((0, 0), 20)], nothing), (rect, up(40))];
                                   guides = [[oncircle(cs[1]), (25.0, -12.0, 40.0)], [oncircle(cs[2]), (-25.0, 12.0, 40.0)], [oncircle(cs[3]), (25.0, 12.0, 40.0)]])
    # smooth through three circles: a surface of revolution whose radius is the quadratic
    # through 2, 3, 1 (2 + 5v − 6v², z = 10v), passing through the middle circle
    vase = loft([([circle2d((0, 0), 2)], nothing), ([circle2d((0, 0), 3)], up(5)), ([circle2d((0, 0), 1)], up(10))])
    @test isvalid(vase) && volume(vase) ≈ 10π * (4 + 10 + 1 / 3 - 15 + 36 / 5)
    # a boss on a loft's side: the closed edge where they cross is rounded (the spine where
    # the cylinder's offset meets the patch's, implicitly)
    pot = union(vase, cylinder(0.6, 5.0; at = up(5) * Solids._framemotor((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, -1.0))))
    rounded = fillet(pot, "side|side:1", 0.2)
    @test isvalid(rounded) && count(f -> f.name == "fillet", rounded.faces) == 2 && volume(rounded) > volume(pot)
    @test volume(fillet(pot, "side|side:1", 0.3)) > volume(rounded)
    @test occursin("RATIONAL_B_SPLINE_SURFACE", sprint(io -> write_step(io, ["r" => rounded])))
    # a loft's rim: the smooth closed chain of edges between the cap and the side patches
    # rounded at once (naming its other edges too is the same)
    top = fillet(vase, "end|side:1", 0.2)
    @test isvalid(top) && count(f -> f.name == "fillet", top.faces) == 2 && volume(top) < volume(vase)
    @test volume(fillet(vase, ["end|side:1", "end|side:2"], 0.2)) ≈ volume(top)
    both = fillet(top, "side:1|start", 0.3)
    @test isvalid(both) && count(f -> f.name == "fillet", both.faces) == 4 && volume(both) < volume(top)
    # an edge of a cap from corner to corner, cut off by the sides (curved faces) where it ends:
    # a frustum's as the same frustum's of planes (the side planes through its edges), and
    # its mesh closes round the tube's ends
    fz = loft([(sq(20), nothing), (sq(12), up(60))])
    pf = box((-30, -30, 0), (30, 30, 60))
    for (n, q) in (((0.0, -60.0, 8.0), (0.0, -20.0, 0.0)), ((60.0, 0.0, 8.0), (20.0, 0.0, 0.0)), ((0.0, 60.0, 8.0), (0.0, 20.0, 0.0)), ((-60.0, 0.0, 8.0), (-20.0, 0.0, 0.0)))
        pf = setdiff(pf, Solids._halfsolid(Solids.PlaneSurface(Solids._plane(Solids._unit(n), q)), 200.0))
    end
    pf = Solid(pf.vertices, pf.circles, [Face(f.surface, f.loops, Solids._normal_at(f.surface, pf.vertices[f.loops[1][1].a])[2] < -0.9 ? "s1" : f.name == "+z" ? "top" : "o$i") for (i, f) in enumerate(pf.faces)])
    ef = fillet(fz, "end|side:1", 2.0)
    pts, tris = triangulate(ef; n = 256)
    @test isvalid(ef) && volume(fz) - volume(ef) ≈ volume(pf) - volume(fillet(pf, "s1|top", 2.0)) &&
          isapprox(volume(ef), sum(Solids._dot(pts[i], Solids._cross(pts[j], pts[k])) for (i, j, k) in tris) / 6; rtol = 2e-6)
    et = fillet(twisted, "end|side:1", 0.2)
    @test isvalid(et) && count(f -> f.name == "fillet", et.faces) == 1 && volume(et) < volume(twisted)
    @test_throws "runs into a fillet" fillet(ef, "end|side:2", 2.0)
    # edges of a cap meeting at corners, rounded together: mitred where the tubes meet (from
    # where both touch the cap), the deeper one cut off below by the other's side; as the same
    # frusta of planes (their fillets overlapping), square and oblong (unequal slopes)
    function planefrustum(a0, b0, a1, b1, h)
        q = box((-50, -50, 0), (50, 50, h))
        for (n, o) in (((0.0, -h, b0 - b1), (0.0, -b0, 0.0)), ((h, 0.0, a0 - a1), (a0, 0.0, 0.0)), ((0.0, h, b0 - b1), (0.0, b0, 0.0)), ((-h, 0.0, a0 - a1), (-a0, 0.0, 0.0)))
            q = setdiff(q, Solids._halfsolid(Solids.PlaneSurface(Solids._plane(Solids._unit(n), o)), 400.0))
        end
        nm(f) = (n = Solids._normal_at(f.surface, q.vertices[f.loops[1][1].a]); n[3] > 0.99 ? "top" : n[3] < -0.99 ? "bottom" : n[2] < -0.5 ? "s1" : n[1] > 0.5 ? "s2" : n[2] > 0.5 ? "s3" : "s4")
        Solid(q.vertices, q.circles, [Face(f.surface, f.loops, nm(f)) for f in q.faces])
    end
    rc(a, b) = [segment2d((-a, -b), (a, -b)), segment2d((a, -b), (a, b)), segment2d((a, b), (-a, b)), segment2d((-a, b), (-a, -b))]
    for (a0, b0, a1, b1, k) in ((20.0, 20.0, 12.0, 12.0, 2), (20.0, 20.0, 12.0, 12.0, 4), (20.0, 15.0, 12.0, 5.0, 2))
        gd = [[(x * a0, y * b0, 0.0), (x * a1, y * b1, 60.0)] for (x, y) in ((-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0))]
        lz = loft([(rc(a0, b0), nothing), (rc(a1, b1), up(60))]; guides = gd)
        cz = fillet(lz, ["end|side:$i" for i in 1:k], 2.0)
        q = planefrustum(a0, b0, a1, b1, 60.0)
        @test isvalid(cz) && count(f -> f.name == "fillet", cz.faces) == k &&
              isapprox(volume(lz) - volume(cz), volume(q) - volume(fillet(q, ["s$i|top" for i in 1:k], 2.0)); rtol = 1e-7)
    end
    tb = fillet(twisted, ["side:$k|start" for k in 1:4], 0.2)
    @test isvalid(tb) && count(f -> f.name == "fillet", tb.faces) == 4
    @test_throws "three edges" fillet(fz, ["end|side:1", "end|side:2", "side:1|side:2"], 2.0)
    # a rim along fillets of the edges up the sides (rounded first): the ball rolls over
    # their tubes too, round the corners; a square's by Pappus (the spandrel r²(1 - π/4) along
    # the straight runs, and swept round each corner at 2 - k r from its axis)
    pz = loft([(sq(20), nothing), (sq(20), up(60))])
    vz = fillet(pz, ["side:1|side:2", "side:2|side:3", "side:3|side:4", "side:1|side:4"], 2.0)
    rz = fillet(vz, "end|side:1", 1.0)
    @test isvalid(rz) && count(f -> f.name == "fillet", rz.faces) == 12 &&
          isapprox(volume(vz) - volume(rz), (1 - π / 4) * (4 * 36 + 2π * (2 - (10 - 3π) / (3 * (4 - π)))); rtol = 2e-4)
    vt = fillet(twisted, ["side:1|side:2", "side:2|side:3", "side:3|side:4", "side:1|side:4"], 0.2)
    rt = fillet(vt, "end|side:1", 0.1)
    @test isvalid(rt) && count(f -> f.name == "fillet", rt.faces) == 12 && 0 < volume(vt) - volume(rt) < 2 * 0.1^2 * 4 * 2.4
    # rims bevelled by a ring lofted round them: a cylinder's exactly (Pappus: the section
    # d²/2 at radius 2 - d/3), the vase's top to the chord tolerance (its section by its
    # meridian: the cap, the curve and the chord), a rim that starts partway round its loop
    cyl = loft([([circle2d((0, 0), 2)], nothing), ([circle2d((0, 0), 2)], up(5))])
    cc = chamfer(cyl, "end|side:1", 0.3)
    @test isvalid(cc) && isapprox(volume(cyl) - volume(cc), 0.3^2 / 2 * 2π * (2 - 0.3 / 3); rtol = 1e-6) && count(f -> f.name == "chamfer", cc.faces) == 2
    cv = chamfer(vase, "end|side:1", 0.2)
    @test isvalid(cv) && isapprox(volume(vase) - volume(cv), 0.1007428288833; rtol = 1e-4)
    rounded = [segment2d((-2, -2), (2, -2)), arc2d((2, -1), 1, -π / 2, π / 2), segment2d((3, -1), (3, 1)), arc2d((2, 1), 1, 0, π / 2),
               segment2d((2, 2), (-2, 2)), arc2d((-2, 1), 1, π / 2, π / 2), segment2d((-3, 1), (-3, -1)), arc2d((-2, -1), 1, π, π / 2)]
    soap = loft([(rounded, nothing), ([circle2d((0, 0), 2)], up(4))])
    cs = chamfer(soap, "side:1|start", 0.3)
    @test isvalid(cs) && 0 < volume(soap) - volume(cs) < 0.3^2 / 2 * (12 + 2π)
    # pieces of different kinds or angles meeting smoothly: the sides cubics by arc length,
    # meeting tangentially at the seams (a ball rolls round the rims); circles alone stay
    # exact quadratics
    sf = [f.surface for f in soap.faces if f.surface isa NurbsSurface]
    crease = maximum(begin
        x = Solids._npoint(A, 1.0, v)
        Solids._norm(Solids._sub(Solids._normal_at(A, x), Solids._normal_at(B, x)))
    end for A in sf, B in sf for v in (0.1, 0.5, 0.9) if A !== B && Solids._norm(Solids._sub(Solids._npoint(A, 1.0, v), Solids._npoint(B, 0.0, v))) < 1e-9)
    @test all(S -> S.pu == 3, sf) && crease < 1e-7 && all(f -> f.surface.pu == 2, filter(f -> f.surface isa NurbsSurface, vase.faces))
    for e in ("side:1|start", "end|side:1")
        rs = fillet(soap, e, 0.3)
        pts, tris = triangulate(rs; n = 256)
        @test isvalid(rs) && 0 < volume(soap) - volume(rs) < 0.3^2 * (12 + 2π) &&
              isapprox(volume(rs), sum(Solids._dot(pts[i], Solids._cross(pts[j], pts[k])) for (i, j, k) in tris) / 6; rtol = 5e-4)
    end
    # straight up from a rounded rectangle: its rims by Pappus (the spandrel along the straight
    # runs and round the corners at 1 - k r from their axes)
    rp = loft([(rounded, nothing), (rounded, up(4))])
    kk = (10 - 3π) / (3 * (4 - π))
    @test isapprox(volume(rp) - volume(fillet(rp, "end|side:1", 0.3)), 0.09 * (1 - π / 4) * (12 + 2π * (1 - 0.3kk)); rtol = 1e-4)
    # chamfers along a loft's edges from cap to cap: a prism's exactly (its sides flat), a
    # twisted loft's by one face; none where the faces meet smoothly
    lp = loft([(sq(2), nothing), (sq(2), up(6))])
    @test volume(setdiff(lp, box((1, 1, -1), (3, 3, 7)))) ≈ 96 - 6     # (rays through flat patches)
    cp = chamfer(lp, "side:1|side:2", 0.5)
    @test isvalid(cp) && volume(cp) ≈ 96 - 0.5^2 / 2 * 6 && count(f -> f.name == "chamfer", cp.faces) == 1
    ct = chamfer(twisted, "side:1|side:2", 0.2)
    @test isvalid(ct) && count(f -> f.name == "chamfer", ct.faces) == 1 && 0 < volume(twisted) - volume(ct) < 0.2^2 / 2 * 7
    # an edge of a cap between corners, cut off by the sides: a frustum's flat sides, as the
    # chamfer's plane cuts it
    fr = loft([(sq(2), nothing), (sq(1.2), up(6))])
    cf = chamfer(fr, "end|side:1", 0.2)
    A, B = (0.0, -1.0, 6.0), Solids._add((0.0, -1.2, 6.0), Solids._mul(Solids._unit((0.0, -0.8, -6.0)), 0.2))
    X = Solids._unit(Solids._sub(B, A))
    cut = transform(box((-9, -9, 0), (9, 9, 9)), Solids._framemotor(A, X, (1.0, 0.0, 0.0)))
    @test isvalid(cf) && volume(fr) - volume(cf) ≈ volume(intersect(fr, cut))
    # inside edges filled: an L's along its length (cut off by the caps, which grow), a boss's
    # rim on a plate (Pappus: d²/2 at radius 2 + d/3)
    pl(ps) = [segment2d(ps[i], ps[mod1(i + 1, length(ps))]) for i in eachindex(ps)]
    Lp = pl([(0.0, 0.0), (4.0, 0.0), (4.0, 1.0), (1.0, 1.0), (1.0, 4.0), (0.0, 4.0)])
    Ls = loft([(Lp, nothing), (Lp, up(5))])
    cL = chamfer(Ls, "side:3|side:4", 0.3)
    @test isvalid(cL) && volume(cL) - volume(Ls) ≈ 0.3^2 / 2 * 5 && count(f -> f.name == "chamfer", cL.faces) == 1 &&
          count(f -> f.name in ("start", "end"), cL.faces) == 2
    pb = box((-5, -5, -1), (5, 5, 0)) ∪ loft([([circle2d((0, 0), 2)], up(-0.5)), ([circle2d((0, 0), 2)], up(3))])
    cb = chamfer(pb, "+z|side:1", 0.3)
    @test isvalid(cb) && isapprox(volume(cb) - volume(pb), 0.3^2 / 2 * 2π * (2 + 0.3 / 3); rtol = 1e-6)
    duct = loft([([circle2d((0, 0), 2)], nothing), (sq(2), up(4))])
    @test_throws "almost smoothly" chamfer(duct, "side:1|side:2", 0.2)
    # hollow lofts: the sides moved in exactly (offset patches), the seams moved with them
    # where the patches meet smoothly; the vase's inside a solid of revolution (by its profile)
    pot2 = hollow(vase, 0.2; open = ["end"])
    rz(z) = 2 + 0.5z - 0.06z^2
    rzp(z) = 0.5 - 0.12z
    Rin(z) = rz(z) - 0.2 / sqrt(1 + rzp(z)^2)
    Zin(z) = z + 0.2rzp(z) / sqrt(1 + rzp(z)^2)
    Vin = sum(begin
        a, b = Zin(z), Zin(z + 0.0005)
        lo, hi = max(min(a, b), 0.2), min(max(a, b), 10.0)
        hi > lo ? π * Rin(z + 0.00025)^2 * (hi - lo) : 0.0
    end for z in range(-1.0, 11.0; length = 24001)[1:end-1])
    @test isvalid(pot2) && isapprox(volume(pot2), volume(vase) - Vin; rtol = 1e-6)
    tw = hollow(twisted, 0.2; open = ["end"])
    pts, tris = triangulate(tw; n = 256)
    @test isvalid(tw) && isapprox(volume(tw), sum(Solids._dot(pts[i], Solids._cross(pts[j], pts[k])) for (i, j, k) in tris) / 6; rtol = 2e-3)
    st = sprint(io -> write_step(io, ["p" => pot2]))
    @test occursin("B_SPLINE_SURFACE_WITH_KNOTS('',3,3", st) && !occursin("OFFSET_SURFACE", st)
    S = first(f.surface for f in vase.faces if f.surface isa NurbsSurface)
    @test maximum(abs(Solids._sdist(S, (3cos(t), 3sin(t), 5.0))) for t in range(0.1, π - 0.1; length = 9)) < 1e-12
    # four mixed sections: the edges along the loft are curves (shared by the patches)
    mixed = loft([(sq(2), nothing), ([circle2d((0, 0), 2.5)], up(4)), (sq(1.5), up(8)), ([circle2d((1, 0), 1)], up(12))])
    pts, tris = triangulate(mixed; n = 512)
    @test isvalid(mixed) && any(C -> C isa Solids.Nurbs3, mixed.circles) &&
          isapprox(volume(mixed), sum(Solids._dot(pts[i], Solids._cross(pts[j], pts[k])) for (i, j, k) in tris) / 6; rtol = 1e-3)
    # cut across the patches, and along their seams (in the plane of the cut)
    V(v) = 10π * (4v + 10v^2 + v^3 / 3 - 15v^4 + 36 / 5 * v^5)
    @test volume(setdiff(vase, box((-5, -5, 6), (5, 5, 20)))) ≈ V(0.6)
    half = setdiff(vase, box((-5, -5, 6), (5, 0, 20)))
    @test isvalid(half) && volume(half) ≈ (V(0.6) + V(1)) / 2
    @test volume(setdiff(loft([([circle2d((0, 0), 3)], nothing), ([circle2d((0, 0), 1)], up(6))]), box((-5, -5, -1), (5, 0, 20)))) ≈ 13π
    for b in (box((-5, -5, 6), (5, 0, 20)), box((-5, -5, -1), (5, 0.3, 20)))
        d, i = setdiff(mixed, b), intersect(mixed, b)
        @test isvalid(d) && isvalid(i) && volume(d) + volume(i) ≈ volume(mixed)
    end
    step = sprint(io -> write_step(io, ["v" => vase, "h" => half]))
    @test count("RATIONAL_B_SPLINE_SURFACE", step) == 4 && occursin("RATIONAL_B_SPLINE_CURVE", step)
end

@testset "sweeps" begin
    sq = [segment2d((-1, -1), (1, -1)), segment2d((1, -1), (1, 1)), segment2d((1, 1), (-1, 1)), segment2d((-1, 1), (-1, -1))]
    ring = [circle2d((0, 0), 1)]
    s = sweep(sq, [(:line, (0, 0, 0), (0, 0, 10))])
    @test isvalid(s) && volume(s) ≈ 40 && sort(unique(facenames(s))) == ["end", "side:1", "side:2", "side:3", "side:4", "start"]
    # along lines and arcs that join smoothly (Pappus: area times the centroid's path)
    s = sweep(ring, [(:line, (0, 0, 0), (0, 0, 10)), (:arc, (5, 0, 10), (0, 1, 0), (0, 0, 10), π / 2), (:line, (5, 0, 15), (15, 0, 15))])
    @test isvalid(s) && volume(s) ≈ π * (20 + 5π / 2)
    holed = [segment2d((-2, -2), (2, -2)), segment2d((2, -2), (2, 2)), arc2d((0, 2), 2, 0, π), segment2d((-2, 2), (-2, -2))]
    A = 16 + 2π - π / 4
    s = sweep(holed, [(:line, (0, 0, 0), (0, 0, 10)), (:arc, (8, 0, 10), (0, 1, 0), (0, 0, 10), π / 2)]; holes = [[circle2d((0, 0), 0.5)]])
    @test isvalid(s) && volume(s) ≈ A * 10 + A * π / 2 * 8
    # leaving the profile's plane on its back: mirrored
    @test volume(sweep(sq, [(:arc, (5, 0, 0), (0, -1, 0), (0, 0, 0), π / 2)])) ≈ 4 * 5 * π / 2
    # mitred corners between lines (the volume is the area times the path's length), and a
    # closed path
    d = (cos(π / 3), 0.0, sin(π / 3))
    s = sweep(sq, [(:line, (0, 0, 0), (0, 0, 10)), (:line, (0, 0, 10), (10d[1], 0.0, 10 + 10d[3]))])
    @test isvalid(s) && volume(s) ≈ 80
    s = sweep(sq, [(:line, (0, 0, 0), (0, 0, 10)), (:line, (0, 0, 10), (10, 0, 10)), (:line, (10, 0, 10), (10, 0, 0)), (:line, (10, 0, 0), (0, 0, 0))])
    @test isvalid(s) && volume(s) ≈ 160 && !("start" in facenames(s))
    @test_throws "start on the profile's plane" sweep(sq, [(:line, (0, 0, 1), (0, 0, 10))])
    @test_throws "right angles" sweep(sq, [(:line, (0, 0, 0), (0, 5, 10))])
    @test_throws "join end to end" sweep(sq, [(:line, (0, 0, 0), (0, 0, 10)), (:line, (0, 0, 11), (0, 0, 20))])
    @test_throws "too tightly" sweep(sq, [(:arc, (0.5, 0, 0), (0, 1, 0), (0, 0, 0), π / 2)])
    @test_throws "smoothly into and out of arcs" sweep(ring, [(:line, (0, 0, 0), (0, 0, 10)), (:arc, (5, 0, 10), (0, 0, 1), (0, 0, 10), π / 2)])
end

@testset "fillets where curved faces cross" begin
    xaxis = P3.Line(P3.Point(0, 0, 0), P3.Point(1, 0, 0))
    vcyl(r, h) = cylinder((0, 0, -h / 2), r, h)
    hcyl(r, h, dx = 0.0) = translate(rotate(vcyl(r, h), xaxis, π / 2), dx, 0, 0)
    # the volume a fillet adds or removes, as a fine mesh has it
    function meshvol(s)
        pts, tris = triangulate(s; n = 512)
        sum(Solids._dot(pts[i], Solids._cross(pts[j], pts[k])) for (i, j, k) in tris) / 6
    end
    for (body, r, adds) in ((vcyl(10, 60) ∪ hcyl(6, 60), 2.0, true),            # a T: inside corners, filled
                            (vcyl(10, 60) ∪ hcyl(6, 60, 2.5), 1.5, true),       # skew axes
                            (setdiff(vcyl(10, 60), hcyl(4, 60)), 1.5, false))   # a cross hole: outside edges, cut
        f = fillet(body, "side|side", r)
        @test isvalid(f) && count(x -> x.name == "fillet", f.faces) == 4
        Δ = volume(f) - volume(body)
        @test (Δ > 0) == adds && isapprox(Δ, meshvol(f) - meshvol(body); rtol = 0.01)
        @test area(f) < area(body)
    end
    # booleans through the fillet's tube: halved (the T is symmetric), drilled, joined
    T = fillet(vcyl(10, 60) ∪ hcyl(6, 60), "side|side", 2.0)
    half = setdiff(T, box((-40, -40, -40), (0, 40, 40)))
    @test isvalid(half) && volume(half) ≈ volume(T) / 2
    @test any(f -> f.name == "fillet", half.faces)
    drilled = setdiff(T, cylinder((7.0, 6.5, -20.0), 1.0, 40.0))
    @test isvalid(drilled) && isapprox(volume(T) - volume(drilled), meshvol(T) - meshvol(drilled); rtol = 0.02)
    joined = T ∪ box((-3, 5, 3), (3, 15, 9))
    @test isvalid(joined) && isapprox(volume(joined) - volume(T), meshvol(joined) - meshvol(T); rtol = 0.01)
    # in STEP: the tube's faces as rational B-spline surfaces, exact arcs around (checked
    # against OCCT by hand: volumes within 4e-7, the surfaces within 5e-8 of the tube)
    st = sprint(io -> write_step(io, ["T" => T]))
    @test count("RATIONAL_B_SPLINE_SURFACE", st) == 4 && count("ADVANCED_FACE", st) == length(T.faces)
    # hollowed: the inside is the inner T with the fillet 1 larger on its inside corners
    hT = hollow(T, 1.0)
    @test isvalid(hT) && volume(hT) ≈ volume(T) - volume(fillet(vcyl(9, 58) ∪ hcyl(5, 58), "side|side", 3.0))
    @test isvalid(hollow(T, 1.0; open = ["top", "bottom"]))
    @test_throws "too large" fillet(vcyl(10, 60) ∪ hcyl(6, 60), "side|side", 30.0)
    # bevelled: by rings round both inside rims (added)
    X = vcyl(10, 60) ∪ hcyl(6, 60)
    cX = chamfer(X, "side|side", 1.0)
    @test isvalid(cX) && count(f -> f.name == "chamfer", cX.faces) == 4 && volume(cX) > volume(X) &&
          isapprox(volume(cX) - volume(X), meshvol(cX) - meshvol(X); rtol = 0.01)
end

@testset "hollow" begin
    h = hollow(box((0, 0, 0), (40, 30, 20)), 2.0; open = ["+z"])
    @test isvalid(h) && volume(h) ≈ 40 * 30 * 20 - 36 * 26 * 18
    c = cylinder((0, 0, 0), 10.0, 20.0)
    @test volume(hollow(c, 1.0; open = ["top"])) ≈ 2000π - 81π * 19
    closed = hollow(c, 1.0)                                       # a closed void
    @test isvalid(closed) && volume(closed) ≈ 2000π - 81π * 18 && nsolids(closed) == 1
    @test volume(hollow(sphere((0, 0, 0), 10.0), 1.0)) ≈ 4π / 3 * (1000 - 729)
    # a filleted edge (cylinder), a hole (it grows), a frustum, a rounded rim (torus)
    f = fillet(box((0, 0, 0), (40, 30, 20)), ["+x|+y"], 5.0)
    @test volume(hollow(f, 2.0; open = ["+z"])) ≈ volume(f) - (36 * 26 * 18 - (9 - 9π / 4) * 18)
    k = setdiff(box((0, 0, 0), (40, 30, 10)), cylinder((20, 15, -1), 5.0, 12.0))
    @test volume(hollow(k, 1.0; open = ["+z"])) ≈ volume(k) - (38 * 28 * 9 - 36π * 9)
    fr = hollow(cone(10, 5, 10), 1.0; open = ["top"])
    ρ0 = 10 - 1 / cos(atan(0.5))
    @test isvalid(fr) && volume(fr) ≈ volume(cone(10, 5, 10)) - π * 9 / 3 * ((ρ0 - 0.5)^2 + (ρ0 - 0.5) * (ρ0 - 5) + (ρ0 - 5)^2)
    @test isvalid(hollow(fillet(c, ["side|top"], 3.0), 1.0; open = ["bottom"]))
    # an L (inside corner), and an elliptic edge
    @test isvalid(hollow(setdiff(box((0, 0, 0), (40, 30, 20)), box((10, -1, 10), (41, 31, 21))), 2.0; open = ["-x"]))
    el = setdiff(box((-20, -20, 0), (20, 20, 10)), rotate(cylinder((0, 0, -20), 5.0, 40.0), P3.Line(P3.Point(0, 0, 5), P3.Point(1, 0, 5)), 0.4))
    @test isvalid(hollow(el, 1.0; open = ["+z"]))
    # where curved faces cross (cylinders: quartics; a cone or a sphere: traced curves), the
    # inside's edges are found again: as the inside built from offset primitives
    xaxis = P3.Line(P3.Point(0, 0, 0), P3.Point(1, 0, 0))
    vcyl(r, h) = cylinder((0, 0, -h / 2), r, h)
    hcyl(r, h, dx = 0.0) = translate(rotate(vcyl(r, h), xaxis, π / 2), dx, 0, 0)
    for (body, inside) in ((vcyl(10, 60) ∪ hcyl(6, 60), vcyl(8.5, 63) ∪ hcyl(4.5, 63)),
                           (vcyl(10, 60) ∪ hcyl(6, 60, 2.5), vcyl(8.5, 63) ∪ hcyl(4.5, 63, 2.5)))
        h = hollow(body, 1.5; open = ["top", "bottom"])
        @test isvalid(h) && volume(h) ≈ volume(setdiff(body, inside))
    end
    sp = vcyl(8, 40) ∪ sphere((6.0, 0.0, 0.0), 6)
    hs = hollow(sp, 1.0; open = ["top", "bottom"])
    @test isvalid(hs) && volume(hs) ≈ volume(setdiff(sp, vcyl(7, 42) ∪ sphere((6.0, 0.0, 0.0), 5)))
    cn = cone(12, 6, 40; at = P3.translation(0, 0, -20)) ∪ hcyl(4, 60)
    d = 1 / cos(atan(6 / 40))
    hc = hollow(cn, 1.0; open = ["top", "bottom"])
    @test isvalid(hc) && volume(hc) ≈ volume(setdiff(cn, cone(12.15 - d, 5.85 - d, 42; at = P3.translation(0, 0, -21)) ∪ hcyl(3, 62)))
    @test_throws "thicker than the radius" hollow(vcyl(10, 60) ∪ hcyl(6, 60), 6.5; open = ["top", "bottom"])
    # what can't be hollowed says why
    @test_throws "thicker than the radius" hollow(f, 6.0; open = ["+z"])
    @test_throws "too thick" hollow(box((0, 0, 0), (4, 4, 4)), 2.5; open = ["+z"])
    @test_throws "no face named" hollow(c, 1.0; open = ["nope"])
end

@testset "STEP export" begin
    # read back by OpenCASCADE (through gmsh): the same solids, volumes and areas
    function occt_step(x)
        path = tempname() * ".step"
        write_step(path, x)
        gmsh.initialize()
        gmsh.option.setNumber("General.Terminal", 0)
        try
            vols = [t for (d, t) in gmsh.model.occ.importShapes(path) if d == 3]
            gmsh.model.occ.synchronize()
            length(vols), sum(t -> gmsh.model.occ.getMass(3, t), vols; init = 0.0),
            sum(((_, t),) -> gmsh.model.occ.getMass(2, t), gmsh.model.getEntities(2); init = 0.0)
        finally
            gmsh.finalize()
            rm(path; force = true)
        end
    end
    X = P3.Line(P3.Point(0, 0, 0), P3.Point(1, 0, 0))
    knob = revolve([segment2d((3, 0), (15, 0)), segment2d((15, 0), (15, 12)), arc2d((3, 3), 15, atan(9, 12), π / 2 - atan(9, 12)), segment2d((3, 18), (3, 0))])
    for s in [setdiff(box((-3, -3, 0), (3, 3, 1)), cylinder((0, 0, -1), 1.0, 3.0)),
              cone(2, 0, 2), sphere((1, 2, 3), 2.0), torus(4, 1),
              knob,                                                         # a spindle torus
              setdiff(box((-3, -3, 0), (3, 3, 2)), rotate(cylinder((0, 0, -5), 1.0, 10.0), P3.Line(P3.Point(0, 0, 1), P3.Point(1, 0, 1)), 0.5)),
              cylinder((0, 0, -3), 1.0, 6.0) ∪ rotate(cylinder((0, 0, -3), 0.7, 6.0), X, π / 2),   # traced meets
              box((0, 0, 0), (1, 1, 1)) ∪ box((3, 0, 0), (4, 1, 1)),
              setdiff(box((0, 0, 0), (4, 4, 4)), sphere((2, 2, 2), 1.0)),   # a void
              fillet(box((0, 0, 0), (10, 10, 10)), ["+x|+y"], 2.0)]
        n, V, A = occt_step(s)
        @test n == nsolids(s) && isapprox(V, volume(s); rtol = 1e-6) && isapprox(A, area(s); rtol = 1e-6)
    end
    n, V, _ = occt_step(["a" => box((0, 0, 0), (1, 1, 1)), "b" => sphere((5, 0, 0), 1.0)])
    @test n == 2 && V ≈ 1 + 4π / 3
    str = sprint(io -> write_step(io, box((0, 0, 0), (1, 2, 3)); name = "Bob's box"))
    @test startswith(str, "ISO-10303-21;") && occursin("PRODUCT('Bob''s box'", str) && count("ADVANCED_FACE", str) == 6
end

@testset "against OpenCASCADE" begin
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    try
        g = LCG(0x5eed)
        B(lo, hi; p = (0.0, 0.0, 0.0), θ = 0.0, t = (0.0, 0.0, 0.0)) = Spec(:box, lo, hi, p, θ, t, (0.0, 0.0, 1.0), 0.0)
        C(c, r, h) = Spec(:cyl, c, (r, h, 0.0), (0.0, 0.0, 0.0), 0.0, (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), 0.0)
        # rounded rectangle at lo with size (w, h, depth) and corner radius r, extruded along z
        R(lo, size, r) = Spec(:rrect, lo, size, (r, 0.0, 0.0), 0.0, (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), 0.0)
        cases = [(B((0, 0, 0), (2, 2, 2)), B((1, 1, 1), (3, 3, 3))),
                 (B((0, 0, 0), (2, 2, 2)), B((0.5, 0.5, -1), (1.5, 1.5, 3); p = (1, 1, 0), θ = 0.4)),
                 (B((-3, -3, 0), (3, 3, 1)), C((0, 0, -1), 1, 3)),        # drilled plate
                 (B((-3, -3, 0), (3, 3, 1)), C((3, 3, -1), 1, 3)),        # corner notch
                 (B((-2, -1, 0), (2, 1, 1)), C((-2, 0, 0), 1, 1)),        # slot end (tangent)
                 (C((0, 0, 0), 2, 3), C((0, 0, -1), 1, 5)),               # tube
                 (C((0, 0, 0), 1, 2), C((1, 0, 0.5), 1, 2)),              # parallel cylinders
                 (C((0, 0, 0), 1, 2), C((0, 0, 1), 1, 2))]                # coaxial, overlapping
        append!(cases, [randpair(g; cylinders = false) for _ in 1:10])
        append!(cases, [(R((0, 0, 0), (10, 6, 3), 2), B((-1, -1, 1), (11, 7, 4))),        # rounded pocket
                        (B((-2, -2, 0), (8, 6, 2)), R((1, 1, 1), (5, 3, 3), 1)),
                        (R((0, 0, 0), (10, 6, 3), 2), C((5, 3, -1), 1.5, 5)),             # with a hole
                        (R((0, 0, 0), (10, 6, 3), 2), R((4, -1, 1), (4, 8, 1), 1.5))])     # crossing
        append!(cases, [randpair(g) for _ in 1:20])
        append!(cases, filter(c -> !(c[1].kind == c[2].kind == :box), [randrevpair(g) for _ in 1:30]))
        # OpenCASCADE integrates faces trimmed by ellipses to about 1e-7
        nexact = length(cases)
        append!(cases, [randoblpair(g) for _ in 1:20])
        for (k, (a, b)) in enumerate(cases), op in (:union, :intersection, :difference)
            V, A, n = occt_result(op, a, b)
            rt = k > nexact ? 1e-6 : 1e-8
            sa, sb = ours(a), ours(b)
            r = op == :union ? sa ∪ sb : op == :intersection ? sa ∩ sb : setdiff(sa, sb)
            ok = isvalid(r) && isapprox(volume(r), V; rtol = rt, atol = 1e-10) &&
                 isapprox(area(r), A; rtol = rt, atol = 1e-10) && nsolids(r) == n
            ok || @info "mismatch" k op volume(r) V area(r) A nsolids(r) n
            @test ok
        end
    finally
        gmsh.finalize()
    end
end

end
