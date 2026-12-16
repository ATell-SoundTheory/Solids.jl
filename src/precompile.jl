# What the first loft, fillet or shell of a session would otherwise compile (most of its time):
# small lofts through two and three profiles (with a guide, a rail and a hole), booleans on
# them, their fillets (a rim, an edge from cap to cap, where a boss crosses a side), a shell,
# and their meshes, measures and STEP.
using PrecompileTools: @setup_workload, @compile_workload

@setup_workload begin
    up(h) = PGA.translation(0.0, 0.0, Float64(h))
    sq(a) = [segment2d((-a, -a), (a, -a)), segment2d((a, -a), (a, a)), segment2d((a, a), (-a, a)), segment2d((-a, a), (-a, -a))]
    @compile_workload begin
        vase = loft([([circle2d((0, 0), 2)], nothing), ([circle2d((0, 0), 3)], up(3)), ([circle2d((0, 0), 1.5)], up(6))])
        duct = loft([([circle2d((0, 0), 2)], nothing), (sq(1.5), up(4))]; guides = [[(2.0, 0.0, 0.0), (1.5, 0.0, 4.0)]])
        bowl = loft([([circle2d((0, 0), 1)], nothing), ([circle2d((0, 0), 1)], up(3))];
                    rails = [[(:arc, (-1.0, 0.0, 1.5), (0.0, -1.0, 0.0), (1.0, 0.0, 0.0), acos(0.28))]])
        tube = loft([([circle2d((0, 0), 2)], nothing, [[circle2d((0, 0), 1)]]), ([circle2d((0, 0), 2)], up(3), [[circle2d((0, 0), 1)]])])
        cut = setdiff(vase, box((-5, -5, 4), (5, 0, 10)))
        rim = fillet(vase, "end|side:1", 0.2)
        corner = fillet(loft([(sq(1), nothing), (sq(0.6), up(3))]), "side:1|side:2", 0.1)
        boss = fillet(union(vase, cylinder(0.3, 4.0; at = up(3) * _framemotor((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, -1.0)))), "side|side:1", 0.1)
        shelled = hollow(vase, 0.2; open = ["end"])
        for s in (duct, bowl, tube, cut, rim, corner, boss, shelled)
            volume(s)
            facetriangles(s; n = 48, tol = 0.01)
            boundingbox(s)
            sprint(io -> write_step(io, ["s" => s]))
        end
    end
end
