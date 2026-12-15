# Lofts: solids through profiles in different places, their sides NURBS surfaces through the
# profiles' pieces (stage 1: ruled between two profiles with the same number of pieces).

"""
    loft(sections) -> Solid

The solid through closed profiles, each a pair `(pieces, at)` of segments and arcs (as for
[`extrude`](@ref)) in the `xy` plane of the PGA3D motor `at`, in order. Two profiles with
the same number of pieces are joined piece to piece by ruled faces (the profiles' pieces
exact, the rulings straight): the second profile is matched to turn the same way as the
first, starting at the piece nearest the first's start. The faces are named `start`, `end`
(the profiles) and `side:k`.
"""
function loft(sections::AbstractVector)
    length(sections) == 2 || throw(ArgumentError("a loft is through two profiles (more come later)"))
    # (a whole circle as two halves: patches that close on themselves would need a periodic
    # domain)
    halves(pcs) = length(pcs) == 1 && _isarc(pcs[1]) && abs(pcs[1].φ) >= 2π - 1e-9 ?
                  (p = pcs[1]; θ = atan(p.a[2] - p.c[2], p.a[1] - p.c[1]); [_arcpiece(p.c, p.r, θ, p.φ / 2), _arcpiece(p.c, p.r, θ + p.φ / 2, p.φ / 2)]) : pcs
    profs = [(halves([p for p in pcs]), at === nothing ? PGA.translation(0.0, 0.0, 0.0) : at) for (pcs, at) in sections]
    n = length(profs[1][1])
    all(p -> length(p[1]) == n, profs) || throw(ArgumentError("the profiles need the same number of pieces"))
    # the profiles in space: per piece its start and its points along it
    W(M, q) = _move(M, (q[1], q[2], 0.0))
    starts(pr) = [W(pr[2], p.a) for p in pr[1]]
    cen(pr) = (s = starts(pr); _mul(reduce(_add, (W(pr[2], _at(p, t)) for p in pr[1] for t in (0.0, 0.5))), 1 / (2n)))
    c1, c2 = cen(profs[1]), cen(profs[2])
    D = _sub(c2, c1)
    _norm(D) > 1e-9 || throw(ArgumentError("the profiles must be apart"))
    # the way a profile turns about D (from the normal of its plane and its 2D turning)
    turning(pr) = sign(_dot(_dir(pr[2], (0.0, 0.0, 1.0)), D)) * sign(_area2(pr[1]))
    rev(pcs) = [Piece(p.b, p.a, p.c, p.r, -p.φ) for p in reverse(pcs)]
    turning(profs[2]) == turning(profs[1]) || (profs[2] = (rev(profs[2][1]), profs[2][2]))
    # both turning counterclockwise about D (the end cap facing along D)
    if turning(profs[1]) < 0
        profs = [(rev(pr[1]), pr[2]) for pr in profs]
    end
    a1, a2 = starts(profs[1]), starts(profs[2])
    sh = argmin(s -> sum(_norm(_sub(a1[k], a2[mod1(k + s, n)])) for k in 1:n), 0:n-1)
    profs[2] = (circshift(profs[2][1], -sh), profs[2][2])
    # spans: quadratic, enough for the widest arc's quarter turns
    m = maximum(_isarc(p) ? ceil(Int, abs(p.φ) / (π / 2) - 1e-9) : 1 for pr in profs for p in pr[1])
    U = [0.0, 0.0, 0.0]
    for k in 1:m-1
        push!(U, k / m, k / m)
    end
    append!(U, [1.0, 1.0, 1.0])
    verts = V3[]
    vid(x) = (k = findfirst(y -> _norm(_sub(x, y)) <= 1e-9 * (1 + _norm(x)), verts); k === nothing ? (push!(verts, x); length(verts)) : k)
    curves = _Curve3[]
    # a profile's piece as an edge (a line, or an arc counterclockwise about its normal)
    function edge(pr, p)
        M = pr[2]
        a, b = vid(W(M, p.a)), vid(W(M, p.b))
        _isarc(p) || return Coedge(a, b, 0)
        nz = _dir(M, (0.0, 0.0, 1.0))
        push!(curves, Circle3(W(M, p.c), p.φ > 0 ? nz : _mul(nz, -1.0), p.r))
        Coedge(a, b, length(curves))
    end
    E1 = [edge(profs[1], p) for p in profs[1][1]]
    E2 = [edge(profs[2], p) for p in profs[2][1]]
    faces = Face[]
    for k in 1:n
        P1, w1 = _quadpiece(profs[1][1][k], profs[1][2], m)
        P2, w2 = _quadpiece(profs[2][1][k], profs[2][2], m)
        S = NurbsSurface(2, 1, U, [0.0, 0.0, 1.0, 1.0], [P1 P2], [w1 w2])
        e1, e2 = E1[k], E2[k]
        loop = [e1, Coedge(e1.b, e2.b, 0), reverse(e2), Coedge(e2.a, e1.a, 0)]
        push!(faces, Face(S, [loop], "side:$k"))
    end
    n1, n2 = _dir(profs[1][2], (0.0, 0.0, 1.0)), _dir(profs[2][2], (0.0, 0.0, 1.0))
    _dot(n1, D) > 0 && (n1 = _mul(n1, -1.0))
    _dot(n2, D) < 0 && (n2 = _mul(n2, -1.0))
    push!(faces, Face(PlaneSurface(_plane(n1, verts[E1[1].a])), [reverse!([reverse(e) for e in E1])], "start"))
    push!(faces, Face(PlaneSurface(_plane(n2, verts[E2[1].a])), [E2], "end"))
    s = Solid(verts, curves, faces)
    problems = check(s)
    isempty(problems) || throw(ArgumentError("can't loft these profiles: " * join(first(problems, 3), "; ")))
    volume(s) > 0 || throw(ArgumentError("can't loft these profiles (the sides cross)"))
    s
end

# the signed area of a closed 2D loop of pieces (positive counterclockwise)
_area2(pcs) = sum(pcs; init = 0.0) do p
    seg = (p.a[1] * p.b[2] - p.b[1] * p.a[2]) / 2
    _isarc(p) || return seg
    # the circular segment between the chord and the arc
    seg + sign(p.φ) * p.r^2 * (abs(p.φ) - sin(abs(p.φ))) / 2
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
