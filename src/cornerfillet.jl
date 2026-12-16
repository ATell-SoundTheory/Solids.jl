# Fillets of open edges of lofts' faces meeting at corners, rounded together. Each edge's tube
# is as for one alone (see `_openfillet`): cut off at an end by the face there, or, where it
# meets another's tube at a corner (the two sharing a face, the cap, and a third edge running
# down between their other faces), mitred: the tubes meet in a curve from the point where
# both touch the cap (where they touch each other: the curve is singular there) down to where
# the shallower one's contact with its side enters the deeper one; from there the deeper tube
# is cut off by the shallower one's side, down to the third edge.

# an open edge's tube: its faces (the edge as in the first's loop), spine, contact curves on
# both, the tube, whether convex
function _edgetube(s::Solid, e::Coedge, r::Float64, scale, tol)
    f1, f2, e = _edgefaces(s, e)
    S1, S2 = f1.surface, f2.surface
    pts = _samples(s, e, 64)
    p = length(pts) > 2 ? pts[cld(length(pts), 2)] : _mul(_add(s.vertices[e.a], s.vertices[e.b]), 0.5)
    tdir = e.k == 0 ? _unit(_sub(s.vertices[e.b], s.vertices[e.a])) : (C = _oriented(s, e); _unit(_ctan(C, _cangle(C, p))))
    _, _, convex = _wedge(f1, f2, p, tdir)
    σ = convex ? 1 : -1
    O1, O2 = _filletoffset(S1, σ * r), _filletoffset(S2, σ * r)
    q = try
        _meet([O1, O2], p, scale)
    catch
        throw(ArgumentError("the radius is too large for this edge"))
    end
    box = [pts; s.vertices[e.b]]
    m = 3r + 1e-6 * scale
    lo = ntuple(k -> minimum(x -> x[k], box) - m, 3)
    hi = ntuple(k -> maximum(x -> x[k], box) + m, 3)
    cands = _tracedmeet(O1, O2, lo, hi, tol)
    k = findfirst(K -> _oncurve(K.C, q, 1e-6 * scale), cands)
    k === nothing && throw(ArgumentError("the radius is too large for this edge (no path for the ball)"))
    sp = _Spine(_alongas(cands[k].C, cands[k].C, q, tdir))
    ID = (1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0)
    O3 = (0.0, 0.0, 0.0)
    C1 = Contact3(sp, S1, O2, σ * r, 1, ID, O3)
    C2 = Contact3(sp, S2, O1, σ * r, 1, ID, O3)
    ρ = sum(_norm(_sub(sp.ps[k+1], sp.ps[k])) for k in 1:length(sp.ps)-1) / _period(sp)
    tube = PipeSurface(sp, r, convex ? 1 : -1, S1, S2, σ, (sp.a + sp.b) / 2, ρ, ID, O3)
    (; e, f1, f2, sp, C1, C2, tube, convex)
end

# where g changes sign along a spine's parameter: the first crossing from a, or the last
# (bisected)
function _signchange(g, a, b, first::Bool; n = 1024)
    ts = range(a, b; length = n + 1)
    idx = first ? (1:n) : (n:-1:1)
    for i in idx
        x, y = ts[i], ts[i+1]
        gx, gy = g(x), g(y)
        (gx > 0) == (gy > 0) && continue
        for _ in 1:80
            mm = (x + y) / 2
            (g(mm) > 0) == (gx > 0) ? ((x, gx) = (mm, g(mm))) : (y = mm)
        end
        return (x + y) / 2
    end
    nothing
end

# a clamped cubic B-spline through points (by chord length): knots and control points
function _interpcubic(pts::Vector{V3})
    n = length(pts)
    d = [0.0; cumsum([_norm(_sub(pts[k+1], pts[k])) for k in 1:n-1])]
    us = d ./ d[end]
    U = [0.0, 0.0, 0.0, 0.0, (sum(us[j+1:j+3]) / 3 for j in 1:n-4)..., 1.0, 1.0, 1.0, 1.0]
    A = zeros(n, n)
    for (i, u) in enumerate(us)
        sp = _nspan(U, 3, u)
        Nb, _ = _nbasisd(U, 3, sp, u)
        for j in 0:3
            A[i, sp-3+j] += Nb[j+1]
        end
    end
    B = reduce(vcat, ([x[1] x[2] x[3]] for x in pts))
    X = lu(A) \ B
    U, [(X[i, 1], X[i, 2], X[i, 3]) for i in 1:n]
end

# The mitre of two tubes at a corner: from X (on the first tube's contact with its side, on
# the second tube) along both tubes to M (where both touch the cap, and so each other: the
# curve is ill-conditioned there), walking by arc length and stopping just short of M, then
# ending there. As a cubic fitted to the points.
function _mitre(U, L, X, M, scale)
    A, B = U.tube, L.tube
    r = min(A.r, B.r)
    tang(x) = _cross(_normal_at(A, x), _normal_at(B, x))
    for h0 in (r / 64, r / 128, r / 256)
        pts = V3[X]
        x = X
        t = _unit(tang(X))
        _dot(t, _sub(M, X)) < 0 && (t = _mul(t, -1.0))
        ok = false
        for _ in 1:20_000
            h = h0
            local p, t2
            while true
                p = _add(x, _mul(t, h))
                for _ in 1:30
                    Δ = _solve3((_normal_at(A, p), _normal_at(B, p), t), (_sdist(A, p), _sdist(B, p), _dot(_sub(p, _add(x, _mul(t, h))), t)))
                    p = _sub(p, Δ)
                    _norm(Δ) <= 1e-14 * scale && break
                end
                d = tang(p)
                _norm(d) < 1e-12 && break
                t2 = _unit(d)
                _dot(t2, t) < 0 && (t2 = _mul(t2, -1.0))
                (_dot(t, t2) < cos(0.05) && h > 1e-3 * h0) || break
                h /= 2
            end
            # (near M the tubes touch: there, end at M)
            _norm(_sub(p, M)) < 0.02r && (ok = true; break)
            (abs(_sdist(A, p)) <= 1e-11 * scale && abs(_sdist(B, p)) <= 1e-11 * scale) || break
            _norm(_sub(p, M)) > 4 * _norm(_sub(X, M)) + 4r && break
            push!(pts, p)
            x, t = p, t2
        end
        ok || continue
        push!(pts, M)
        Uk, P = _interpcubic(pts)
        C = Nurbs3(3, Uk, P, ones(length(P)), 1)
        lo, hi = _crange(C)[2:3]
        err = maximum(τ -> (y = _cpoint(C, τ); max(abs(_sdist(A, y)), abs(_sdist(B, y)))), range(lo, hi; length = 4length(pts) + 1))
        err <= 1e-9 * scale && return C
    end
    throw(ArgumentError("can't round these edges: their fillets' mitre at a corner"))
end

# Round open edges of lofts' faces (each ending on one face, or at a corner where another of
# them ends) together, their tubes mitred at the corners.
function _openfillets(s::Solid, es::Vector{Coedge}, r::Float64)
    scale = 1.0 + maximum(p -> maximum(abs, p), s.vertices; init = 0.0)
    tol = 1e-9 * scale
    T = [_edgetube(s, e, r, scale, tol) for e in es]
    n = length(T)
    onface(x, f) = any(l -> any(c -> c == x || c == reverse(x), l), f.loops)
    faceat(v, skip) = [f for f in s.faces if !any(g -> g === f, skip) && any(l -> any(x -> v in (x.a, x.b), l), f.loops)]
    edgesat(v) = unique(x -> minmax(x.a, x.b) .* (x.k == 0 ? 1 : abs(x.k)), [x for f in s.faces for l in f.loops for x in l if v in (x.a, x.b)])
    sel(x) = findfirst(t -> x == t.e || x == reverse(t.e), T)
    # the ends: at a corner (two of the edges) or on a face
    corners = Dict{Int,Tuple{Int,Int}}()
    for t in T, v in (t.e.a, t.e.b)
        count(o -> v in (o.e.a, o.e.b), T) <= 2 || throw(ArgumentError("can't round three edges of lofted faces meeting at a corner yet (round the edges up the sides first, then the rim along them)"))
    end
    for i in 1:n, j in i+1:n, v in (T[i].e.a, T[i].e.b)
        v in (T[j].e.a, T[j].e.b) && (corners[v] = (i, j))
    end
    for t in T, v in (t.e.a, t.e.b)
        length(edgesat(v)) == 3 || throw(ArgumentError("can't round these edges: other edges end where they do"))
        haskey(corners, v) && continue
        fs = faceat(v, (t.f1, t.f2))
        length(fs) == 1 || throw(ArgumentError("can't round this edge: its ends must be on one face each"))
        fs[1].surface isa PipeSurface && throw(ArgumentError("can't round this edge where it runs into a fillet yet (round the edges round a corner as one smooth chain, e.g. a rim after the edges up the sides)"))
    end
    verts = V3[]
    vmap = Dict{Int,Int}()
    ends = Set(v for t in T for v in (t.e.a, t.e.b))
    for (k, x) in enumerate(s.vertices)
        k in ends && continue
        push!(verts, x)
        vmap[k] = length(verts)
    end
    newv(x) = (push!(verts, x); length(verts))
    curves = Vector{_Curve3}(copy(s.circles))
    newc(C) = (push!(curves, C); length(curves))
    k1 = [newc(t.C1) for t in T]
    k2 = [newc(t.C2) for t in T]
    pairs = Dict{Tuple{Int,Int},Int}()          # (vertex, vertex) => the curve joining them
    endv = Dict{Tuple{Int,Int,Int},Int}()       # (edge, old vertex, side 1 or 2) => new vertex
    otherv = Dict{Int,Any}()                    # old vertex => (coedge => new vertex) for the others there
    chain = Dict{Tuple{Int,Int},Vector{Int}}()  # (edge, old vertex) => the tube's boundary there, side 1 to 2
    # the ends on faces: as for one edge alone
    for (i, t) in enumerate(T), v in (t.e.a, t.e.b)
        haskey(corners, v) && continue
        G = faceat(v, (t.f1, t.f2))[1]
        first = v == t.e.a
        g(C) = τ -> _sdist(G.surface, _cpoint(C, τ))
        t1, t2 = _signchange(g(t.C1), t.sp.a, t.sp.b, first), _signchange(g(t.C2), t.sp.a, t.sp.b, first)
        (t1 === nothing || t2 === nothing) && throw(ArgumentError("the radius is too large for this edge (the fillet doesn't reach past its ends)"))
        P1, P2 = _cpoint(t.C1, t1), _cpoint(t.C2, t2)
        lo, hi = ntuple(k -> min(P1[k], P2[k]) - 3r, 3), ntuple(k -> max(P1[k], P2[k]) + 3r, 3)
        cs = _tracedmeet(G.surface, t.tube, lo, hi, tol)
        k = findfirst(K -> _oncurve(K.C, P1, 1e-6 * scale) && _oncurve(K.C, P2, 1e-6 * scale), cs)
        k === nothing && throw(ArgumentError("can't round this edge: the fillet's end can't be found"))
        a, b = newv(P1), newv(P2)
        pairs[minmax(a, b)] = newc(cs[k].C)
        endv[(i, v, 1)], endv[(i, v, 2)] = a, b
        chain[(i, v)] = [a, b]
        otherv[v] = x -> onface(x, t.f1) ? a : b
    end
    # the corners: the mitre, and where the deeper tube is cut off by the other's side
    for (v, (i, j)) in corners
        ti, tj = T[i], T[j]
        F = first(f for f in (ti.f1, ti.f2) if f === tj.f1 || f === tj.f2)
        CF(t) = t.f1 === F ? t.C1 : t.C2
        CG(t) = t.f1 === F ? t.C2 : t.C1
        G(t) = t.f1 === F ? t.f2 : t.f1
        # M: where the contacts on the cap meet (Gauss-Newton on both parameters)
        a = _spnear(ti.sp, s.vertices[v]); b = _spnear(tj.sp, s.vertices[v])
        for _ in 1:60
            (x, xa), (y, yb) = _cpointd(CF(ti), a), _cpointd(CF(tj), b)
            d = _sub(x, y)
            _norm(d) <= 1e-13 * scale && break
            A11, A12, A22 = _dot(xa, xa), -_dot(xa, yb), _dot(yb, yb)
            r1, r2 = -_dot(xa, d), _dot(yb, d)
            det = A11 * A22 - A12^2
            a += (A22 * r1 - A12 * r2) / det
            b += (A11 * r2 - A12 * r1) / det
        end
        M = _cpoint(CF(ti), a)
        _norm(_sub(M, _cpoint(CF(tj), b))) <= 1e-9 * scale || throw(ArgumentError("can't round these edges: their fillets don't meet on the face they share"))
        # each tube's contact with its side where it reaches the third edge (the other's side)
        Q = map(((ti, tj), (tj, ti))) do (t, o)
            τ = _signchange(x -> _sdist(G(o).surface, _cpoint(CG(t), x)), t.sp.a, t.sp.b, v == t.e.a)
            τ === nothing && throw(ArgumentError("the radius is too large for these edges (a fillet doesn't reach the corner's edge)"))
            τ
        end
        Qx = [_cpoint(CG(ti), Q[1]), _cpoint(CG(tj), Q[2])]
        depth = [abs(_sdist(F.surface, x)) for x in Qx]
        u, l = depth[1] <= depth[2] ? (1, 2) : (2, 1)
        U, L = (ti, tj)[u], (ti, tj)[l]
        iU, iL = (i, j)[u], (i, j)[l]
        QL = Qx[l]
        # X: where the shallower one's contact with its side enters the deeper tube
        same = _norm(_sub(Qx[1], Qx[2])) <= 1e-6 * scale
        sX = if same
            Q[u]
        else
            τ = _signchange(x -> _sdist(L.tube, _cpoint(CG(U), x)), v == U.e.a ? Q[u] : U.sp.a, v == U.e.a ? U.sp.b : Q[u], v == U.e.a)
            τ === nothing && throw(ArgumentError("can't round these edges: their fillets at a corner"))
            τ
        end
        X = same ? _mul(_add(Qx[1], Qx[2]), 0.5) : _cpoint(CG(U), sX)
        mitre = _mitre(U, L, X, M, scale)
        iM, iX = newv(M), newv(X)
        pairs[minmax(iM, iX)] = newc(mitre)
        iQ = iX
        if !same
            iQ = newv(QL)
            lo, hi = ntuple(k -> min(X[k], QL[k]) - 3r, 3), ntuple(k -> max(X[k], QL[k]) + 3r, 3)
            cs = _tracedmeet(G(U).surface, L.tube, lo, hi, tol)
            k = findfirst(K -> _oncurve(K.C, X, 1e-6 * scale) && _oncurve(K.C, QL, 1e-6 * scale), cs)
            k === nothing && throw(ArgumentError("can't round these edges: where a fillet is cut off at a corner"))
            pairs[minmax(iX, iQ)] = newc(cs[k].C)
        end
        sideF(t) = t.f1 === F ? 1 : 2
        endv[(iU, v, sideF(U))], endv[(iU, v, 3 - sideF(U))] = iM, iX
        endv[(iL, v, sideF(L))], endv[(iL, v, 3 - sideF(L))] = iM, iQ
        for (it, t, path) in ((iU, U, [iM, iX]), (iL, L, iQ == iX ? [iM, iX] : [iM, iX, iQ]))
            chain[(it, v)] = sideF(t) == 1 ? path : reverse(path)
        end
        otherv[v] = x -> iQ
    end
    # the short way along a joining curve from one vertex to another
    function link(a, b)
        kk = pairs[minmax(a, b)]
        K = curves[kk]
        closed, _, _ = _crange(K)
        θa, θb = _cangle(K, verts[a]), _cangle(K, verts[b])
        fwd = closed ? mod(θb - θa, 2π) <= π : θb > θa
        Coedge(a, b, fwd ? kk : -kk)
    end
    nv(x, v) = v in ends ? otherv[v](x) : vmap[v]
    newfaces = Face[]
    for f in s.faces
        loops = Vector{Coedge}[]
        for l in f.loops
            out = Coedge[]
            for x in l
                i = sel(x)
                if i === nothing
                    push!(out, Coedge(nv(x, x.a), nv(x, x.b), x.k))
                elseif x == T[i].e           # (in the first face's loop: its contact forward)
                    push!(out, Coedge(endv[(i, x.a, 1)], endv[(i, x.b, 1)], k1[i]))
                else
                    push!(out, Coedge(endv[(i, x.a, 2)], endv[(i, x.b, 2)], -k2[i]))
                end
            end
            # where the new ends differ, the curve joining them (a tube's end, a mitre's foot)
            fixed = Coedge[]
            for (m, x) in enumerate(out)
                push!(fixed, x)
                a, b = x.b, out[mod1(m + 1, length(out))].a
                a == b || push!(fixed, link(a, b))
            end
            push!(loops, fixed)
        end
        push!(newfaces, Face(f.surface, loops, f.name))
    end
    for (i, t) in enumerate(T)
        a, b = t.e.a, t.e.b
        loop = [Coedge(endv[(i, b, 1)], endv[(i, a, 1)], -k1[i])]
        ca, cb = chain[(i, a)], chain[(i, b)]
        append!(loop, link(ca[k], ca[k+1]) for k in 1:length(ca)-1)
        push!(loop, Coedge(endv[(i, a, 2)], endv[(i, b, 2)], k2[i]))
        append!(loop, link(cb[k+1], cb[k]) for k in length(cb)-1:-1:1)
        push!(newfaces, Face(t.tube, [loop], "fillet"))
    end
    out = Solid(verts, curves, newfaces)
    problems = check(out)
    isempty(problems) || throw(ArgumentError("can't round these edges: " * join(first(problems, 3), "; ")))
    out
end
