# Fillets along closed chains of edges between faces that may be split into several smooth
# pieces (a loft's rim: its cap against the side patches), rounded by a ball rolling along
# both sides: a tube about the curve its centre runs on, as for single closed edges where
# curved faces cross (see `_crossfillet`), the pieces on each side taken together.

# Surfaces meeting smoothly taken as one: the nearest part answers.
struct CompositeSurface <: Surface
    parts::Vector{Surface}
    last::Base.RefValue{Int}                 # the part found last (tried first)
    boxes::Vector{Tuple{V3,V3}}              # around the tubes among the parts (others: all)
end
function CompositeSurface(parts::Vector{Surface})
    boxes = map(parts) do S
        S isa PipeSurface || return ((-Inf, -Inf, -Inf), (Inf, Inf, Inf))
        ps = [_pworld(S, x) for x in S.sp.ps]
        m = S.r + 2S.sp.step
        (ntuple(k -> minimum(p -> p[k], ps) - m, 3), ntuple(k -> maximum(p -> p[k], ps) + m, 3))
    end
    CompositeSurface(parts, Ref(1), boxes)
end
# whether the nearest point of a part is on it (not beyond its edges)
_onpart(S::NurbsSurface, p::V3) = all(t -> -1e-9 <= t <= 1 + 1e-9, _nnear(S, p)[1:2])
_onpart(O::NurbsOffset, p::V3) = _onpart(O.S, p)
_onpart(S::Surface, p::V3) = false
_partdist(S::NurbsSurface, p::V3) = ((u, v) = _nnear(S, p); _norm(_sub(p, _npoint(S, u, v))) + max(0.0, -u, u - 1, -v, v - 1) * (S.su + S.sv))
_partdist(O::NurbsOffset, p::V3) = _partdist(O.S, p)
_partdist(S::Surface, p::V3) = abs(_sdist(S, p))
# a fillet's tube: its band (from contact 1 at angle 0 to contact 2), along its spine
function _tubeout(P::PipeSurface, p::V3)
    x = _plocal(P, p)
    t = _spnear(P.sp, x)
    c, tn, d1, b1 = _pframe(P, t)
    w = _sub(x, c)
    φ, φ2 = atan(_dot(w, b1), _dot(w, d1)), _pangle(P, t)
    lo, hi = min(0.0, φ2), max(0.0, φ2)
    # (beyond the band's sides by arc length, beyond an open spine's ends by distance)
    P.r * max(0.0, lo - φ, φ - hi) + (P.sp.closed ? 0.0 : abs(_dot(w, tn)))
end
_onpart(P::PipeSurface, p::V3) = _tubeout(P, p) <= 1e-9 * (1 + P.r)
_partdist(P::PipeSurface, p::V3) = abs(_sdist(P, p)) + _tubeout(P, p)
function _cpart(c::CompositeSurface, p::V3)
    # (a fillet's tube first: the patches it was cut into still reach under it)
    for (k, S) in enumerate(c.parts)
        S isa PipeSurface || continue
        lo, hi = c.boxes[k]
        all(j -> lo[j] <= p[j] <= hi[j], 1:3) && _onpart(S, p) && (c.last[] = k; return S)
    end
    tubes = any(S -> S isa PipeSurface, c.parts)
    # (the part found last, if the point is on it; patches cut by tubes reach beyond their
    # faces, so then the nearest)
    !tubes && _onpart(c.parts[c.last[]], p) && return c.parts[c.last[]]
    best, bd = 1, Inf
    # (outside every tube's band: one of the patches)
    patches = any(S -> !(S isa PipeSurface), c.parts)
    for (k, S) in enumerate(c.parts)
        patches && S isa PipeSurface && continue
        d = _partdist(S, p)
        d < bd && ((best, bd) = (k, d))
    end
    c.last[] = best
    c.parts[best]
end
_sdist(c::CompositeSurface, p::V3) = _sdist(_cpart(c, p), p)
_normal_at(c::CompositeSurface, p::V3) = _normal_at(_cpart(c, p), p)
_nurbspoints(c::CompositeSurface, lo::V3, hi::V3) = reduce(vcat, [_nurbspoints(S, lo, hi) for S in c.parts]; init = V3[])
_nurbspoints(P::PipeSurface, lo::V3, hi::V3) = _tubepoints(P, lo, hi)
_filletoffset(c::CompositeSurface, d) = CompositeSurface(Surface[_filletoffset(S, d) for S in c.parts])
_inpatch(c::CompositeSurface, x::V3) = any(S -> _inpatch(S, x), c.parts)
_gstep(c::CompositeSurface) = maximum(_gstep, c.parts)

# the closed chain of edges through e that runs on smoothly in a loop of one of its faces
# (coedges as that loop has them), and the face, or nothing
function _smoothchain(s::Solid, e::Coedge)
    for f in s.faces, l in f.loops
        i = findfirst(x -> x == e || x == reverse(e), l)
        i === nothing && continue
        n = length(l)
        chain = [l[i]]
        k = i
        while true
            nxt = l[mod1(k + 1, n)]
            mod1(k + 1, n) == i && return chain, f
            _tangentat(s, l[mod1(k, n)], l[mod1(k, n)].b, nxt) || break
            push!(chain, nxt)
            k += 1
        end
    end
    nothing
end

# Round a closed smooth chain of edges (coedges as a loop of face f has them).
function _chainfillet(s::Solid, chain::Vector{Coedge}, r::Float64)
    scale = 1.0 + maximum(p -> maximum(abs, p), s.vertices; init = 0.0)
    tol = 1e-9 * scale
    face(e) = first(f for f in s.faces for l in f.loops if e in l)
    F1 = [face(e) for e in chain]                     # the faces on each side, edge by edge
    F2 = [face(reverse(e)) for e in chain]
    surf(fs) = (u = unique(f -> objectid(f.surface), fs); length(u) == 1 ? u[1].surface : CompositeSurface(Surface[f.surface for f in u]))
    S1, S2 = surf(F1), surf(F2)
    # a point of the first edge, and the edge's way there
    pts = _samples(s, chain[1], 64)
    p = length(pts) > 2 ? pts[cld(length(pts), 2)] : _mul(_add(s.vertices[chain[1].a], s.vertices[chain[1].b]), 0.5)
    tdir = chain[1].k == 0 ? _unit(_sub(s.vertices[chain[1].b], s.vertices[chain[1].a])) :
           (C = _oriented(s, chain[1]); _unit(_ctan(C, _cangle(C, p))))
    _, _, convex = _wedge(F1[1], F2[1], p, tdir)
    σ = convex ? 1 : -1
    O1, O2 = _filletoffset(S1, σ * r), _filletoffset(S2, σ * r)
    # the spine: where the offsets meet, the component through the point moved onto both
    q = try
        _meet([O1, O2], p, scale)
    catch
        throw(ArgumentError("the radius is too large for this edge"))
    end
    box = [x for e in chain for x in _samples(s, e, 64)]
    m = 2r + 1e-6 * scale
    lo = ntuple(k -> minimum(x -> x[k], box) - m, 3)
    hi = ntuple(k -> maximum(x -> x[k], box) + m, 3)
    cands = _tracedmeet(O1, O2, lo, hi, tol)
    k = findfirst(K -> K.C.ref.closed && _oncurve(K.C, q, 1e-6 * scale), cands)
    k === nothing && throw(ArgumentError("the radius is too large for this edge (no closed path for the ball)"))
    D = _alongas(cands[k].C, cands[k].C, q, tdir)
    sp = _Spine(D)
    T = _period(sp)
    ID = (1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0)
    O3 = (0.0, 0.0, 0.0)
    C1 = Contact3(sp, S1, O2, σ * r, 1, ID, O3)
    C2 = Contact3(sp, S2, O1, σ * r, 1, ID, O3)
    for (Ci, fs) in ((C1, F1), (C2, F2))
        fds = [_FaceData(s, f) for f in unique(fs)]
        all(t -> any(fd -> _locate3(fd, _cpoint(Ci, t), 1e3 * tol) != :outside, fds), range(sp.a, sp.b; length = 65)[1:end-1]) ||
            throw(ArgumentError("the radius is too large for this edge (the fillet would run off its faces)"))
    end
    # the chain's vertices go; the other edges there (between pieces of one side) end where
    # the contact curve of that side crosses them
    cv = Set(e.a for e in chain)
    onchain(x) = any(e -> x == e || x == reverse(e), chain)
    sideof(f) = any(g -> g === f, F1) ? 1 : any(g -> g === f, F2) ? 2 : 0
    tv = Dict{Tuple{Int,Int},Float64}()               # (side, vertex) => the contact parameter there
    for f in s.faces, l in f.loops, x in l
        onchain(x) && continue
        for v in (x.a, x.b)
            v in cv || continue
            j = sideof(f)
            j == 0 && throw(ArgumentError("can't round this edge: other edges end on it"))
            haskey(tv, (j, v)) && continue
            tv[(j, v)] = _crossparam(j == 1 ? C1 : C2, s, x, sp)
        end
    end
    norm_t(t) = sp.a + mod(t - sp.a, T)
    near(x, y) = abs(mod(x - y + T / 2, T) - T / 2) < 1e-9T
    splits = Float64[]
    foreach(t -> any(y -> near(t, y), splits) || push!(splits, t), norm_t.(collect(values(tv))))
    isempty(splits) && push!(splits, norm_t(_spnear(sp, s.vertices[chain[1].a])))
    length(splits) == 1 && push!(splits, norm_t(splits[1] + T / 2))
    sort!(splits)
    verts = V3[]
    vmap = Dict{Int,Int}()
    for (k, x) in enumerate(s.vertices)
        k in cv && continue
        push!(verts, x)
        vmap[k] = length(verts)
    end
    id1 = Dict(t => (push!(verts, _cpoint(C1, t)); length(verts)) for t in splits)
    id2 = Dict(t => (push!(verts, _cpoint(C2, t)); length(verts)) for t in splits)
    curves = Vector{_Curve3}(copy(s.circles))
    push!(curves, C1); k1 = length(curves)
    push!(curves, C2); k2 = length(curves)
    arcs = Dict(t => begin
        c = _spt(sp, t)
        d1, d2 = _mul(_normal_at(S1, c), σ), _mul(_normal_at(S2, c), σ)
        push!(curves, Circle3(c, _unit(_cross(d1, d2)), r))
        length(curves)
    end for t in splits)
    look(ids, t) = ids[argmin(x -> abs(mod(x - t + T / 2, T) - T / 2), collect(keys(ids)))]
    function run(ids, kc, p, q, dir)
        p, q = norm_t(p), norm_t(q)
        span = dir > 0 ? mod(q - p, T) : mod(p - q, T)
        span < 1e-12T && (span = T)
        d(t) = dir > 0 ? mod(t - p, T) : mod(p - t, T)
        seq = [p; sort!([t for t in splits if 1e-12T < d(t) < span - 1e-12T]; by = d); q]
        [Coedge(look(ids, seq[i]), look(ids, seq[i+1]), dir * kc) for i in 1:length(seq)-1]
    end
    newfaces = Face[]
    for f in s.faces
        j = sideof(f)
        loops = Vector{Coedge}[]
        for l in f.loops
            ischain(x) = j == 1 ? x in chain : j == 2 ? reverse(x) in chain : false
            if !any(ischain, l)
                push!(loops, [Coedge(j != 0 && x.a in cv ? look(j == 1 ? id1 : id2, tv[(j, x.a)]) : vmap[x.a],
                                     j != 0 && x.b in cv ? look(j == 1 ? id1 : id2, tv[(j, x.b)]) : vmap[x.b], x.k) for x in l])
                continue
            end
            ids, kc, dir = j == 1 ? (id1, k1, 1) : (id2, k2, -1)
            if all(ischain, l)                        # the whole loop: the contact curve all round
                push!(loops, run(ids, kc, splits[1], splits[1], dir))
                continue
            end
            i0 = findfirst(!ischain, l)
            l = circshift(l, 1 - i0)
            out = Coedge[]
            i = 1
            while i <= length(l)
                x = l[i]
                if !ischain(x)
                    a = x.a in cv ? look(ids, tv[(j, x.a)]) : vmap[x.a]
                    b = x.b in cv ? look(ids, tv[(j, x.b)]) : vmap[x.b]
                    push!(out, Coedge(a, b, x.k))
                    i += 1
                    continue
                end
                i2 = i
                while i2 < length(l) && ischain(l[i2+1])
                    i2 += 1
                end
                append!(out, run(ids, kc, tv[(j, l[i].a)], tv[(j, l[i2].b)], dir))
                i = i2 + 1
            end
            push!(loops, out)
        end
        push!(newfaces, Face(f.surface, loops, f.name))
    end
    # the tube's faces, between cross sections at the splits
    ρ = sum(_norm(_sub(sp.ps[mod1(k + 1, length(sp.ps))], sp.ps[k])) for k in eachindex(sp.ps)) / T
    for i in eachindex(splits)
        p, q = splits[i], i < length(splits) ? splits[i+1] : splits[1] + T
        loop = [run(id1, k1, q, p, -1); Coedge(look(id1, p), look(id2, p), look(arcs, p)); run(id2, k2, p, q, 1); Coedge(look(id2, q), look(id1, q), -look(arcs, q))]
        S = PipeSurface(sp, r, convex ? 1 : -1, S1, S2, σ, norm_t((p + q) / 2), ρ, ID, O3)
        push!(newfaces, Face(S, [loop], "fillet"))
    end
    out = Solid(verts, curves, newfaces)
    problems = check(out)
    isempty(problems) || throw(ArgumentError("can't round this edge: " * join(first(problems, 3), "; ")))
    out
end

# the parameter of contact curve Ci where it crosses edge x of s (nearest approach)
function _crossparam(Ci::Contact3, s::Solid, x::Coedge, sp::_Spine)
    a, b = s.vertices[x.a], s.vertices[x.b]
    dist(t) = begin
        y = _cpoint(Ci, t)
        if x.k == 0
            d = _sub(b, a)
            w = clamp(_dot(_sub(y, a), d) / _dot(d, d), 0.0, 1.0)
            _norm(_sub(y, _add(a, _mul(d, w))))
        else
            # (the nearest point of the edge's curve between its ends: samples, then golden
            # section; the curve's own inverse may jump between branches)
            K, u0, u1 = _curve(s, x)
            f(u) = _norm(_sub(y, _eval(K, u)))
            us = range(u0, u1; length = 33)
            j = argmin(i -> f(us[i]), eachindex(us))
            l, h = us[max(j - 1, 1)], us[min(j + 1, length(us))]
            for _ in 1:60
                m1, m2 = l + 0.382 * (h - l), l + 0.618 * (h - l)
                f(m1) < f(m2) ? (h = m2) : (l = m1)
            end
            f((l + h) / 2)
        end
    end
    ts = range(sp.a, sp.b; length = 513)
    k = argmin(i -> dist(ts[i]), eachindex(ts))
    # (round a closed spine's start: the crossing may be next to it)
    Δ = step(ts)
    lo, hi = sp.closed ? (ts[k] - Δ, ts[k] + Δ) : (ts[max(k - 1, 1)], ts[min(k + 1, length(ts))])
    for _ in 1:80                                       # golden section
        m1, m2 = lo + 0.382 * (hi - lo), lo + 0.618 * (hi - lo)
        dist(m1) < dist(m2) ? (hi = m2) : (lo = m1)
    end
    t = (lo + hi) / 2
    # (the spine is interpolated: off by a little more where the faces' curvatures change)
    dist(t) <= 1e-5 * (1 + _norm(a)) || throw(ArgumentError("can't round this edge: the fillet doesn't cross an edge ending on it"))
    sp.closed ? sp.a + mod(t - sp.a, sp.b - sp.a) : t
end

# Round an open edge whose ends are on one face each (a loft's edge from cap to cap, or along
# a cap from corner to corner): the tube between both faces' contact curves, cut off by the
# end faces, whose loops then run round the tube's end (the short arc where the face cuts the
# tube) instead of the corner.
function _openfillet(s::Solid, e::Coedge, r::Float64)
    scale = 1.0 + maximum(p -> maximum(abs, p), s.vertices; init = 0.0)
    tol = 1e-9 * scale
    f1, f2, e = _edgefaces(s, e)
    S1, S2 = f1.surface, f2.surface
    vs, ve = e.a, e.b
    # at each end: the face there (flat) and the edges of f1 and f2 that end there
    function endof(v)
        fs = [f for f in s.faces if f !== f1 && f !== f2 && any(l -> any(x -> v in (x.a, x.b), l), f.loops)]
        length(fs) == 1 || throw(ArgumentError("can't round this edge: its ends must be on one face each"))
        fs[1].surface isa PipeSurface && throw(ArgumentError("can't round this edge where it runs into a fillet yet (round the edges round a corner as one smooth chain, e.g. a rim after the edges up the sides)"))
        at = [x for f in s.faces for l in f.loops for x in l if v in (x.a, x.b)]
        length(unique(x -> minmax(x.a, x.b) .* (x.k == 0 ? 1 : abs(x.k)), at)) == 3 ||
            throw(ArgumentError("can't round this edge: other edges end where it does"))
        fs[1]
    end
    Gs, Ge = endof(vs), endof(ve)
    pts = _samples(s, e, 64)
    p = length(pts) > 2 ? pts[cld(length(pts), 2)] : _mul(_add(s.vertices[vs], s.vertices[ve]), 0.5)
    tdir = e.k == 0 ? _unit(_sub(s.vertices[ve], s.vertices[vs])) : (C = _oriented(s, e); _unit(_ctan(C, _cangle(C, p))))
    _, _, convex = _wedge(f1, f2, p, tdir)
    σ = convex ? 1 : -1
    O1, O2 = _filletoffset(S1, σ * r), _filletoffset(S2, σ * r)
    q = try
        _meet([O1, O2], p, scale)
    catch
        throw(ArgumentError("the radius is too large for this edge"))
    end
    box = [x for x in [pts; s.vertices[ve]]]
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
    # where each contact curve crosses each end's plane (the first and last crossing)
    function cross(Ci, G, first::Bool)
        g(t) = _sdist(G.surface, _cpoint(Ci, t))
        ts = range(sp.a, sp.b; length = 1025)
        idx = first ? (1:length(ts)-1) : (length(ts)-1:-1:1)
        for i in idx
            a, b = ts[i], ts[i+1]
            ga, gb = g(a), g(b)
            (ga > 0) == (gb > 0) && continue
            for _ in 1:80
                mm = (a + b) / 2
                (g(mm) > 0) == (ga > 0) ? ((a, ga) = (mm, g(mm))) : (b = mm)
            end
            return (a + b) / 2
        end
        throw(ArgumentError("the radius is too large for this edge (the fillet doesn't reach past its ends)"))
    end
    t1s, t2s, t1e, t2e = cross(C1, Gs, true), cross(C2, Gs, true), cross(C1, Ge, false), cross(C2, Ge, false)
    for (Ci, f, a, b) in ((C1, f1, t1s, t1e), (C2, f2, t2s, t2e))
        fd = _FaceData(s, f)
        all(t -> _locate3(fd, _cpoint(Ci, t), 1e3 * tol) != :outside, range(a, b; length = 33)[2:end-1]) ||
            throw(ArgumentError("the radius is too large for this edge (the fillet would run off its faces)"))
    end
    ρ = sum(_norm(_sub(sp.ps[k+1], sp.ps[k])) for k in 1:length(sp.ps)-1) / _period(sp)
    tube = PipeSurface(sp, r, convex ? 1 : -1, S1, S2, σ, (sp.a + sp.b) / 2, ρ, ID, O3)
    P1s, P2s, P1e, P2e = _cpoint(C1, t1s), _cpoint(C2, t2s), _cpoint(C1, t1e), _cpoint(C2, t2e)
    # the tube's ends: where the end planes cut it (the curve through both contact points)
    function endcurve(G, a, b)
        lo = ntuple(k -> min(a[k], b[k]) - 3r, 3)
        hi = ntuple(k -> max(a[k], b[k]) + 3r, 3)
        cs = _tracedmeet(G.surface, tube, lo, hi, tol)
        k = findfirst(K -> _oncurve(K.C, a, 1e-6 * scale) && _oncurve(K.C, b, 1e-6 * scale), cs)
        k === nothing && throw(ArgumentError("can't round this edge: the fillet's end can't be found"))
        cs[k].C
    end
    Ks, Ke = endcurve(Gs, P1s, P2s), endcurve(Ge, P1e, P2e)
    # the new vertices instead of the edge's two
    verts = V3[]
    vmap = Dict{Int,Int}()
    for (k, x) in enumerate(s.vertices)
        k in (vs, ve) && continue
        push!(verts, x)
        vmap[k] = length(verts)
    end
    push!(verts, P1s, P2s, P1e, P2e)
    i1s, i2s, i1e, i2e = length(verts) - 3, length(verts) - 2, length(verts) - 1, length(verts)
    curves = Vector{_Curve3}(copy(s.circles))
    push!(curves, C1); k1 = length(curves)
    push!(curves, C2); k2 = length(curves)
    push!(curves, Ks); ks = length(curves)
    push!(curves, Ke); ke = length(curves)
    # the short way round an end curve from one vertex to another
    function arc(K, kk, a, b)
        closed, _, _ = _crange(K)
        θa, θb = _cangle(K, verts[a]), _cangle(K, verts[b])
        fwd = closed ? mod(θb - θa, 2π) <= π : θb > θa
        Coedge(a, b, fwd ? kk : -kk)
    end
    # each end's vertex: on f1's side the first contact curve's, on f2's the second's
    onside(x, f) = any(l -> any(c -> c == x || c == reverse(x), l), f.loops)
    function endv(x, v)
        v == vs && return onside(x, f1) ? i1s : i2s
        v == ve && return onside(x, f1) ? i1e : i2e
        vmap[v]
    end
    newfaces = Face[]
    endarcs = Dict{Int,Coedge}()
    for f in s.faces
        loops = Vector{Coedge}[]
        for l in f.loops
            out = Coedge[]
            for x in l
                if x == e
                    push!(out, Coedge(i1s, i1e, k1))
                elseif x == reverse(e)
                    push!(out, Coedge(i2e, i2s, -k2))
                else
                    push!(out, Coedge(endv(x, x.a), endv(x, x.b), x.k))
                end
            end
            # an end face: round the tube's end where the corner was
            if f === Gs || f === Ge
                n = length(out)
                fixed = Coedge[]
                for i in 1:n
                    push!(fixed, out[i])
                    a, b = out[i].b, out[mod1(i + 1, n)].a
                    a == b && continue
                    c = arc(f === Gs ? Ks : Ke, f === Gs ? ks : ke, a, b)
                    push!(fixed, c)
                    endarcs[f === Gs ? 1 : 2] = c
                end
                out = fixed
            end
            push!(loops, out)
        end
        push!(newfaces, Face(f.surface, loops, f.name))
    end
    (haskey(endarcs, 1) && haskey(endarcs, 2)) || throw(ArgumentError("can't round this edge: its ends"))
    loop = [Coedge(i1e, i1s, -k1), reverse(endarcs[1]), Coedge(i2s, i2e, k2), reverse(endarcs[2])]
    push!(newfaces, Face(tube, [loop], "fillet"))
    out = Solid(verts, curves, newfaces)
    problems = check(out)
    isempty(problems) || throw(ArgumentError("can't round this edge: " * join(first(problems, 3), "; ")))
    out
end

# A chamfer tool's section at E on an edge with tangent T between faces f1, f2 (surfaces S1,
# S2, which may be composites of smooth pieces): the triangle of the points of both faces at
# distance d from E square to the edge (the chord pushed past both faces, so that the chamfer
# crosses them) and a point beyond the corner (outside an outside edge, σ = 1, to be taken
# away; inside an inside one, σ = -1, to be added), with its frame; its corners in space; and
# the chord's ends on the faces.
function _chamfersection(f1, f2, S1, S2, E, T, d, σ)
    function onface(S, x)
        for _ in 1:40
            w = _sub(x, E)
            F = (_sdist(S, x), _dot(w, T), _dot(w, w) - d^2)
            abs(F[1]) + abs(F[2]) + abs(F[3]) / (2d) < 1e-12 * (1 + d) && return x
            x = _sub(x, _solve3((_normal_at(S, x), T, _mul(w, 2.0)), F))
        end
        abs(_sdist(S, x)) < 1e-8 * (1 + d) || throw(ArgumentError("the chamfer is too large for this edge"))
        x
    end
    n1, n2 = _normal_at(S1, E), _normal_at(S2, E)
    # (where the faces meet smoothly the chamfer would graze them)
    _dot(n1, n2) < cos(deg2rad(10)) || throw(ArgumentError("can't bevel an edge where its faces meet almost smoothly"))
    u1, u2, _ = _wedge(f1, f2, E, T)
    c1, c2 = onface(S1, _add(E, _mul(u1, d))), onface(S2, _add(E, _mul(u2, d)))
    m = (c1, c2)
    w = _unit(_sub(c1, c2))
    c1, c2 = _add(c1, _mul(w, 0.5d)), _sub(c2, _mul(w, 0.5d))
    o = _add(E, _mul(_unit(_add(n1, n2)), 2σ * d))
    x = _unit(_sub(c1, E))
    y = _cross(T, x)
    q(p) = (_dot(_sub(p, E), x), _dot(_sub(p, E), y))
    a, b, c = q(c1), q(c2), q(o)
    ([segment2d(a, b), segment2d(b, c), segment2d(c, a)], _framemotor(E, x, y)), (c1, c2, o), m
end

# a tool lofted through sections at ts (guided at the triangles' corners: one face each side),
# with as many sections between as keep its chamfer within 1e-5 d of the chords between them
function _chambertool(sec, a, b, d)
    local tool
    for n in (8, 16, 32, 64)
        ts = range(a, b; length = n + 1)
        ss = [sec(t) for t in ts]
        tool = loft([x[1] for x in ss]; guides = [[x[2][i] for x in ss] for i in 1:3])
        m = ss[1][3]
        k = findfirst(f -> all(p -> abs(_sdist(f.surface, p)) < 1e-9 * (1 + d), m), tool.faces)
        k === nothing && break
        mids = [sec((ts[i] + ts[i+1]) / 2)[3] for i in 1:n]
        maximum(abs(_sdist(tool.faces[k].surface, p)) for m2 in mids for p in m2) < 1e-5 * d && break
    end
    tool
end

# Bevel an open edge of a loft's faces (from cap to cap) by d along both faces: a tool lofted
# through sections square to the edge, reaching past the edge's ends, taken away. Its face
# through the sections' chords is the chamfer.
function _loftchamfer(s::Solid, e::Coedge, d::Float64)
    f1, f2, e = _edgefaces(s, e)
    K, s0, s1 = _curve(s, e)
    pt(t) = _eval(K, t)
    h = 1e-5 * (abs(s1 - s0) + 1)
    tan(t) = _unit(_sub(pt(t + h), pt(t - h)))
    speed = _norm(_sub(pt(s1), pt(s0))) / abs(s1 - s0) + 1e-300
    ext = 2d / speed * sign(s1 - s0)
    σ = _wedge(f1, f2, pt((s0 + s1) / 2), tan((s0 + s1) / 2))[3] ? 1 : -1
    tool = _chambertool(t -> _chamfersection(f1, f2, f1.surface, f2.surface, pt(t), tan(t), d, σ), s0 - ext, s1 + ext, d)
    tool = _rename(tool, Dict(nm => "chamfer" for nm in facenames(tool)))
    if σ < 0
        # (added: cut off by the planes of the faces where the edge ends, which it reaches past)
        L = 4 * (1 + maximum(p -> maximum(abs, p), s.vertices))
        for v in (e.a, e.b)
            g = findfirst(f -> f !== f1 && f !== f2 && any(l -> any(x -> x.a == v, l), f.loops), s.faces)
            (g !== nothing && s.faces[g].surface isa PlaneSurface) || throw(ArgumentError("can't bevel this edge: it doesn't end on flat faces"))
            p = s.vertices[v]
            n = _normal_at(s.faces[g].surface, p)
            x = _unit(_cross(n, abs(n[1]) < 0.9 ? (1.0, 0.0, 0.0) : (0.0, 1.0, 0.0)))
            cut = transform(box((-L, -L, 0), (L, L, L)), _framemotor(p, x, _cross(_mul(n, -1.0), x)))
            tool = intersect(tool, _rename(cut, Dict(nm => s.faces[g].name for nm in facenames(cut))))
        end
    end
    _chamferwith(s, tool, σ)
end

# Bevel a closed smooth chain of edges (a loft's rim; coedges as a loop of a face has them):
# a ring of two tools lofted along its halves through the same sections where they meet,
# welded there, taken away.
function _rimchamfer(s::Solid, chain::Vector{Coedge}, d::Float64)
    face(e) = first(f for f in s.faces for l in f.loops if e in l)
    F1, F2 = [face(e) for e in chain], [face(reverse(e)) for e in chain]
    surf(fs) = (u = unique(f -> objectid(f.surface), fs); length(u) == 1 ? u[1].surface : CompositeSurface(Surface[f.surface for f in u]))
    S1, S2 = surf(F1), surf(F2)
    # the chain by arc length
    Ks = [_curve(s, e) for e in chain]
    lens = [sum(k -> _norm(_sub(_eval(K, a + (b - a) * k / 64), _eval(K, a + (b - a) * (k - 1) / 64))), 1:64) for (K, a, b) in Ks]
    acc = cumsum([0.0; lens])
    Ltot = acc[end]
    K, a, b = Ks[1]
    σ = _wedge(F1[1], F2[1], _eval(K, (a + b) / 2), _unit(_sub(_eval(K, (a + b) / 2 + 1e-5), _eval(K, (a + b) / 2 - 1e-5))))[3] ? 1 : -1
    function sec(t)
        t = mod(t, Ltot)
        i = clamp(searchsortedlast(acc, t), 1, length(chain))
        K, a, b = Ks[i]
        θ = a + (b - a) * (t - acc[i]) / lens[i]
        h = 1e-5 * (abs(b - a) + 1)
        _chamfersection(F1[i], F2[i], S1, S2, _eval(K, θ), _unit(_sub(_eval(K, θ + h), _eval(K, θ - h))), d, σ)
    end
    halves = [_chambertool(sec, 0.0, Ltot / 2, d), _chambertool(sec, Ltot / 2, Ltot, d)]
    ring = _weld(halves, ("start", "end"))
    problems = check(ring)
    isempty(problems) || throw(ArgumentError("can't bevel this rim: " * join(first(problems, 3), "; ")))
    _chamferwith(s, _rename(ring, Dict(nm => "chamfer" for nm in facenames(ring))), σ)
end
# the tool taken away (at outside edges) or added (inside)
_chamferwith(s, tool, σ) = σ > 0 ? setdiff(s, tool) : union(s, tool)

# solids joined where faces of theirs (named `drop`) coincide: those faces gone, the vertices
# there merged (the faces' edges, the same on both sides, then shared)
function _weld(parts, drop)
    tol = 1e-9 * (1 + maximum(p -> maximum(abs, p), (x for b in parts for x in b.vertices)))
    verts, curves, faces = V3[], _Curve3[], Face[]
    for b in parts
        vm = map(b.vertices) do x
            k = findfirst(y -> _norm(_sub(x, y)) <= tol, verts)
            k === nothing ? (push!(verts, x); length(verts)) : k
        end
        off = length(curves)
        append!(curves, b.circles)
        for f in b.faces
            f.name in drop && continue
            push!(faces, Face(f.surface, [[Coedge(vm[x.a], vm[x.b], x.k == 0 ? 0 : sign(x.k) * (abs(x.k) + off)) for x in l] for l in f.loops], f.name))
        end
    end
    Solid(verts, curves, faces)
end
