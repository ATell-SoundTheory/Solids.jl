# NURBS surfaces: rational B-spline patches (as lofts make them). A patch is evaluated a
# little beyond its parameter range too (the end polynomials continued), so that the meets
# of its faces with other surfaces can be traced across their edges.

# --- B-spline basis functions ------------------------------------------------------------------

# the knot span of u: the index i (1-based) of the last basis function nonzero there, the
# first or last span for u outside the knots (continuing their polynomials)
function _nspan(U::Vector{Float64}, p::Int, u)
    n = length(U) - p - 1          # number of basis functions
    u >= U[n+1] && return n
    u <= U[p+1] && return p + 1
    lo, hi = p + 1, n + 1
    while hi - lo > 1
        mid = (lo + hi) ÷ 2
        u < U[mid] ? (hi = mid) : (lo = mid)
    end
    lo
end
# the p + 1 basis functions nonzero in span i at u, and their first derivatives (Piegl and
# Tiller A2.3)
function _nbasisd(U::Vector{Float64}, p::Int, i::Int, u)
    ndu = zeros(p + 1, p + 1)
    left, right = zeros(p + 1), zeros(p + 1)
    ndu[1, 1] = 1.0
    for j in 1:p
        left[j+1] = u - U[i+1-j]
        right[j+1] = U[i+j] - u
        saved = 0.0
        for r in 0:j-1
            ndu[j+1, r+1] = right[r+2] + left[j-r+1]
            t = ndu[r+1, j] / ndu[j+1, r+1]
            ndu[r+1, j+1] = saved + right[r+2] * t
            saved = left[j-r+1] * t
        end
        ndu[j+1, j+1] = saved
    end
    N = [ndu[r+1, p+1] for r in 0:p]
    p == 0 && return N, zeros(1)
    D = zeros(p + 1)
    for r in 0:p
        d = 0.0
        r >= 1 && (d += ndu[r, p] / ndu[p+1, r])
        r <= p - 1 && (d -= ndu[r+1, p] / ndu[p+1, r+1])
        D[r+1] = p * d
    end
    N, D
end

# the same for degrees up to 3 without allocating: 4-tuples (zeros beyond p), worked out in
# scratch arrays of the thread's
const _NBUF = [(zeros(4, 4), zeros(4), zeros(4)) for _ in 1:Threads.maxthreadid()]
function _nbasisd4(U::Vector{Float64}, p::Int, i::Int, u)
    p <= 3 || (ND = _nbasisd(U, p, i, u); return ntuple(k -> ND[1][k], 4), ntuple(k -> ND[2][k], 4))
    ndu, left, right = _NBUF[Threads.threadid()]
    ndu[1, 1] = 1.0
    for j in 1:p
        left[j+1] = u - U[i+1-j]
        right[j+1] = U[i+j] - u
        saved = 0.0
        for r in 0:j-1
            ndu[j+1, r+1] = right[r+2] + left[j-r+1]
            t = ndu[r+1, j] / ndu[j+1, r+1]
            ndu[r+1, j+1] = saved + right[r+2] * t
            saved = left[j-r+1] * t
        end
        ndu[j+1, j+1] = saved
    end
    N = (ndu[1, p+1], p >= 1 ? ndu[2, p+1] : 0.0, p >= 2 ? ndu[3, p+1] : 0.0, p >= 3 ? ndu[4, p+1] : 0.0)
    p == 0 && return N, (0.0, 0.0, 0.0, 0.0)
    dr(r) = r > p ? 0.0 : p * ((r >= 1 ? ndu[r, p] / ndu[p+1, r] : 0.0) - (r <= p - 1 ? ndu[r+1, p] / ndu[p+1, r+1] : 0.0))
    N, (dr(0), dr(1), dr(2), dr(3))
end

# --- the surface -------------------------------------------------------------------------------------

"""
    NurbsSurface(pu, pv, U, V, P, W; sense = 1)

A rational B-spline surface of degrees `pu`, `pv` with knot vectors `U`, `V` (clamped, on
[0, 1]), control points `P[i, j]` and weights `W[i, j]`; with `sense` +1 its normal
`S_u × S_v` points out of the solid. Faces on it have the domain (u, v) scaled by `su`, `sv`
(about the lengths of the patch's sides), so that lengths there are near those in space.
"""
struct NurbsSurface <: Surface
    pu::Int
    pv::Int
    U::Vector{Float64}
    V::Vector{Float64}
    P::Matrix{V3}
    W::Matrix{Float64}
    sense::Int
    su::Float64
    sv::Float64
    grid::Vector{Tuple{Float64,Float64,V3}}            # samples (u, v, point), for locating
    gstep::Float64                                       # the largest distance between neighbouring samples
    last::Base.RefValue{Tuple{V3,Float64,Float64}}      # the last point located
end
# (a patch's offset, see below)
struct NurbsOffset <: Surface
    S::NurbsSurface
    d::Float64
    grid::Vector{Tuple{Float64,Float64,V3}}
    gstep::Float64
end
const _Patch = Union{NurbsSurface,NurbsOffset}
const _NEXT = 0.25        # how far beyond [0, 1] the patch is continued
function NurbsSurface(pu, pv, U, V, P, W; sense = 1)
    S0 = NurbsSurface(pu, pv, Float64.(U), Float64.(V), P, Float64.(W), sense, 1.0, 1.0, Tuple{Float64,Float64,V3}[], 0.0, Ref(((Inf, Inf, Inf), 0.0, 0.0)))
    # the scales: the mean lengths of the u and v lines
    len(f) = sum(_norm(_sub(f(k / 16), f((k - 1) / 16))) for k in 1:16)
    su = sum(len(u -> _npoint(S0, u, v)) for v in (0.0, 0.5, 1.0)) / 3
    sv = sum(len(v -> _npoint(S0, u, v)) for u in (0.0, 0.5, 1.0)) / 3
    nu, nv = 49, 25
    grid = [(u, v, _npoint(S0, u, v)) for u in range(-_NEXT, 1 + _NEXT; length = nu) for v in range(-_NEXT, 1 + _NEXT; length = nv)]
    G = reshape(grid, nv, nu)
    gstep = max(maximum(_norm(_sub(G[j, i][3], G[j+1, i][3])) for i in 1:nu, j in 1:nv-1),
                maximum(_norm(_sub(G[j, i][3], G[j, i+1][3])) for i in 1:nu-1, j in 1:nv))
    NurbsSurface(pu, pv, S0.U, S0.V, P, S0.W, sense, max(su, 1e-12), max(sv, 1e-12), grid, gstep, Ref(((Inf, Inf, Inf), 0.0, 0.0)))
end
# the point and its first derivatives at (u, v)
function _nders(S::NurbsSurface, u, v)
    iu, iv = _nspan(S.U, S.pu, u), _nspan(S.V, S.pv, v)
    Nu, Du = _nbasisd4(S.U, S.pu, iu, u)
    Nv, Dv = _nbasisd4(S.V, S.pv, iv, v)
    A = Au = Av = (0.0, 0.0, 0.0)
    w = wu = wv = 0.0
    for a in 0:S.pu, b in 0:S.pv
        i, j = iu - S.pu + a, iv - S.pv + b
        ww = S.W[i, j]
        q = _mul(S.P[i, j], ww)
        nu, du, nv, dv = Nu[a+1], Du[a+1], Nv[b+1], Dv[b+1]
        A = _add(A, _mul(q, nu * nv)); Au = _add(Au, _mul(q, du * nv)); Av = _add(Av, _mul(q, nu * dv))
        w += ww * nu * nv; wu += ww * du * nv; wv += ww * nu * dv
    end
    X = _mul(A, 1 / w)
    X, _mul(_sub(Au, _mul(X, wu)), 1 / w), _mul(_sub(Av, _mul(X, wv)), 1 / w)
end
_npoint(S::NurbsSurface, u, v) = _nders(S, u, v)[1]

# the parameters of the patch's point nearest to x (within its continuation): from the
# nearest sample, by Newton on the foot conditions
function _nnear(S::NurbsSurface, x::V3)
    lx, lu, lv = S.last[]
    lx == x && return lu, lv
    # (from the last point found, if x is next to it: tracing asks for points in a row)
    if _norm(_sub(x, lx)) < S.gstep
        r = _nnewton(S, x, lu, lv)
        if r !== nothing
            S.last[] = (x, r[1], r[2])
            return r
        end
    end
    k = argmin(k -> (q = S.grid[k][3]; (q[1] - x[1])^2 + (q[2] - x[2])^2 + (q[3] - x[3])^2), eachindex(S.grid))
    u, v = S.grid[k][1], S.grid[k][2]
    for _ in 1:40
        X, Xu, Xv = _nders(S, u, v)
        d = _sub(X, x)
        a, b, c = _dot(Xu, Xu), _dot(Xu, Xv), _dot(Xv, Xv)
        g1, g2 = _dot(d, Xu), _dot(d, Xv)
        det = a * c - b^2
        det > 0 || break
        du, dv = -(c * g1 - b * g2) / det, -(a * g2 - b * g1) / det
        u2 = clamp(u + du, -_NEXT, 1 + _NEXT)
        v2 = clamp(v + dv, -_NEXT, 1 + _NEXT)
        # (settled when the step is a rounding error in space: where a direction is badly
        # conditioned, or the foot is held at the continuation's edge, the parameters jitter)
        done = _norm(_add(_mul(Xu, u2 - u), _mul(Xv, v2 - v))) <= 1e-13 * (1 + _norm(X))
        u, v = u2, v2
        done && break
    end
    S.last[] = (x, u, v)
    u, v
end
# Newton on the foot conditions from (u, v): the parameters if it settles there (inside the
# patch's continuation), else nothing
function _nnewton(S::NurbsSurface, x::V3, u, v)
    for _ in 1:12
        X, Xu, Xv = _nders(S, u, v)
        d = _sub(X, x)
        a, b, c = _dot(Xu, Xu), _dot(Xu, Xv), _dot(Xv, Xv)
        g1, g2 = _dot(d, Xu), _dot(d, Xv)
        det = a * c - b^2
        det > 0 || return nothing
        du, dv = -(c * g1 - b * g2) / det, -(a * g2 - b * g1) / det
        u, v = u + du, v + dv
        (-_NEXT <= u <= 1 + _NEXT && -_NEXT <= v <= 1 + _NEXT) || return nothing
        # (settled when the step is a rounding error in space: where a direction is badly
        # conditioned the parameters jitter)
        _norm(_add(_mul(Xu, du), _mul(Xv, dv))) <= 1e-13 * (1 + _norm(X)) && return (u, v)
    end
    nothing
end
function _sdist(S::NurbsSurface, p::V3)
    u, v = _nnear(S, p)
    X, Xu, Xv = _nders(S, u, v)
    S.sense * _dot(_sub(p, X), _unit(_cross(Xu, Xv)))
end
function _normal_at(S::NurbsSurface, p::V3)
    u, v = _nnear(S, p)
    _, Xu, Xv = _nders(S, u, v)
    _mul(_unit(_cross(Xu, Xv)), S.sense)
end
_nurbs2d(S::_Patch, p::V3) = ((u, v) = _nnear(S, p); (_su(S) * u, _sv(S) * v))
_to3d(S::_Patch, q::V2) = _npoint(S, q[1] / _su(S), q[2] / _sv(S))
function _dmap(S::_Patch, X, Xd)
    u, v = _nnear(S, X)
    _, Xu, Xv = _nders(S, u, v)
    a, b, c = _dot(Xu, Xu), _dot(Xu, Xv), _dot(Xv, Xv)
    g1, g2 = _dot(Xd, Xu), _dot(Xd, Xv)
    det = a * c - b^2
    (_su(S) * (c * g1 - b * g2) / det, _sv(S) * (a * g2 - b * g1) / det)
end

_flip(S::NurbsSurface) = NurbsSurface(S.pu, S.pv, S.U, S.V, S.P, S.W, -S.sense, S.su, S.sv, S.grid, S.gstep, Ref(((Inf, Inf, Inf), 0.0, 0.0)))
_movenurbs(S::NurbsSurface, f, flip) = NurbsSurface(S.pu, S.pv, S.U, S.V, map(f, S.P), S.W; sense = flip ? -S.sense : S.sense)
_transform(S::NurbsSurface, M::PGA.Motor) = _movenurbs(S, p -> _move(M, p), false)
# (a mirror image's S_u × S_v turns inward)
_reflect(S::NurbsSurface, pl::PGA.Plane) = _movenurbs(S, p -> _move(pl, p), true)
_coincident(A::NurbsSurface, B::NurbsSurface, tol) = A.P == B.P && A.W == B.W && A.U == B.U && A.V == B.V ? (A.sense == B.sense ? :same : :opposite) : nothing
_meet(A::NurbsSurface, B::Surface, tol) = _unsupported("a NURBS surface")
_meet(B::Surface, A::NurbsSurface, tol) = _unsupported("a NURBS surface")
_meet(A::NurbsSurface, B::NurbsSurface, tol) = _coincident(A, B, tol) === nothing ? _unsupported("a NURBS surface") : :coincident
_meet(A::NurbsSurface, B::PipeSurface, tol) = _unsupported("a NURBS surface")
_meet(B::PipeSurface, A::NurbsSurface, tol) = _unsupported("a NURBS surface")
_offset(S::NurbsSurface, d) = NurbsOffset(S, d)

# points of the patch within a box (seeds for tracing its meets): within the samples'
# spacing of it, however thin the box
function _nurbspoints(S::NurbsSurface, lo::V3, hi::V3)
    m = 0.05 * _norm(_sub(hi, lo)) + S.gstep
    [q for (_, _, q) in S.grid if all(j -> lo[j] - m <= q[j] <= hi[j] + m, 1:3)]
end

# A patch moved by d against its outward normal (into the solid): each point moved along
# the patch's normal there (an exact offset; for a wall thinner than the patch's radii of
# curvature its normal lines are the patch's, and its parameters those of the patch's
# nearest point). Hollow lofts' insides, and fillets' spines between lofts' faces.
function NurbsOffset(S::NurbsSurface, d::Real)
    O = NurbsOffset(S, Float64(d), Tuple{Float64,Float64,V3}[], 0.0)
    grid = [(u, v, _npoint(O, u, v)) for (u, v, _) in S.grid]
    NurbsOffset(S, Float64(d), grid, S.gstep + 2abs(d))
end
_sdist(O::NurbsOffset, p::V3) = _sdist(O.S, p) + O.d
_normal_at(O::NurbsOffset, p::V3) = _normal_at(O.S, p)
_nnear(O::NurbsOffset, p::V3) = _nnear(O.S, p)
# the patch's outward unit normal at (u, v)
_nnormal(S::NurbsSurface, u, v) = ((_, Xu, Xv) = _nders(S, u, v); _mul(_unit(_cross(Xu, Xv)), S.sense))
_npoint(O::NurbsOffset, u, v) = _sub(_npoint(O.S, u, v), _mul(_nnormal(O.S, u, v), O.d))
function _nders(O::NurbsOffset, u, v)
    X, Xu, Xv = _nders(O.S, u, v)
    n = _mul(_unit(_cross(Xu, Xv)), O.S.sense)
    h = 1e-6
    nu = _mul(_sub(_nnormal(O.S, u + h, v), _nnormal(O.S, u - h, v)), 1 / 2h)
    nv = _mul(_sub(_nnormal(O.S, u, v + h), _nnormal(O.S, u, v - h)), 1 / 2h)
    _sub(X, _mul(n, O.d)), _sub(Xu, _mul(nu, O.d)), _sub(Xv, _mul(nv, O.d))
end
function _nurbspoints(O::NurbsOffset, lo::V3, hi::V3)
    m = 0.05 * _norm(_sub(hi, lo)) + O.gstep
    [q for (_, _, q) in O.grid if all(j -> lo[j] - m <= q[j] <= hi[j] + m, 1:3)]
end
_sense(S::NurbsSurface) = S.sense
_sense(O::NurbsOffset) = O.S.sense
_su(S::NurbsSurface) = S.su
_su(O::NurbsOffset) = O.S.su
_sv(S::NurbsSurface) = S.sv
_sv(O::NurbsOffset) = O.S.sv
_base(S::NurbsSurface) = S
_base(O::NurbsOffset) = O.S
_flip(O::NurbsOffset) = NurbsOffset(_flip(O.S), -O.d)
_transform(O::NurbsOffset, M::PGA.Motor) = NurbsOffset(_transform(O.S, M), O.d)
_reflect(O::NurbsOffset, pl::PGA.Plane) = NurbsOffset(_reflect(O.S, pl), O.d)
function _coincident(A::NurbsOffset, B::NurbsOffset, tol)
    c = _coincident(A.S, B.S, tol)
    c === :same && A.d == B.d && return :same
    c === :opposite && A.d == -B.d && return :opposite
    nothing
end
_offset(O::NurbsOffset, d) = NurbsOffset(O.S, O.d + d)
_meet(A::NurbsOffset, B::Surface, tol) = _unsupported("an offset NURBS surface")
_meet(B::Surface, A::NurbsOffset, tol) = _unsupported("an offset NURBS surface")
_meet(A::NurbsOffset, B::NurbsOffset, tol) = _coincident(A, B, tol) === nothing ? _unsupported("an offset NURBS surface") : :coincident
_meet(A::NurbsOffset, B::NurbsSurface, tol) = _unsupported("an offset NURBS surface")
_meet(A::NurbsSurface, B::NurbsOffset, tol) = _unsupported("an offset NURBS surface")
_meet(A::NurbsOffset, B::PipeSurface, tol) = _unsupported("an offset NURBS surface")
_meet(A::PipeSurface, B::NurbsOffset, tol) = _unsupported("an offset NURBS surface")
# offsets as fillets need them: exact where the kernel has them, implicit for patches
_filletoffset(S::Surface, d) = _offset(S, d)
_filletoffset(S::NurbsSurface, d) = NurbsOffset(S, d)
_inpatch(S::Union{NurbsSurface,NurbsOffset}, x::V3) = all(t -> -0.1 <= t <= 1.1, _nnear(S, x)[1:2])

# where the ray p + s d meets the patch: sign changes of the distance, sampled finely within
# the patch's box, kept where the point is on the patch
function _rayhits(S::_Patch, p::V3, d::V3)
    pts = [q for (_, _, q) in S.grid]     # (an offset's grid: its own points)
    lo = ntuple(k -> minimum(q[k] for q in pts), 3)
    hi = ntuple(k -> maximum(q[k] for q in pts), 3)
    size = _norm(_sub(hi, lo))
    # (padded: a flat patch's box has no thickness, through which no ray would pass)
    m = 0.01 * size
    lo, hi = _sub(lo, (m, m, m)), _add(hi, (m, m, m))
    s0, s1 = -Inf, Inf
    for k in 1:3
        if abs(d[k]) < 1e-300
            lo[k] <= p[k] <= hi[k] || return Float64[]
        else
            a, b = (lo[k] - p[k]) / d[k], (hi[k] - p[k]) / d[k]
            s0, s1 = max(s0, min(a, b)), min(s1, max(a, b))
        end
    end
    s0 < s1 || return Float64[]
    f(s) = _sdist(S, _add(p, _mul(d, s)))
    n = max(2, ceil(Int, (s1 - s0) * _norm(d) / (size / 200)))
    out = Float64[]
    sa, fa = s0, f(s0)
    for i in 1:n
        sb = s0 + (s1 - s0) * i / n
        fb = f(sb)
        if (fa > 0) != (fb > 0)
            a, b, ga = sa, sb, fa
            for _ in 1:60
                m = (a + b) / 2
                gm = f(m)
                (gm > 0) == (ga > 0) ? ((a, ga) = (m, gm)) : (b = m)
            end
            x = _add(p, _mul(d, (a + b) / 2))
            u, v = _nnear(S, x)
            # (a sign change where the nearest point jumps is no hit)
            _norm(_sub(_npoint(S, u, v), x)) <= 1e-7 * size && push!(out, (a + b) / 2)
        end
        sa, fa = sb, fb
    end
    out
end

# --- faces on a patch: loops, measures, meshes --------------------------------------------------

# circles (a loft's profile arcs) as images of curves: the parameter range and derivative,
# and their plane (which the patch crosses there)
_crange(C::Circle3) = (true, 0.0, 2π)
function _cpointd(C::Circle3, θ)
    e1, e2 = _circleframe(C)
    _cpoint(C, θ), _add(_mul(e1, -C.r * sin(θ)), _mul(e2, C.r2 * cos(θ)))
end
_crossing(S::_Patch, C::Circle3) = (n = _unit(C.n); p -> _dot(_sub(p, C.c), n))

function _loops2d(s::Solid, f::Face, S::_Patch)
    [map(l) do e
        pa, pb = s.vertices[e.a], s.vertices[e.b]
        e.k == 0 && return _seg(_nurbs2d(S, pa), _nurbs2d(S, pb))      # (a loft's rulings and straight edges)
        C = s.circles[abs(e.k)]
        t0 = _cangle(C, pa)
        _genpiece(_tr2(S, C), t0, t0 + sign(e.k) * _sweep(s, e))
    end for l in f.loops]
end
# the point and the domain's X_U × X_V at (U, V) for all V, at U
_njacat(S::_Patch, U) = V -> begin
    X, Xu, Xv = _nders(S, U / _su(S), V / _sv(S))
    X, _mul(_cross(Xu, Xv), 1 / (_su(S) * _sv(S)))
end
function _nurbssign(S::_Patch, lps)
    q = first(first(lps)).a
    c = reduce((a, b) -> _add(a, b), (p.a for l in lps for p in l))
    m = _mul(c, 1 / sum(length, lps))                   # (inside the loop, roughly)
    x, n = _njacat(S, m[1])(m[2])
    _dot(n, _normal_at(S, x)) > 0 ? 1.0 : -1.0
end
_facearea(s::Solid, f::Face, S::_Patch) = (lps = _loops2d(s, f); _nurbssign(S, lps) * _pipegreen(U -> (J = _njacat(S, U); V -> _norm(J(V)[2])), lps))
function _facevolume(s::Solid, f::Face, S::_Patch)
    lps = _loops2d(s, f)
    σ = _nurbssign(S, lps)
    σ * _pipegreen(U -> (J = _njacat(S, U); V -> (xn = J(V); σ * _dot(xn[1], xn[2]))), lps) / 3
end
function _mesh!(tris, ix, s::Solid, f::Face, S::_Patch, lps, n)
    m = n isa _Res ? n.n : n
    du, dv = _nsteps(S, lps, n)
    _stripmesh!(tris, ix, lps, (u, v) -> _to3d(S, (u, v)), min(du, _su(S) / max(8, m ÷ 2)), min(dv, _sv(S) / max(2, m ÷ 8)), _nurbssign(S, lps) < 0; n = m)
end
# Mesh steps in the domain along u and v: turning at most 2π/n per step (as arcs do), and with
# chords within the tolerance, by the patch's curvature across each direction (sampled over the
# face's part of the domain).
function _nsteps(S::_Patch, lps, n)
    m = n isa _Res ? n.n : n
    tol = n isa _Res ? n.tol : 0.0
    qs = [_at(p, t) for l in lps for p in l for t in (0.0, 0.5)]
    (u0, u1), (v0, v1) = extrema(first, qs), extrema(last, qs)
    K = 24
    hu, hv = max(u1 - u0, 1e-9) / K, max(v1 - v0, 1e-9) / K
    X(u, v) = _to3d(S, (u, v))
    best = [Inf, Inf]
    for i in 0:K, j in 0:K
        u, v = u0 + i * hu, v0 + j * hv
        x = X(u, v)
        xu, xv = _sub(X(u + hu, v), X(u - hu, v)), _sub(X(u, v + hv), X(u, v - hv))
        nrm = _cross(xu, xv)
        _norm(nrm) > 0 || continue
        nrm = _unit(nrm)
        for (k, (h, d1, x2)) in enumerate(((hu, xu, _add(X(u + hu, v), X(u - hu, v))), (hv, xv, _add(X(u, v + hv), X(u, v - hv)))))
            c = abs(_dot(_sub(x2, _mul(x, 2.0)), nrm)) / h^2      # |X''·n|
            c > 1e-12 || continue
            s = _norm(d1) / 2h                                     # |X'|
            Δ = 2π * s / (m * c)
            tol > 0 && (Δ = min(Δ, sqrt(8tol / c)))
            best[k] = min(best[k], Δ)
        end
    end
    (max(best[1], (u1 - u0) / 512), max(best[2], (v1 - v0) / 512))
end

# --- NURBS curves (a loft's edges along it) ------------------------------------------------------

"""
    Nurbs3

A rational B-spline curve of degree `p` with knots `U` (on [0, 1]), control points `P` and
weights `W`, run the way `dir` says (as the edges of lofts through more than two profiles).
Its parameter runs over [0.5, 5.5] as a traced curve's does (resolutions by the turn see a
whole curve as most of one).
"""
struct Nurbs3 <: _Curve3
    p::Int
    U::Vector{Float64}
    P::Vector{V3}
    W::Vector{Float64}
    dir::Int
end
_isellipse(::Nurbs3) = false
_reversed(C::Nurbs3) = Nurbs3(C.p, C.U, C.P, C.W, -C.dir)
_movecurve(C::Nurbs3, P, D, flip::Bool) = Nurbs3(C.p, C.U, map(P, C.P), C.W, C.dir)
_crange(C::Nurbs3) = (false, minmax(0.5C.dir, 5.5C.dir)...)
_nknot(C::Nurbs3, s) = (C.dir * s - 0.5) / 5
function _nc(C::Nurbs3, t)
    i = _nspan(C.U, C.p, t)
    N, D = _nbasisd4(C.U, C.p, i, t)
    A = Ad = (0.0, 0.0, 0.0)
    w = wd = 0.0
    for a in 0:C.p
        k = i - C.p + a
        q = _mul(C.P[k], C.W[k])
        A = _add(A, _mul(q, N[a+1])); Ad = _add(Ad, _mul(q, D[a+1]))
        w += C.W[k] * N[a+1]; wd += C.W[k] * D[a+1]
    end
    X = _mul(A, 1 / w)
    X, _mul(_sub(Ad, _mul(X, wd)), 1 / w)
end
_cpoint(C::Nurbs3, s) = _nc(C, _nknot(C, s))[1]
_cpointd(C::Nurbs3, s) = ((X, Xd) = _nc(C, _nknot(C, s)); (X, _mul(Xd, C.dir / 5)))
function _cangle(C::Nurbs3, p::V3)
    ts = range(-0.1, 1.1; length = 121)
    t = ts[argmin([_norm(_sub(_nc(C, t)[1], p)) for t in ts])]
    for _ in 1:30
        X, Xd = _nc(C, t)
        dt = _dot(_sub(p, X), Xd) / _dot(Xd, Xd)
        t += dt
        abs(dt) < 1e-15 && break
    end
    C.dir * (0.5 + 5t)
end
_oncurve(C::Nurbs3, p::V3, tol) = _norm(_sub(_cpoint(C, _cangle(C, p)), p)) <= tol
function _circleid!(cs::AbstractVector, C::Nurbs3, tol)
    for (k, D) in enumerate(cs)
        D isa Nurbs3 && D.P == C.P && D.W == C.W && D.U == C.U || continue
        return D.dir == C.dir ? k : -k
    end
    push!(cs, C)
    length(cs)
end
# on a patch, such an edge is a line of constant u: what crosses it is u
function _crossing(S::_Patch, C::Nurbs3)
    u0 = round(_nnear(S, _cpoint(C, C.dir * 3.0))[1])
    p -> _nnear(S, p)[1] - u0
end
# on another surface (a plane through a seam of a loft): the offset across the curve in the
# surface's tangent plane
function _crossing(S::Surface, C::Nurbs3)
    p -> begin
        t = _cangle(C, p)
        q, d = _cpointd(C, t)
        _dot(_sub(p, q), _cross(_normal_at(S, q), d))
    end
end

# A curve on a patch moved by d against the patch's normal: a seam between two patches
# meeting smoothly (a loft's edge along it), offset as the patches are. (Their offsets meet
# tangentially there, where tracing their meet can't.)
struct OffsetCurve3 <: _Curve3
    C::_Curve3
    S::NurbsSurface
    d::Float64
end
_isellipse(::OffsetCurve3) = false
_reversed(C::OffsetCurve3) = OffsetCurve3(_reversed(C.C), C.S, C.d)
_movecurve(C::OffsetCurve3, P, D, flip::Bool) = OffsetCurve3(_movecurve(C.C, P, D, flip), _movenurbs(C.S, P, flip), C.d)
_crange(C::OffsetCurve3) = _crange(C.C)
_cpoint(C::OffsetCurve3, s) = (x = _cpoint(C.C, s); _sub(x, _mul(_normal_at(C.S, x), C.d)))
function _cpointd(C::OffsetCurve3, s)
    h = 1e-4
    p1, m1, p2, m2 = _cpoint(C, s + h), _cpoint(C, s - h), _cpoint(C, s + 2h), _cpoint(C, s - 2h)
    _cpoint(C, s), _mul(_sub(_mul(_sub(p1, m1), 8.0), _sub(p2, m2)), 1 / 12h)
end
_cangle(C::OffsetCurve3, p::V3) = _cangle(C.C, _add(p, _mul(_normal_at(C.S, p), C.d)))
_oncurve(C::OffsetCurve3, p::V3, tol) = _norm(_sub(_cpoint(C, _cangle(C, p)), p)) <= tol
function _circleid!(cs::AbstractVector, C::OffsetCurve3, tol)
    closed, a, b = _crange(C)
    ts = [a + (b - a) * f for f in (0.3, 0.5, 0.7)]
    for (k, D) in enumerate(cs)
        D isa OffsetCurve3 && all(t -> _oncurve(D, _cpoint(C, t), tol), ts) || continue
        x = _cpoint(C, ts[2])
        same = _dot(_cpointd(C, ts[2])[2], _cpointd(D, _cangle(D, x))[2]) > 0
        return same ? k : -k
    end
    push!(cs, C)
    length(cs)
end
# on a patch, such a seam is a line of constant u (as its base curve is on the base patch)
function _crossing(S::_Patch, C::OffsetCurve3)
    closed, a, b = _crange(C)
    u0 = round(_nnear(S, _cpoint(C, (a + b) / 2))[1])
    p -> _nnear(S, p)[1] - u0
end
function _crossing(S::Surface, C::OffsetCurve3)
    p -> begin
        q, d = _cpointd(C, _cangle(C, p))
        _dot(_sub(p, q), _cross(_normal_at(S, q), d))
    end
end
# a straight segment as a curve (for offsetting a loft's straight seams)
_line3(a::V3, b::V3) = Nurbs3(1, [0.0, 0.0, 1.0, 1.0], [a, b], [1.0, 1.0], 1)
