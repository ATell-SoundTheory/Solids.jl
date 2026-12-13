# Polygon triangulation with holes: a port of the core of Mapbox's earcut
# (https://github.com/mapbox/earcut), without its z-order speedup for large polygons.
#
# ISC License
#
# Copyright (c) 2016, Mapbox
#
# Permission to use, copy, modify, and/or distribute this software for any purpose
# with or without fee is hereby granted, provided that the above copyright notice
# and this permission notice appear in all copies.
#
# THE SOFTWARE IS PROVIDED "AS IS" AND ISC DISCLAIMS ALL WARRANTIES WITH REGARD TO
# THIS SOFTWARE INCLUDING ALL IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS.
# IN NO EVENT SHALL ISC BE LIABLE FOR ANY SPECIAL, DIRECT, INDIRECT, OR CONSEQUENTIAL
# DAMAGES OR ANY DAMAGES WHATSOEVER RESULTING FROM LOSS OF USE, DATA OR PROFITS,
# WHETHER IN AN ACTION OF CONTRACT, NEGLIGENCE OR OTHER TORTIOUS ACTION, ARISING OUT
# OF OR IN CONNECTION WITH THE USE OR PERFORMANCE OF THIS SOFTWARE.

mutable struct _Node
    i::Int
    x::Float64
    y::Float64
    prev::_Node
    next::_Node
    steiner::Bool
    _Node(i, x, y) = (n = new(i, x, y); n.prev = n; n.next = n; n.steiner = false; n)
end

_ar(p, q, r) = (q.y - p.y) * (r.x - q.x) - (q.x - p.x) * (r.y - q.y)
_eq(p, q) = p.x == q.x && p.y == q.y

function _insert(i, x, y, last::Union{_Node,Nothing})
    p = _Node(i, x, y)
    if last !== nothing
        p.next = last.next
        p.prev = last
        last.next.prev = p
        last.next = p
    end
    p
end
_remove!(p::_Node) = (p.next.prev = p.prev; p.prev.next = p.next; nothing)

# a circular list of the points idx, counterclockwise if ccw (else clockwise)
function _ring(pts, idx, ccw::Bool)
    s = sum(k -> (pts[idx[mod1(k - 1, end)]][1] - pts[idx[k]][1]) * (pts[idx[k]][2] + pts[idx[mod1(k - 1, end)]][2]), eachindex(idx))
    last = nothing
    for i in (ccw == (s > 0) ? idx : reverse(idx))
        last = _insert(i, pts[i][1], pts[i][2], last)
    end
    if last !== nothing && _eq(last, last.next)
        _remove!(last)
        last = last.next
    end
    last
end

# remove duplicate and collinear points
function _filter(start::Union{_Node,Nothing}, stop::Union{_Node,Nothing} = start)
    start === nothing && return nothing
    stop === nothing && (stop = start)
    p = start
    while true
        again = false
        if !p.steiner && (_eq(p, p.next) || _ar(p.prev, p, p.next) == 0)
            _remove!(p)
            p = stop = p.prev
            p === p.next && break
            again = true
        else
            p = p.next
        end
        (again || p !== stop) || break
    end
    stop
end

function _inside_tri(ax, ay, bx, by, cx, cy, px, py)
    (cx - px) * (ay - py) >= (ax - px) * (cy - py) && (ax - px) * (by - py) >= (bx - px) * (ay - py) &&
        (bx - px) * (cy - py) >= (cx - px) * (by - py)
end

function _isear(ear::_Node)
    a, b, c = ear.prev, ear, ear.next
    _ar(a, b, c) >= 0 && return false   # reflex
    p = ear.next.next
    while p !== ear.prev
        !(a.x == p.x && a.y == p.y) && _inside_tri(a.x, a.y, b.x, b.y, c.x, c.y, p.x, p.y) && _ar(p.prev, p, p.next) >= 0 && return false
        p = p.next
    end
    true
end

function _earcut!(tris, ear::Union{_Node,Nothing}, pass::Int)
    ear === nothing && return
    stop = ear
    while ear.prev !== ear.next
        prev, next = ear.prev, ear.next
        if _isear(ear)
            push!(tris, (prev.i, ear.i, next.i))
            _remove!(ear)
            ear = next.next
            stop = next.next
            continue
        end
        ear = next
        if ear === stop
            if pass == 0
                _earcut!(tris, _filter(ear), 1)
            elseif pass == 1
                _earcut!(tris, _cure!(tris, _filter(ear)), 2)
            else
                _split!(tris, ear)
            end
            break
        end
    end
end

_sgn(x) = x > 0 ? 1 : x < 0 ? -1 : 0
_onseg(p, q, r) = q.x <= max(p.x, r.x) && q.x >= min(p.x, r.x) && q.y <= max(p.y, r.y) && q.y >= min(p.y, r.y)
function _crosses(p1, q1, p2, q2)
    o1, o2, o3, o4 = _sgn(_ar(p1, q1, p2)), _sgn(_ar(p1, q1, q2)), _sgn(_ar(p2, q2, p1)), _sgn(_ar(p2, q2, q1))
    (o1 != o2 && o3 != o4) || (o1 == 0 && _onseg(p1, p2, q1)) || (o2 == 0 && _onseg(p1, q2, q1)) ||
        (o3 == 0 && _onseg(p2, p1, q2)) || (o4 == 0 && _onseg(p2, q1, q2))
end

_locallyinside(a, b) = _ar(a.prev, a, a.next) < 0 ? _ar(a, b, a.next) >= 0 && _ar(a, a.prev, b) >= 0 :
                       _ar(a, b, a.prev) < 0 || _ar(a, a.next, b) < 0

# go through local self-intersections and fix them with a triangle
function _cure!(tris, start::Union{_Node,Nothing})
    start === nothing && return nothing
    p = start
    while true
        a, b = p.prev, p.next.next
        if !_eq(a, b) && _crosses(a, p, p.next, b) && _locallyinside(a, b) && _locallyinside(b, a)
            push!(tris, (a.i, p.i, b.i))
            _remove!(p)
            _remove!(p.next)
            p = start = b
        end
        p = p.next
        p === start && break
    end
    _filter(p)
end

function _intersectspoly(a, b)
    p = a
    while true
        p.i != a.i && p.next.i != a.i && p.i != b.i && p.next.i != b.i && _crosses(p, p.next, a, b) && return true
        p = p.next
        p === a && return false
    end
end

function _middleinside(a, b)
    p, inside = a, false
    px, py = (a.x + b.x) / 2, (a.y + b.y) / 2
    while true
        if (p.y > py) != (p.next.y > py) && p.next.y != p.y && px < (p.next.x - p.x) * (py - p.y) / (p.next.y - p.y) + p.x
            inside = !inside
        end
        p = p.next
        p === a && return inside
    end
end

function _validdiagonal(a, b)
    a.next.i != b.i && a.prev.i != b.i && !_intersectspoly(a, b) &&
        ((_locallyinside(a, b) && _locallyinside(b, a) && _middleinside(a, b) && (_ar(a.prev, a, b.prev) != 0 || _ar(a, b.prev, b) != 0)) ||
         (_eq(a, b) && _ar(a.prev, a, a.next) > 0 && _ar(b.prev, b, b.next) > 0))
end

# link a and b with a bridge; returns the copy of b in the second polygon
function _splitpoly(a::_Node, b::_Node)
    a2, b2 = _Node(a.i, a.x, a.y), _Node(b.i, b.x, b.y)
    an, bp = a.next, b.prev
    a.next = b
    b.prev = a
    a2.next = an
    an.prev = a2
    b2.next = a2
    a2.prev = b2
    bp.next = b2
    b2.prev = bp
    b2
end

function _split!(tris, start::_Node)
    a = start
    while true
        b = a.next.next
        while b !== a.prev
            if a.i != b.i && _validdiagonal(a, b)
                c = _splitpoly(a, b)
                _earcut!(tris, _filter(a, a.next), 0)
                _earcut!(tris, _filter(c, c.next), 0)
                return
            end
            b = b.next
        end
        a = a.next
        a === start && return
    end
end

_sectorcontains(m, p) = _ar(m.prev, m, p.prev) < 0 && _ar(p.next, m, m.next) < 0

function _holebridge(hole::_Node, outer::_Node)
    p = outer
    hx, hy = hole.x, hole.y
    qx = -Inf
    m = nothing
    # the nearest edge to the left of the hole's leftmost point
    while true
        if hy <= p.y && hy >= p.next.y && p.next.y != p.y
            x = p.x + (hy - p.y) * (p.next.x - p.x) / (p.next.y - p.y)
            if x <= hx && x > qx
                qx = x
                m = p.x < p.next.x ? p : p.next
                x == hx && return m
            end
        end
        p = p.next
        p === outer && break
    end
    m === nothing && return nothing
    # points inside the triangle (hole, intersection, m) block it: take the one at the smallest angle
    stop = m
    mx, my = m.x, m.y
    tanmin = Inf
    p = m
    while true
        if hx >= p.x && p.x >= mx && hx != p.x &&
           _inside_tri(hy < my ? hx : qx, hy, mx, my, hy < my ? qx : hx, hy, p.x, p.y)
            t = abs(hy - p.y) / (hx - p.x)
            if _locallyinside(p, hole) && (t < tanmin || (t == tanmin && (p.x > m.x || (p.x == m.x && _sectorcontains(m, p)))))
                m = p
                tanmin = t
            end
        end
        p = p.next
        p === stop && break
    end
    m
end

function _leftmost(start::_Node)
    p = l = start
    while true
        (p.x < l.x || (p.x == l.x && p.y < l.y)) && (l = p)
        p = p.next
        p === start && return l
    end
end

"""
    _triangulate2d(pts, outer, holes) -> triangles

Triangles (index triples into `pts`, counterclockwise) of the region bounded by the loop
`outer` with the loops `holes` cut out (indices into `pts`; any orientation).
"""
function _triangulate2d(pts::Vector{V2}, outer::Vector{Int}, holes::Vector{Vector{Int}} = Vector{Int}[])
    tris = NTuple{3,Int}[]
    node = _ring(pts, outer, true)
    (node === nothing || node.next === node.prev) && return tris
    starts = _Node[]
    for h in holes
        l = _ring(pts, h, false)
        l === nothing && continue
        l === l.next && (l.steiner = true)
        push!(starts, _leftmost(l))
    end
    sort!(starts; by = n -> (n.x, n.y))
    for h in starts
        b = _holebridge(h, node)
        b === nothing && continue
        r = _splitpoly(b, h)
        _filter(r, r.next)
        node = _filter(b, b.next)
    end
    _earcut!(tris, node, 0)
    tris
end
