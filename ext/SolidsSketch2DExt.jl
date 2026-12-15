# Extruding and revolving Sketch2D profiles and regions.
module SolidsSketch2DExt

using Solids
using Sketch2D: Sketch2D, Sketch, Profile, Region, SegmentShape, ArcShape, CircleShape, regions

_piece(sh::SegmentShape) = segment2d(sh.a, sh.b)
_piece(sh::ArcShape) = arc2d(sh.center, sh.radius, sh.start, sh.sweep)
_piece(sh::CircleShape) = circle2d(sh.center, sh.radius)
_pieces(p::Profile) = (p.closed || throw(ArgumentError("only closed profiles can be extruded or revolved")); [_piece(sh) for sh in p.shapes])

function _regions(s::Sketch)
    rs = regions(s)
    isempty(rs) && throw(ArgumentError("the sketch has no closed regions"))
    rs
function Solids._sketchloop(s::Sketch)
    rs = _regions(s)
    length(rs) == 1 || throw(ArgumentError("a loft's profile sketch must have one closed region"))
    isempty(rs[1].holes) || throw(ArgumentError("a loft's profile can't have holes yet"))
    _pieces(rs[1].outer)
end

end

# faces are named after the sketch entities they come from (side:12, rev:7)
_tags(r::Region) = [[r.outer.tags]; [h.tags for h in r.holes]]
Solids.extrude(p::Profile, height::Real; kw...) = extrude(_pieces(p), height; tags = [p.tags], kw...)
Solids.extrude(r::Region, height::Real; kw...) = extrude(_pieces(r.outer), height; holes = [_pieces(h) for h in r.holes], tags = _tags(r), kw...)
Solids.extrude(s::Sketch, height::Real; kw...) = reduce(∪, (extrude(r, height; kw...) for r in _regions(s)))

Solids.revolve(p::Profile, angle::Real = 2π; kw...) = revolve(_pieces(p), angle; tags = [p.tags], kw...)
Solids.revolve(r::Region, angle::Real = 2π; kw...) = revolve(_pieces(r.outer), angle; holes = [_pieces(h) for h in r.holes], tags = _tags(r), kw...)
Solids.revolve(s::Sketch, angle::Real = 2π; kw...) = reduce(∪, (revolve(r, angle; kw...) for r in _regions(s)))

Solids.sweep(p::Profile, path::AbstractVector; kw...) = sweep(_pieces(p), path; tags = [p.tags], kw...)
Solids.sweep(r::Region, path::AbstractVector; kw...) = sweep(_pieces(r.outer), path; holes = [_pieces(h) for h in r.holes], tags = _tags(r), kw...)
Solids.sweep(s::Sketch, path::AbstractVector; kw...) = reduce(∪, (sweep(r, path; kw...) for r in _regions(s)))

function Solids._sketchloop(s::Sketch)
    rs = _regions(s)
    length(rs) == 1 || throw(ArgumentError("a loft's profile sketch must have one closed region"))
    isempty(rs[1].holes) || throw(ArgumentError("a loft's profile can't have holes yet"))
    _pieces(rs[1].outer)
end

end
