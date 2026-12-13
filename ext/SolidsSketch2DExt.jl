# Extruding Sketch2D profiles and regions.
module SolidsSketch2DExt

using Solids
using Sketch2D: Sketch2D, Sketch, Profile, Region, SegmentShape, ArcShape, CircleShape, regions

_piece(sh::SegmentShape) = segment2d(sh.a, sh.b)
_piece(sh::ArcShape) = arc2d(sh.center, sh.radius, sh.start, sh.sweep)
_piece(sh::CircleShape) = circle2d(sh.center, sh.radius)
_pieces(p::Profile) = (p.closed || throw(ArgumentError("only closed profiles can be extruded")); [_piece(sh) for sh in p.shapes])

Solids.extrude(p::Profile, height::Real; kw...) = extrude(_pieces(p), height; kw...)
Solids.extrude(r::Region, height::Real; kw...) = extrude(_pieces(r.outer), height; holes = [_pieces(h) for h in r.holes], kw...)

function Solids.extrude(s::Sketch, height::Real; kw...)
    rs = regions(s)
    isempty(rs) && throw(ArgumentError("the sketch has no closed regions"))
    reduce(∪, (extrude(r, height; kw...) for r in rs))
end

end
