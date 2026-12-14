# A parametric feature history with persistent face names.

"""
    Feature

A step of a [`Model`](@ref): a function `make(p)` or `make(p, m)` of the parameters `p`
(and of the model `m`, whose bodies are those built by earlier features) that returns a
solid (or `nothing` for features without geometry, such as sketches or work planes),
and how it enters the bodies: `:new` (a body named after the feature), `:join`,
`:cut` or `:intersect` (with the body `target`, by default the latest one), or `:modify`:
the solid replaces the target (`make(p, m)` gets it as `body(m, target)`, e.g. to fillet
it or combine it with other bodies), and only its new faces are named after the feature
(faces from bodies of the model keep their `Feature:` names).
"""
mutable struct Feature
    name::String
    make::Any
    op::Symbol
    target::String
    suppressed::Bool
end

"""
    Model()

A feature history: named parameters and an ordered list of features, rebuilt from the
start whenever they change. Faces are named after the feature that made them and the
face of its solid (`"Base:+z"`, `"Hole:side"`, `"Pad:side:3"`), and keep those names
through later booleans, so that they can be referred to across rebuilds.

```julia
m = Model()
param!(m, :w, 40)
feature!(m, "Base", p -> box((0, 0, 0), (p.w, 20, 5)))
feature!(m, "Hole", p -> cylinder((p.w / 2, 10, -1), 3, 7); op = :cut)
param!(m, :w, 60)              # rebuilds: the hole moves with the width
body(m)                        # the solid named "Base"
placement(body(m), "Base:+z")  # a motor onto the top face, e.g. for a sketch
```
"""
mutable struct Model
    params::Dict{Symbol,Float64}
    features::Vector{Feature}
    bodies::Dict{String,Solid}
    order::Vector{String}
    errors::Dict{String,String}
end
Model() = Model(Dict{Symbol,Float64}(), Feature[], Dict{String,Solid}(), String[], Dict{String,String}())

# the parameters as seen by features: p.w or p[:w]
struct Params
    d::Dict{Symbol,Float64}
end
Base.getproperty(p::Params, k::Symbol) = getfield(p, :d)[k]
Base.getindex(p::Params, k::Symbol) = getfield(p, :d)[k]
Base.haskey(p::Params, k::Symbol) = haskey(getfield(p, :d), k)
Base.propertynames(p::Params) = collect(keys(getfield(p, :d)))

"""
    param!(m, name, value)
    feature!(m, name, make; op = :new, target = "")
    edit!(m, name; make, op, target)
    suppress!(m, name, suppressed = true)
    remove!(m, name)

Change the history; each rebuilds the model. Features that fail are skipped and their
errors kept in `m.errors` (by feature name), as in a CAD history.
"""
param!(m::Model, name::Symbol, value::Real) = (m.params[name] = Float64(value); rebuild!(m))
function feature!(m::Model, name::AbstractString, make; op::Symbol = :new, target::AbstractString = "")
    any(f -> f.name == name, m.features) && throw(ArgumentError("a feature named $name exists"))
    op in (:new, :join, :cut, :intersect, :modify) || throw(ArgumentError("op must be :new, :join, :cut, :intersect or :modify"))
    push!(m.features, Feature(name, make, op, target, false))
    rebuild!(m)
end
function _feature(m::Model, name)
    k = findfirst(f -> f.name == name, m.features)
    k === nothing && throw(ArgumentError("no feature named $name"))
    m.features[k]
end
function edit!(m::Model, name::AbstractString; make = nothing, op = nothing, target = nothing)
    f = _feature(m, name)
    make === nothing || (f.make = make)
    op === nothing || (f.op = op)
    target === nothing || (f.target = target)
    rebuild!(m)
end
suppress!(m::Model, name::AbstractString, suppressed::Bool = true) = (_feature(m, name).suppressed = suppressed; rebuild!(m))
remove!(m::Model, name::AbstractString) = (filter!(f -> f.name != name, m.features); rebuild!(m))

"""
    rebuild!(m) -> m

Evaluate the features in order.
"""
function rebuild!(m::Model)
    empty!(m.bodies)
    empty!(m.order)
    empty!(m.errors)
    for f in m.features
        apply!(m, f)
    end
    m
end

"""
    apply!(m, f::Feature) -> Model

Apply one feature to the bodies of `m` (as [`rebuild!`](@ref) does for each in turn, for
callers that rebuild incrementally); an error is recorded in `m.errors`.
"""
function apply!(m::Model, f::Feature)
    f.suppressed && return m
    P = Params(m.params)
    try
        s = applicable(f.make, P, m) ? f.make(P, m) : f.make(P)
        s === nothing && return m
        s isa Solid || throw(ArgumentError("the feature returned a $(typeof(s)), not a Solid"))
        if f.op == :modify
            # the target body changed in place (a fillet, or a boolean with other
            # bodies): only new faces get the feature's name; faces of the model's
            # bodies keep theirs
            isempty(m.order) && throw(ArgumentError("there is no body to modify"))
            t = isempty(f.target) ? m.order[end] : f.target
            haskey(m.bodies, t) || throw(ArgumentError("there is no body named $t"))
            old = Set(facenames(m.bodies[t]))
            m.bodies[t] = Solid(s.vertices, s.circles, [Face(g.surface, g.loops, g.name in old || occursin(':', g.name) ? g.name : "$(f.name):$(g.name)") for g in s.faces])
            return m
        end
        s = _prefixed(s, f.name)
        if f.op == :new
            m.bodies[f.name] = s
            push!(m.order, f.name)
        else
            isempty(m.order) && throw(ArgumentError("there is no body to $(f.op)"))
            t = isempty(f.target) ? m.order[end] : f.target
            haskey(m.bodies, t) || throw(ArgumentError("there is no body named $t"))
            b = m.bodies[t]
            m.bodies[t] = f.op == :join ? b ∪ s : f.op == :cut ? setdiff(b, s) : b ∩ s
        end
    catch e
        m.errors[f.name] = sprint(showerror, e)
    end
    m
end

"""
    body(m, name = latest) -> Solid
    bodies(m) -> Vector{Solid}
"""
body(m::Model, name::AbstractString = m.order[end]) = m.bodies[name]
bodies(m::Model) = [m.bodies[n] for n in m.order]

"""
    placement(s, facename; index = 1) -> PGA3D.Motor

A motor from the `xy` plane onto a planar face (`index` picks among faces of the same
name): the origin goes to the face's centroid, `z` to its outward normal. With
it, sketches and features can be placed on faces, and follow them when the model changes.
"""
function placement(s::Solid, facename::AbstractString; index::Int = 1)
    fs = faces(s, facename)
    isempty(fs) && throw(ArgumentError("no face named $facename"))
    f = fs[index]
    f.surface isa PlaneSurface || throw(ArgumentError("the face $facename is not planar"))
    # the area centroid (Green's theorem in the plane: x̄ A = ∮ x²/2 dy, ȳ A = -∮ y²/2 dx)
    lps = _loops2d(s, f)
    A = sum(_area2, lps)
    mom(g) = sum(p -> _gaussconv(u -> g(_at(p, u), _dpiece(p, u)), 0.0, 1.0, 8), reduce(vcat, lps))
    c = (mom((q, d) -> q[1]^2 / 2 * d[2]) / A, -mom((q, d) -> q[2]^2 / 2 * d[1]) / A)
    o = _to3d(f.surface, c)
    _, u, v = _frame(f.surface)
    _framemotor(o, u, v)
end

# the motor taking the standard frame to the right-handed frame (o; u, v, u × v)
function _framemotor(o::V3, u::V3, v::V3)
    n = _cross(u, v)
    # the rotation matrix [u v n]: its axis and angle
    tr = u[1] + v[2] + n[3]
    ax = (v[3] - n[2], n[1] - u[3], u[2] - v[1])
    θ = atan(_norm(ax) / 2, (tr - 1) / 2)
    M = PGA.translation(o...)
    abs(θ) < 1e-12 && return M
    if _norm(ax) < 1e-9          # a half turn: the axis from the symmetric part
        R = ((u[1], v[1], n[1]), (u[2], v[2], n[2]), (u[3], v[3], n[3]))
        k = argmax((R[1][1], R[2][2], R[3][3]))
        ax = _unit(ntuple(j -> R[j][k] + (j == k ? 1.0 : 0.0), 3))      # a column of R + I = 2aaᵀ
    end
    a = _unit(ax)
    M * PGA.rotation(PGA.Line(PGA.Point(0.0, 0.0, 0.0), PGA.Point(a...)), θ)
end
