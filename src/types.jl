using StaticArrays

"""3D Cartesian vector stored inline on the stack (zero heap allocation)."""
const Vec3 = SVector{3, Float64}

@inline function to_vec3(v::AbstractVector{<:Real})::Vec3
    length(v) == 3 || throw(ArgumentError("Expected a 3-element vector, got length $(length(v))"))
    return Vec3(Float64(v[1]), Float64(v[2]), Float64(v[3]))
end

"""
    NodeSpec(mass, pos; vel=Vec3(0, 0, 0), fixed=false)
    NodeSpec(mass, pos, fixed::Bool)

Immutable specification for a structural point mass.
"""
struct NodeSpec
    mass::Float64
    pos::Vec3
    vel::Vec3
    fixed::Bool

    function NodeSpec(mass::Real, pos::AbstractVector{<:Real}, vel::AbstractVector{<:Real}, fixed::Bool)
        m = Float64(mass)
        isfinite(m) && m > 0 || throw(ArgumentError("Node mass must be finite and > 0, got $mass"))
        p = to_vec3(pos)
        v = to_vec3(vel)
        all(isfinite, p) || throw(ArgumentError("Node position must be finite, got $pos"))
        all(isfinite, v) || throw(ArgumentError("Node velocity must be finite, got $vel"))
        return new(m, p, v, fixed)
    end
end

NodeSpec(mass::Real, pos::AbstractVector{<:Real}; vel::AbstractVector{<:Real}=Vec3(0.0, 0.0, 0.0), fixed::Bool=false) =
    NodeSpec(mass, pos, vel, fixed)

NodeSpec(mass::Real, pos::AbstractVector{<:Real}, fixed::Bool) =
    NodeSpec(mass, pos, Vec3(0.0, 0.0, 0.0), fixed)

"""
    BeamSpec(i, j, stiffness, rest_length, damping=0.0; max_strain=Inf)

Immutable specification for an axial spring-damper element connecting nodes `i` and `j`.
If `max_strain` is finite, the beam fractures once `abs((L - L0) / L0) > max_strain`.
"""
struct BeamSpec
    i::Int
    j::Int
    stiffness::Float64
    rest_length::Float64
    damping::Float64
    max_strain::Float64

    function BeamSpec(i::Integer, j::Integer, stiffness::Real, rest_length::Real, damping::Real=0.0; max_strain::Real=Inf)
        ii, jj = Int(i), Int(j)
        ii >= 1 && jj >= 1 || throw(ArgumentError("Node indices must be >= 1, got ($i, $j)"))
        ii != jj || throw(ArgumentError("Beam endpoints must be distinct, got $i"))
        k = Float64(stiffness)
        l0 = Float64(rest_length)
        d = Float64(damping)
        ms = Float64(max_strain)
        isfinite(k) && k >= 0 || throw(ArgumentError("Beam stiffness must be >= 0, got $stiffness"))
        isfinite(l0) && l0 > 0 || throw(ArgumentError("Beam rest_length must be > 0, got $rest_length"))
        isfinite(d) && d >= 0 || throw(ArgumentError("Beam damping must be >= 0, got $damping"))
        ms > 0 || throw(ArgumentError("Beam max_strain must be > 0, got $max_strain"))
        return new(ii, jj, k, l0, d, ms)
    end
end

"""
    HingeSpec(i, j, k, stiffness, rest_angle=π, damping=0.0)

Immutable specification for a 3-node angular (bending) spring centered at pivot node `j`,
acting on the angle between arm `j -> i` and arm `j -> k`.
"""
struct HingeSpec
    i::Int
    j::Int
    k::Int
    stiffness::Float64
    rest_angle::Float64
    damping::Float64

    function HingeSpec(i::Integer, j::Integer, k::Integer, stiffness::Real, rest_angle::Real=π, damping::Real=0.0)
        ii, jj, kk = Int(i), Int(j), Int(k)
        (ii >= 1 && jj >= 1 && kk >= 1) || throw(ArgumentError("Hinge node indices must be >= 1"))
        (ii != jj && jj != kk && ii != kk) || throw(ArgumentError("Hinge nodes (i, j, k) must be distinct"))
        st = Float64(stiffness)
        ang = Float64(rest_angle)
        dp = Float64(damping)
        isfinite(st) && st >= 0 || throw(ArgumentError("Hinge stiffness must be >= 0"))
        0.0 <= ang <= Float64(π) || throw(ArgumentError("Hinge rest_angle must be in [0, π], got $rest_angle"))
        isfinite(dp) && dp >= 0 || throw(ArgumentError("Hinge damping must be >= 0"))
        return new(ii, jj, kk, st, ang, dp)
    end
end

"""
    GroundPlane(; y=0.0, stiffness=5e4, damping=50.0, friction=0.4)

Horizontal penalty contact plane at height `y` with normal restitution damping and Coulomb friction.
"""
struct GroundPlane
    y::Float64
    stiffness::Float64
    damping::Float64
    friction::Float64

    function GroundPlane(; y::Real=0.0, stiffness::Real=5.0e4, damping::Real=50.0, friction::Real=0.4)
        yy, k, d, mu = Float64(y), Float64(stiffness), Float64(damping), Float64(friction)
        isfinite(yy) || throw(ArgumentError("Ground height must be finite"))
        isfinite(k) && k > 0 || throw(ArgumentError("Ground stiffness must be > 0"))
        isfinite(d) && d >= 0 || throw(ArgumentError("Ground damping must be >= 0"))
        isfinite(mu) && mu >= 0 || throw(ArgumentError("Ground friction must be >= 0"))
        return new(yy, k, d, mu)
    end
end

"""
    UniformGravity(g=Vec3(0.0, -9.81, 0.0))

Callable external acceleration field applying constant acceleration `g` to all free nodes.
"""
struct UniformGravity
    g::Vec3
end

UniformGravity(g::AbstractVector{<:Real}) = UniformGravity(to_vec3(g))
UniformGravity() = UniformGravity(Vec3(0.0, -9.81, 0.0))

@inline (ug::UniformGravity)(t::Float64, idx::Int, pos::AbstractVector{Vec3}, vel::AbstractVector{Vec3})::Vec3 = ug.g

"""
    Structure(nodes, beams; hinges=HingeSpec[], ground=nothing, ext_accel=UniformGravity())

Immutable mechanical structure specification decoupled from mutable simulation state.
"""
struct Structure{F}
    nodes::Vector{NodeSpec}
    beams::Vector{BeamSpec}
    hinges::Vector{HingeSpec}
    masses::Vector{Float64}
    inv_masses::Vector{Float64}
    fixed::BitVector
    ground::Union{Nothing, GroundPlane}
    ext_accel::F

    function Structure(
        nodes::AbstractVector{NodeSpec},
        beams::AbstractVector{BeamSpec};
        hinges::AbstractVector{HingeSpec}=HingeSpec[],
        ground::Union{Nothing, GroundPlane}=nothing,
        ext_accel=UniformGravity(),
    )
        n_nodes = length(nodes)
        n_nodes >= 1 || throw(ArgumentError("Structure must have at least 1 node"))

        for (bidx, b) in enumerate(beams)
            (1 <= b.i <= n_nodes && 1 <= b.j <= n_nodes) ||
                throw(BoundsError("Beam $bidx references out-of-range node ($(b.i), $(b.j)) for $n_nodes nodes"))
        end
        for (hidx, h) in enumerate(hinges)
            (1 <= h.i <= n_nodes && 1 <= h.j <= n_nodes && 1 <= h.k <= n_nodes) ||
                throw(BoundsError("Hinge $hidx references out-of-range node ($(h.i), $(h.j), $(h.k)) for $n_nodes nodes"))
        end

        accel_fn = ext_accel isa AbstractVector ? UniformGravity(ext_accel) : ext_accel

        ns = collect(NodeSpec, nodes)
        bs = collect(BeamSpec, beams)
        hs = collect(HingeSpec, hinges)
        ms = Float64[n.mass for n in ns]
        fs = BitVector(n.fixed for n in ns)
        invs = Float64[n.fixed ? 0.0 : 1.0 / n.mass for n in ns]

        return new{typeof(accel_fn)}(ns, bs, hs, ms, invs, fs, ground, accel_fn)
    end
end

"""
    State(t, pos, vel, beam_intact)

Explicit simulation state snapshot at time `t`.
"""
struct State
    t::Float64
    pos::Vector{Vec3}
    vel::Vector{Vec3}
    beam_intact::BitVector

    function State(t::Real, pos::Vector{Vec3}, vel::Vector{Vec3}, beam_intact::BitVector)
        length(pos) == length(vel) || throw(ArgumentError("pos and vel lengths must match"))
        return new(Float64(t), pos, vel, beam_intact)
    end
end

Base.copy(st::State) = State(st.t, copy(st.pos), copy(st.vel), copy(st.beam_intact))

"""
    initial_state(s::Structure; t=0.0)

Construct a fresh initial `State` from `Structure` `s` with all beams marked intact.
"""
function initial_state(s::Structure; t::Real=0.0)::State
    pos = Vec3[n.pos for n in s.nodes]
    vel = Vec3[n.vel for n in s.nodes]
    intact = trues(length(s.beams))
    return State(t, pos, vel, intact)
end

"""
    Trajectory(ts, states)

Immutable simulation result containing sampled timestamps and `State` snapshots.
"""
struct Trajectory
    ts::Vector{Float64}
    states::Vector{State}
end
