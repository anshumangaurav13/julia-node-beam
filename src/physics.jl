using LinearAlgebra

"""
    Workspace(n_nodes::Int)

Preallocated scratch buffers for zero-allocation time integration.
"""
struct Workspace
    pos::Vector{Vec3}
    vel::Vector{Vec3}
    acc::Vector{Vec3}
    pos_tmp::Vector{Vec3}
    vel_tmp::Vector{Vec3}
    k1_x::Vector{Vec3}
    k1_v::Vector{Vec3}
    k2_x::Vector{Vec3}
    k2_v::Vector{Vec3}
    k3_x::Vector{Vec3}
    k3_v::Vector{Vec3}
    k4_x::Vector{Vec3}
    k4_v::Vector{Vec3}
    beam_intact::BitVector
    lambdas::Vector{Float64}
end

function Workspace(n_nodes::Int, n_beams::Int=0)
    z() = fill(zero(Vec3), n_nodes)
    return Workspace(
        z(), z(), z(), z(), z(),
        z(), z(), z(), z(), z(), z(), z(), z(),
        trues(n_beams),
        zeros(Float64, n_beams),
    )
end

Workspace(s::Structure) = Workspace(length(s.nodes), length(s.beams))

@inline function safe_unit(v::Vec3)::Tuple{Vec3, Float64}
    n2 = dot(v, v)
    if n2 <= 1.0e-24
        return zero(Vec3), 0.0
    end
    n = sqrt(n2)
    return v / n, n
end

"""
    compute_accelerations!(acc, pos, vel, beam_intact, t, s::Structure)

Compute total nodal accelerations into `acc` with zero heap allocations.
Includes intact axial beams, 3-node bending hinges, optional ground contact, and external acceleration.
"""
function compute_accelerations!(
    acc::Vector{Vec3},
    pos::Vector{Vec3},
    vel::Vector{Vec3},
    beam_intact::BitVector,
    t::Float64,
    s::Structure,
)
    @inbounds for idx in eachindex(acc)
        acc[idx] = s.fixed[idx] ? zero(Vec3) : s.ext_accel(t, idx, pos, vel)
    end

    # 1. Axial spring-damper beams
    @inbounds for bidx in eachindex(s.beams)
        beam_intact[bidx] || continue
        b = s.beams[bidx]
        rij = pos[b.j] - pos[b.i]
        u, L = safe_unit(rij)
        L > 0.0 || continue

        vij = vel[b.j] - vel[b.i]
        # Force exerted on node i (positive when stretched beyond rest_length)
        f_mag = (L - b.rest_length) * b.stiffness + dot(vij, u) * b.damping
        F = f_mag * u

        acc[b.i] += F * s.inv_masses[b.i]
        acc[b.j] -= F * s.inv_masses[b.j]
    end

    # 2. Three-node angular bending hinges (exact linear & angular momentum conservation)
    @inbounds for h in s.hinges
        r1 = pos[h.i] - pos[h.j]
        r2 = pos[h.k] - pos[h.j]
        u1, L1 = safe_unit(r1)
        u2, L2 = safe_unit(r2)
        (L1 > 0.0 && L2 > 0.0) || continue

        c = clamp(dot(u1, u2), -1.0, 1.0)
        p1 = u2 - c * u1
        sin_th = norm(p1)
        sin_th > 1.0e-10 || continue

        theta = acos(c)
        p2 = u1 - c * u2

        grad_i = -p1 / (L1 * sin_th)
        grad_k = -p2 / (L2 * sin_th)

        v1 = vel[h.i] - vel[h.j]
        v2 = vel[h.k] - vel[h.j]
        theta_dot = dot(grad_i, v1) + dot(grad_k, v2)

        torque = -h.stiffness * (theta - h.rest_angle) - h.damping * theta_dot
        Fi = torque * grad_i
        Fk = torque * grad_k
        Fj = -(Fi + Fk)

        acc[h.i] += Fi * s.inv_masses[h.i]
        acc[h.j] += Fj * s.inv_masses[h.j]
        acc[h.k] += Fk * s.inv_masses[h.k]
    end

    # 3. Horizontal penalty ground contact with Coulomb friction
    g = s.ground
    if g !== nothing
        @inbounds for idx in eachindex(pos)
            s.fixed[idx] && continue
            pen = g.y - pos[idx][2]
            pen > 0.0 || continue

            vy = vel[idx][2]
            fn = max(0.0, g.stiffness * pen - g.damping * vy)

            vx, vz = vel[idx][1], vel[idx][3]
            vt = hypot(vx, vz)
            if vt > 1.0e-9 && g.friction > 0.0
                # Smoothly clamp tangential friction force near zero slip speed
                ft_scale = -min(g.friction * fn, s.masses[idx] * vt / 1.0e-3) / vt
                f_contact = Vec3(ft_scale * vx, fn, ft_scale * vz)
            else
                f_contact = Vec3(0.0, fn, 0.0)
            end
            acc[idx] += f_contact * s.inv_masses[idx]
        end
    end

    return acc
end

"""
    update_fractures!(beam_intact, pos, s::Structure) -> Bool

Fracture any intact beam whose strain `abs(L - L0) / L0` exceeds `max_strain`.
Returns `true` if any beam fractured on this call.
"""
function update_fractures!(beam_intact::BitVector, pos::Vector{Vec3}, s::Structure)::Bool
    any_broken = false
    @inbounds for bidx in eachindex(s.beams)
        beam_intact[bidx] || continue
        b = s.beams[bidx]
        isfinite(b.max_strain) || continue
        L = norm(pos[b.j] - pos[b.i])
        strain = abs(L - b.rest_length) / b.rest_length
        if strain > b.max_strain
            beam_intact[bidx] = false
            any_broken = true
        end
    end
    return any_broken
end

"""
    kinetic_energy(st::State, s::Structure) -> Float64
"""
function kinetic_energy(st::State, s::Structure)::Float64
    ke = 0.0
    @inbounds for idx in eachindex(st.vel)
        s.fixed[idx] && continue
        v = st.vel[idx]
        ke += 0.5 * s.masses[idx] * dot(v, v)
    end
    return ke
end

"""
    elastic_energy(st::State, s::Structure) -> Float64

Sum of elastic potential energy in intact axial beams and bending hinges.
"""
function elastic_energy(st::State, s::Structure)::Float64
    pe = 0.0
    @inbounds for bidx in eachindex(s.beams)
        st.beam_intact[bidx] || continue
        b = s.beams[bidx]
        dl = norm(st.pos[b.j] - st.pos[b.i]) - b.rest_length
        pe += 0.5 * b.stiffness * dl * dl
    end
    @inbounds for h in s.hinges
        u1, L1 = safe_unit(st.pos[h.i] - st.pos[h.j])
        u2, L2 = safe_unit(st.pos[h.k] - st.pos[h.j])
        (L1 > 0.0 && L2 > 0.0) || continue
        dth = acos(clamp(dot(u1, u2), -1.0, 1.0)) - h.rest_angle
        pe += 0.5 * h.stiffness * dth * dth
    end
    return pe
end

function _scalar_matrix(s::Structure, field::Symbol)::Matrix{Float64}
    n = length(s.nodes)
    M = zeros(Float64, n, n)
    for b in s.beams
        val = getfield(b, field)
        fi, fj = s.fixed[b.i], s.fixed[b.j]
        if !fi && !fj
            M[b.i, b.i] += val
            M[b.i, b.j] -= val
            M[b.j, b.i] -= val
            M[b.j, b.j] += val
        elseif fi && !fj
            M[b.j, b.j] += val
        elseif !fi && fj
            M[b.i, b.i] += val
        end
    end
    return M
end

"""
    stiff_matrix(s::Structure) -> Matrix{Float64}

Scalar nodal stiffness graph matrix with fixed nodes eliminated from coupling.
"""
stiff_matrix(s::Structure) = _scalar_matrix(s, :stiffness)

"""
    damp_matrix(s::Structure) -> Matrix{Float64}

Scalar nodal damping graph matrix with fixed nodes eliminated from coupling.
"""
damp_matrix(s::Structure) = _scalar_matrix(s, :damping)

"""
    mass_matrix(s::Structure) -> Matrix{Float64}
"""
mass_matrix(s::Structure) = diagm(s.masses)

"""
    modal_frequencies(s::Structure; pos=nothing) -> Vector{Float64}

Compute natural frequencies (in Hz) of the linearized 3D axial truss around `pos`
(defaults to initial node positions), restricted to free degrees of freedom.
"""
function modal_frequencies(s::Structure; pos::Union{Nothing, Vector{Vec3}}=nothing)::Vector{Float64}
    p = pos === nothing ? Vec3[n.pos for n in s.nodes] : pos
    free_nodes = findall(!, s.fixed)
    nf = length(free_nodes)
    nf == 0 && return Float64[]

    node_to_free = zeros(Int, length(s.nodes))
    for (k, nidx) in enumerate(free_nodes)
        node_to_free[nidx] = k
    end

    dim = 3 * nf
    K = zeros(Float64, dim, dim)
    M_diag = Vector{Float64}(undef, dim)
    for (k, nidx) in enumerate(free_nodes)
        m = s.masses[nidx]
        M_diag[3k - 2] = m
        M_diag[3k - 1] = m
        M_diag[3k] = m
    end

    for b in s.beams
        u, L = safe_unit(p[b.j] - p[b.i])
        L > 0.0 || continue
        K_block = b.stiffness * (u * u')
        fi = node_to_free[b.i]
        fj = node_to_free[b.j]
        if fi > 0 && fj > 0
            ri = (3fi - 2):(3fi)
            rj = (3fj - 2):(3fj)
            K[ri, ri] .+= K_block
            K[rj, rj] .+= K_block
            K[ri, rj] .-= K_block
            K[rj, ri] .-= K_block
        elseif fi > 0
            ri = (3fi - 2):(3fi)
            K[ri, ri] .+= K_block
        elseif fj > 0
            rj = (3fj - 2):(3fj)
            K[rj, rj] .+= K_block
        end
    end

    evals = eigvals(Symmetric(K), Symmetric(diagm(M_diag)))
    return [sqrt(max(0.0, λ)) / (2.0 * π) for λ in evals]
end

"""
    max_stable_dt(s::Structure; safety=0.25) -> Float64

Conservative explicit time-step bound estimated from nodal stiffness-to-mass ratios.
"""
function max_stable_dt(s::Structure; safety::Real=0.25)::Float64
    ω_max = 0.0
    # Upper bound on node-pair angular frequency sqrt(k * (1/m_i + 1/m_j))
    for b in s.beams
        invm = s.inv_masses[b.i] + s.inv_masses[b.j]
        ω = sqrt(b.stiffness * invm)
        ω_max = max(ω_max, ω)
        if b.damping > 0.0
            # Include damping eigenvalue bound 2*c*invm
            ω_max = max(ω_max, 2.0 * b.damping * invm)
        end
    end
    for h in s.hinges
        L1 = max(1.0e-6, norm(s.nodes[h.i].pos - s.nodes[h.j].pos))
        L2 = max(1.0e-6, norm(s.nodes[h.k].pos - s.nodes[h.j].pos))
        keff = h.stiffness / (min(L1, L2)^2)
        invm = max(s.inv_masses[h.i], s.inv_masses[h.j], s.inv_masses[h.k])
        ω_max = max(ω_max, sqrt(keff * invm))
    end
    if s.ground !== nothing
        for idx in eachindex(s.nodes)
            s.fixed[idx] && continue
            ω_max = max(ω_max, sqrt(s.ground.stiffness * s.inv_masses[idx]))
        end
    end
    ω_max == 0.0 && return Inf
    return Float64(safety) * 2.0 / ω_max
end

"""
    suggest_substeps(s::Structure, dt::Real; safety=0.25) -> Int

Compute the minimum number of explicit substeps per frame `dt` for stability.
"""
function suggest_substeps(s::Structure, dt::Real; safety::Real=0.25)::Int
    dt_lim = max_stable_dt(s; safety=safety)
    isfinite(dt_lim) || return 1
    return max(1, ceil(Int, Float64(dt) / dt_lim))
end
