"""Abstract supertype for all mechanical time integrators."""
abstract type Integrator end

"""Explicit 1st-order Forward Euler integrator."""
struct ForwardEuler <: Integrator end

"""Symplectic 1st-order Euler-Cromer (semi-implicit Euler) integrator."""
struct EulerCromer <: Integrator end

"""Explicit 2nd-order Midpoint (RK2) integrator."""
struct Midpoint <: Integrator end

"""Explicit 3rd-order Kutta Runge-Kutta (RK3) integrator."""
struct Kutta3 <: Integrator end

"""Explicit 4th-order Runge-Kutta (RK4) integrator."""
struct RK4 <: Integrator end

"""Symplectic 2nd-order Drift-Kick-Drift Verlet integrator."""
struct Verlet <: Integrator end

"""Symplectic 4th-order Forest-Ruth integrator."""
struct ForestRuth <: Integrator end

"""Symplectic 4th-order Position-Extended Forest-Ruth-Like (Omelyan) integrator."""
struct PEFRL <: Integrator end

"""
    XPBD(; iterations=12, compliance_scale=1.0)

Extended Position-Based Dynamics constraint integrator.
Unconditionally stable on stiff/inextensible beams with large time steps.
"""
struct XPBD <: Integrator
    iterations::Int
    compliance_scale::Float64

    function XPBD(; iterations::Integer=12, compliance_scale::Real=1.0)
        it = Int(iterations)
        cs = Float64(compliance_scale)
        it >= 1 || throw(ArgumentError("XPBD iterations must be >= 1, got $iterations"))
        isfinite(cs) && cs >= 0 || throw(ArgumentError("XPBD compliance_scale must be >= 0"))
        return new(it, cs)
    end
end

const _FOREST_RUTH_THETA = 1.0 / (2.0 - cbrt(2.0))
const _PEFRL_XI = +0.17861789584480910
const _PEFRL_LAMBDA = -0.21234183106260540
const _PEFRL_CHI = -0.06626458266981849

@inline function _drift!(pos::Vector{Vec3}, vel::Vector{Vec3}, fixed::BitVector, h::Float64)
    @inbounds for i in eachindex(pos)
        fixed[i] && continue
        pos[i] += h * vel[i]
    end
    return nothing
end

@inline function _kick!(vel::Vector{Vec3}, acc::Vector{Vec3}, fixed::BitVector, h::Float64)
    @inbounds for i in eachindex(vel)
        fixed[i] && continue
        vel[i] += h * acc[i]
    end
    return nothing
end

function substep!(ws::Workspace, s::Structure, t::Float64, dt::Float64, ::ForwardEuler)
    compute_accelerations!(ws.acc, ws.pos, ws.vel, ws.beam_intact, t, s)
    @inbounds for i in eachindex(ws.pos)
        s.fixed[i] && continue
        ws.pos[i] += dt * ws.vel[i]
        ws.vel[i] += dt * ws.acc[i]
    end
    update_fractures!(ws.beam_intact, ws.pos, s)
    return nothing
end

function substep!(ws::Workspace, s::Structure, t::Float64, dt::Float64, ::EulerCromer)
    _drift!(ws.pos, ws.vel, s.fixed, dt)
    compute_accelerations!(ws.acc, ws.pos, ws.vel, ws.beam_intact, t + dt, s)
    _kick!(ws.vel, ws.acc, s.fixed, dt)
    update_fractures!(ws.beam_intact, ws.pos, s)
    return nothing
end

function substep!(ws::Workspace, s::Structure, t::Float64, dt::Float64, ::Midpoint)
    compute_accelerations!(ws.k1_v, ws.pos, ws.vel, ws.beam_intact, t, s)
    half = 0.5 * dt
    @inbounds for i in eachindex(ws.pos)
        if s.fixed[i]
            ws.pos_tmp[i] = ws.pos[i]
            ws.vel_tmp[i] = zero(Vec3)
        else
            ws.pos_tmp[i] = ws.pos[i] + half * ws.vel[i]
            ws.vel_tmp[i] = ws.vel[i] + half * ws.k1_v[i]
        end
    end
    compute_accelerations!(ws.k2_v, ws.pos_tmp, ws.vel_tmp, ws.beam_intact, t + half, s)
    @inbounds for i in eachindex(ws.pos)
        s.fixed[i] && continue
        ws.pos[i] += dt * ws.vel_tmp[i]
        ws.vel[i] += dt * ws.k2_v[i]
    end
    update_fractures!(ws.beam_intact, ws.pos, s)
    return nothing
end

function substep!(ws::Workspace, s::Structure, t::Float64, dt::Float64, ::Kutta3)
    compute_accelerations!(ws.k1_v, ws.pos, ws.vel, ws.beam_intact, t, s)
    @inbounds for i in eachindex(ws.pos)
        ws.k1_x[i] = s.fixed[i] ? zero(Vec3) : ws.vel[i]
        ws.pos_tmp[i] = ws.pos[i] + 0.5 * dt * ws.k1_x[i]
        ws.vel_tmp[i] = ws.vel[i] + 0.5 * dt * ws.k1_v[i]
    end

    compute_accelerations!(ws.k2_v, ws.pos_tmp, ws.vel_tmp, ws.beam_intact, t + 0.5 * dt, s)
    @inbounds for i in eachindex(ws.pos)
        ws.k2_x[i] = s.fixed[i] ? zero(Vec3) : ws.vel_tmp[i]
        ws.pos_tmp[i] = ws.pos[i] + dt * (-ws.k1_x[i] + 2.0 * ws.k2_x[i])
        ws.vel_tmp[i] = ws.vel[i] + dt * (-ws.k1_v[i] + 2.0 * ws.k2_v[i])
    end

    compute_accelerations!(ws.k3_v, ws.pos_tmp, ws.vel_tmp, ws.beam_intact, t + dt, s)
    @inbounds for i in eachindex(ws.pos)
        s.fixed[i] && continue
        k3_x = ws.vel_tmp[i]
        ws.pos[i] += (dt / 6.0) * (ws.k1_x[i] + 4.0 * ws.k2_x[i] + k3_x)
        ws.vel[i] += (dt / 6.0) * (ws.k1_v[i] + 4.0 * ws.k2_v[i] + ws.k3_v[i])
    end
    update_fractures!(ws.beam_intact, ws.pos, s)
    return nothing
end

function substep!(ws::Workspace, s::Structure, t::Float64, dt::Float64, ::RK4)
    half = 0.5 * dt

    compute_accelerations!(ws.k1_v, ws.pos, ws.vel, ws.beam_intact, t, s)
    @inbounds for i in eachindex(ws.pos)
        ws.k1_x[i] = s.fixed[i] ? zero(Vec3) : ws.vel[i]
        ws.pos_tmp[i] = ws.pos[i] + half * ws.k1_x[i]
        ws.vel_tmp[i] = ws.vel[i] + half * ws.k1_v[i]
    end

    compute_accelerations!(ws.k2_v, ws.pos_tmp, ws.vel_tmp, ws.beam_intact, t + half, s)
    @inbounds for i in eachindex(ws.pos)
        ws.k2_x[i] = s.fixed[i] ? zero(Vec3) : ws.vel_tmp[i]
        ws.pos_tmp[i] = ws.pos[i] + half * ws.k2_x[i]
        ws.vel_tmp[i] = ws.vel[i] + half * ws.k2_v[i]
    end

    compute_accelerations!(ws.k3_v, ws.pos_tmp, ws.vel_tmp, ws.beam_intact, t + half, s)
    @inbounds for i in eachindex(ws.pos)
        ws.k3_x[i] = s.fixed[i] ? zero(Vec3) : ws.vel_tmp[i]
        ws.pos_tmp[i] = ws.pos[i] + dt * ws.k3_x[i]
        ws.vel_tmp[i] = ws.vel[i] + dt * ws.k3_v[i]
    end

    compute_accelerations!(ws.k4_v, ws.pos_tmp, ws.vel_tmp, ws.beam_intact, t + dt, s)
    w6 = dt / 6.0
    @inbounds for i in eachindex(ws.pos)
        s.fixed[i] && continue
        k4_x = ws.vel_tmp[i]
        ws.pos[i] += w6 * (ws.k1_x[i] + 2.0 * ws.k2_x[i] + 2.0 * ws.k3_x[i] + k4_x)
        ws.vel[i] += w6 * (ws.k1_v[i] + 2.0 * ws.k2_v[i] + 2.0 * ws.k3_v[i] + ws.k4_v[i])
    end
    update_fractures!(ws.beam_intact, ws.pos, s)
    return nothing
end

function substep!(ws::Workspace, s::Structure, t::Float64, dt::Float64, ::Verlet)
    _drift!(ws.pos, ws.vel, s.fixed, 0.5 * dt)
    compute_accelerations!(ws.acc, ws.pos, ws.vel, ws.beam_intact, t + 0.5 * dt, s)
    _kick!(ws.vel, ws.acc, s.fixed, dt)
    _drift!(ws.pos, ws.vel, s.fixed, 0.5 * dt)
    update_fractures!(ws.beam_intact, ws.pos, s)
    return nothing
end

function substep!(ws::Workspace, s::Structure, t::Float64, dt::Float64, ::ForestRuth)
    θ = _FOREST_RUTH_THETA
    c1 = 0.5 * θ * dt
    c2 = 0.5 * (1.0 - θ) * dt
    d1 = θ * dt
    d2 = (1.0 - 2.0 * θ) * dt

    _drift!(ws.pos, ws.vel, s.fixed, c1)
    compute_accelerations!(ws.acc, ws.pos, ws.vel, ws.beam_intact, t + c1, s)
    _kick!(ws.vel, ws.acc, s.fixed, d1)

    _drift!(ws.pos, ws.vel, s.fixed, c2)
    compute_accelerations!(ws.acc, ws.pos, ws.vel, ws.beam_intact, t + 0.5 * dt, s)
    _kick!(ws.vel, ws.acc, s.fixed, d2)

    _drift!(ws.pos, ws.vel, s.fixed, c2)
    compute_accelerations!(ws.acc, ws.pos, ws.vel, ws.beam_intact, t + dt - c1, s)
    _kick!(ws.vel, ws.acc, s.fixed, d1)

    _drift!(ws.pos, ws.vel, s.fixed, c1)
    update_fractures!(ws.beam_intact, ws.pos, s)
    return nothing
end

function substep!(ws::Workspace, s::Structure, t::Float64, dt::Float64, ::PEFRL)
    ξ, λ, χ = _PEFRL_XI, _PEFRL_LAMBDA, _PEFRL_CHI
    d1 = ξ * dt
    d2 = χ * dt
    d3 = (1.0 - 2.0 * (χ + ξ)) * dt
    k1 = 0.5 * (1.0 - 2.0 * λ) * dt
    k2 = λ * dt

    _drift!(ws.pos, ws.vel, s.fixed, d1)
    compute_accelerations!(ws.acc, ws.pos, ws.vel, ws.beam_intact, t + d1, s)
    _kick!(ws.vel, ws.acc, s.fixed, k1)

    _drift!(ws.pos, ws.vel, s.fixed, d2)
    compute_accelerations!(ws.acc, ws.pos, ws.vel, ws.beam_intact, t + d1 + d2, s)
    _kick!(ws.vel, ws.acc, s.fixed, k2)

    _drift!(ws.pos, ws.vel, s.fixed, d3)
    compute_accelerations!(ws.acc, ws.pos, ws.vel, ws.beam_intact, t + dt - d1 - d2, s)
    _kick!(ws.vel, ws.acc, s.fixed, k2)

    _drift!(ws.pos, ws.vel, s.fixed, d2)
    compute_accelerations!(ws.acc, ws.pos, ws.vel, ws.beam_intact, t + dt - d1, s)
    _kick!(ws.vel, ws.acc, s.fixed, k1)

    _drift!(ws.pos, ws.vel, s.fixed, d1)
    update_fractures!(ws.beam_intact, ws.pos, s)
    return nothing
end

function substep!(ws::Workspace, s::Structure, t::Float64, dt::Float64, xpbd::XPBD)
    # 1. Compute hinge & external accelerations on current state (beams handled via constraints)
    @inbounds for idx in eachindex(ws.acc)
        ws.acc[idx] = s.fixed[idx] ? zero(Vec3) : s.ext_accel(t, idx, ws.pos, ws.vel)
    end
    @inbounds for h in s.hinges
        r1 = ws.pos[h.i] - ws.pos[h.j]
        r2 = ws.pos[h.k] - ws.pos[h.j]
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
        v1 = ws.vel[h.i] - ws.vel[h.j]
        v2 = ws.vel[h.k] - ws.vel[h.j]
        theta_dot = dot(grad_i, v1) + dot(grad_k, v2)
        torque = -h.stiffness * (theta - h.rest_angle) - h.damping * theta_dot
        Fi = torque * grad_i
        Fk = torque * grad_k
        Fj = -(Fi + Fk)
        ws.acc[h.i] += Fi * s.inv_masses[h.i]
        ws.acc[h.j] += Fj * s.inv_masses[h.j]
        ws.acc[h.k] += Fk * s.inv_masses[h.k]
    end

    # 2. Unconstrained prediction
    @inbounds for idx in eachindex(ws.pos)
        ws.pos_tmp[idx] = ws.pos[idx]
        ws.vel_tmp[idx] = ws.vel[idx]
        s.fixed[idx] && continue
        ws.vel[idx] += dt * ws.acc[idx]
        ws.pos[idx] += dt * ws.vel[idx]
    end

    # 3. Gauss-Seidel XPBD distance & ground constraint projection
    fill!(ws.lambdas, 0.0)
    inv_dt2 = 1.0 / (dt * dt)
    g = s.ground

    for _ in 1:xpbd.iterations
        @inbounds for bidx in eachindex(s.beams)
            ws.beam_intact[bidx] || continue
            b = s.beams[bidx]
            wi = s.inv_masses[b.i]
            wj = s.inv_masses[b.j]
            wsum = wi + wj
            wsum > 0.0 || continue

            u, L = safe_unit(ws.pos[b.j] - ws.pos[b.i])
            L > 0.0 || continue

            C = L - b.rest_length
            α_tilde = b.stiffness > 0.0 ? (xpbd.compliance_scale / b.stiffness) * inv_dt2 : 1.0e12
            dλ = (-C - α_tilde * ws.lambdas[bidx]) / (wsum + α_tilde)
            ws.lambdas[bidx] += dλ

            ws.pos[b.i] -= (wi * dλ) * u
            ws.pos[b.j] += (wj * dλ) * u
        end

        if g !== nothing
            @inbounds for idx in eachindex(ws.pos)
                s.fixed[idx] && continue
                if ws.pos[idx][2] < g.y
                    p = ws.pos[idx]
                    ws.pos[idx] = Vec3(p[1], g.y, p[3])
                end
            end
        end
    end

    # 4. Derive velocities and apply unconditional damping + ground friction
    inv_dt = 1.0 / dt
    @inbounds for idx in eachindex(ws.pos)
        if s.fixed[idx]
            ws.vel[idx] = zero(Vec3)
            continue
        end
        v_new = (ws.pos[idx] - ws.pos_tmp[idx]) * inv_dt
        if g !== nothing && ws.pos[idx][2] <= g.y + 1.0e-7 && g.friction > 0.0
            # Tangential impulse proportional to normal velocity change
            dvn = max(0.0, v_new[2] - ws.vel_tmp[idx][2])
            vt = hypot(v_new[1], v_new[3])
            if vt > 1.0e-12
                scale = max(0.0, 1.0 - g.friction * dvn / vt)
                v_new = Vec3(v_new[1] * scale, v_new[2], v_new[3] * scale)
            end
        end
        ws.vel[idx] = v_new
    end

    # Unconditionally stable exponential axial damping
    @inbounds for bidx in eachindex(s.beams)
        ws.beam_intact[bidx] || continue
        b = s.beams[bidx]
        b.damping > 0.0 || continue
        wi = s.inv_masses[b.i]
        wj = s.inv_masses[b.j]
        wsum = wi + wj
        wsum > 0.0 || continue

        u, L = safe_unit(ws.pos[b.j] - ws.pos[b.i])
        L > 0.0 || continue

        vn = dot(ws.vel[b.j] - ws.vel[b.i], u)
        damp_frac = 1.0 - exp(-b.damping * wsum * dt)
        dv = -vn * damp_frac / wsum
        ws.vel[b.i] -= (wi * dv) * u
        ws.vel[b.j] += (wj * dv) * u
    end

    update_fractures!(ws.beam_intact, ws.pos, s)
    return nothing
end

"""
    default_substeps(s::Structure, dt::Real, integrator::Integrator) -> Int

Choose substeps automatically: 1 for `XPBD`, and `suggest_substeps(s, dt)` for explicit ODE integrators.
"""
default_substeps(s::Structure, dt::Real, ::XPBD)::Int = 1
default_substeps(s::Structure, dt::Real, ::Integrator)::Int = suggest_substeps(s, dt)

"""
    step!(ws::Workspace, s::Structure, state::State, dt::Real, integrator::Integrator; substeps=:auto) -> State

Advance `ws` and `state` by `dt` seconds using `substeps` sub-iterations and return the updated `State`.
"""
function step!(
    ws::Workspace,
    s::Structure,
    t::Float64,
    dt::Real,
    integrator::Integrator;
    substeps::Union{Int, Symbol}=:auto,
)::Float64
    dtf = Float64(dt)
    dtf > 0.0 || throw(ArgumentError("dt must be > 0, got $dt"))
    n_sub = substeps === :auto ? default_substeps(s, dtf, integrator) : Int(substeps)
    n_sub >= 1 || throw(ArgumentError("substeps must be >= 1, got $n_sub"))

    h = dtf / n_sub
    t_curr = t
    for k in 0:(n_sub - 1)
        substep!(ws, s, t_curr + k * h, h, integrator)
    end
    return t + dtf
end

@inline function load_workspace!(ws::Workspace, st::State)
    copyto!(ws.pos, st.pos)
    copyto!(ws.vel, st.vel)
    copyto!(ws.beam_intact, st.beam_intact)
    return ws
end

@inline function snapshot_state(ws::Workspace, t::Float64)::State
    return State(t, copy(ws.pos), copy(ws.vel), copy(ws.beam_intact))
end

"""
    simulate(s::Structure, state0::State, tspan, dt::Real; integrator=RK4(), substeps=:auto) -> Trajectory

Run a pure simulation from `state0` over `tspan = (t0, t1)` without mutating `s` or `state0`.
"""
function simulate(
    s::Structure,
    state0::State,
    tspan::Tuple{Real, Real},
    dt::Real;
    integrator::Integrator=RK4(),
    substeps::Union{Int, Symbol}=:auto,
)::Trajectory
    t0, t1 = Float64(tspan[1]), Float64(tspan[2])
    dtf = Float64(dt)
    t1 >= t0 || throw(ArgumentError("tspan end must be >= start, got $tspan"))
    dtf > 0.0 || throw(ArgumentError("dt must be > 0, got $dt"))

    n_sub = substeps === :auto ? default_substeps(s, dtf, integrator) : Int(substeps)
    n_sub >= 1 || throw(ArgumentError("substeps must be >= 1, got $n_sub"))

    n_steps = floor(Int, (t1 - t0) / dtf + 1.0e-12) + 1
    ts = Vector{Float64}(undef, n_steps)
    states = Vector{State}(undef, n_steps)

    ws = Workspace(s)
    load_workspace!(ws, state0)

    t_curr = t0
    ts[1] = t_curr
    states[1] = snapshot_state(ws, t_curr)

    for step_idx in 2:n_steps
        t_curr = step!(ws, s, t_curr, dtf, integrator; substeps=n_sub)
        ts[step_idx] = t_curr
        states[step_idx] = snapshot_state(ws, t_curr)
    end

    return Trajectory(ts, states)
end
