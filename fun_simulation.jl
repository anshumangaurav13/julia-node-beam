ENV["GKSwstype"] = "100"

include("nodebeam.jl")
using Plots

"""
    build_coupled_bridge()

Create a flexible 4-bay truss bridge pinned at both ends with two hanging
double pendulums: pendulum A starts raised high, pendulum B starts at rest.
"""
function build_coupled_bridge()
    xs = [0.0, 1.5, 3.0, 4.5, 6.0]
    h = 0.8
    m_truss = 1.0

    nodes = Node[]
    for (idx, x) in enumerate(xs)
        push!(nodes, Node(m_truss, [x, 0.0, 0.0], idx == 1 || idx == 5))
    end
    for (idx, x) in enumerate(xs)
        push!(nodes, Node(m_truss, [x, h, 0.0], idx == 1 || idx == 5))
    end

    beams = Tuple{Int, Int, Float64, Float64, Float64}[]
    dist(i, j) = norm(nodes[j].pos - nodes[i].pos)
    add_beam!(i, j, k, d) = push!(beams, (i, j, k, dist(i, j), d))

    k_truss = 550.0
    d_truss = 1.0
    for i in 1:4
        add_beam!(i, i + 1, k_truss, d_truss)
        add_beam!(5 + i, 6 + i, k_truss, d_truss)
    end
    for i in 2:4
        add_beam!(i, 5 + i, k_truss, d_truss)
    end
    for i in 1:4
        add_beam!(i, 6 + i, 0.8 * k_truss, d_truss)
        add_beam!(5 + i, i + 1, 0.8 * k_truss, d_truss)
    end

    l1, l2 = 1.45, 1.15
    θ1 = -135.0 * π / 180
    θ2 = -165.0 * π / 180
    pA1 = nodes[2].pos + [l1 * sin(θ1), -l1 * cos(θ1), 0.0]
    pA2 = pA1 + [l2 * sin(θ2), -l2 * cos(θ2), 0.0]
    push!(nodes, Node(2.4, pA1)) # 11: pendulum A upper bob
    push!(nodes, Node(1.8, pA2)) # 12: pendulum A lower bob

    pB1 = nodes[4].pos + [0.0, -l1, 0.0]
    pB2 = pB1 + [0.0, -l2, 0.0]
    push!(nodes, Node(2.4, pB1)) # 13: pendulum B upper bob
    push!(nodes, Node(1.8, pB2)) # 14: pendulum B lower bob

    k_rod = 6000.0
    d_rod = 0.25
    push!(beams, (2, 11, k_rod, l1, d_rod))
    push!(beams, (11, 12, k_rod, l2, d_rod))
    push!(beams, (4, 13, k_rod, l1, d_rod))
    push!(beams, (13, 14, k_rod, l2, d_rod))

    extforce(t, sim) = [0.0, -9.81, 0.0]
    return Sim(nodes, beams, extforce)
end

function strain_color(strain::Float64)
    # Map axial strain in [-0.08, +0.08] from warm orange (compression) -> silver -> cyan (tension)
    s = clamp(strain / 0.08, -1.0, 1.0)
    if s >= 0
        return RGB(0.75 * (1 - s) + 0.15 * s, 0.80 * (1 - s) + 0.85 * s, 0.88 * (1 - s) + 1.00 * s)
    else
        u = -s
        return RGB(0.75 * (1 - u) + 1.00 * u, 0.80 * (1 - u) + 0.38 * u, 0.88 * (1 - u) + 0.20 * u)
    end
end

function render_frame(sim::Sim, frame_idx::Int; trail_len::Int=45)
    ts = sim.history[1]
    phases = sim.history[2]
    pos = phases[frame_idx][1]
    vel = phases[frame_idx][2]

    ke = 0.5 * sum(sim.masses[j] * normsq(vel[j]) for j in 1:sim.N_nodes)

    p = plot(
        xlims=(-1.6, 7.2),
        ylims=(-3.5, 2.5),
        aspect_ratio=:equal,
        size=(960, 660),
        background_color=RGB(0.06, 0.08, 0.12),
        foreground_color=RGB(0.85, 0.88, 0.94),
        grid=true,
        gridalpha=0.12,
        gridcolor=RGB(0.5, 0.6, 0.8),
        legend=false,
        axis=false,
        ticks=false,
        title="Coupled Double Pendulums on an Elastic Truss Bridge",
        titlefontsize=13,
        margin=6Plots.mm,
    )

    # Motion trails for lower pendulum bobs
    start_idx = max(1, frame_idx - trail_len)
    for (node_idx, col) in ((12, RGB(0.22, 0.74, 0.97)), (14, RGB(0.96, 0.45, 0.71)))
        for k in start_idx:(frame_idx - 1)
            α = ((k - start_idx + 1) / max(1, frame_idx - start_idx))^1.8 * 0.75
            p1, p2 = phases[k][1][node_idx], phases[k + 1][1][node_idx]
            plot!(p, [p1[1], p2[1]], [p1[2], p2[2]], color=col, alpha=α, linewidth=2.4)
        end
    end

    # Beams colored by axial strain
    for (idx, beam) in enumerate(sim.beams)
        i, j, _, rest_l, _ = beam
        curr_l = norm(pos[j] - pos[i])
        strain = (curr_l - rest_l) / rest_l
        lw = idx > 19 ? 2.6 : 2.0
        plot!(p, [pos[i][1], pos[j][1]], [pos[i][2], pos[j][2]],
            color=strain_color(strain), linewidth=lw)
    end

    # Nodes
    for j in 1:sim.N_nodes
        if sim.fixed[j]
            scatter!(p, [pos[j][1]], [pos[j][2]],
                markershape=:square, markersize=6,
                color=RGB(0.95, 0.65, 0.25), markerstrokewidth=0)
        elseif j in (11, 12)
            scatter!(p, [pos[j][1]], [pos[j][2]],
                markersize=(j == 11 ? 8 : 7),
                color=RGB(0.22, 0.74, 0.97), markerstrokecolor=:white, markerstrokewidth=1.2)
        elseif j in (13, 14)
            scatter!(p, [pos[j][1]], [pos[j][2]],
                markersize=(j == 13 ? 8 : 7),
                color=RGB(0.96, 0.45, 0.71), markerstrokecolor=:white, markerstrokewidth=1.2)
        else
            scatter!(p, [pos[j][1]], [pos[j][2]],
                markersize=4.5,
                color=RGB(0.88, 0.92, 0.98), markerstrokewidth=0)
        end
    end

    t_str = round(ts[frame_idx]; digits=2)
    ke_str = round(ke; digits=1)
    annotate!(p, 2.8, 2.25, text("t = $(t_str) s   |   KE = $(ke_str) J   |   orange = compression, cyan = tension", 9, RGB(0.75, 0.80, 0.88)))
    return p
end

function make_video(out_path::AbstractString="coupled_bridge_pendulum.mp4"; preview_dir::Union{Nothing, AbstractString}=nothing)
    sim = build_coupled_bridge()
    println("Running simulation (12.0 s @ 30 fps, 150 RK4 substeps)...")
    run(sim, [0.0, 12.0], 1 / 30.0; ode_solver=rk4!, substeps=150)

    n_frames = length(sim.history[1])
    println("Rendering $n_frames frames...")
    anim = @animate for i in 1:n_frames
        render_frame(sim, i)
    end

    mp4(anim, out_path; fps=30)
    println("Saved video: $out_path")

    if preview_dir !== nothing
        mkpath(preview_dir)
        for (tag, idx) in (("frame_start", 1), ("frame_mid", cld(n_frames, 3)), ("frame_late", cld(2 * n_frames, 3)))
            p = render_frame(sim, idx)
            savefig(p, joinpath(preview_dir, "$tag.png"))
        end
        println("Saved preview frames in: $preview_dir")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    preview = length(ARGS) >= 1 ? ARGS[1] : nothing
    make_video("coupled_bridge_pendulum.mp4"; preview_dir=preview)
end
