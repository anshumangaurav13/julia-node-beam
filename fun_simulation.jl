ENV["GKSwstype"] = "100"

using NodeBeam
using LinearAlgebra
using Plots

include(joinpath(@__DIR__, "examples", "structures.jl"))

function strain_color(strain::Float64)
    s = clamp(strain / 0.08, -1.0, 1.0)
    if s >= 0
        return RGB(0.75 * (1 - s) + 0.15 * s, 0.80 * (1 - s) + 0.85 * s, 0.88 * (1 - s) + 1.00 * s)
    else
        u = -s
        return RGB(0.75 * (1 - u) + 1.00 * u, 0.80 * (1 - u) + 0.38 * u, 0.88 * (1 - u) + 0.20 * u)
    end
end

function render_frame(s::Structure, traj::Trajectory, frame_idx::Int; trail_len::Int=45)
    st = traj.states[frame_idx]
    pos = st.pos
    ke = kinetic_energy(st, s)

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

    start_idx = max(1, frame_idx - trail_len)
    for (node_idx, col) in ((12, RGB(0.22, 0.74, 0.97)), (14, RGB(0.96, 0.45, 0.71)))
        for k in start_idx:(frame_idx - 1)
            α = ((k - start_idx + 1) / max(1, frame_idx - start_idx))^1.8 * 0.75
            p1, p2 = traj.states[k].pos[node_idx], traj.states[k + 1].pos[node_idx]
            plot!(p, [p1[1], p2[1]], [p1[2], p2[2]], color=col, alpha=α, linewidth=2.4)
        end
    end

    for (idx, b) in enumerate(s.beams)
        st.beam_intact[idx] || continue
        curr_l = norm(pos[b.j] - pos[b.i])
        strain = (curr_l - b.rest_length) / b.rest_length
        lw = idx > 19 ? 2.6 : 2.0
        plot!(p, [pos[b.i][1], pos[b.j][1]], [pos[b.i][2], pos[b.j][2]],
            color=strain_color(strain), linewidth=lw)
    end

    for j in eachindex(s.nodes)
        if s.fixed[j]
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

    t_str = round(st.t; digits=2)
    ke_str = round(ke; digits=1)
    annotate!(p, 2.8, 2.25, text("t = $(t_str) s   |   KE = $(ke_str) J   |   orange = compression, cyan = tension", 9, RGB(0.75, 0.80, 0.88)))
    return p
end

function make_video(out_path::AbstractString="coupled_bridge_pendulum.mp4"; preview_dir::Union{Nothing, AbstractString}=nothing)
    s, st0 = coupled_bridge()
    println("Running simulation (12.0 s @ 30 fps, RK4 auto-substeps = $(suggest_substeps(s, 1 / 30)))...")
    traj = simulate(s, st0, (0.0, 12.0), 1 / 30.0; integrator=RK4(), substeps=:auto)

    n_frames = length(traj.ts)
    println("Rendering $n_frames frames...")
    anim = @animate for i in 1:n_frames
        render_frame(s, traj, i)
    end

    mp4(anim, out_path; fps=30)
    println("Saved video: $out_path")

    if preview_dir !== nothing
        mkpath(preview_dir)
        for (tag, idx) in (("frame_start", 1), ("frame_mid", cld(n_frames, 3)), ("frame_late", cld(2 * n_frames, 3)))
            p = render_frame(s, traj, idx)
            savefig(p, joinpath(preview_dir, "$tag.png"))
        end
        println("Saved preview frames in: $preview_dir")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    preview = length(ARGS) >= 1 ? ARGS[1] : nothing
    make_video("coupled_bridge_pendulum.mp4"; preview_dir=preview)
end
