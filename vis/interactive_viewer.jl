using GLMakie
using LinearAlgebra
using NodeBeam

include(joinpath(@__DIR__, "..", "examples", "structures.jl"))

function _strain_rgba(strain::Float64)::RGBAf
    s = clamp(strain / 0.08, -1.0, 1.0)
    if s >= 0.0
        return RGBAf(
            Float32(0.75 * (1 - s) + 0.15 * s),
            Float32(0.80 * (1 - s) + 0.85 * s),
            Float32(0.88 * (1 - s) + 1.00 * s),
            1.0f0,
        )
    else
        u = -s
        return RGBAf(
            Float32(0.75 * (1 - u) + 1.00 * u),
            Float32(0.80 * (1 - u) + 0.38 * u),
            Float32(0.88 * (1 - u) + 0.20 * u),
            1.0f0,
        )
    end
end

@inline _to_makie(p::NodeBeam.Vec3) = Point3f(p[1], p[3], p[2])

function _build_beam_geometry(s::Structure, pos::Vector{NodeBeam.Vec3}, intact::BitVector)
    pts = Point3f[]
    cols = RGBAf[]
    for (bidx, b) in enumerate(s.beams)
        intact[bidx] || continue
        p1 = _to_makie(pos[b.i])
        p2 = _to_makie(pos[b.j])
        L = norm(pos[b.j] - pos[b.i])
        strain = (L - b.rest_length) / b.rest_length
        c = _strain_rgba(strain)
        push!(pts, p1, p2)
        push!(cols, c, c)
    end
    return pts, cols
end

function _scene_bounds(s::Structure, st0::State)
    xs = [p[1] for p in st0.pos]
    ys = [p[2] for p in st0.pos]
    zs = [p[3] for p in st0.pos]
    cx = 0.5 * (minimum(xs) + maximum(xs))
    cy = 0.5 * (minimum(ys) + maximum(ys))
    cz = 0.5 * (minimum(zs) + maximum(zs))
    span = max(2.2, maximum(xs) - minimum(xs), maximum(ys) - minimum(ys), maximum(zs) - minimum(zs)) * 0.75
    z_min = s.ground !== nothing ? min(s.ground.y, cy - span) : cy - span
    rect = Rect3f(Point3f(cx - span, cz - span, z_min), Point3f(2span, 2span, (cy + span) - z_min))
    center = Vec3f(cx, cz, 0.5 * (z_min + cy + span))
    eye = Vec3f(cx + 1.65span, cz - 1.65span, center[3] + 0.85span)
    return rect, eye, center
end

"""
    launch_viewer(s::Structure, st0::State; integrator=RK4(), substeps=:auto, dt=1/60)

Open an interactive GPU-accelerated 3D `GLMakie` window to simulate, orbit, pause,
reset, switch integrators, and click-poke nodes in real time.
"""
function launch_viewer(
    s::Structure,
    st0::State;
    integrator::Integrator=RK4(),
    substeps::Union{Int, Symbol}=:auto,
    dt::Real=1 / 60,
)
    GLMakie.activate!(; visible=true)
    ws = Workspace(s)
    load_workspace!(ws, st0)
    t_curr = Ref(st0.t)
    running = Observable(true)
    active_integ = Ref{Integrator}(integrator)

    fig = Figure(size=(1200, 820), backgroundcolor=RGBf(0.06, 0.08, 0.12))

    hud_text = Observable("t = 0.00 s | Intact: $(count(ws.beam_intact))/$(length(s.beams)) | KE = 0.0 J")
    Label(fig[1, 1], hud_text; color=:white, fontsize=15, tellwidth=false, padding=(8, 8, 8, 8))

    rect, eye, center = _scene_bounds(s, st0)
    lscene = LScene(fig[2, 1]; show_axis=true, scenekw=(backgroundcolor=RGBf(0.06, 0.08, 0.12), limits=rect))
    update_cam!(lscene.scene, eye, center)

    # Ground grid if enabled
    if s.ground !== nothing
        gy = Float32(s.ground.y)
        grid_pts = Point3f[]
        for k in -4:4
            fk = Float32(k)
            push!(grid_pts, Point3f(-4f0, fk, gy), Point3f(4f0, fk, gy))
            push!(grid_pts, Point3f(fk, -4f0, gy), Point3f(fk, 4f0, gy))
        end
        linesegments!(lscene, grid_pts; color=RGBAf(0.35, 0.45, 0.6, 0.35), linewidth=1)
    end

    pts0, cols0 = _build_beam_geometry(s, ws.pos, ws.beam_intact)
    beam_pts = Observable(pts0)
    beam_cols = Observable(cols0)
    linesegments!(lscene, beam_pts; color=beam_cols, linewidth=3.5)

    node_pts = Observable([_to_makie(p) for p in ws.pos])
    node_cols = [s.fixed[i] ? RGBf(0.96, 0.65, 0.22) : RGBf(0.88, 0.93, 0.99) for i in eachindex(s.nodes)]
    node_sizes = [Float32(clamp(8.0 + 3.0 * sqrt(s.masses[i]), 8.0, 22.0)) for i in eachindex(s.nodes)]
    node_plt = scatter!(lscene, node_pts; color=node_cols, markersize=node_sizes, strokewidth=1, strokecolor=:black)

    # Controls bar
    ctrl = GridLayout(fig[3, 1]; tellwidth=false)
    btn_play = Button(ctrl[1, 1]; label=lift(r -> r ? "Pause" : "Play", running))
    btn_step = Button(ctrl[1, 2]; label="Step")
    btn_reset = Button(ctrl[1, 3]; label="Reset")
    btn_poke = Button(ctrl[1, 4]; label="Impulse Poke")
    menu_integ = Menu(ctrl[1, 5]; options=["RK4", "PEFRL", "Verlet", "XPBD"], default="RK4")

    on(btn_play.clicks) do _
        running[] = !running[]
    end
    on(btn_reset.clicks) do _
        load_workspace!(ws, st0)
        t_curr[] = st0.t
    end
    on(btn_poke.clicks) do _
        for i in eachindex(ws.vel)
            s.fixed[i] && continue
            ws.vel[i] += NodeBeam.Vec3(1.5 * sin(i), 2.5, 1.5 * cos(i))
        end
    end
    on(menu_integ.selection) do sel
        active_integ[] = if sel == "PEFRL"
            PEFRL()
        elseif sel == "Verlet"
            Verlet()
        elseif sel == "XPBD"
            XPBD(iterations=12)
        else
            RK4()
        end
    end

    # Click any node in the 3D scene to give it a vertical/lateral impulse
    on(events(lscene).mousebutton) do event
        if event.button == Mouse.left && event.action == Mouse.press
            plt, idx = pick(lscene.scene)
            if plt == node_plt && 1 <= idx <= length(ws.vel) && !s.fixed[idx]
                ws.vel[idx] += NodeBeam.Vec3(0.0, 4.0, 1.5)
            end
        end
    end

    function sync_observables!()
        pts, cols = _build_beam_geometry(s, ws.pos, ws.beam_intact)
        beam_pts[] = pts
        beam_cols[] = cols
        node_pts[] = [_to_makie(p) for p in ws.pos]
        ke = kinetic_energy(snapshot_state(ws, t_curr[]), s)
        hud_text[] = "t = $(round(t_curr[]; digits=2)) s  |  Intact: $(count(ws.beam_intact))/$(length(s.beams))  |  KE = $(round(ke; digits=1)) J"
    end

    on(btn_step.clicks) do _
        t_curr[] = step!(ws, s, t_curr[], dt, active_integ[]; substeps=substeps)
        sync_observables!()
    end

    display(fig)

    dtf = Float64(dt)
    @async while isopen(fig.scene)
        t0 = time()
        if running[]
            t_curr[] = step!(ws, s, t_curr[], dtf, active_integ[]; substeps=substeps)
            sync_observables!()
        end
        sleep(max(0.001, dtf - (time() - t0)))
    end

    return fig
end

"""
    record_3d_video(s::Structure, st0::State, out_path; tspan=(0.0, 10.0), dt=1/30, integrator=RK4(), substeps=:auto)

Simulate `s` and render a GPU-accelerated 3D MP4 animation using `GLMakie.record`.
"""
function record_3d_video(
    s::Structure,
    st0::State,
    out_path::AbstractString;
    tspan::Tuple{Real, Real}=(0.0, 10.0),
    dt::Real=1 / 30,
    integrator::Integrator=RK4(),
    substeps::Union{Int, Symbol}=:auto,
    orbit_speed::Real=0.22,
)
    GLMakie.activate!(; visible=false)
    traj = simulate(s, st0, tspan, dt; integrator=integrator, substeps=substeps)

    fig = Figure(size=(1080, 760), backgroundcolor=RGBf(0.06, 0.08, 0.12))
    hud = Observable("t = 0.00 s")
    Label(fig[1, 1], hud; color=:white, fontsize=16, tellwidth=false, padding=(8, 8, 8, 8))

    rect, eye, center = _scene_bounds(s, st0)
    lscene = LScene(fig[2, 1]; show_axis=true, scenekw=(backgroundcolor=RGBf(0.06, 0.08, 0.12), limits=rect))
    update_cam!(lscene.scene, eye, center)

    if s.ground !== nothing
        gy = Float32(s.ground.y)
        grid_pts = Point3f[]
        for k in -4:4
            fk = Float32(k)
            push!(grid_pts, Point3f(-4f0, fk, gy), Point3f(4f0, fk, gy))
            push!(grid_pts, Point3f(fk, -4f0, gy), Point3f(fk, 4f0, gy))
        end
        linesegments!(lscene, grid_pts; color=RGBAf(0.35, 0.45, 0.6, 0.35), linewidth=1)
    end

    st1 = traj.states[1]
    pts0, cols0 = _build_beam_geometry(s, st1.pos, st1.beam_intact)
    beam_pts = Observable(pts0)
    beam_cols = Observable(cols0)
    linesegments!(lscene, beam_pts; color=beam_cols, linewidth=3.8)

    node_pts = Observable([_to_makie(p) for p in st1.pos])
    node_cols = [s.fixed[i] ? RGBf(0.96, 0.65, 0.22) : RGBf(0.88, 0.93, 0.99) for i in eachindex(s.nodes)]
    node_sizes = [Float32(clamp(10.0 + 3.5 * sqrt(s.masses[i]), 10.0, 24.0)) for i in eachindex(s.nodes)]
    scatter!(lscene, node_pts; color=node_cols, markersize=node_sizes, strokewidth=1, strokecolor=:black)

    fps = round(Int, 1 / dt)
    record(fig, out_path, eachindex(traj.states); framerate=fps) do idx
        st = traj.states[idx]
        pts, cols = _build_beam_geometry(s, st.pos, st.beam_intact)
        beam_pts[] = pts
        beam_cols[] = cols
        node_pts[] = [_to_makie(p) for p in st.pos]
        ke = kinetic_energy(st, s)
        hud[] = "t = $(round(st.t; digits=2)) s  |  Intact: $(count(st.beam_intact))/$(length(s.beams))  |  KE = $(round(ke; digits=1)) J"
        if orbit_speed != 0
            rotate_cam!(lscene.scene, Vec3f(Float32(orbit_speed * dt), 0, 0))
        end
    end
    return out_path
end

if abspath(PROGRAM_FILE) == @__FILE__
    mode = length(ARGS) >= 1 ? ARGS[1] : "interactive"
    if mode == "record_tower"
        s, st0 = collapsing_3d_tower()
        out = length(ARGS) >= 2 ? ARGS[2] : "tower_collapse_3d.mp4"
        record_3d_video(s, st0, out; tspan=(0.0, 6.0), dt=1 / 30, integrator=RK4())
        println("Recorded 3D video: ", out)
    else
        s, st0 = collapsing_3d_tower()
        launch_viewer(s, st0; integrator=RK4())
    end
end
