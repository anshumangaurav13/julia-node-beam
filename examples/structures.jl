using NodeBeam
using LinearAlgebra

"""
    cantilever_truss(; stiffness=50.0, damping=10.0) -> (Structure, State)

7-node, 12-beam cantilevered truss pinned on the left wall under gravity.
"""
function cantilever_truss(; stiffness::Real=50.0, damping::Real=10.0)
    l = 10.0
    m = 5.0
    k = Float64(stiffness)
    d = Float64(damping)

    nodes = [
        NodeSpec(m, [0.0, 0.0, 0.0], true),
        NodeSpec(m, [0.0, l, 0.0], true),
        NodeSpec(m, [l, 0.0, 0.0]),
        NodeSpec(m, [2l, 0.0, 0.0]),
        NodeSpec(m, [l, l, 0.0]),
        NodeSpec(m, [2l, l, 0.0]),
        NodeSpec(m, [(2.1 + sqrt(3) / 2) * l, 0.5 * l, 0.0]),
    ]

    beams = [
        BeamSpec(1, 3, k, l, d),
        BeamSpec(2, 5, k, l, d),
        BeamSpec(5, 3, k, l, d),
        BeamSpec(3, 4, k, l, d),
        BeamSpec(5, 6, k, l, d),
        BeamSpec(4, 6, k, l, d),
        BeamSpec(7, 6, k, l, d),
        BeamSpec(4, 7, k, l, d),
        BeamSpec(2, 3, 10k, sqrt(2) * l, d),
        BeamSpec(4, 5, 10k, sqrt(2) * l, d),
        BeamSpec(1, 5, 10k, sqrt(2) * l, d),
        BeamSpec(3, 6, 10k, sqrt(2) * l, d),
    ]

    s = Structure(nodes, beams; ext_accel=UniformGravity([0.0, -9.81, 0.0]))
    return s, initial_state(s)
end

"""
    double_pendulum(; k=55000.0, damping=5.0) -> (Structure, State)

3-node stiff elastic double pendulum released from horizontal.
Runs cleanly at `dt = 1/60` with `XPBD()` (`substeps=1`) or explicit `RK4()` (`substeps=:auto`).
"""
function double_pendulum(; k::Real=55000.0, damping::Real=5.0)
    l = 2.0
    m = 2.0
    nodes = [
        NodeSpec(m, [0.0, 0.0, 0.0], true),
        NodeSpec(2m, [l, 0.0, 0.0]),
        NodeSpec(0.5m, [2l, 0.0, 0.0]),
    ]
    beams = [
        BeamSpec(1, 2, k, l, damping),
        BeamSpec(2, 3, k, l, damping),
    ]
    s = Structure(nodes, beams; ext_accel=UniformGravity([0.0, -9.81, 0.0]))
    return s, initial_state(s)
end

"""
    coupled_bridge(; k_truss=550.0, k_rod=6000.0) -> (Structure, State)

4-bay flexible truss bridge with two hanging double pendulums transferring energy across the span.
"""
function coupled_bridge(; k_truss::Real=550.0, k_rod::Real=6000.0)
    xs = [0.0, 1.5, 3.0, 4.5, 6.0]
    h = 0.8
    m_truss = 1.0

    nodes = NodeSpec[]
    for (idx, x) in enumerate(xs)
        push!(nodes, NodeSpec(m_truss, [x, 0.0, 0.0], idx == 1 || idx == 5))
    end
    for (idx, x) in enumerate(xs)
        push!(nodes, NodeSpec(m_truss, [x, h, 0.0], idx == 1 || idx == 5))
    end

    beams = BeamSpec[]
    dist(i, j) = norm(nodes[j].pos - nodes[i].pos)
    add_beam!(i, j, k, d) = push!(beams, BeamSpec(i, j, k, dist(i, j), d))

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
    pA1 = nodes[2].pos + NodeBeam.Vec3(l1 * sin(θ1), -l1 * cos(θ1), 0.0)
    pA2 = pA1 + NodeBeam.Vec3(l2 * sin(θ2), -l2 * cos(θ2), 0.0)
    push!(nodes, NodeSpec(2.4, pA1))
    push!(nodes, NodeSpec(1.8, pA2))

    pB1 = nodes[4].pos + NodeBeam.Vec3(0.0, -l1, 0.0)
    pB2 = pB1 + NodeBeam.Vec3(0.0, -l2, 0.0)
    push!(nodes, NodeSpec(2.4, pB1))
    push!(nodes, NodeSpec(1.8, pB2))

    d_rod = 0.25
    push!(beams, BeamSpec(2, 11, k_rod, l1, d_rod))
    push!(beams, BeamSpec(11, 12, k_rod, l2, d_rod))
    push!(beams, BeamSpec(4, 13, k_rod, l1, d_rod))
    push!(beams, BeamSpec(13, 14, k_rod, l2, d_rod))

    s = Structure(nodes, beams; ext_accel=UniformGravity([0.0, -9.81, 0.0]))
    return s, initial_state(s)
end

"""
    collapsing_3d_tower(; max_strain=0.06) -> (Structure, State)

A 3D elastic-hinged tower with fracture-prone tension braces and a heavy wrecking mass
falling onto a ground plane with friction.
"""
function collapsing_3d_tower(; max_strain::Real=0.06)
    nodes = NodeSpec[]
    # 3 levels of a 3D triangular prism tower (base at y = 0.2, step dy = 1.1)
    r = 0.8
    for lvl in 0:2
        y = 0.2 + 1.1 * lvl
        for a in 0:2
            ang = 2.0 * π * a / 3.0
            m = lvl == 2 ? 2.5 : 1.0
            push!(nodes, NodeSpec(m, [r * cos(ang), y, r * sin(ang)], false))
        end
    end
    # Heavy offset cap node that tips and stresses the braces
    push!(nodes, NodeSpec(8.0, [0.9, 3.6, 0.2], false))

    beams = BeamSpec[]
    dist(i, j) = norm(nodes[j].pos - nodes[i].pos)
    function link!(i, j, k, d; ms=Inf)
        push!(beams, BeamSpec(i, j, k, dist(i, j), d; max_strain=ms))
    end

    # Horizontal rings
    for lvl in 0:2
        b = 3 * lvl
        link!(b + 1, b + 2, 1800.0, 8.0)
        link!(b + 2, b + 3, 1800.0, 8.0)
        link!(b + 3, b + 1, 1800.0, 8.0)
    end
    # Vertical columns + breakable diagonal braces
    for lvl in 0:1
        b0 = 3 * lvl
        b1 = 3 * (lvl + 1)
        for a in 1:3
            next_a = a == 3 ? 1 : a + 1
            link!(b0 + a, b1 + a, 2200.0, 10.0)
            link!(b0 + a, b1 + next_a, 900.0, 4.0; ms=max_strain)
        end
    end
    # Connect cap node 10 to top ring (7, 8, 9)
    for a in 7:9
        link!(a, 10, 1500.0, 6.0; ms=max_strain)
    end

    # Bending hinges along the 3 vertical columns
    hinges = [
        HingeSpec(1, 4, 7, 35.0, Float64(π), 1.0),
        HingeSpec(2, 5, 8, 35.0, Float64(π), 1.0),
        HingeSpec(3, 6, 9, 35.0, Float64(π), 1.0),
    ]

    ground = GroundPlane(y=0.0, stiffness=2.5e4, damping=180.0, friction=0.65)
    s = Structure(nodes, beams; hinges=hinges, ground=ground, ext_accel=UniformGravity([0.0, -9.81, 0.0]))
    return s, initial_state(s)
end
