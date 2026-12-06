using Test
using LinearAlgebra
using NodeBeam

function harmonic_oscillator(k=100.0, m=1.0, x0=1.2)
    nodes = [
        NodeSpec(1.0, [0.0, 0.0, 0.0], true),
        NodeSpec(m, [x0, 0.0, 0.0], false),
    ]
    beams = [BeamSpec(1, 2, k, 1.0, 0.0)]
    return Structure(nodes, beams; ext_accel=UniformGravity([0.0, 0.0, 0.0]))
end

function run_allocated_test(s, integrator)
    ws = Workspace(s)
    load_workspace!(ws, initial_state(s))
    substep!(ws, s, 0.0, 1e-4, integrator)
    return @allocated substep!(ws, s, 0.0, 1e-4, integrator)
end

@testset "NodeBeam Test Suite" begin
    @testset "Validation and illegal-state prevention" begin
        @test_throws ArgumentError NodeSpec(0.0, [0, 0, 0])
        @test_throws ArgumentError NodeSpec(-1.0, [0, 0, 0])
        @test_throws ArgumentError NodeSpec(1.0, [0, 0])
        @test_throws ArgumentError NodeSpec(1.0, [NaN, 0, 0])
        @test_throws ArgumentError BeamSpec(1, 1, 10.0, 1.0)
        @test_throws ArgumentError BeamSpec(1, 2, -1.0, 1.0)
        @test_throws ArgumentError BeamSpec(1, 2, 10.0, 0.0)
        @test_throws ArgumentError HingeSpec(1, 2, 2, 10.0, π)
        @test_throws ArgumentError HingeSpec(1, 2, 3, 10.0, 4.0)
        @test_throws ArgumentError GroundPlane(stiffness=0.0)
        @test_throws BoundsError Structure([NodeSpec(1.0, [0, 0, 0])], [BeamSpec(1, 2, 10.0, 1.0)])
    end

    @testset "Zero-allocation inner step" begin
        s = Structure(
            [NodeSpec(1.0, [0, 0, 0], true), NodeSpec(1.0, [1.2, 0, 0]), NodeSpec(1.0, [2.2, 0.2, 0])],
            [BeamSpec(1, 2, 100.0, 1.0, 0.5), BeamSpec(2, 3, 100.0, 1.0, 0.5)];
            hinges=[HingeSpec(1, 2, 3, 5.0, π, 0.1)],
            ground=GroundPlane(y=-1.0),
        )
        for integ in (ForwardEuler(), EulerCromer(), Midpoint(), Kutta3(), RK4(), Verlet(), ForestRuth(), PEFRL(), XPBD())
            @test run_allocated_test(s, integ) == 0
        end
    end

    @testset "Integrator convergence orders" begin
        k, m, L0, dx0 = 100.0, 1.0, 1.0, 0.25
        ω = sqrt(k / m)
        T_end = 0.5
        exact_x = L0 + dx0 * cos(ω * T_end)

        s = harmonic_oscillator(k, m, L0 + dx0)
        st0 = initial_state(s)

        function end_error(integ, dt)
            traj = simulate(s, st0, (0.0, T_end), dt; integrator=integ, substeps=1)
            return abs(traj.states[end].pos[2][1] - exact_x)
        end

        cases = [
            (ForwardEuler(), 1e-4, 2e-4, 0.9, 1.15),
            (EulerCromer(), 1e-4, 2e-4, 0.9, 1.15),
            (Midpoint(), 5e-4, 1e-3, 1.9, 2.15),
            (Kutta3(), 1e-3, 2e-3, 2.85, 3.15),
            (RK4(), 2e-3, 4e-3, 3.85, 4.15),
            (Verlet(), 5e-4, 1e-3, 1.9, 2.15),
            (ForestRuth(), 2e-3, 4e-3, 3.85, 4.15),
            (PEFRL(), 2e-3, 4e-3, 3.85, 4.15),
        ]

        for (integ, dt1, dt2, lo, hi) in cases
            e1 = end_error(integ, dt1)
            e2 = end_error(integ, dt2)
            order = log2(e2 / e1)
            @test lo <= order <= hi
        end

        # PEFRL should beat ForestRuth in accuracy at identical dt
        @test end_error(PEFRL(), 2e-3) < end_error(ForestRuth(), 2e-3)
    end

    @testset "Symplectic energy conservation vs ForwardEuler" begin
        s = harmonic_oscillator(100.0, 1.0, 1.3)
        st0 = initial_state(s)
        E0 = kinetic_energy(st0, s) + elastic_energy(st0, s)

        traj_pefrl = simulate(s, st0, (0.0, 20.0), 0.01; integrator=PEFRL(), substeps=1)
        E_pefrl = [kinetic_energy(st, s) + elastic_energy(st, s) for st in traj_pefrl.states]
        @test maximum(abs.(E_pefrl .- E0)) / E0 < 1e-4

        traj_fe = simulate(s, st0, (0.0, 20.0), 0.01; integrator=ForwardEuler(), substeps=1)
        E_fe_end = kinetic_energy(traj_fe.states[end], s) + elastic_energy(traj_fe.states[end], s)
        @test E_fe_end > 5.0 * E0
    end

    @testset "Purity and fixed-node invariance" begin
        s = harmonic_oscillator(100.0, 1.0, 1.4)
        st0 = initial_state(s)
        pos0_copy = copy(st0.pos)

        t1 = simulate(s, st0, (0.0, 1.0), 0.01; integrator=RK4(), substeps=5)
        t2 = simulate(s, st0, (0.0, 1.0), 0.01; integrator=Verlet(), substeps=5)

        @test st0.pos == pos0_copy
        @test all(st.pos[1] == Vec3(0.0, 0.0, 0.0) && st.vel[1] == zero(Vec3) for st in t1.states)
        @test all(st.pos[1] == Vec3(0.0, 0.0, 0.0) && st.vel[1] == zero(Vec3) for st in t2.states)
    end

    @testset "Bending hinge momentum conservation and damping" begin
        nodes = [
            NodeSpec(1.5, [-1.0, 0.3, 0.0]),
            NodeSpec(2.0, [0.0, 0.0, 0.0]),
            NodeSpec(1.2, [1.0, 0.2, 0.4]),
        ]
        beams = [
            BeamSpec(1, 2, 200.0, norm(nodes[2].pos - nodes[1].pos), 0.0),
            BeamSpec(2, 3, 200.0, norm(nodes[3].pos - nodes[2].pos), 0.0),
        ]
        hinges = [HingeSpec(1, 2, 3, 25.0, Float64(π), 0.5)]
        s = Structure(nodes, beams; hinges=hinges, ext_accel=UniformGravity([0.0, 0.0, 0.0]))
        st0 = initial_state(s)

        traj = simulate(s, st0, (0.0, 4.0), 0.01; integrator=RK4(), substeps=10)
        st_end = traj.states[end]

        P_end = sum(s.masses[i] * st_end.vel[i] for i in 1:3)
        L_end = sum(s.masses[i] * cross(st_end.pos[i], st_end.vel[i]) for i in 1:3)
        @test norm(P_end) < 1e-10
        @test norm(L_end) < 1e-10

        u1 = normalize(st_end.pos[1] - st_end.pos[2])
        u2 = normalize(st_end.pos[3] - st_end.pos[2])
        angle_end = acos(clamp(dot(u1, u2), -1.0, 1.0))
        u1_0 = normalize(st0.pos[1] - st0.pos[2])
        u2_0 = normalize(st0.pos[3] - st0.pos[2])
        angle_0 = acos(clamp(dot(u1_0, u2_0), -1.0, 1.0))
        @test abs(π - angle_end) < abs(π - angle_0)
    end

    @testset "Ground plane contact and friction" begin
        nodes = [NodeSpec(2.0, [0.0, 0.5, 0.0]; vel=[2.0, 0.0, 0.0])]
        s = Structure(nodes, BeamSpec[]; ground=GroundPlane(y=0.0, stiffness=2e4, damping=250.0, friction=0.8))
        traj = simulate(s, initial_state(s), (0.0, 2.0), 1 / 60; integrator=RK4(), substeps=20)
        st_end = traj.states[end]
        @test st_end.pos[1][2] >= -0.005
        @test abs(st_end.vel[1][1]) < 0.05
    end

    @testset "Beam fracture transition" begin
        nodes = [
            NodeSpec(1.0, [0.0, 0.0, 0.0], true),
            NodeSpec(1.0, [1.0, 0.0, 0.0]),
        ]
        # Rest length 1.0, max_strain 0.15; gravity stretches it past fracture
        beams = [BeamSpec(1, 2, 10.0, 1.0, 0.0; max_strain=0.15)]
        s = Structure(nodes, beams; ext_accel=UniformGravity([0.0, -9.81, 0.0]))
        traj = simulate(s, initial_state(s), (0.0, 1.0), 1 / 60; integrator=RK4(), substeps=10)
        @test traj.states[1].beam_intact[1] == true
        @test traj.states[end].beam_intact[1] == false
        # Once broken, node 2 free-falls below y = -2.0
        @test traj.states[end].pos[2][2] < -2.0
    end

    @testset "Modal frequencies, matrices, and auto substeps" begin
        k, m = 200.0, 2.0
        s = harmonic_oscillator(k, m, 1.0)
        K = stiff_matrix(s)
        @test K == [0.0 0.0; 0.0 k]
        @test mass_matrix(s) == [1.0 0.0; 0.0 m]

        freqs = modal_frequencies(s)
        @test isapprox(maximum(freqs), sqrt(k / m) / (2π); rtol=1e-10)
        @test suggest_substeps(s, 0.1) >= 1
    end

    @testset "XPBD stiff equilibrium and double pendulum" begin
        # Static Hooke's law equilibrium under gravity with compliant XPBD
        k_s, m_s, g_val = 200.0, 2.0, 9.81
        nodes_eq = [NodeSpec(1.0, [0.0, 0.0, 0.0], true), NodeSpec(m_s, [0.0, -1.0, 0.0])]
        beams_eq = [BeamSpec(1, 2, k_s, 1.0, 15.0)]
        s_eq = Structure(nodes_eq, beams_eq; ext_accel=UniformGravity([0.0, -g_val, 0.0]))
        traj_eq = simulate(s_eq, initial_state(s_eq), (0.0, 3.0), 1 / 60; integrator=XPBD(iterations=15))
        expected_y = -(1.0 + m_s * g_val / k_s)
        @test isapprox(traj_eq.states[end].pos[2][2], expected_y; atol=0.01)

        # Very stiff double pendulum (k = 1e6) at dt = 1/60 with substeps = 1
        nodes_dp = [
            NodeSpec(1.0, [0.0, 0.0, 0.0], true),
            NodeSpec(2.0, [1.0, 0.0, 0.0]),
            NodeSpec(1.5, [2.0, 0.0, 0.0]),
        ]
        beams_dp = [
            BeamSpec(1, 2, 1.0e6, 1.0, 0.1),
            BeamSpec(2, 3, 1.0e6, 1.0, 0.1),
        ]
        s_dp = Structure(nodes_dp, beams_dp)
        traj_dp = simulate(s_dp, initial_state(s_dp), (0.0, 3.0), 1 / 60; integrator=XPBD(iterations=15), substeps=1)
        st_end = traj_dp.states[end]
        @test abs(norm(st_end.pos[2] - st_end.pos[1]) - 1.0) < 0.02
        @test abs(norm(st_end.pos[3] - st_end.pos[2]) - 1.0) < 0.02
    end
end
