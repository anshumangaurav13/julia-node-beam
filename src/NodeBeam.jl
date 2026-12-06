module NodeBeam

export Vec3,
       NodeSpec,
       BeamSpec,
       HingeSpec,
       GroundPlane,
       UniformGravity,
       Structure,
       State,
       Trajectory,
       Workspace,
       Integrator,
       ForwardEuler,
       EulerCromer,
       Midpoint,
       Kutta3,
       RK4,
       Verlet,
       ForestRuth,
       PEFRL,
       XPBD,
       initial_state,
       load_workspace!,
       snapshot_state,
       compute_accelerations!,
       update_fractures!,
       kinetic_energy,
       elastic_energy,
       stiff_matrix,
       damp_matrix,
       mass_matrix,
       modal_frequencies,
       max_stable_dt,
       suggest_substeps,
       substep!,
       step!,
       simulate

include("types.jl")
include("physics.jl")
include("integrators.jl")

end
