# julia-node-beam (`NodeBeam`)

Zero-allocation 3D mechanical node-and-beam simulator in Julia featuring explicit & symplectic ODE integrators, XPBD constraint solving, bending hinges, ground contact, beam fracture, modal analysis, and an interactive `GLMakie` 3D viewer.

## Project Structure

- `src/` — Core `NodeBeam` package:
  - `types.jl`: Immutable `NodeSpec`, `BeamSpec`, `HingeSpec`, `GroundPlane`, `Structure`, explicit `State`, and `Trajectory` (`SVector{3, Float64}` vectors).
  - `physics.jl`: Zero-allocation `compute_accelerations!`, 3-node angular bending hinges, ground contact + Coulomb friction, strain-based beam fracture (`max_strain`), `stiff_matrix`, `damp_matrix`, `mass_matrix`, `modal_frequencies`, and `suggest_substeps`.
  - `integrators.jl`: Unified `Integrator` interface (`ForwardEuler`, `EulerCromer`, `Midpoint`, `Kutta3`, `RK4`, `Verlet`, `ForestRuth`, `PEFRL`, `XPBD`) and pure `simulate(...)`.
- `examples/structures.jl` — Ready-to-run structures (`cantilever_truss`, `double_pendulum`, `coupled_bridge`, `collapsing_3d_tower`).
- `vis/interactive_viewer.jl` — Real-time GPU-accelerated 3D `GLMakie` viewer (orbit/zoom, play/pause/step/reset, live solver switcher, click-to-poke nodes) and `record_3d_video`.
- `fun_simulation.jl` — Headless 2D strain-colored MP4 renderer (`coupled_bridge_pendulum.mp4`).
- `test/runtests.jl` — Unit tests for validation, zero allocations, integrator convergence orders, symplectic energy conservation, momentum conservation, contact, fracture, modal frequencies, and XPBD.

## Quick Start

Run the test suite:

```powershell
julia --project=. -e "using Pkg; Pkg.test()"
```

Run a simulation in Julia:

```julia
using NodeBeam
include("examples/structures.jl")

s, st0 = coupled_bridge()
traj = simulate(s, st0, (0.0, 10.0), 1 / 60; integrator=RK4(), substeps=:auto)

# Stiff double pendulum solved at 1 substep per frame via XPBD:
s_dp, st_dp = double_pendulum()
traj_dp = simulate(s_dp, st_dp, (0.0, 10.0), 1 / 60; integrator=XPBD(iterations=12))
```

Launch the interactive 3D viewer (once `vis/` is instantiated):

```powershell
julia --project=vis vis/interactive_viewer.jl
```

Record a 3D video of the fracturing tower collapse:

```powershell
julia --project=vis vis/interactive_viewer.jl record_tower tower_collapse_3d.mp4
```
