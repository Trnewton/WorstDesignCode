# Worst-Case Actuator Design for Semilinear Evolution Equations

MATLAB code that reproduces the figures and the table of

> T. R. Newton and K. Morris, *Worst-Case Actuator Design for Semilinear Evolution Equations*.

The method solves the nested problem

    min over designs theta   max over initial conditions z0   min over controls u   J(z0, u, theta)

with three nested solvers: a hybrid optimal-control solver (inner level), a
multistart projected-gradient oracle for the worst initial condition (middle
level), and a quadratic BFGS bundle method for the actuator design (outer level).

## Requirements

- MATLAB R2021a or newer. The results in the paper were computed with R2024a.
- Optimization Toolbox (`quadprog`, `fminunc`).
- Parallel Computing Toolbox (`parfor`, `parpool`).

## Quick start

```matlab
cd WorstDesignCode
setup_paths
run_all
```

`run_all` computes all results, saves them in `data/`, and writes the figures
to `figs/` and the table to `tables/`. The result files are not part of this
repository. Computing all runs took about 6 hours on the machine described
below.

Every computation step skips a result file that already exists in `data/`, so
`run_all` can be restarted without repeating finished runs, and the figures
can be redrawn without recomputing anything. To recompute a result, delete its
file or set `overwrite = true` at the top of the corresponding script.

## What produces what

| Paper item | Output file(s) | Script | Input |
| --- | --- | --- | --- |
| Fig. 1, heat example without a saddle point | `GDA_fail_cost.png`, `GDA_fail_design.png`, `GDA_fail_IC.png` | `figures/fig_gda_failure.m` | none |
| Fig. 3, three-zone LQR and 1D heat | `lqr_three_zone_design.png`, `heat_1d_one_actuator_design.png` | `figures/fig_design_iterations.m` | runs and sweeps `lqr_three_zone`, `heat_1d` |
| Fig. 4, beam design iterates | `beam_one_actuators_design.png` | `figures/fig_design_iterations.m` | run and sweep `beam_1d` |
| Fig. 5, beam controls and state norms | `beam_one_actuators_controllers.png`, `beam_one_actuators_state_trajectories.png` | `figures/fig_solution_comparison.m` | run `beam_1d` |
| Fig. 6, Burgers design iterations | `burgers_2d_four_actuators_independent_cost.png`, `..._design.png` | `figures/fig_design_iterations.m` | run `burgers_2d_Na4` |
| Fig. 7, Burgers actuators, controls and state norms | `burgers_2d_four_actuators_independent_initial_actuator.png`, `..._final_actuator.png`, `..._controllers.png`, `..._state_trajectories.png` | `figures/fig_solution_comparison.m` | run `burgers_2d_Na4` |
| Table 1, computational performance | `performance.tex`, `performance.csv` | `figures/table_performance.m` | runs `lqr_three_zone`, `heat_1d`, `beam_1d`, `burgers_2d_Na2`, `burgers_2d_Na4`, `burgers_2d_Na8` |

Fig. 2 of the paper is a TikZ diagram and needs no code. Figure and table
numbers refer to the manuscript at the time of this release.

## Pipeline

1. `experiments/run_experiments.m` runs the bundle method on the six problem
   instances defined in `experiments/paper_experiments.m` and saves one file
   per run in `data/runs/`.
2. `experiments/run_design_sweeps.m` evaluates the exact worst-case objective
   of the three linear examples on a grid of 1000 points per design dimension,
   using the Riccati operator, and saves it in `data/sweeps/`. These values
   are used only to validate the method. They are never given to the algorithm.
3. `experiments/compute_solution_data.m` computes, for the beam and Burgers
   runs, the worst-case initial condition and the optimal control and state
   trajectories of the initial and of the optimized design, and appends them
   to the run files.
4. The scripts in `figures/` draw the figures and build the table.

Each script can also be run on its own after `setup_paths`.

## Runs

| Key | Problem | State, control, design dimension | Initial design | Wall time |
| --- | --- | --- | --- | --- |
| `lqr_three_zone` | three-zone LQR | 3, 3, 2 | (0.12, -0.08) | 0:00:54 |
| `heat_1d` | 1D heat equation, 8 modes, 1 actuator | 8, 1, 1 | 0.7833 | 0:02:39 |
| `beam_1d` | Euler-Bernoulli beam, 5 modes, 1 actuator | 10, 1, 1 | 0.5001 | 1:30:38 |
| `burgers_2d_Na2` | 2D Burgers, 5x5 modes, 2 actuators | 25, 2, 4 | regular grid | 0:47:18 |
| `burgers_2d_Na4` | 2D Burgers, 5x5 modes, 4 actuators | 25, 4, 8 | perturbed grid | 1:26:54 |
| `burgers_2d_Na8` | 2D Burgers, 5x5 modes, 8 actuators | 25, 8, 16 | regular grid | 0:59:49 |

Wall times are those of the runs reported in the paper: MATLAB R2024a,
Ubuntu 24.04, one 32-core AMD EPYC 7513, 251 GiB of memory, parallel
multistart search.

All runs use the same solver settings, listed at the top of
`experiments/run_experiments.m`:

- oracle: 16 random starts plus the active initial conditions of the previous
  design, at most 50 projected-gradient iterations per start, initial step 1,
  backtracking factor 0.5, Armijo constant 1e-6, tolerances 1e-5 (projected
  gradient), 1e-6 (active set) and 1e-2 (merging);
- bundle method: at most 10 cuts, BFGS memory 10, termination tolerance 1e-4;
- random-number generator seeded with `rng(1)` before every run.

## Layout

```
setup_paths.m, project_root.m, run_all.m
src/
  quad_bundle_bfgs.m              quadratic BFGS bundle method (outer level)
  semilin_multistart_worstcase.m  multistart worst-case oracle (middle level)
  hybrid_control_solver.m         optimal-control solver (inner level)
  nonlin_QOCP_direct.m            direct gradient-based optimal-control solve
  nonlin_QOCP_bvp.m               boundary-value optimal-control solve
  lqr_worstcase_value.m           exact worst-case value of a linear problem
  load_run.m                      load a saved run
examples/
  lqr_three_zone.m, heat_1d.m, beam_1d.m, burger_2d.m   problem definitions
  actuator_grid_2d.m              initial actuator grids for burger_2d
experiments/
  paper_experiments.m             the six problem instances and initial designs
  run_experiments.m, run_design_sweeps.m, compute_solution_data.m
figures/
  fig_gda_failure.m, fig_design_iterations.m, fig_solution_comparison.m
  table_performance.m
data/                             created by the scripts, not in the repository
  runs/      one result file per run
  sweeps/    exact worst-case objective on a design grid
```

A problem is a structure with fields `A`, `F`, `DF` (dynamics
`z' = A z + F(z) + B(theta) u` and the Jacobian of `F`), `B`, `DB` (actuator
map and its design derivative), `Q`, `R` (cost weights), `T`, `Nt` (horizon and
time grid), and `Gz`, `z_radius` (the ball of admissible initial conditions).
The example files show how to build one.

## Reproducibility

The oracle's random starting points are drawn from a seeded generator and the
initial designs are fixed in `paper_experiments.m`, so a rerun starts from
exactly the same data as the runs reported in the paper. The solvers inside
(`ode15s`, `bvp4c`, `fminunc`, `quadprog`) are deterministic, but their
floating-point results can change with the MATLAB release and the hardware,
and the bundle method takes tolerance-based decisions. A rerun on a different
system can therefore follow slightly different iterates than those shown in
the paper.

## License

Released under the MIT License; see `LICENSE`.
