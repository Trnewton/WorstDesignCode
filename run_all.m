%% run_all.m
% Reproduce every figure and table of
%   T. R. Newton and K. Morris, "Worst-Case Actuator Design for Semilinear
%   Evolution Equations".
%
% Computing everything from scratch takes several hours on a 32-core
% machine. The first three steps skip every result file that already exists
% in data/, so the script can be restarted without repeating finished runs.
% Delete the files in data/runs and data/sweeps, or set overwrite = true in
% the corresponding script, to recompute them.

setup_paths;

run_experiments;          % bundle method on all examples   -> data/runs
run_design_sweeps;        % exact Riccati objectives        -> data/sweeps
compute_solution_data;    % worst-case trajectories         -> data/runs

fig_gda_failure;          % Fig. 1
fig_design_iterations;    % Figs. 3, 4 and 6
fig_solution_comparison;  % Figs. 5 and 7
table_performance;        % Table 1
