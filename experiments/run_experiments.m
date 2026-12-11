%% run_experiments.m
% Run the quadratic BFGS bundle method with the multistart worst-case oracle
% on the examples of the paper. Each run is saved to data/runs/<key>.mat,
% where <key> is one of the identifiers listed in paper_experiments.
%
% A run whose result file already exists is skipped. Set overwrite = true
% (or delete the file) to recompute it.

clear;
close all;

%% Selection
keys = [];    % empty: all runs; otherwise e.g. ["heat_1d","beam_1d"]
overwrite = true;      % recompute runs whose result file already exists
n_workers = [];         % parallel pool size; [] uses the default profile

%% Quadratic BFGS bundle options
bopts.maxit = 100;
bopts.max_inner = 50;
bopts.gamma = 1e-1;
bopts.Gamma = 0.9;
bopts.gamma_tilde = 0.5;
bopts.c = 1e-1;
bopts.tau = 5;
bopts.T = 1e6;
bopts.q = 1e4;
bopts.zeta = 1e-8;
bopts.tol = 1e-4;
bopts.max_bundle = 10;
bopts.bfgs_memory = 10;
bopts.bfgs_tol = 1e-10;
bopts.store_history = true;
bopts.verbose = true;
bopts.qp_opts = optimoptions("quadprog", ...
    "Algorithm","interior-point-convex", ...
    "Display","none", ...
    "MaxIterations",5000, ...
    "OptimalityTolerance",1e-6);

%% Worst-case oracle options
mopts.n_starts = 32;
mopts.maxit = 50;
mopts.use_parallel = true;
mopts.store_history = true;
mopts.verbose = true;
mopts.alpha0 = 1;
mopts.beta = 0.5;
mopts.c1 = 1e-6;
mopts.max_backtracks = 20;
mopts.boundary_tol = 1e-10;
mopts.consistency_tol = 1e-6;
mopts.d_tol = 1e-5;
mopts.active_tol = 1e-6;
mopts.merge_tol = 1e-2;
mopts.print_every = 1;

%% Optimal-control solver options
% The first solve of each multistart run uses a direct gradient-based method
% (fminunc with adjoint gradients). Later solves treat the optimality system
% as a boundary-value problem (bvp4c) warm-started from the previous solution
% and fall back to the direct method if the boundary-value solve fails.
mopts.control_solver = @hybrid_control_solver;
mopts.ctrl.direct.optim = optimoptions("fminunc", ...
    "Algorithm","quasi-newton", ...
    "Display","none", ...
    "SpecifyObjectiveGradient",true, ...
    "MaxIterations",100, ...
    "MaxFunctionEvaluations",5000, ...
    "OptimalityTolerance",1e-6, ...
    "StepTolerance",1e-7);
mopts.ctrl.direct.ode = odeset("RelTol",1e-5,"AbsTol",1e-7);
mopts.ctrl.nMesh = 128;
mopts.ctrl.bvp = bvpset( ...
    "RelTol",1e-3, ...
    "AbsTol",1e-6, ...
    "NMax",100000, ...
    "Stats","off");

%% Run
data_dir = fullfile(project_root(),"data","runs");
if ~isfolder(data_dir)
    mkdir(data_dir);
end

experiments = paper_experiments(keys);

for e = 1:numel(experiments)

    key = experiments(e).key;
    ex = experiments(e).ex;
    prob = ex.prob;
    data_file = fullfile(data_dir,key+".mat");

    if isfile(data_file) && ~overwrite
        fprintf("Skipping %s: %s already exists.\n",key,data_file);
        continue
    end

    if mopts.use_parallel && isempty(gcp("nocreate"))
        if isempty(n_workers)
            parpool;
        else
            parpool(n_workers);
        end
    end

    theta0 = ex.theta0(:);
    lb = ex.bounds(:,1);
    ub = ex.bounds(:,2);

    fprintf("\n============================================================\n");
    fprintf("%s: %s\n",key,ex.name);
    fprintf("============================================================\n");

    % The oracle draws its random multistart points from this stream.
    rng(1);
    rng_state = rng;

    oracle = @(theta,state) semilin_multistart_worstcase(theta,prob,mopts,state);

    result = struct();
    timer = tic;

    [result.W,result.theta,result.bundle,result.hist,result.state] = ...
        quad_bundle_bfgs(theta0,lb,ub,oracle,bopts);

    result.time = toc(timer);

    print_bundle_summary(theta0,result);

    output = struct();
    output.name = ex.name;
    output.prob = ex.prob;
    output.theta0 = ex.theta0;
    output.bounds = ex.bounds;
    output.options = struct("bundle",bopts,"oracle",mopts);
    output.rng_state = rng_state;
    output.saved_at = datetime("now","TimeZone","local");
    output.projected_gradient = result;

    save(data_file,"output","-v7.3");
    fprintf("Saved data to %s\n",data_file);
end

%% Local functions

function print_bundle_summary(theta0,result)

    fprintf("\nSummary:\n");
    fprintf("  theta0       = [");
    fprintf(" %.10e",theta0);
    fprintf(" ]\n");
    fprintf("  theta        = [");
    fprintf(" %.10e",result.theta);
    fprintf(" ]\n");
    fprintf("  W           = %.10e\n",result.W);
    fprintf("  serious     = %d\n",nnz(result.hist.serious));
    fprintf("  inner iters = %d\n",numel(result.hist.serious));
    fprintf("  time        = %.3f s\n",result.time);
end
