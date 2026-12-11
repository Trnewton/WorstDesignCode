%% run_design_sweeps.m
% Evaluate the exact worst-case objective W(theta) of the three linear
% examples on a uniform grid of designs, using the Riccati characterization
% in lqr_worstcase_value. The sweeps are the reference curves and contours
% behind the design iterates in Figs. 3 and 4. Each sweep is saved to
% data/sweeps/<key>.mat.
%
% A sweep whose result file already exists is skipped. Set overwrite = true
% (or delete the file) to recompute it.

clear;
close all;

%% Selection
keys = ["lqr_three_zone","heat_1d","beam_1d"];
n_grid = 1000;          % grid points per design dimension
overwrite = false;      % recompute sweeps whose result file already exists
n_workers = [];         % parallel pool size; [] uses the default profile

%% Run
data_dir = fullfile(project_root(),"data","sweeps");
if ~isfolder(data_dir)
    mkdir(data_dir);
end

experiments = paper_experiments(keys);

for e = 1:numel(experiments)

    key = experiments(e).key;
    ex = experiments(e).ex;
    data_file = fullfile(data_dir,key+".mat");

    if isfile(data_file) && ~overwrite
        fprintf("Skipping sweep %s: %s already exists.\n",key,data_file);
        continue
    end

    if isempty(gcp("nocreate"))
        if isempty(n_workers)
            parpool;
        else
            parpool(n_workers);
        end
    end

    fprintf("\n============================================================\n");
    fprintf("Sweep %s: %s\n",key,ex.name);
    fprintf("============================================================\n");

    result = run_design_sweep(ex,n_grid);

    save(data_file,"result","-v7.3");
    fprintf("Saved data to %s\n",data_file);
end

%% Local functions

function result = run_design_sweep(ex,n)

    bounds = ex.bounds;
    nDesign = size(bounds,1);

    % Construct tensor-product grid
    grid = cell(nDesign,1);
    for j = 1:nDesign
        grid{j} = linspace(bounds(j,1),bounds(j,2),n);
    end

    Grid = cell(nDesign,1);
    [Grid{:}] = ndgrid(grid{:});

    nPoints = numel(Grid{1});
    Theta = zeros(nDesign,nPoints);
    for j = 1:nDesign
        Theta(j,:) = Grid{j}(:).';
    end

    fprintf("Design dimension  : %d\n",nDesign);
    fprintf("Points/dimension  : %d\n",n);
    fprintf("Total evaluations : %d\n",nPoints);

    % Evaluate sweep in parallel
    prob = ex.prob;
    W = zeros(nPoints,1);

    timer = tic;
    parfor i = 1:nPoints
        W(i) = lqr_worstcase_value(prob,Theta(:,i));
    end
    sweepTime = toc(timer);

    % Find best design
    [Wmin,iMin] = min(W);
    thetaMin = Theta(:,iMin);

    fprintf("\nSweep complete\n");
    fprintf("Time               : %.1f s\n",sweepTime);
    fprintf("Minimum value      : %.10e\n",Wmin);
    fprintf("Minimizer          : [");
    fprintf(" %.6f",thetaMin);
    fprintf(" ]\n");

    % Store
    result = struct();

    result.name = ex.name;
    result.ex = ex;

    result.nDesign = nDesign;
    result.nGrid = n;
    result.nPoints = nPoints;
    result.Theta = Theta;

    result.W = W;

    result.thetaMin = thetaMin;
    result.Wmin = Wmin;

    result.time = sweepTime;
end
