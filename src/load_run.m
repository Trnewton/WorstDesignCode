function output = load_run(file)
    %LOAD_RUN Load a saved bundle run and rebuild its problem definition.
    % A run file stores the problem (output.prob) as function handles that
    % were created inside the example files. Handles to local functions do
    % not reliably survive a change of folder or machine, so the problem is
    % rebuilt here from the saved example name and parameters. All saved
    % numerical results are returned unchanged.

    if ~isfile(file)
        error("load_run:MissingFile", ...
            "Run file not found: %s\nRun run_experiments first.",file);
    end

    state = warning("off","MATLAB:dispatcher:UnresolvedFunctionHandle");
    restore = onCleanup(@() warning(state));
    data = load(file,"output");

    if ~isfield(data,"output") || ~isfield(data.output,"projected_gradient")
        error("load_run:InvalidFile","Invalid run file: %s",file);
    end

    output = data.output;

    % Some example constructors draw a random default design; keep the
    % caller's random-number stream untouched.
    rng_state = rng;
    output.prob = rebuild_problem(output.name,output.prob.params);
    rng(rng_state);
end

function prob = rebuild_problem(name,params)
    name = string(name);
    args = namedargs2cell(params);

    if startsWith(name,"LQR three-zone")
        ex = lqr_three_zone(args{:});
    elseif startsWith(name,"Heat 1D")
        ex = heat_1d(args{:});
    elseif startsWith(name,"Beam")
        ex = beam_1d(args{:});
    elseif startsWith(name,"Burgers 2D")
        ex = burger_2d(args{:});
    else
        error("load_run:UnknownExample", ...
            "No example constructor is known for '%s'.",name);
    end

    prob = ex.prob;
end
