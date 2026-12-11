%% table_performance.m
% Computational performance of the bundle method (Table 1), built from the
% saved runs in data/runs.
%
%   tables/performance.csv   full-precision values
%   tables/performance.tex   table rows formatted as in the paper

clear;

root_dir = project_root();
run_dir = fullfile(root_dir,"data","runs");
table_dir = fullfile(root_dir,"tables");

run_keys = [
    "lqr_three_zone"
    "heat_1d"
    "beam_1d"
    "burgers_2d_Na2"
    "burgers_2d_Na4"
    "burgers_2d_Na8"
];

example_names = [
    "Three-zone LQR"
    "1D heat equation"
    "Beam equation"
    "2D Burgers, $N_a=2$"
    "2D Burgers, $N_a=4$"
    "2D Burgers, $N_a=8$"
];

method_field = "projected_gradient";

rows = repmat(empty_row(),0,1);

for i = 1:numel(run_keys)
    output = load_run(fullfile(run_dir,run_keys(i)+".mat"));
    rows(end+1,1) = extract_row(example_names(i),run_keys(i),output,method_field); %#ok<SAGROW>
end

performance_table = struct2table(rows);
disp(performance_table);

if ~isfolder(table_dir)
    mkdir(table_dir);
end

csv_file = fullfile(table_dir,"performance.csv");
tex_file = fullfile(table_dir,"performance.tex");

writetable(performance_table,csv_file);
write_latex_table(performance_table,tex_file);

fprintf("Saved %s\n",csv_file);
fprintf("Saved %s\n",tex_file);

%% Local functions

function row = empty_row()
    row = struct( ...
        "Example","", ...
        "n",NaN, ...
        "m",NaN, ...
        "d",NaN, ...
        "W_initial",NaN, ...
        "W_final",NaN, ...
        "Reduction_percent",NaN, ...
        "Serious_steps",NaN, ...
        "Null_steps",NaN, ...
        "Time","--", ...
        "Control_evaluations",NaN);
end

function row = extract_row(example_name,run_file,output,method_field)
    row = empty_row();
    row.Example = example_name;

    result = output.(method_field);
    hist = struct();
    if isfield(result,"hist") && isstruct(result.hist)
        hist = result.hist;
    end

    theta_ref = [];
    if isfield(output,"theta0") && ~isempty(output.theta0)
        theta_ref = output.theta0(:);
    elseif isfield(result,"theta") && ~isempty(result.theta)
        theta_ref = result.theta(:);
    end

    if ~isempty(theta_ref)
        row.d = numel(theta_ref);
    end

    if isfield(output,"prob") && isstruct(output.prob)
        prob = output.prob;

        if isfield(prob,"A") && ~isempty(prob.A)
            row.n = size(prob.A,1);
        end

        if isfield(prob,"B") && ~isempty(prob.B) && ~isempty(theta_ref)
            try
                if isa(prob.B,"function_handle")
                    B = prob.B(theta_ref);
                else
                    B = prob.B;
                end
                row.m = size(B,2);
            catch ME
                warning("Could not determine m for %s: %s", ...
                    run_file,ME.message);
            end
        end
    end

    if isfield(hist,"W") && ~isempty(hist.W)
        row.W_initial = real(hist.W(1));
    end

    if isfield(result,"W") && isscalar(result.W) && isfinite(result.W)
        row.W_final = real(result.W);
    elseif isfield(hist,"W") && ~isempty(hist.W)
        row.W_final = real(hist.W(end));
    end

    row.Reduction_percent = 100*(row.W_initial-row.W_final)/row.W_initial;

    if isfield(hist,"serious") && ~isempty(hist.serious)
        serious = logical(hist.serious(:));
        row.Serious_steps = nnz(serious);
        row.Null_steps = nnz(~serious);
    end

    if isfield(result,"time") && isscalar(result.time) && ...
            isfinite(result.time)
        row.Time = format_wall_time(real(result.time));
    end

    % Total number of optimal-control solves, if the run recorded them.
    n_oracle = count_oracle_calls(hist);

    ctrl_evals = [];
    if isfield(hist,"oracle_ctrl_evals")
        ctrl_evals = hist.oracle_ctrl_evals(:);
    elseif isfield(hist,"ctrl_evals")
        ctrl_evals = hist.ctrl_evals(:);
    end

    if ~isempty(ctrl_evals)
        complete_history = ~isfinite(n_oracle) || ...
            numel(ctrl_evals) == n_oracle;

        if complete_history && all(isfinite(ctrl_evals))
            row.Control_evaluations = sum(ctrl_evals);
        else
            warning(["Control-evaluation history is incomplete for %s; " + ...
                "the table entry will be left unavailable."],run_file);
        end
    end
end

function n_oracle = count_oracle_calls(hist)
    n_oracle = NaN;

    if isfield(hist,"oracle_time") && ~isempty(hist.oracle_time)
        n_oracle = numel(hist.oracle_time);
    elseif isfield(hist,"candidate_W")
        n_oracle = 1 + numel(hist.candidate_W);
    elseif isfield(hist,"serious")
        n_oracle = 1 + numel(hist.serious);
    end
end

function write_latex_table(T,file)
    % Columns: Example, (n,m,d), W(theta_0), W(theta_f), Reduction,
    % Serious/Null, Time.
    fid = fopen(file,"w");
    if fid < 0
        error("Could not open %s for writing.",file);
    end
    cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
    for i = 1:height(T)
        dimensions = format_dimensions(T.n(i),T.m(i),T.d(i));
        W_initial = format_objective(T.W_initial(i));
        W_final = format_objective(T.W_final(i));
        reduction = format_reduction(T.Reduction_percent(i));
        steps = format_steps(T.Serious_steps(i),T.Null_steps(i));

        fprintf(fid,"%s & %s & %s & %s & %s & %s & %s\\\\\n", ...
            T.Example(i),dimensions,W_initial,W_final,reduction,steps, ...
            T.Time(i));
    end
end

function value = format_dimensions(n,m,d)
    if all(isfinite([n,m,d]))
        value = sprintf("$(%d,%d,%d)$",n,m,d);
    else
        value = "--";
    end
end

function value = format_objective(W)
    % Four significant digits, written as mantissa times a power of ten.
    if ~isfinite(W) || W == 0
        value = "--";
        return
    end

    exponent = floor(log10(abs(W)));
    mantissa = round(W/10^exponent,3);
    if abs(mantissa) >= 10
        mantissa = mantissa/10;
        exponent = exponent + 1;
    end

    if exponent == 0
        value = sprintf("$%.3f$",mantissa);
    else
        value = sprintf("$%.3f{\\times}10^{%d}$",mantissa,exponent);
    end
end

function value = format_reduction(reduction)
    if isfinite(reduction)
        value = sprintf("$%.1f\\%%$",reduction);
    else
        value = "--";
    end
end

function value = format_steps(n_serious,n_null)
    if isfinite(n_serious) && isfinite(n_null)
        value = sprintf("$%d/%d$",n_serious,n_null);
    else
        value = "--";
    end
end

function value = format_wall_time(time_seconds)
    if ~isfinite(time_seconds)
        value = "--";
        return
    end

    time_seconds = round(max(time_seconds,0));
    hours = floor(time_seconds/3600);
    minutes = floor((time_seconds-3600*hours)/60);
    seconds = time_seconds-3600*hours-60*minutes;
    value = sprintf("%d:%02d:%02d",hours,minutes,seconds);
end
