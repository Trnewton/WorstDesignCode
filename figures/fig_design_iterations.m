%% fig_design_iterations.m
% Design iterates of the bundle method (Figs. 3, 4 and 6).
%
%   lqr_three_zone_design.png                         Fig. 3(a)
%   heat_1d_one_actuator_design.png                   Fig. 3(b)
%   beam_one_actuators_design.png                     Fig. 4
%   burgers_2d_four_actuators_independent_cost.png    Fig. 6(a)
%   burgers_2d_four_actuators_independent_design.png  Fig. 6(b)
%
% For the linear examples the iterates are drawn on top of the exact
% worst-case objective from run_design_sweeps, and the value at every
% iterate is recomputed with lqr_worstcase_value. For the Burgers example,
% for which no exact objective is available, the oracle estimates and the
% actuator coordinates are shown against the iteration count.

clear;
close all;

root_dir = project_root();
run_dir = fullfile(root_dir,"data","runs");
sweep_dir = fullfile(root_dir,"data","sweeps");
figure_dir = fullfile(root_dir,"figs");

% One row per example: run key, output file label, whether a design sweep
% is available, and whether the cost history is saved as well.
run_keys = [
    "lqr_three_zone"
    "heat_1d"
    "beam_1d"
    "burgers_2d_Na4"
];

file_labels = [
    "lqr_three_zone"
    "heat_1d_one_actuator"
    "beam_one_actuators"
    "burgers_2d_four_actuators_independent"
];

has_sweep = [true; true; true; false];
save_cost = [false; false; false; true];

figure_visible = "on";
figure_size = [5.5 4.0];
png_resolution = 600;
font_size = 10;
legend_font_size = 9;

if ~isfolder(figure_dir)
    mkdir(figure_dir);
end

for i = 1:numel(run_keys)
    output = load_run(fullfile(run_dir,run_keys(i)+".mat"));
    h = history_data(output.projected_gradient.hist);
    lqr_values = get_lqr_values(output.prob,h.eval_theta);

    if save_cost(i)
        fig = new_figure(file_labels(i)+" cost",figure_visible,figure_size);
        ax = axes(fig);
        plot_cost_history(ax,h,lqr_values);
        format_figure(fig,font_size,legend_font_size);
        save_paper_figure(fig,figure_dir,file_labels(i)+"_cost",png_resolution);
    end

    fig = new_figure(file_labels(i)+" design",figure_visible,figure_size);
    ax = axes(fig);
    if has_sweep(i)
        sweep = load_sweep(fullfile(sweep_dir,run_keys(i)+".mat"));
        plot_sweep(ax,sweep,h,lqr_values,output.bounds);
    else
        design_labels = make_design_labels(output.name,size(h.theta,1));
        plot_design_history(ax,h,output.bounds,design_labels);
    end
    format_figure(fig,font_size,legend_font_size);
    save_paper_figure(fig,figure_dir,file_labels(i)+"_design",png_resolution);
end

%% Local functions

function fig = new_figure(name,visibility,figure_size)
    fig = figure("Name",name,"Color","w","Visible",visibility, ...
        "WindowStyle","normal","Units","inches", ...
        "Position",[1 1 figure_size]);
end

function result = load_sweep(file)
    if ~isfile(file)
        error("Sweep file not found: %s\nRun run_design_sweeps first.",file);
    end
    state = warning("off","MATLAB:dispatcher:UnresolvedFunctionHandle");
    restore = onCleanup(@() warning(state));
    data = load(file,"result");
    if ~isfield(data,"result")
        error("Invalid sweep file: %s",file);
    end
    result = data.result;
end

function h = history_data(hist)
    n = min([size(hist.candidate,2),numel(hist.candidate_W), ...
        numel(hist.serious),size(hist.theta,2)-1,numel(hist.W)-1]);
    h.n = max(n,0);
    h.iter = 0:h.n;
    h.step_iter = 1:h.n;
    h.serious = logical(hist.serious(1:h.n));
    h.candidate = hist.candidate(:,1:h.n);
    h.eval_theta = [hist.theta(:,1),h.candidate];
    h.oracle = [hist.W(1),reshape(hist.candidate_W(1:h.n),1,[])];
    h.theta = hist.theta(:,1:h.n+1);
end

function plot_cost_history(ax,h,lqr_values)
    colors = plot_colors();

    if isempty(lqr_values)
        values = h.oracle;
        value_name = "Multistart";
        y_label = "Estimated Worst-Case Cost";
    else
        values = lqr_values;
        value_name = "Exact LQR";
        y_label = "Worst-Case Cost";
    end

    hold(ax,"on");
    plot(ax,h.iter,values,".-","Color",[0.35 0.35 0.35], ...
        "LineWidth",1.2,"MarkerSize",8,"DisplayName",value_name);

    if h.n > 0
        serious = find(h.serious);
        null = find(~h.serious);

        plot(ax,h.step_iter(serious),values(1+serious),"o", ...
            "Color",colors(1,:),"MarkerFaceColor",colors(1,:), ...
            "MarkerSize",4.5,"DisplayName","Serious");

        plot(ax,h.step_iter(null),values(1+null),"x", ...
            "Color",colors(2,:),"LineWidth",1.3,"MarkerSize",5.5, ...
            "DisplayName","Trial");
    end

    xlabel(ax,"Iteration count");
    ylabel(ax,y_label);
    grid(ax,"on");
    box(ax,"on");
    legend(ax,"Location","northeast","NumColumns",1);
end

function plot_design_history(ax,h,bounds,design_labels)
    colors = plot_colors();
    styles = ["-","--",":","-."];
    hold(ax,"on");

    if numel(design_labels) ~= size(h.theta,1)
        error("Provide one label for each design component.");
    end

    for d = 1:size(h.theta,1)
        color = colors(1+mod(d-1,size(colors,1)),:);
        style = styles(1+mod(d-1,numel(styles)));

        plot(ax,h.iter,h.theta(d,:), ...
            "Color",color,"LineStyle",style, ...
            "LineWidth",1.2, ...
            "DisplayName",design_labels(d));

        plot(ax,h.step_iter(h.serious),h.candidate(d,h.serious),"o", ...
            "Color",color,"MarkerFaceColor",color,"MarkerSize",4, ...
            "HandleVisibility","off");

        plot(ax,h.step_iter(~h.serious),h.candidate(d,~h.serious),"x", ...
            "Color",color,"LineWidth",1.3,"MarkerSize",5.5, ...
            "HandleVisibility","off");
    end

    plot(ax,nan,nan,"ko","MarkerFaceColor","k","MarkerSize",4, ...
        "DisplayName","Serious");
    plot(ax,nan,nan,"kx","LineWidth",1.3,"MarkerSize",5.5, ...
        "DisplayName","Trial");

    xlabel(ax,"Iteration count");
    ylabel(ax,"Actuator coordinate");
    ylim(ax,[min(bounds(:,1)),max(bounds(:,2))]);
    grid(ax,"on");
    box(ax,"on");

    n_entries = size(h.theta,1) + 2;
    possible_rows = [3,2];
    empty_cells = ceil(n_entries./possible_rows).*possible_rows - n_entries;
    [~,idx] = min(empty_cells);
    n_columns = ceil(n_entries/possible_rows(idx));

    legend(ax,"Location","southeast","NumColumns",n_columns);
end

function plot_sweep(ax,sweep,h,lqr_values,bounds)
    if sweep.nDesign ~= size(h.theta,1)
        error("Sweep and run design dimensions do not match.");
    end

    colors = plot_colors();
    hold(ax,"on");

    if sweep.nDesign == 1
        [theta,order] = sort(sweep.Theta(1,:));
        W = reshape(sweep.W(order),1,[]);
        plot(ax,theta,W,"k-","LineWidth",1.2,"DisplayName","Exact LQR");

        if isempty(lqr_values)
            trial_W = interp1(theta,W,h.eval_theta(1,:),"linear","extrap");
            path_W = interp1(theta,W,h.theta(1,:),"linear","extrap");
        else
            trial_W = lqr_values;
            path_W = accepted_values(h,trial_W);
        end
        plot(ax,h.theta(1,:),path_W,"-","Color",colors(3,:), ...
            "LineWidth",1.4,"HandleVisibility","off");
        plot(ax,h.candidate(1,h.serious),trial_W(1+find(h.serious)),"o", ...
            "Color",colors(1,:),"MarkerFaceColor",colors(1,:), ...
            "MarkerSize",4.5,"DisplayName","Serious");
        plot(ax,h.candidate(1,~h.serious),trial_W(1+find(~h.serious)),"x", ...
            "Color",colors(2,:),"LineWidth",1.3,"MarkerSize",5.5, ...
            "DisplayName","Trial");
        plot(ax,h.theta(1,1),path_W(1),"s","Color","k", ...
            "MarkerFaceColor","w","MarkerSize",5,"DisplayName","Initial");
        plot(ax,h.theta(1,end),path_W(end),"p","Color","k", ...
            "MarkerFaceColor","w","MarkerSize",7,"DisplayName","Final");
        xlabel(ax,"\theta");
        ylabel(ax,"Worst-Case Cost");
        xlim(ax,bounds(1,:));
        % ytickformat(ax,"%.2e");

    elseif sweep.nDesign == 2
        n = sweep.nGrid;
        X = reshape(sweep.Theta(1,:),n,n);
        Y = reshape(sweep.Theta(2,:),n,n);
        W = reshape(sweep.W,n,n);
        contourf(ax,X,Y,W,24,"LineColor","none","HandleVisibility","off");
        colormap(ax,parula(256));
        cb = colorbar(ax);
        cb.Label.String = "Worst-Case Cost";
        cb.Ruler.Exponent = 0;
        % cb.TickLabels = compose("%.2e",cb.Ticks);

        plot(ax,h.theta(1,:),h.theta(2,:),"-","Color",colors(3,:), ...
            "LineWidth",1.5,"HandleVisibility","off");
        plot(ax,h.candidate(1,h.serious),h.candidate(2,h.serious),"o", ...
            "Color",colors(1,:),"MarkerFaceColor",colors(1,:), ...
            "MarkerSize",4.5,"DisplayName","Serious");
        plot(ax,h.candidate(1,~h.serious),h.candidate(2,~h.serious),"x", ...
            "Color",colors(2,:),"LineWidth",1.3,"MarkerSize",5.5, ...
            "DisplayName","Null");
        plot(ax,h.theta(1,1),h.theta(2,1),"s","Color","k", ...
            "MarkerFaceColor","w","MarkerSize",5,"DisplayName","Initial");
        plot(ax,h.theta(1,end),h.theta(2,end),"p","Color","k", ...
            "MarkerFaceColor","w","MarkerSize",7,"DisplayName","Final");
        xlabel(ax,"\theta_1");
        ylabel(ax,"\theta_2");
        axis(ax,"xy");
        xlim(ax,bounds(1,:));
        ylim(ax,bounds(2,:));

    else
        error("Sweep plots support only one- and two-dimensional designs.");
    end

    grid(ax,"on");
    box(ax,"on");
    legend(ax,"Location","northwest","NumColumns",2);
end

function values = accepted_values(h,trial_values)
    values = zeros(size(trial_values));
    values(1) = trial_values(1);
    for k = 1:h.n
        if h.serious(k)
            values(k+1) = trial_values(k+1);
        else
            values(k+1) = values(k);
        end
    end
end

function W = get_lqr_values(prob,Theta)
    W = [];
    if ~is_linear_problem(prob)
        return
    end

    try
        W = zeros(1,size(Theta,2));
        for i = 1:size(Theta,2)
            W(i) = lqr_worstcase_value(prob,Theta(:,i));
        end
    catch ME
        warning("fig_design_iterations:LQRValueFailed", ...
            "Could not compute LQR values; using oracle values instead: %s", ...
            ME.message);
        W = [];
    end
end

function tf = is_linear_problem(prob)
    if ~isfield(prob,"F") || isempty(prob.F)
        tf = true;
        return
    end

    n = size(prob.A,1);
    Z = [ones(n,1),sin((1:n).'),cos(sqrt(2)*(1:n).')];
    Z = Z./vecnorm(Z,2,1);
    tf = true;
    for j = 1:size(Z,2)
        try
            f = prob.F(Z(:,j));
        catch
            tf = false;
            return
        end
        if norm(f) > 1e-11*(1+norm(Z(:,j)))
            tf = false;
            return
        end
    end
end

function colors = plot_colors()
    colors = [
        0.0000 0.4470 0.6980
        0.8350 0.3690 0.0000
        0.8000 0.4750 0.6550
        0.3370 0.7060 0.9140
        0.9020 0.6240 0.0000
        0.0000 0.0000 0.0000
        0.9410 0.8940 0.2590
        0.0000 0.6200 0.4510
    ];
end

function format_figure(fig,font_size,legend_font_size)
    ax = findall(fig,"Type","axes");
    set(ax,"FontSize",font_size,"LineWidth",0.8, ...
        "TitleFontSizeMultiplier",1,"LabelFontSizeMultiplier",1);
    set(findall(fig,"Type","legend"),"FontSize",legend_font_size);
    set(findall(fig,"Type","colorbar"),"FontSize",legend_font_size);
end

function save_paper_figure(fig,dir,name,resolution)
    file = fullfile(dir,name+".png");
    drawnow;
    exportgraphics(fig,file,"Resolution",resolution, ...
        "BackgroundColor","white");
    fprintf("Saved %s\n",file);
end

function labels = make_design_labels(problem_name,n_design)
    labels = compose("\\theta_{%d}",1:n_design);
    
    name = lower(string(problem_name));
    is_burgers_2d = contains(name,"burger") && contains(name,"2d");
    
    if ~is_burgers_2d
        return
    end
    
    if mod(n_design,2) ~= 0
        error("A 2D actuator design must have an even number of components.");
    end
    
    labels = strings(1,n_design);
    n_actuators = n_design/2;
    
    for j = 1:n_actuators
        labels(2*j-1) = sprintf("\\theta_{%d,x}",j);
        labels(2*j)   = sprintf("\\theta_{%d,y}",j);
    end
end
