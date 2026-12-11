%% fig_solution_comparison.m
% Initial versus optimized design at their respective worst-case initial
% conditions (Figs. 5 and 7).
%
%   beam_one_actuators_controllers.png                             Fig. 5(a)
%   beam_one_actuators_state_trajectories.png                      Fig. 5(b)
%   burgers_2d_four_actuators_independent_initial_actuator.png     Fig. 7(a)
%   burgers_2d_four_actuators_independent_final_actuator.png       Fig. 7(b)
%   burgers_2d_four_actuators_independent_controllers.png          Fig. 7(c)
%   burgers_2d_four_actuators_independent_state_trajectories.png   Fig. 7(d)
%
% Requires the solution data produced by compute_solution_data.

clear;
close all;

root_dir = project_root();
run_dir = fullfile(root_dir,"data","runs");
figure_dir = fullfile(root_dir,"figs");

% One row per example: run key, output file label, and whether the
% actuator profiles are drawn.
run_keys = [
    "beam_1d"
    "burgers_2d_Na4"
];

file_labels = [
    "beam_one_actuators"
    "burgers_2d_four_actuators_independent"
];

actuator_panels = [false; true];

figure_visible = "on";
figure_width = 5.5;
figure_height = 4;
png_resolution = 600;
font_size = 10;
legend_font_size = 9;

if ~isfolder(figure_dir)
    mkdir(figure_dir);
end

for i = 1:numel(run_keys)
    [output,data] = load_solution_data(fullfile(run_dir,run_keys(i)+".mat"));
    colors = plot_colors();

    if actuator_panels(i)
        fig = panel_figure(figure_visible,figure_width,figure_height);
        ax = axes(fig);
        plot_actuator(ax,output.name,output.prob,data.initial.theta,"",colors(1,:));
        format_panel(fig,font_size,legend_font_size);
        save_panel(fig,figure_dir,file_labels(i)+"_initial_actuator", ...
            png_resolution);

        fig = panel_figure(figure_visible,figure_width,figure_height);
        ax = axes(fig);
        plot_actuator(ax,output.name,output.prob,data.final.theta,"",colors(2,:));
        format_panel(fig,font_size,legend_font_size);
        save_panel(fig,figure_dir,file_labels(i)+"_final_actuator", ...
            png_resolution);
    end

    fig = panel_figure(figure_visible,figure_width,figure_height);
    ax = axes(fig);
    plot_controller_comparison(ax,data.initial,data.final);
    format_panel(fig,font_size,legend_font_size);
    save_panel(fig,figure_dir,file_labels(i)+"_controllers", ...
        png_resolution);

    fig = panel_figure(figure_visible,figure_width,figure_height);
    ax = axes(fig);
    plot_state_comparison(ax,output.prob,data);
    format_panel(fig,font_size,legend_font_size);
    save_panel(fig,figure_dir,file_labels(i)+"_state_trajectories", ...
        png_resolution);
end

%% Local functions

function [output,data] = load_solution_data(file)
    output = load_run(file);
    result = output.projected_gradient;
    if ~isfield(result,"solution_data")
        error("No solution data in %s. Run compute_solution_data first.",file);
    end

    data = result.solution_data;
    if ~all(isfield(data,["initial","final"]))
        error("Cached solution data is incomplete in %s.",file);
    end
    if ~isfield(data,"initial_uncontrolled")
        data.initial_uncontrolled = solve_uncontrolled(output.prob,data.initial.z0);
    end
    if ~isfield(data,"final_uncontrolled")
        if isfield(data,"uncontrolled")
            data.final_uncontrolled = data.uncontrolled;
        else
            data.final_uncontrolled = solve_uncontrolled(output.prob,data.final.z0);
        end
    end
end

function fig = panel_figure(visibility,width,height)
    fig = figure("Color","w","Visible",visibility,"WindowStyle","normal", ...
        "Units","inches","Position",[1 1 width height]);
end

function plot_controller_comparison(ax,initial,final)
    colors = plot_colors();
    hold(ax,"on");

    initial_norm = control_norm_in_time(initial.u,initial.tu);
    final_norm = control_norm_in_time(final.u,final.tu);

    plot(ax,initial.tu,initial_norm, ...
        "Color",colors(1,:), ...
        "LineStyle","-", ...
        "LineWidth",1.3, ...
        "DisplayName","Initial");

    plot(ax,final.tu,final_norm, ...
        "Color",colors(2,:), ...
        "LineStyle","--", ...
        "LineWidth",1.3, ...
        "DisplayName","Final");

    xlabel(ax,"t");
    ylabel(ax,"$\|u(t)\|$","Interpreter","latex");
    grid(ax,"on");
    box(ax,"on");
    legend(ax,"Location","northeast");
end

function u_norm = control_norm_in_time(u,t)
    if size(u,2) == numel(t)
        u_norm = sqrt(sum(abs(u).^2,1));
    elseif size(u,1) == numel(t)
        u_norm = sqrt(sum(abs(u).^2,2));
    else
        error("The dimensions of u and the time grid are inconsistent.");
    end

    % Match the orientation of the time vector for plotting.
    u_norm = reshape(u_norm,size(t));
end

function plot_state_comparison(ax,prob,data)
    colors = plot_colors();
    hold(ax,"on");
    plot_norm(ax,data.initial.t,data.initial.z,prob,colors(1,:), ...
        "-","Initial controlled");
    plot_norm(ax,data.initial_uncontrolled.t,data.initial_uncontrolled.z, ...
        prob,colors(1,:),"--","Initial uncontrolled");
    plot_norm(ax,data.final.t,data.final.z,prob,colors(2,:), ...
        "-","Final controlled");
    plot_norm(ax,data.final_uncontrolled.t,data.final_uncontrolled.z, ...
        prob,colors(2,:),"--","Final uncontrolled");
    xlabel(ax,"t");
    ylabel(ax,"||z(t)||");
    grid(ax,"on");
    box(ax,"on");
    legend(ax,"Location","northeast","NumColumns",2);
end

function plot_norm(ax,t,z,prob,color,style,name)
    Gz = get_field(prob,"Gz",eye(size(z,1)));
    norm_sq = real(sum(conj(z).*(Gz*z),1));
    plot(ax,t,sqrt(max(norm_sq,0)),"Color",color,"LineStyle",style, ...
        "LineWidth",1.3,"DisplayName",name);
end

function plot_actuator(ax,name,prob,theta,title_text,color)
    kind = problem_kind(name);
    if kind == "pde1d"
        L = problem_length(prob);
        sigma = problem_sigma(prob,L);
        x = linspace(0,L,400);
        centers = theta(:).';
        profile = sum(exp(-0.5*((x-centers.')/sigma).^2),1) ...
            /(sqrt(numel(centers))*sqrt(2*pi)*sigma);
        plot(ax,x,profile,"Color",color,"LineWidth",1.4);
        hold(ax,"on");
        for center = centers
            xline(ax,center,"--","Color",[0.35 0.35 0.35]);
        end
        xlabel(ax,"x");
        ylabel(ax,"b(x;\theta)");
        grid(ax,"on");
    elseif kind == "pde2d"
        L = problem_length(prob);
        sigma = problem_sigma(prob,L);
        x = linspace(0,L,180);
        [X,Y] = ndgrid(x);
        centers = reshape(theta,2,[]);
        profile = zeros(size(X));
        for j = 1:size(centers,2)
            profile = profile + exp(-((X-centers(1,j)).^2 + ...
                (Y-centers(2,j)).^2)/(2*sigma^2));
        end
        profile = profile/(sqrt(size(centers,2))*2*pi*sigma^2);
        imagesc(ax,x,x,profile.');
        axis(ax,"xy");
        axis(ax,"image");
        xlabel(ax,"x");
        ylabel(ax,"y");
        colormap(ax,parula(256));
        colorbar(ax);
    else
        B = prob.B(theta);
        if isvector(B)
            bar(ax,B,"FaceColor",color);
            xlabel(ax,"State component");
            ylabel(ax,"B(\theta)");
        else
            imagesc(ax,B);
            xlabel(ax,"Control input");
            ylabel(ax,"State component");
            colormap(ax,parula(256));
            colorbar(ax);
        end
    end
    title(ax,title_text,"Interpreter","none","FontWeight","normal");
    box(ax,"on");
end

function sol = solve_uncontrolled(prob,z0)
    Nt = get_field(prob,"Nt",501);
    tspan = linspace(0,prob.T,Nt);
    opts = odeset("RelTol",1e-7,"AbsTol",1e-9);
    [t,z] = ode15s(@(~,x) uncontrolled_rhs(prob,x),tspan,z0,opts);
    sol = struct("t",t(:).',"z",z.');
end

function dz = uncontrolled_rhs(prob,z)
    dz = prob.A*z;
    if isfield(prob,"F") && ~isempty(prob.F)
        dz = dz + prob.F(z);
    end
end

function kind = problem_kind(name)
    name = lower(string(name));
    if (contains(name,"heat") || contains(name,"burger")) && contains(name,"2d")
        kind = "pde2d";
    elseif contains(name,"heat") || contains(name,"burger") || contains(name,"beam")
        kind = "pde1d";
    else
        kind = "state";
    end
end

function L = problem_length(prob)
    L = get_param(prob,"L",1);
end

function sigma = problem_sigma(prob,L)
    sigma = get_param(prob,"sigma",[]);
    if isempty(sigma)
        sigma = get_param(prob,"sigma_ratio",0.04)*L;
    end
end

function value = get_param(prob,name,default)
    value = default;
    if isfield(prob,"params") && isstruct(prob.params) && isfield(prob.params,name)
        value = prob.params.(name);
    end
end

function value = get_field(s,name,default)
    value = default;
    if isfield(s,name) && ~isempty(s.(name))
        value = s.(name);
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
    ];
end

function format_panel(fig,font_size,legend_font_size)
    set(findall(fig,"Type","axes"),"FontSize",font_size,"LineWidth",0.8, ...
        "TitleFontSizeMultiplier",1,"LabelFontSizeMultiplier",1);
    set(findall(fig,"Type","legend"),"FontSize",legend_font_size);
    set(findall(fig,"Type","colorbar"),"FontSize",legend_font_size);
end

function save_panel(fig,dir,name,resolution)
    file = fullfile(dir,name+".png");
    drawnow;
    exportgraphics(fig,file,"Resolution",resolution, ...
        "BackgroundColor","white");
    fprintf("Saved %s\n",file);
end
