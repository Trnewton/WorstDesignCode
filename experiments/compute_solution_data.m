%% compute_solution_data.m
% For the runs shown in Figs. 5 and 7, compute the worst-case initial
% condition of the initial and of the optimized design, together with the
% corresponding optimal control and state trajectories. The result is
% appended to the run file as output.projected_gradient.solution_data.
%
% Linear problems use the exact Riccati solution: the worst-case initial
% condition is the leading eigenvector of the Riccati operator. Nonlinear
% problems rerun the multistart oracle at the two designs.
%
% Run files that already contain matching solution data are left unchanged.

clear;
close all;

%% Selection
keys = ["beam_1d","burgers_2d_Na4"];
solution_use_parallel = true;
lqr_active_tol = 1e-8;
recompute_solution_data = false;
solution_cache_version = 1;

%% Run
run_dir = fullfile(project_root(),"data","runs");

solution_opts = struct( ...
    "use_parallel",solution_use_parallel, ...
    "active_tol",lqr_active_tol, ...
    "force_recompute",recompute_solution_data, ...
    "cache_version",solution_cache_version);

for i = 1:numel(keys)
    run_file = fullfile(run_dir,keys(i)+".mat");
    output = load_run(run_file);

    [output,computed] = load_or_compute_solution_data(output,solution_opts);

    if computed
        save(run_file,"output","-append");
        fprintf("Saved solution data to %s\n",run_file);
    else
        fprintf("Solution data already present in %s\n",run_file);
    end
end

%% Local functions

function [output,computed] = load_or_compute_solution_data(output,opts)
    key = solution_data_key(output,opts);
    result = output.projected_gradient;

    if ~opts.force_recompute && isfield(result,"solution_data")
        data = result.solution_data;
        required = ["key","initial","final","uncontrolled"];
        if all(isfield(data,required)) && isequaln(data.key,key)
            computed = false;
            return
        end
    end

    initial = solve_design(output,output.theta0,opts);
    final = solve_design(output,result.theta,opts);
    uncontrolled = solve_uncontrolled(output.prob,final.z0);

    data = struct( ...
        "key",key, ...
        "computed_at",datetime("now","TimeZone","local"), ...
        "initial",initial, ...
        "final",final, ...
        "uncontrolled",uncontrolled);
    output.projected_gradient.solution_data = data;
    computed = true;
end

function key = solution_data_key(output,opts)
    linear = is_linear_problem(output.prob);
    key = struct( ...
        "version",opts.cache_version, ...
        "theta0",output.theta0(:), ...
        "theta_final",output.projected_gradient.theta(:), ...
        "linear",linear, ...
        "active_tol",[], ...
        "n_starts",[], ...
        "maxit",[]);

    if linear
        key.active_tol = opts.active_tol;
    else
        key.n_starts = output.options.oracle.n_starts;
        key.maxit = output.options.oracle.maxit;
    end
end

function sol = solve_design(output,theta,overrides)
    prob = output.prob;
    if is_linear_problem(prob)
        sol = solve_lqr_design(prob,theta,overrides.active_tol);
        return
    end

    opts = output.options.oracle;
    opts.control_solver = @hybrid_control_solver;
    opts.verbose = false;
    opts.store_history = false;
    opts.use_parallel = overrides.use_parallel;
    if isfield(output,"rng_state")
        rng(output.rng_state);
    end

    [~,~,state] = semilin_multistart_worstcase(theta,prob,opts,struct());
    if isempty(state.active_idx)
        error("The worst-case oracle returned no active initial condition.");
    end

    run = state.runs(state.active_idx(1));
    z0 = run.z0;
    ctrl_prob = prob;
    ctrl_prob.B = prob.B(theta);
    [u,V,z,~,~] = opts.control_solver(z0,ctrl_prob,opts.ctrl,struct());

    z = state_columns(z,size(prob.A,1));
    u = control_rows(u,size(ctrl_prob.B,2));
    sol = struct( ...
        "theta",theta(:),"z0",z0(:),"value",V,"z",z,"u",u, ...
        "t",linspace(0,prob.T,size(z,2)), ...
        "tu",linspace(0,prob.T,size(u,2)), ...
        "Z_hat",state.Z_hat, ...
        "multiplicity",size(state.Z_hat,2));
end

function sol = solve_lqr_design(prob,theta,active_tol)
    A = prob.A;
    B = prob.B(theta);
    R = prob.R;
    n = size(A,1);
    Gz = get_field(prob,"Gz",eye(n));
    radius = get_field(prob,"z_radius",1);
    ode_opts = get_field(prob,"ode_opts",odeset("RelTol",1e-7,"AbsTol",1e-9));
    [P0,Pfun] = lqr_riccati(prob,theta);

    [V,D] = eig(P0,Gz,"vector");
    [lambda,order] = sort(real(D),"descend");
    V = real(V(:,order));
    active = abs(lambda-lambda(1)) <= active_tol*max(1,abs(lambda(1)));
    Z0 = radius*metric_orthonormalize(V(:,active),Gz);
    z0 = fix_eigenvector_sign(Z0(:,1));

    t = linspace(0,prob.T,prob.Nt);
    rhs = @(s,z) A*z-B*(R\(B.'*Pfun(s)*z));
    zSol = ode15s(rhs,[0,prob.T],z0,ode_opts);
    z = deval(zSol,t);
    u = zeros(size(B,2),numel(t));
    for k = 1:numel(t)
        u(:,k) = -(R\(B.'*Pfun(t(k))*z(:,k)));
    end

    sol = struct( ...
        "theta",theta(:),"z0",z0,"value",radius^2*lambda(1), ...
        "z",z,"u",u,"t",t,"tu",t,"Z_hat",[Z0,-Z0], ...
        "multiplicity",size(Z0,2));
end

function z = fix_eigenvector_sign(z)
    [~,i] = max(abs(z));
    if z(i) < 0
        z = -z;
    end
end

function V = metric_orthonormalize(V,Gz)
    C = V.'*Gz*V;
    [R,flag] = chol(C);
    if flag == 0
        V = V/R;
        return
    end

    [U,D] = eig(C,"vector");
    d = real(D);
    tol = 1e-12*max(1,max(d));
    if any(d <= tol)
        error("Active generalized eigenvectors are numerically dependent.");
    end
    V = V*U*diag(1./sqrt(d));
end

function sol = solve_uncontrolled(prob,z0)
    Nt = get_field(prob,"Nt",501);
    tspan = linspace(0,prob.T,Nt);
    opts = odeset("RelTol",1e-7,"AbsTol",1e-9);
    [t,z] = ode15s(@(~,x) uncontrolled_rhs(prob,x),tspan,z0,opts);
    sol = struct("z0",z0(:),"t",t(:).',"z",z.');
end

function dz = uncontrolled_rhs(prob,z)
    dz = prob.A*z;
    if isfield(prob,"F") && ~isempty(prob.F)
        dz = dz + prob.F(z);
    end
end

function z = state_columns(z,nState)
    if size(z,1) == nState
        return
    elseif size(z,2) == nState
        z = z.';
    else
        error("Could not identify the state dimension in the controller output.");
    end
end

function u = control_rows(u,nControl)
    if size(u,1) == nControl
        return
    elseif size(u,2) == nControl
        u = u.';
    elseif mod(numel(u),nControl) == 0
        u = reshape(u,nControl,[]);
    else
        error("Could not identify the control dimension in the controller output.");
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

function [P0,Pfun] = lqr_riccati(prob,theta)
    A = prob.A;
    B = prob.B(theta);
    Q = prob.Q;
    R = prob.R;
    n = size(A,1);
    opts = get_field(prob,"ode_opts",odeset("RelTol",1e-7,"AbsTol",1e-9));
    rhs = @(~,p) riccati_rhs(p,A,B,Q,R,n);
    Psol = ode15s(rhs,[prob.T,0],zeros(n^2,1),opts);
    Pfun = @(t) reshape(deval(Psol,t),n,n);
    P0 = Pfun(0);
    P0 = 0.5*(P0+P0.');
end

function dp = riccati_rhs(p,A,B,Q,R,n)
    P = reshape(p,n,n);
    dp = (-A.'*P-P*A+P*B*(R\(B.'*P))-Q);
    dp = dp(:);
end

function value = get_field(s,name,default)
    value = default;
    if isfield(s,name) && ~isempty(s.(name))
        value = s.(name);
    end
end
