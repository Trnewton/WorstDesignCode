function [W_hat,G_hat,state] = semilin_multistart_worstcase(theta,prob,opts,state)

    arguments
        theta
        prob (1,1) struct
        opts (1,1) struct = struct()
        state (1,1) struct = struct()
    end

    opts = set_defaults(opts,struct( ...
        "n_starts",20,"maxit",100,"use_parallel",false, ...
        "store_history",false,"verbose",false,"print_every",10, ...
        "active_tol",1e-8,"merge_tol",1e-4, ...
        "control_solver",@direct_control_solver, ...
        "d_tol",1e-9,"alpha0",1,"beta",0.5,"c1",1e-4, ...
        "boundary_tol",1e-10,"max_backtracks",5, ...
        "consistency_tol",1e-10));

    nState = size(prob.A,1);
    prob = set_defaults(prob,struct("Gz",eye(nState),"z_radius",1));

    ctrl_prob = prob;
    ctrl_prob.B = prob.B(theta);
    ctrl_prob.DB = split_design_derivative(prob.DB(theta),ctrl_prob.B);

    Z_init = sample_metric_ball(nState,opts.n_starts,prob.Gz,prob.z_radius);
    if isfield(state,"Z_hat") && ~isempty(state.Z_hat)
        Z_init = [state.Z_hat,Z_init];
    end

    nStarts = size(Z_init,2);

    template = struct( ...
        "run_id", [], ...
        "z0",[], ...
        "value",NaN, ...
        "grad_theta",[], ...
        "grad_z0",[], ...
        "d_norm",NaN, ...
        "z_norm",NaN, ...
        "converged_z",false, ...
        "exit_reason",false, ...
        "iterations",NaN, ...
        "evaluations",NaN, ...
        "history",[]);

    runs = repmat(template,nStarts,1);

    if opts.use_parallel
        parfor r = 1:nStarts
            runs(r) = run_one_start(r,Z_init(:,r),ctrl_prob,opts);
        end
    else
        for r = 1:nStarts
            runs(r) = run_one_start(r,Z_init(:,r),ctrl_prob,opts);
        end
    end

    values = [runs.value];
    W_hat = max(values);
    active_idx = find(values >= W_hat - opts.active_tol);
    active_idx = merge_active_points(runs,active_idx,prob.Gz,opts.merge_tol);

    nActive = numel(active_idx);
    nDesign = numel(runs(active_idx(1)).grad_theta);

    Z_hat = zeros(nState,nActive);
    G_hat = zeros(nActive,nDesign);

    for q = 1:nActive
        i = active_idx(q);
        Z_hat(:,q) = runs(i).z0(:);
        G_hat(q,:) = runs(i).grad_theta(:);
    end

    state.theta = theta;
    state.W_hat = W_hat;
    state.Z_hat = Z_hat;
    state.G_hat = G_hat;
    state.sampled_starts = Z_init;
    state.runs = runs;
    state.values = values(:);
    state.active_idx = active_idx(:);
    state.converged = [runs.converged_z].';
end

function result = run_one_start(run_id,z0,prob,opts)

    print_iterations = opts.verbose && ~opts.use_parallel;
    if print_iterations
        fprintf("\nRestart %d\n",run_id);
        fprintf(" it/line          V         ||q||_G     ||d||_G    ||z||_G    ||step||     alpha  gain\n");
    end

    nState = size(prob.A,1);
    nDesign = numel(prob.DB);

    z0_Gnorm = weighted_norm(z0, prob.Gz);
    if z0_Gnorm >= prob.z_radius
        z0 = (prob.z_radius/z0_Gnorm)*z0;
    end

    ctrl_state = struct();
    [~,V,~,p,ctrl_state] = opts.control_solver(z0,prob,opts.ctrl,ctrl_state);

    if opts.store_history
        history.value = nan(opts.maxit,1);
        history.z = nan(nState,opts.maxit + 1);
        history.grad_z = nan(nState,opts.maxit);
        history.direction = nan(nState,opts.maxit);
        history.step = nan(nState,opts.maxit);
        history.alpha = nan(opts.maxit,1);
        history.backtracks = nan(opts.maxit,1);
        history.z(:,1) = z0;
    else
        history = [];
    end

    converged_z = false;
    exit_reason = "maximum_iterations";
    n_value_evals = 1;
    for k = 1:opts.maxit
        z_old = z0;
        V_old = V;
        z_norm_sq = z_old.'*prob.Gz*z_old;

        g = p(:,1);
        q = prob.Gz \ g;

        if z_norm_sq < prob.z_radius^2*(1 - opts.boundary_tol)
            d = q;
        else
            radial_coeff = (z_old.'*g)/z_norm_sq;
            d = q - max(0,radial_coeff)*z_old;
        end

        q_norm_sq = g.'*q;
        d_norm_sq = d.'*prob.Gz*d;

        q_norm = sqrt(max(0,q_norm_sq));
        d_norm = sqrt(max(0,d_norm_sq));

        DV = g.'*d;
        if abs(DV - d_norm_sq) > opts.consistency_tol
            error("Metric projected-gradient consistency check failed.");
        end

        if d_norm <= opts.d_tol
            converged_z = true;
            exit_reason = "projected_gradient_tolerance";
            break
        end

        alpha = opts.alpha0;
        accepted = false;
        for j = 0:opts.max_backtracks
            z_trial = z_old + alpha*d;

            trial_norm_sq = z_trial.'*prob.Gz*z_trial;
            if trial_norm_sq > prob.z_radius^2
                z_trial = (prob.z_radius/sqrt(trial_norm_sq))*z_trial;
            end


            [~,V_trial,~,p_trial,ctrl_trial] = opts.control_solver( ...
                z_trial,prob,opts.ctrl,ctrl_state);
            n_value_evals = n_value_evals + 1;

            if V_trial >= V_old + opts.c1*alpha*DV
                accepted = true;
                break
            end

            alpha = opts.beta*alpha;
        end

        if ~accepted
            exit_reason = "line_search_failed";
            z_norm = weighted_norm(z_trial, prob.Gz);
            if print_iterations
                fprintf("  %4d/%2d\t%.4e  %.4e  %.4e  %.2e  NA\t NA\t NA\n", ...
                    k, j, V, q_norm, d_norm, z_norm);
            end
            break
        end

        z0 = z_trial;
        V = V_trial;
        p = p_trial;
        ctrl_state = ctrl_trial;

        actual_step = z_trial - z_old;
        predicted_gain = g.'*actual_step;
        step_norm = weighted_norm(actual_step, prob.Gz);
        z_norm = weighted_norm(z0, prob.Gz);

        actual_gain = V - V_old;
        gain_ratio = actual_gain/predicted_gain;

        if print_iterations && (k == 1 || mod(k,opts.print_every) == 0)
            fprintf("  %4d/%2d  %.8e  %.4e  %.4e  %.2e  %.4e  %.2e  %.2f\n", ...
                k, j, V, q_norm, d_norm, z_norm, step_norm, alpha, gain_ratio);
        end

        if opts.store_history
            history.value(k) = V;
            history.z(:,k+1) = z0;
            history.grad_z(:,k) = g;
            history.direction(:,k) = d;
            history.step(:,k) = actual_step;
            history.alpha(k) = alpha;
            history.backtracks(k) = j;
        end
    end

    iterations = k;
    z_norm = weighted_norm(z0, prob.Gz);

    [u_opt,V,~,p_opt,~] = opts.control_solver(z0,prob,opts.ctrl,ctrl_state);
    n_value_evals = n_value_evals + 1;
    grad_z0 = real(prob.Gz \ p_opt(:,1));

    t = linspace(0,prob.T,prob.Nt);
    grad_theta = zeros(nDesign,1);

    for j = 1:nDesign
        forcing_derivative = prob.DB{j} * u_opt;
        integrand = real(sum(conj(p_opt).*forcing_derivative,1));
        grad_theta(j) = trapz(t,integrand);
    end

    if opts.store_history
        history.value = history.value(1:iterations);
        history.z = history.z(:,1:iterations+1);
        history.grad_z = history.grad_z(:,1:iterations);
        history.direction = history.direction(:,1:iterations);
        history.step = history.step(:,1:iterations);
        history.alpha = history.alpha(1:iterations);
        history.backtracks = history.backtracks(1:iterations);
    end

    result = struct( ...
        "run_id",run_id, ...
        "z0",z0, ...
        "value",V, ...
        "grad_theta",grad_theta, ...
        "grad_z0",grad_z0, ...
        "d_norm",d_norm, ...
        "z_norm",z_norm, ...
        "converged_z",converged_z, ...
        "exit_reason",exit_reason, ...
        "iterations",iterations, ...
        "evaluations",n_value_evals, ...
        "history",history);

    if opts.verbose
        fprintf("Restart %3d: V = %.8e, ||d||_G = %.3e, ||z||_G = %.2f, ||D_theta V|| = %.3e, iterations = %d, evaluations = %d, status = %s\n", ...
            run_id,V,d_norm,z_norm,norm(grad_theta), ...
            iterations,n_value_evals,exit_reason);
    end
end

function [u,V,z,p,state] = direct_control_solver(z0,prob,opts,state)

    u0 = [];

    if isfield(state,"u") && ~isempty(state.u)
        u0 = state.u;
    end

    [u,V,z,p] = nonlin_QOCP_direct(z0,prob,opts,u0);
    state.u = u;
end

function Z = sample_metric_ball(nState,nStarts,Gz,radius)
    %SAMPLE_METRIC_BALL Uniformly sample z satisfying z'*Gz*z <= radius^2.
    Y = randn(nState,nStarts);
    Y = Y./vecnorm(Y,2,1);
    r = radius*rand(1,nStarts).^(1/nState);
    L = chol(Gz,"lower");
    Z = L'\(Y.*r);
end

function nz = weighted_norm(z,Gz)
    nz = sqrt(z(:).'*Gz*z(:));
end

function active_keep = merge_active_points(runs,active_idx,Gz,merge_tol)

    if isempty(active_idx)
        active_keep = active_idx;
        return
    end

    [~,order] = sort([runs(active_idx).value],"descend");
    candidates = active_idx(order);
    active_keep = zeros(0,1);

    for i = candidates(:).'
        zi = runs(i).z0;
        is_duplicate = false;
        for j = active_keep(:).'
            zj = runs(j).z0;
            distance = weighted_norm(zi-zj,Gz);
            if distance <= merge_tol
                is_duplicate = true;
                break
            end
        end

        if ~is_duplicate
            active_keep(end+1,1) = i; %#ok<AGROW>
        end
    end
end

function DB = split_design_derivative(db,B)

    if iscell(db)
        DB = db(:);
    elseif ndims(db) == 3
        DB = squeeze(num2cell(db,[1,2]));
        DB = DB(:);
    elseif size(B,2) == 1 && size(db,2) > 1
        DB = num2cell(db,1).';
    else
        DB = {db};
    end
end

function opts = set_defaults(opts,d)
    f = fieldnames(d);
    for i = 1:numel(f)
        if ~isfield(opts,f{i}) || isempty(opts.(f{i}))
            opts.(f{i}) = d.(f{i});
        end
    end
end
