function [W,theta,bundle,hist,state] = quad_bundle_bfgs(theta0,lb,ub,oracle,opts)

    opts = set_defaults(opts,struct( ...
        "maxit",50,"max_inner",50,"gamma",0.1,"Gamma",0.9, ...
        "gamma_tilde",0.5,"c",1,"tau",1,"T",1e6,"q",1e4, ...
        "zeta",1e-8,"tol",1e-6,"max_bundle",10, ...
        "bfgs_memory",10,"bfgs_tol",1e-10, ...
        "store_history",true,"verbose",true));

    theta = theta0(:);
    n = numel(theta);
    lb = expand_bound(lb,n);
    ub = expand_bound(ub,n);
    theta = min(max(theta,lb),ub);

    if isfield(opts,"qp_opts") && ~isempty(opts.qp_opts)
        qp_opts = opts.qp_opts;
    else
        qp_opts = optimoptions("quadprog","Display","off");
    end

    state = struct();
    t = tic;
    [W,G,state] = oracle(theta,state);
    oracle_time = toc(t);
    G = check_G(G,n);

    if opts.verbose
        fprintf(" init  | W=% .8e | theta=[",W);
        fprintf(" %.4e",theta);
        fprintf(" ] | cuts=%d | ||g||=%.3e | oracle=%.2fs\n", ...
            size(G,1),norm(representative_gradient(G)),oracle_time);
    end

    bundle.theta = theta*ones(1,size(G,1));
    bundle.W = W*ones(1,size(G,1));
    bundle.G = G;

    bfgs.theta = theta;
    bfgs.g = representative_gradient(G);

    tau_mem = opts.tau;

    if opts.store_history
        hist.theta = theta;
        hist.W = W;
        hist.candidate = zeros(n,0);
        hist.candidate_W = [];
        hist.model_value = [];
        hist.model_gap = [];
        hist.actual_decrease = [];
        hist.rho = [];
        hist.rho_tilde = [];
        hist.serious = [];
        hist.outer = [];
        hist.inner = [];
        hist.tau = tau_mem;
        hist.n_cuts = size(G,1);
        hist.oracle_time = oracle_time;
        hist.oracle_ctrl_evals = sum([state.runs.evaluations]);
    else
        hist = [];
    end

    stop = false;
    exit_reason = "maxit";

    for j = 1:opts.maxit
        Q = bfgs_matrix(bfgs,opts);
        tau = min(opts.T,max(tau_mem,-min(eig(Q))+opts.zeta));
        work = exact_model(theta,W,G);
        small_count = 0;

        for k = 1:opts.max_inner
            [trial,phi_trial,lambda] = tangent_qp(work,theta,Q,tau,lb,ub,qp_opts);

            d = trial-theta;
            Phi_trial = phi_trial + 0.5*d.'*Q*d;
            pred = W-Phi_trial;

            t = tic;
            [W_trial,G_trial,state] = oracle(trial,state);
            oracle_time = toc(t);
            G_trial = check_G(G_trial,n);

            bfgs.theta(:,end+1) = trial;
            bfgs.g(:,end+1) = representative_gradient(G_trial);

            bundle.theta = [bundle.theta,trial*ones(1,size(G_trial,1))];
            bundle.W = [bundle.W,W_trial*ones(1,size(G_trial,1))];
            bundle.G = [bundle.G;G_trial];

            actual = W-W_trial;
            rho = actual/pred;
            if pred <= eps*(1+abs(W))
                rho = -Inf;
            end

            new = shifted_model(trial,W_trial,G_trial,theta,W,opts.c);
            M_trial = max(new.a + new.G*trial) + 0.5*d.'*Q*d;
            rho_tilde = (W-M_trial)/pred;
            if pred <= eps*(1+abs(W))
                rho_tilde = 1;
            end

            serious = rho >= opts.gamma;
            rel_step = norm(d)/(1+norm(theta));

            if opts.verbose
                fprintf("%3d.%02d | W=% .8e | Wt=% .8e | step=%.3e | pred=%.3e | " + ...
                    "rho=%.3e | rhot=%.3e | tau=%.3e | cuts=%d | %s\n", ...
                    j,k,W,W_trial,norm(d),pred,rho,rho_tilde,tau,size(work.G,1), ...
                    ternary(serious,"serious","null"));
            end

            if serious
                theta = trial;
                W = W_trial;
                G = G_trial;
                tau_mem = tau;

                if rho >= opts.Gamma
                    tau_mem = 0.5*tau_mem;
                end

                tau_mem = min(opts.T,tau_mem);
            else
                work = aggregate_model(work,lambda,theta,W,G,trial,W_trial,G_trial,opts);

                if rho_tilde >= opts.gamma_tilde
                    tau = 2*tau;
                end
            end

            if opts.store_history
                hist.candidate(:,end+1) = trial;
                hist.candidate_W(end+1) = W_trial;
                hist.model_value(end+1) = Phi_trial;
                hist.model_gap(end+1) = pred;
                hist.actual_decrease(end+1) = actual;
                hist.rho(end+1) = rho;
                hist.rho_tilde(end+1) = rho_tilde;
                hist.serious(end+1) = serious;
                hist.outer(end+1) = j;
                hist.inner(end+1) = k;
                hist.theta(:,end+1) = theta;
                hist.W(end+1) = W;
                hist.tau(end+1) = ternary(serious,tau_mem,tau);
                hist.n_cuts(end+1) = size(work.G,1);
                hist.oracle_time(end+1) = oracle_time;
                hist.oracle_ctrl_evals(end+1) = sum([state.runs.evaluations]);
            end

            if serious
                if rel_step < opts.tol
                    stop = true;
                    exit_reason = "small_serious_step";
                end
                break
            end

            if rel_step < opts.tol
                small_count = small_count + 1;
            else
                small_count = 0;
            end

            if small_count >= 3
                stop = true;
                exit_reason = "three_small_null_steps";
                break
            end

            if k == opts.max_inner
                stop = true;
                exit_reason = "max_inner";
                break
            end
        end

        if stop
            break
        end
    end

    if opts.store_history
        hist.exit_reason = exit_reason;
    end

    work = exact_model(theta,W,G);
    Q = bfgs_matrix(bfgs,opts);

    bundle.work = work;
    bundle.bfgs = bfgs;
    bundle.Q = Q;
end

function [y,phi,lambda] = tangent_qp(work,x,Q,tau,lb,ub,qp_opts)
    n = numel(x);
    Hx = Q + tau*eye(n);

    H = blkdiag(Hx,0);
    f = [-Hx*x;1];
    A = [work.G,-ones(size(work.G,1),1)];
    b = -work.a;

    eta0 = max(work.a + work.G*x);
    [z,~,flag,out,dual] = quadprog(H,f,A,b,[],[],[lb;-Inf],[ub;Inf],[x;eta0],qp_opts);

    if isempty(z) || flag <= 0
        error("Tangent QP failed: %s",out.message);
    end

    y = z(1:n);
    phi = max(work.a + work.G*y);

    lambda = max(dual.ineqlin,0);
    if sum(lambda) > 0
        lambda = lambda/sum(lambda);
    end
end

function work = aggregate_model(work,lambda,x,Wx,Gx,y,Wy,Gy,opts)
    exact = exact_model(x,Wx,Gx);
    new = shifted_model(y,Wy,Gy,x,Wx,opts.c);

    if sum(lambda) == 0
        [~,i] = max(work.a + work.G*y);
        lambda = zeros(size(work.a));
        lambda(i) = 1;
    end

    agg.a = lambda.'*work.a;
    agg.G = lambda.'*work.G;

    old = find(~work.exact);
    [~,ord] = sort(lambda(old),"descend");

    nkeep = max(0,opts.max_bundle-size(exact.G,1)-size(new.G,1)-1);
    old = old(ord(1:min(nkeep,numel(old))));

    work.a = [exact.a;new.a;agg.a;work.a(old)];
    work.G = [exact.G;new.G;agg.G;work.G(old,:)];
    work.exact = [true(size(exact.G,1),1);false(size(new.G,1)+1,1);false(numel(old),1)];
end

function model = exact_model(x,Wx,Gx)
    model.a = Wx-Gx*x;
    model.G = Gx;
    model.exact = true(size(Gx,1),1);
end

function model = shifted_model(y,Wy,Gy,x,Wx,c)
    shift = max(0,Wy + Gy*(x-y) - Wx) + c*norm(y-x)^2;
    model.a = Wy-Gy*y-shift;
    model.G = Gy;
end

function Q = bfgs_matrix(bfgs,opts)
    n = size(bfgs.theta,1);
    m = size(bfgs.theta,2);
    Q = eye(n);

    i0 = max(1,m-opts.bfgs_memory);

    for i = i0:m-1
        s = bfgs.theta(:,i+1)-bfgs.theta(:,i);
        y = bfgs.g(:,i+1)-bfgs.g(:,i);

        ys = y.'*s;
        Qs = Q*s;
        sQs = s.'*Qs;

        if ys > opts.bfgs_tol*norm(y)*norm(s) && sQs > eps
            Q = Q + (y*y.')/ys - (Qs*Qs.')/sQs;
        end
    end

    [V,D] = eig(0.5*(Q+Q.'));
    d = min(max(diag(D),0),opts.q);
    Q = V*diag(d)*V.';
    Q = 0.5*(Q+Q.');
end

function g = representative_gradient(G)
    g = mean(G,1).';
end

function G = check_G(G,n)
    if n == 1
        G = G(:);
    elseif isvector(G)
        G = G(:).';
    end
    if size(G,2) ~= n || any(~isfinite(G),"all")
        error("Each row of G must contain %d finite entries.",n);
    end
end

function b = expand_bound(b,n)
    if isscalar(b), b = repmat(b,n,1); else, b = b(:); end
    if numel(b) ~= n, error("Bounds must be scalar or length %d.",n); end
end

function opts = set_defaults(opts,d)
    f = fieldnames(d);
    for i = 1:numel(f)
        if ~isfield(opts,f{i}) || isempty(opts.(f{i}))
            opts.(f{i}) = d.(f{i});
        end
    end
end

function out = ternary(cond,a,b)
    if cond, out = a; else, out = b; end
end
