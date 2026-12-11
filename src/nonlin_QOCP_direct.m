function [u,V,z,p] = nonlin_QOCP_direct(z0,prob,opts,u0)

    nControl = size(prob.B,2);

    if nargin < 4 || isempty(u0)
        u0 = zeros(nControl,prob.Nt);
    end

    % Optimize the time-discretized control
    obj = @(u_vec) cost_w_grad(u_vec,z0,prob,opts);
    [u_vec,V] = fminunc(obj,u0(:),opts.optim);

    % Recover the final control, state, and adjoint trajectories
    u = reshape(u_vec,nControl,prob.Nt);
    [~,~,z,p] = cost_w_grad(u_vec,z0,prob,opts);
end

function [J,DJ,z,p] = cost_w_grad(u_vec,z0,prob,opts)

    nControl = size(prob.B,2);
    Nt = prob.Nt;

    t_eval = linspace(0,prob.T,Nt);
    dt = prob.T/(Nt - 1);

    % Control trajectory
    u = reshape(u_vec,nControl,Nt);
    u_fun = @(t) interp1(t_eval,u.',t,"linear","extrap").';

    % Forward state equation
    z_rhs = @(t,z) prob.A*z + prob.F(z) + prob.B*u_fun(t);
    solz = ode15s(z_rhs,[0,prob.T],z0,opts.ode);
    z = deval(solz,t_eval);
    z_fun = @(t) deval(solz,t);

    % Backward adjoint equation
    p_rhs = @(t,p) -prob.A.'*p -prob.DF(z_fun(t)).'*p -2*prob.Q*z_fun(t);
    solp = ode15s(p_rhs,[prob.T,0],zeros(size(z0)),opts.ode);
    p = deval(solp,t_eval);

    % Objective value
    J = trapz(t_eval,sum(z.*(prob.Q*z),1) + sum(u.*(prob.R*u),1));

    % Control gradient at the time-grid points
    weights = ones(1,Nt);
    weights([1,end]) = 0.5;

    DJ = dt*(2*prob.R*u + prob.B.'*p).*weights;
    DJ = DJ(:);
end