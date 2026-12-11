function [u,V,z,p,sol] = nonlin_QOCP_bvp(z0,prob,opts,sol_init)

    nState = size(prob.A,1);

    ode = @(t,y) optimality_system(t,y,prob);
    bc = @(ya,yb) [ya(1:nState)-z0; yb(nState+1:end)];
    sol = bvp4c(ode,bc,sol_init,opts);

    t_eval = linspace(0,prob.T, prob.Nt);
    y = deval(sol, t_eval);
    z = y(1:nState,:);
    p = y(nState+1:end,:);
    u = -0.5*(prob.R\(prob.B.'*p));
    V = trapz(t_eval,sum(z.*(prob.Q*z),1) + sum(u.*(prob.R*u),1));
end

function dydt = optimality_system(~,y,prob)

    nState = size(prob.A,1);

    z = y(1:nState,:);
    p = y(nState+1:2*nState,:);

    B = prob.B;

    % For scalar control, ensure B is a column vector
    if isvector(B)
        B = B(:);
    end

    nControl = size(B,2);

    % p is nState-by-1, so B'*p is nControl-by-1
    u = -0.5*(prob.R\(B.'*p));

    dz = prob.A*z + prob.F(z) + B*u;
    dp = -2*prob.Q*z - prob.A.'*p - prob.DF(z).'*p;

    dydt = [dz; dp];
end