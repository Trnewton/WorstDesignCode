function W = lqr_worstcase_value(prob,theta)
    %LQR_WORSTCASE_VALUE Exact worst-case cost of a linear-quadratic problem.
    % For a linear problem (prob.F = 0) the value function is
    % V(z0,theta) = z0'*P(0;theta)*z0, where P solves the finite-horizon
    % differential Riccati equation, so the worst case over the ball
    % z0'*Gz*z0 <= z_radius^2 is z_radius^2 times the largest generalized
    % eigenvalue of P(0;theta).
    %
    % This value is used only to validate the bundle method on the linear
    % examples. It is never supplied to the algorithm.

    A = prob.A;
    B = prob.B(theta);
    Q = prob.Q;
    R = prob.R;
    n = size(A,1);

    opts = get_field(prob,"ode_opts",odeset("RelTol",1e-7,"AbsTol",1e-9));
    rhs = @(~,p) riccati_rhs(p,A,B,Q,R,n);
    [~,P] = ode15s(rhs,[prob.T,0],zeros(n^2,1),opts);

    P0 = reshape(P(end,:),n,n);
    P0 = 0.5*(P0+P0.');

    Gz = get_field(prob,"Gz",eye(n));
    radius = get_field(prob,"z_radius",1);
    L = chol(Gz,"lower");
    M = L\P0/L.';
    W = radius^2*max(real(eig(0.5*(M+M.'))));
end

function dp = riccati_rhs(p,A,B,Q,R,n)
    P = reshape(p,n,n);
    dp = -A.'*P-P*A+P*B*(R\(B.'*P))-Q;
    dp = dp(:);
end

function value = get_field(s,name,default)
    value = default;
    if isfield(s,name) && ~isempty(s.(name))
        value = s.(name);
    end
end
