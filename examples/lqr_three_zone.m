function ex = lqr_three_zone(params)
    arguments
        params.decay (1,1) double = 0.4
        params.control_weight (1,1) double = 0.1
    end

    a = params.decay;
    r = params.control_weight;

    prob = struct();

    prob.A = -a*eye(3);
    prob.F = @(z) zeros(size(z));
    prob.DF = @(z) zeros(numel(z));
    prob.Q = eye(3);
    prob.R = r*eye(3);

    capacity = @(theta) [
        1/3 + theta(1)
        1/3 + theta(2)
        1/3 - theta(1) - theta(2)
    ];

    prob.B = @(theta) diag(capacity(theta));
    prob.DB = @(theta) cat(3, diag([1,0,-1]), diag([0,1,-1]));

    prob.T = 5;
    prob.Nt = 256;
    prob.Gz = eye(3);
    prob.z_radius = 1;

    prob.params = params;

    ex = struct( ...
        "name","LQR three-zone nonsmooth", ...
        "prob",prob, ...
        "theta0",[0.12;-0.08], ...
        "bounds",[-0.15,0.15;-0.15,0.15]);
end
