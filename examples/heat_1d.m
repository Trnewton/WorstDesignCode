function ex = heat_1d(params)
    %HEAT_1D Construct a spectral controlled 1D heat-equation problem.
    % If sharedController is true, all actuators share one scalar input.
    % Otherwise, each actuator has an independent scalar input.

    arguments
        params.nActuators (1,1) double {mustBeInteger,mustBePositive} = 1
        params.nModes (1,1) double {mustBeInteger,mustBePositive} = 4
        params.sharedController (1,1) logical = true
        params.L (1,1) double {mustBePositive} = 1
        params.diffusivity (1,1) double {mustBePositive} = 0.05
        params.decay (1,1) double {mustBeNonnegative} = 0.1
        params.sigma_ratio (1,1) double {mustBePositive} = 0.04
        params.Q double {mustBeReal,mustBeFinite} = 1
        params.R double {mustBeReal,mustBeFinite} = 1e-2
    end

    Ns = params.nModes;
    Na = params.nActuators;
    L = params.L;

    sigma = params.sigma_ratio*L;
    k = (1:Ns).'*pi/L;

    prob = struct();

    prob.A = -diag(params.diffusivity*k.^2 + params.decay);
    prob.F = @(z) zeros(size(z));
    prob.DF = @(z) zeros(Ns);

    actuatorFactor = sqrt(2/L)/sqrt(Na) .* exp(-0.5*(sigma*k).^2);

    if params.sharedController
        prob.B = @(theta) actuatorFactor .* sum(sin(k*theta(:).'),2);
        prob.DB = @(theta) k.*actuatorFactor .* cos(k*theta(:).');

        nControls = 1;
        controlName = "shared";
    else
        prob.B = @(theta) actuatorFactor .* sin(k*theta(:).');
        prob.DB = @(theta) independent_actuator_derivative( ...
            theta,k,actuatorFactor,Ns,Na);

        nControls = Na;
        controlName = "independent";
    end

    prob.Q = weight_matrix(params.Q,Ns,"Q",false);
    prob.R = weight_matrix(params.R,nControls,"R",true);

    prob.T = 5;
    prob.Nt = 501;

    prob.Gz = eye(Ns);
    prob.z_radius = 1;

    prob.params = params;

    bounds = [
        0.05*L*ones(Na,1), ...
        0.95*L*ones(Na,1)
    ];

    theta = bounds(:,1) + rand(Na,1).*(bounds(:,2) - bounds(:,1));

    ex = struct( ...
        "name",sprintf( ...
            "Heat 1D, %d modes, %d actuators, %s control", ...
            Ns,Na,controlName), ...
        "prob",prob, ...
        "theta0",theta, ...
        "bounds",bounds);
end

function DB = independent_actuator_derivative(theta,k,actuatorFactor,Ns,Na)

    dB = k.*actuatorFactor.*cos(k*theta(:).');

    DB = zeros(Ns,Na,Na);

    for j = 1:Na
        DB(:,j,j) = dB(:,j);
    end
end

function W = weight_matrix(value,n,name,positiveDefinite)
    if isscalar(value)
        W = value*eye(n);
    elseif isvector(value) && numel(value) == n
        W = diag(value(:));
    elseif isequal(size(value),[n,n])
        W = value;
    else
        error("heat_1d:InvalidWeight", ...
            "%s must be a scalar, a length-%d vector, or a %d-by-%d matrix.", ...
            name,n,n,n);
    end

    tol = 1e-12*max(1,norm(W,"fro"));

    if norm(W-W',"fro") > tol
        error("heat_1d:InvalidWeight", ...
            "%s must be symmetric.",name);
    end

    W = (W+W')/2;

    if positiveDefinite
        [~,flag] = chol(W);

        if flag ~= 0
            error("heat_1d:InvalidWeight", ...
                "%s must be positive definite.",name);
        end
    elseif min(eig(W)) < -tol
        error("heat_1d:InvalidWeight", ...
            "%s must be positive semidefinite.",name);
    end
end