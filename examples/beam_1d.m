function ex = beam_1d(params)
    %BEAM_1D_ENERGY Spectral controlled Euler-Bernoulli beam problem.
    % If sharedController is true, all actuators share one scalar input.
    % Otherwise, each actuator has an independent scalar input.

    arguments
        params.nActuators (1,1) double {mustBeInteger,mustBePositive} = 1
        params.nModes (1,1) double {mustBeInteger,mustBePositive} = 4
        params.sharedController (1,1) logical = true
        params.L (1,1) double {mustBePositive} = 1
        params.rhoA (1,1) double {mustBePositive} = 1
        params.EI (1,1) double {mustBePositive} = 1
        params.Cd (1,1) double {mustBeNonnegative} = 1e-4
        params.mu (1,1) double {mustBeNonnegative} = 0.1
        params.sigma_ratio (1,1) double {mustBePositive} = 0.04
        params.Q double {mustBeReal,mustBeFinite} = 1
        params.R double {mustBeReal,mustBeFinite} = 1e-2
    end

    Ns = params.nModes;
    Na = params.nActuators;

    L = params.L;
    rhoA = params.rhoA;
    EI = params.EI;
    Cd = params.Cd;
    mu = params.mu;

    k = (1:Ns).'*pi/L;
    k2 = k.^2;
    k4 = k.^4;

    sigma = params.sigma_ratio*L;
    omega = sqrt(EI/rhoA)*k2;
    gamma = (Cd*k4 + mu)/rhoA;

    Omega = diag(omega);
    Gamma = diag(gamma);

    prob = struct();

    prob.A = [
        zeros(Ns), Omega
        -Omega,    -Gamma
    ];

    actuatorFactor = sqrt(2/L).*exp(-0.5*(sigma*k).^2)/sqrt(rhoA*Na);

    if params.sharedController
        prob.B = @(theta) [
            zeros(Ns,1)
            actuatorFactor.*sum(sin(k*theta(:).'),2)
        ];

        prob.DB = @(theta) [
            zeros(Ns,Na)
            k.*actuatorFactor.*cos(k*theta(:).')
        ];

        nControls = 1;
        controlName = "shared";
    else
        prob.B = @(theta) [
            zeros(Ns,Na)
            actuatorFactor.*sin(k*theta(:).')
        ];

        prob.DB = @(theta) independent_actuator_derivative( ...
            theta,k,actuatorFactor,Ns,Na);

        nControls = Na;
        controlName = "independent";
    end

    prob.Q = weight_matrix(params.Q,2*Ns,"Q",false);
    prob.R = weight_matrix(params.R,nControls,"R",true);

    prob.F = @(z) zeros(size(z));
    prob.DF = @(z) zeros(2*Ns);

    prob.T = 3;
    prob.Nt = 401;

    prob.Gz = eye(2*Ns);
    prob.z_radius = 1;

    prob.params = params;

    prob.modal.k = k;
    prob.modal.omega = omega;
    prob.modal.gamma = gamma;

    bounds = [0.05*L*ones(Na,1), 0.95*L*ones(Na,1)];

    relativePositions = ((1:Na)' - 0.5)/Na + 1e-4;
    theta = bounds(:,1) + relativePositions.*(bounds(:,2) - bounds(:,1));

    ex = struct( ...
        "name",sprintf( ...
            "Beam, %d modes, %d actuators, %s control", ...
            Ns,Na,controlName), ...
        "prob",prob, ...
        "theta0",theta, ...
        "bounds",bounds);
end

function DB = independent_actuator_derivative(theta,k,actuatorFactor,Ns,Na)
    dB = k.*actuatorFactor.*cos(k*theta(:).');

    DB = zeros(2*Ns,Na,Na);
    for j = 1:Na
        DB(Ns+1:end,j,j) = dB(:,j);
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
        error("beam_1d_energy:InvalidWeight", ...
            "%s must be a scalar, a length-%d vector, or a %d-by-%d matrix.", ...
            name,n,n,n);
    end

    if ~isreal(W) || any(~isfinite(W),"all")
        error("beam_1d_energy:InvalidWeight", ...
            "%s must be real and finite.",name);
    end

    tol = 1e-12*max(1,norm(W,"fro"));
    if norm(W-W',"fro") > tol
        error("beam_1d_energy:InvalidWeight", ...
            "%s must be symmetric.",name);
    end

    W = (W+W')/2;

    if positiveDefinite
        [~,flag] = chol(W);
        if flag ~= 0
            error("beam_1d_energy:InvalidWeight", ...
                "%s must be positive definite.",name);
        end
    elseif min(eig(W)) < -tol
        error("beam_1d_energy:InvalidWeight", ...
            "%s must be positive semidefinite.",name);
    end
end
