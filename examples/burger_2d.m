function ex = burger_2d(params)
    %BURGER_2D Construct a spectral controlled 2D Burgers problem.
    % If sharedController is true, all actuators share one scalar input.
    % Otherwise, each actuator has an independent scalar input.
    % The initial design ex.theta0 places the actuators on a regular grid
    % (see actuator_grid_2d).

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

    k = (1:Ns).'*pi/L;
    sigma = params.sigma_ratio*L;
    nState = Ns^2;

    prob = struct();

    [kx,ky] = ndgrid(k,k);
    prob.A = -diag( ...
        params.diffusivity*(kx(:).^2 + ky(:).^2) + params.decay);

    M = burgers_2d_sine_tensor(Ns,L);
    prob.F = @(z) burgers_2d_sine_nonlinearity(z,M);
    prob.DF = @(z) burgers_2d_sine_jacobian(z,M);

    filter = exp(-0.5*(sigma*k).^2);
    scale = 2/(L*sqrt(Na));

    if params.sharedController
        prob.B = @(theta) shared_gaussian_actuators(theta,k,filter,scale,Na);
        prob.DB = @(theta) shared_gaussian_derivative(theta,k,filter,scale,Na);

        nControls = 1;
        controlName = "shared";
    else
        prob.B = @(theta) independent_gaussian_actuators( ...
            theta,k,filter,scale,Na);
        prob.DB = @(theta) independent_gaussian_derivative( ...
            theta,k,filter,scale,Na);

        nControls = Na;
        controlName = "independent";
    end

    prob.Q = weight_matrix(params.Q,nState,"Q",false);
    prob.R = weight_matrix(params.R,nControls,"R",true);

    prob.T = 5;
    prob.Nt = 501;

    prob.Gz = eye(nState);
    prob.z_radius = 1;

    prob.params = params;

    bounds = [
        0.05*L*ones(2*Na,1), ...
        0.95*L*ones(2*Na,1)
    ];

    theta0 = actuator_grid_2d(Na,L);

    ex = struct( ...
        "name",sprintf( ...
            "Burgers 2D, %dx%d modes, %d actuators, %s control", ...
            Ns,Ns,Na,controlName), ...
        "prob",prob, ...
        "theta0",theta0, ...
        "bounds",bounds);
end

function b = shared_gaussian_actuators(theta,k,filter,scale,Na)
    centers = reshape(theta,2,Na);
    Sx = filter.*sin(k*centers(1,:));
    Sy = filter.*sin(k*centers(2,:));
    b = reshape(scale*(Sx*Sy.'),[],1);
end

function db = shared_gaussian_derivative(theta,k,filter,scale,Na)
    centers = reshape(theta,2,Na);

    Sx = filter.*sin(k*centers(1,:));
    Sy = filter.*sin(k*centers(2,:));
    dSx = k.*filter.*cos(k*centers(1,:));
    dSy = k.*filter.*cos(k*centers(2,:));

    Ns = numel(k);
    nState = Ns^2;

    dbx = reshape(reshape(dSx,Ns,1,Na).*reshape(Sy,1,Ns,Na),nState,Na);
    dby = reshape(reshape(Sx,Ns,1,Na).*reshape(dSy,1,Ns,Na),nState,Na);

    db = zeros(nState,2*Na);
    db(:,1:2:end) = scale*dbx;
    db(:,2:2:end) = scale*dby;
end

function B = independent_gaussian_actuators(theta,k,filter,scale,Na)
    centers = reshape(theta,2,Na);
    Sx = filter.*sin(k*centers(1,:));
    Sy = filter.*sin(k*centers(2,:));
    Ns = numel(k);
    B = scale*reshape(reshape(Sx,Ns,1,Na).*reshape(Sy,1,Ns,Na),Ns^2,Na);
end

function DB = independent_gaussian_derivative(theta,k,filter,scale,Na)
    centers = reshape(theta,2,Na);

    Sx = filter.*sin(k*centers(1,:));
    Sy = filter.*sin(k*centers(2,:));
    dSx = k.*filter.*cos(k*centers(1,:));
    dSy = k.*filter.*cos(k*centers(2,:));

    Ns = numel(k);
    nState = Ns^2;

    dbx = scale*reshape(reshape(dSx,Ns,1,Na).*reshape(Sy,1,Ns,Na),nState,Na);
    dby = scale*reshape(reshape(Sx,Ns,1,Na).*reshape(dSy,1,Ns,Na),nState,Na);

    DB = zeros(nState,Na,2*Na);
    for j = 1:Na
        DB(:,j,2*j-1) = dbx(:,j);
        DB(:,j,2*j) = dby(:,j);
    end
end

function M = burgers_2d_sine_tensor(Ns,L)
    %BURGERS_2D_SINE_TENSOR Precompute the quadratic Galerkin tensor.

    nState = Ns^2;
    k = (1:Ns).'*pi/L;

    p = reshape((1:Ns).',Ns,1,1);
    m = reshape(1:Ns,1,Ns,1);
    r = reshape(1:Ns,1,1,Ns);

    % D(p,m,r) = integral psi_m*psi_r*d(psi_p)/dx.
    D = reshape(k,Ns,1,1)/sqrt(2*L) ...
        .* (double(abs(m-r) == p) - double(m+r == p));

    % T(p,m,r) = integral psi_p*psi_m*psi_r.
    T = ( ...
            sine_index_integral(p+m-r) ...
        + sine_index_integral(p-m+r) ...
        + sine_index_integral(-p+m+r) ...
        - sine_index_integral(p+m+r)) ...
        /sqrt(2*L);

    M = zeros(nState,nState,nState);

    for q = 1:Ns
        Tq = reshape(T(q,:,:),Ns,Ns);
        Dq = reshape(D(q,:,:),Ns,Ns);

        for pMode = 1:Ns
            Tp = reshape(T(pMode,:,:),Ns,Ns);
            Dp = reshape(D(pMode,:,:),Ns,Ns);

            outputIndex = pMode + (q-1)*Ns;

            interaction = 0.5*( ...
                kron(Tq,Dp) ...   % -y*y_x
                + kron(Dq,Tp));   % -y*y_y

            M(outputIndex,:,:) = reshape(interaction,1,nState,nState);
        end
    end
end

function value = sine_index_integral(index)
    %SINE_INDEX_INTEGRAL Return integral_0^1 sin(index*pi*x) dx.

    value = zeros(size(index));
    isOdd = index ~= 0 & mod(abs(index),2) == 1;
    value(isOdd) = 2./(pi*index(isOdd));
end

function F = burgers_2d_sine_nonlinearity(z,M)

    z = z(:);
    nState = numel(z);
    zz = reshape(z,1,nState,1) .* reshape(z,1,1,nState);
    F = reshape(sum(M.*zz,[2,3]),nState,1);
end

function DF = burgers_2d_sine_jacobian(z,M)

    z = z(:);
    nState = numel(z);
    % M is symmetric in its final two indices.
    DF = 2*reshape(sum(M.*reshape(z,1,1,nState),3),nState,nState);
end

function W = weight_matrix(value,n,name,positiveDefinite)
    if isscalar(value)
        W = value*eye(n);
    elseif isvector(value) && numel(value) == n
        W = diag(value(:));
    elseif isequal(size(value),[n,n])
        W = value;
    else
        error("burger_2d:InvalidWeight", ...
            "%s must be a scalar, a length-%d vector, or a %d-by-%d matrix.", ...
            name,n,n,n);
    end

    tol = 1e-12*max(1,norm(W,"fro"));

    if norm(W-W',"fro") > tol
        error("burger_2d:InvalidWeight", ...
            "%s must be symmetric.",name);
    end

    W = (W+W')/2;

    if positiveDefinite
        [~,flag] = chol(W);

        if flag ~= 0
            error("burger_2d:InvalidWeight", ...
                "%s must be positive definite.",name);
        end
    elseif min(eig(W)) < -tol
        error("burger_2d:InvalidWeight", ...
            "%s must be positive semidefinite.",name);
    end
end
