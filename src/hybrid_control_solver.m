function [u,V,z,p,state] = hybrid_control_solver(z0,prob,opts,state)

    if nargin < 4 || isempty(state)
        state = struct();
    end

    nState = size(prob.A,1);
    firstSolve = ~isfield(state,"y") || isempty(state.y);

    if firstSolve
        % First solve: direct method
        [u,V,z,p] = nonlin_QOCP_direct(z0,prob,opts.direct);

        y = format_trajectory(z,p,nState);
        state.t = linspace(0,prob.T,size(y,2));
        state.y = y;

    else
        % Subsequent solves: try BVP method
        solInit = make_bvp_initial_guess(state,z0,prob.T,nState,opts.nMesh);

        try
            % Clear any previously recorded warning
            lastwarn("");

            [u,V,z,p,bvpSol] = nonlin_QOCP_bvp(z0,prob,opts.bvp,solInit);

            % Check whether bvp4c returned without meeting its tolerance
            [warnMsg,warnID] = lastwarn;

            toleranceFailed = ...
                contains(warnMsg, ...
                    "Unable to meet the tolerance", ...
                    "IgnoreCase",true) || ...
                contains(warnMsg, ...
                    "mesh points", ...
                    "IgnoreCase",true);

            if toleranceFailed
                error( ...
                    "hybrid_control_solver:BVPToleranceNotMet", ...
                    "BVP solver did not achieve the requested tolerance.\n%s", ...
                    warnMsg);
            end

            % Store the successful BVP solution on its adaptive mesh
            state.t = bvpSol.x;
            state.y = bvpSol.y;

        catch ME
            warning( ...
                "hybrid_control_solver:BVPFailed", ...
                ["BVP solve failed or did not achieve the requested tolerance:\n" ...
                "%s\nFalling back to direct solver."], ...
                ME.message);

            % Backup: direct method
            [u,V,z,p] = nonlin_QOCP_direct(z0,prob,opts.direct);

            y = format_trajectory(z,p,nState);
            state.t = linspace(0,prob.T,size(y,2));
            state.y = y;
        end
    end

    state.z0 = z0(:);

    end

    function y = format_trajectory(z,p,nState)
    %FORMAT_TRAJECTORY Return a 2*nState-by-nTime trajectory.

        if size(z,2) == nState && size(p,2) == nState
            % Time is along rows
            y = [z,p].';

        elseif size(z,1) == nState && size(p,1) == nState
            % Time is along columns
            y = [z; p];

        else
            error( ...
                "Unexpected trajectory dimensions: " + ...
                "size(z) = [%s], size(p) = [%s].", ...
                num2str(size(z)),num2str(size(p)));
    end
end

function solInit = make_bvp_initial_guess(state,z0New,T,nState,nMesh)

    delta = z0New(:) - state.z0(:);

    % Fixed mesh avoids carrying over a very large adaptive mesh
    mesh = linspace(0,T,nMesh);
    solInit = bvpinit(mesh,@guess);

    function y = guess(t)

        % Interpolate previous solution
        y = interp1(state.t(:),state.y.',t(:),"linear","extrap").';

        % Linear correction:
        %   correction(0) = delta
        %   correction(T) = 0
        weight = 1 - t(:).'/T;
        correction = delta .* weight;
        y(1:nState,:) = y(1:nState,:) + correction;
    end
end