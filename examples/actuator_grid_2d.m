function [theta,positions] = actuator_grid_2d(Na,L,offset,jitter)
    %ACTUATOR_GRID_2D Create approximately uniform actuator positions.
    % The actuators are arranged row by row on a nearly square grid inside
    % [0.05*L,0.95*L]^2. Every normalized grid coordinate is shifted by
    % offset. If jitter is true, each coordinate is instead shifted by an
    % independent uniform random amount in [-offset,offset] (uses rand, so
    % seed the generator beforehand for a reproducible result).
    %
    % theta is ordered as [x1; y1; x2; y2; ...].
    % positions is an Na-by-2 matrix with rows [xj,yj].

    arguments
        Na (1,1) double {mustBeInteger,mustBePositive}
        L (1,1) double {mustBePositive}
        offset (1,1) double {mustBeNonnegative} = 1e-4
        jitter (1,1) logical = false
    end

    lower = 0.05*L;
    upper = 0.95*L;
    span = upper - lower;

    % Choose a nearly square arrangement
    nRows = max(1,round(sqrt(Na)));

    % Distribute actuators as evenly as possible among rows
    rowCounts = floor(Na/nRows)*ones(nRows,1);
    nExtra = mod(Na,nRows);
    rowCounts(1:nExtra) = rowCounts(1:nExtra) + 1;

    maxGridCount = max([nRows;rowCounts]);

    if offset >= 0.5/maxGridCount
        error( ...
            "actuator_grid_2d:OffsetTooLarge", ...
            "The normalized offset is too large for Na = %d.",Na);
    end

    positions = zeros(Na,2);
    index = 1;

    for row = 1:nRows
        nInRow = rowCounts(row);

        xRelative = ((1:nInRow)' - 0.5)/nInRow;
        yRelative = (row - 0.5)/nRows*ones(nInRow,1);

        if jitter
            xRelative = xRelative + offset*(2*rand(nInRow,1) - 1);
            yRelative = yRelative + offset*(2*rand(nInRow,1) - 1);
        else
            xRelative = xRelative + offset;
            yRelative = yRelative + offset;
        end

        ids = index:index+nInRow-1;

        positions(ids,1) = lower + span*xRelative;
        positions(ids,2) = lower + span*yRelative;

        index = index + nInRow;
    end

    theta = reshape(positions.',[],1);
end
