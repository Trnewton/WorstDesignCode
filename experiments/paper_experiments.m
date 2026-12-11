function experiments = paper_experiments(keys)
    %PAPER_EXPERIMENTS Problem definitions of the runs reported in the paper.
    % experiments = paper_experiments() returns a struct array with fields
    %   key    short identifier, also the name of the result file
    %   label  row label used in the performance table
    %   ex     example structure with fields name, prob, theta0 and bounds
    %
    % experiments = paper_experiments(keys) returns only the listed keys.
    %
    %   key                   used for
    %   lqr_three_zone        Table 1, Fig. 3(a)
    %   heat_1d               Table 1, Fig. 3(b)
    %   beam_1d               Table 1, Figs. 4 and 5
    %   burgers_2d_Na2        Table 1
    %   burgers_2d_Na4        Table 1, Figs. 6 and 7
    %   burgers_2d_Na8        Table 1
    %
    % The initial designs are fixed here so that every run is reproducible.

    arguments
        keys (1,:) string = strings(1,0)
    end

    all_keys = [ ...
        "lqr_three_zone","heat_1d","beam_1d", ...
        "burgers_2d_Na2","burgers_2d_Na4","burgers_2d_Na8"];

    if isempty(keys)
        keys = all_keys;
    end

    experiments = repmat(struct("key","","label","","ex",[]),0,1);

    for key = keys
        switch key
            case "lqr_three_zone"
                label = "Three-zone LQR";
                ex = lqr_three_zone();

            case "heat_1d"
                label = "1D heat equation";
                % heat_1d draws the initial actuator location uniformly at
                % random. The reported run used the first number of MATLAB's
                % default generator, which gives theta0 = 0.7833.
                rng("default");
                ex = heat_1d(nActuators=1,nModes=8,R=1e-3,decay=0);

            case "beam_1d"
                label = "Beam equation";
                ex = beam_1d(nActuators=1,nModes=5,R=1e-2, ...
                    sharedController=false);

            case {"burgers_2d_Na2","burgers_2d_Na8"}
                % Actuators start on a regular grid.
                Na = str2double(extractAfter(key,"burgers_2d_Na"));
                label = sprintf("2D Burgers, $N_a=%d$",Na);
                ex = burger_2d(nActuators=Na,nModes=5,R=1e-2, ...
                    sharedController=false);

            case "burgers_2d_Na4"
                % Actuators start on a randomly perturbed grid
                % (normalized jitter 0.2, seed 1).
                label = "2D Burgers, $N_a=4$";
                ex = burger_2d(nActuators=4,nModes=5,R=1e-2, ...
                    sharedController=false);
                rng(1);
                ex.theta0 = actuator_grid_2d(4,ex.prob.params.L,0.2,true);

            otherwise
                error("paper_experiments:UnknownKey", ...
                    "Unknown experiment '%s'. Valid keys are: %s.", ...
                    key,join(all_keys,", "));
        end

        experiments(end+1,1) = struct("key",key,"label",label,"ex",ex); %#ok<AGROW>
    end
end
