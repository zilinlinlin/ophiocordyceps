function res = run_stochastic_ensemble(p, y0, method)
% RUN_STOCHASTIC_ENSEMBLE
% Shared ensemble driver for a four-stage numerical benchmark.
%
% INPUTS:
%   p       - structure containing simulation parameters
%   y0      - 4 x 1 initial compartment populations
%   method  - 'gillespie', 'poisson' or 'binomial'
%
% OUTPUT:
%   res     - structure containing plotting data and statistics
%
% DEPENDENCIES:
%   gillespie_event.m
%   poisson_events.m
%   binomial_events.m
%   summarise_ensemble.m

    y0 = double(y0(:));

    assert(numel(y0) == 4);
    assert(all(isfinite(y0) & y0 >= 0 & y0 == fix(y0)));
    assert(sum(y0) > 0);

    assert(isscalar(p.runs) && isfinite(p.runs) ...
        && p.runs >= 1 && p.runs == fix(p.runs));

    assert(isscalar(p.dt) && isfinite(p.dt) && p.dt > 0);
    assert(isscalar(p.tmax) && isfinite(p.tmax) && p.tmax > 0);

    rates = p.demo_rates(:);

    assert(numel(rates) == 3);
    assert(all(isfinite(rates) & rates >= 0));

    % Daily output times, independent of internal integration steps.
    t = (0:1:p.tmax)';

    if t(end) < p.tmax
        t(end+1,1) = p.tmax;
    end

    T = numel(t);

    % Each column describes the population change from one event.
    V = [-1  0  0;
          1 -1  0;
          0  1 -1;
          0  0  1];

    % Store every realisation.
    % Dimension 1: time
    % Dimension 2: compartment
    % Dimension 3: simulation run
    totals_runs = zeros(T, 4, p.runs);

    % Restore the original random-number state when finished.
    previous_rng = rng;
    cleanup = onCleanup(@() rng(previous_rng));

    for run = 1:p.runs

        % Set reproducible random seeds.
        if isfield(p, 'seeds') && numel(p.seeds) >= run
            rng(p.seeds(run), 'twister');
        else
            rng(run, 'twister');
        end

        % Reset the initial state.
        y = y0;
        current_time = 0;

        totals_runs(1,:,run) = y';

        % Advance between consecutive output times.
        for k = 2:T

            target_time = t(k);

            while current_time < target_time

                remaining = target_time - current_time;

                % Event propensities for the benchmark.
                a = rates .* y(1:3);

                if sum(a) == 0
                    current_time = target_time;
                    break;
                end

                switch lower(method)

                    case 'gillespie'

                        % Random waiting time and one event.
                        [K, tau] = gillespie_event(a);

                        if tau > remaining

                            % No event before the output time.
                            current_time = target_time;
                            break;

                        end

                        y = y + V*K;
                        current_time = current_time + tau;

                    case 'poisson'

                        % Multiple events over one time interval.
                        h = min(p.dt, remaining);

                        while true

                            K = poisson_events(a, h);

                            % Reject draws exceeding the available
                            % population and retry with a shorter step.
                            if all(K <= y(1:3))
                                break;
                            end

                            h = h/2;

                            if current_time + h == current_time
                                error('Poisson step became too small.');
                            end

                        end

                        y = y + V*K;
                        current_time = current_time + h;

                    case 'binomial'

                        % Bounded event counts over one time step.
                        h = min(p.dt, remaining);

                        K = binomial_events(y(1:3), rates, h);

                        y = y + V*K;
                        current_time = current_time + h;

                    otherwise

                        error('Unknown simulation method: %s', method);

                end

                % Check physical and numerical validity.
                assert(all(y >= 0), ...
                    'Negative compartment population.');

                assert(sum(y) == sum(y0), ...
                    'Population conservation violated.');

                % Remove negligible floating-point time differences.
                if abs(current_time-target_time) ...
                        <= 10*eps(max(1,target_time))
                    current_time = target_time;
                end

            end

            % Store state at the requested output time.
            totals_runs(k,:,run) = y';

        end

        fprintf('%s: completed %d/%d runs\n', ...
            method, run, p.runs);

    end

    % All three methods use identical statistical processing.
    res = summarise_ensemble(t, totals_runs);

    res.method = method;
    res.n_runs = p.runs;

end