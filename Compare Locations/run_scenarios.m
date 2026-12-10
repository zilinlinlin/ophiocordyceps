function all_res = run_scenarios(p, scenarios, methods)
% RUN_SCENARIOS ODE + all stochastic models for each scenario.
%   scenarios(k).name  label
%   scenarios(k).seed  [row col] to mark on maps, or []
%   scenarios(k).apply @(p) -> [p, E0grid]   (changes whatever parameter you like)
%   all_res(k).ode / .gillespie / .poisson / .binomial / .sde share one format.
    if nargin < 3, methods = []; end
    for s = 1:numel(scenarios)
        [ps, E0grid] = scenarios(s).apply(p);
        res.name = scenarios(s).name;
        res.seed = scenarios(s).seed;

        tic;
        ode = run_grid_scenario(ps, E0grid);
        ode.Ncell = ps.Ncell; ode.method = 'ode';
        fprintf('%-13s %-9s | t50: %6.1f d | final size: %.4f | %.0f s\n', ...
                res.name, 'ODE', ode.time_to_50, ode.final_size, toc);
        res.ode = ode;

        st = run_stochastic_methods(ps, E0grid, methods);
        for m = fieldnames(st).'
            r = st.(m{1});
            fprintf('%-13s %-9s | t50: %6.1f d | final size: %.4f | faded: %3.0f%% | %.0f s\n', ...
                    res.name, upper(m{1}), r.time_to_50, r.final_size, 100*r.faded_frac, r.runtime);
            res.(m{1}) = r;
        end
        all_res(s) = res; %#ok<AGROW>
        clear res
    end
end