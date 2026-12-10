function out = run_stochastic_methods(p, E0grid, methods)
% RUN_STOCHASTIC_METHODS Run every requested stochastic model of the SEFD grid.
%   out.(method) has the same fields as run_sde_ensemble, plus
%   .Ncell (population actually simulated), .method and .runtime.
    if nargin < 3 || isempty(methods), methods = p.methods; end
    solvers = struct('gillespie',@gillespie_solver, 'poisson',@poisson_solver, ...
                     'binomial',@binomial_solver, 'sde',@sde45);
    out = struct();
    for k = 1:numel(methods)
        m = methods{k};
        assert(isfield(solvers, m), 'Unknown method "%s".', m);
        pm = p;
        switch m
            case 'gillespie'      % scale population, keep populated cells >= 1 person
                pm.Ncell = max(round(p.Ncell*p.gillespie.pop_scale), double(p.Ncell>0));
                pm.Ncell(~p.open) = 0;
                pm.Ncell = max(pm.Ncell, ceil(E0grid));
            case {'poisson','binomial'}
                pm.dt = p.(m).dt;
        end
        tic;
        ens = run_sde_ensemble(pm, E0grid, solvers.(m));
        ens.method  = m;
        ens.Ncell   = pm.Ncell;
        ens.runtime = toc;
        if ~p.keep_run_histories
            ens.U_runs = [];
            ens.median.U = [];
        end
        out.(m) = ens;
    end
end