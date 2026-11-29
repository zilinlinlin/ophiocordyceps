function ens = stochastic_ensemble(p, E0, mode, n_runs, opt)
% STOCHASTIC_ENSEMBLE  Repeat a scenario with reproducible different RNG seeds.
% Called by run_stochastic.m, or directly for grid comparisons and sweeps.
% Retains totals and key outcomes, not every spatial map from every run.
% E0 is used in BOTH modes, allowing a common interface for experiments.
% Quantile bands describe variation of trajectories, not uncertainty of a mean.
    if nargin < 5, opt = struct(); end
    opt = stochastic_options(opt); opt.store_grid = false;
    validateattributes(n_runs, {'numeric'}, {'scalar','integer','positive','finite'});
    assert(opt.seed+n_runs-1 <= 2^32-1,'Seeds would exceed the allowed RNG range.');
    base_seed = opt.seed;
    for run = 1:n_runs
        opt.seed = base_seed+run-1;
        r = stochastic_model(p,E0,mode,opt);
        if run == 1
            all_totals = zeros(numel(r.t),4,n_runs);
            final_size = zeros(n_runs,1); time_to_50 = nan(n_runs,1);
            extinct = false(n_runs,1);
        end
        all_totals(:,:,run) = r.totals;
        final_size(run) = r.final_size; time_to_50(run) = r.time_to_50;
        extinct(run) = r.extinct;
    end
    ever = (r.Ntot-reshape(all_totals(:,1,:),numel(r.t),n_runs))/r.Ntot;
    ens.t = r.t; ens.Ntot = r.Ntot; ens.totals = all_totals;
    ens.mean_totals = mean(all_totals,3);
    ens.mean_ever = mean(ever,2);
    ens.quantiles_ever = quantile(ever,[.025 .5 .975],2);
    ens.final_size = final_size; ens.time_to_50 = time_to_50;
    ens.extinct = extinct;
    ens.probability_reach_50_by_tmax = mean(~isnan(time_to_50));
    ens.seeds = (base_seed:base_seed+n_runs-1)';
    ens.n_runs = n_runs; ens.mode = mode;
    ens.options = opt; ens.options.seed = base_seed;
end
