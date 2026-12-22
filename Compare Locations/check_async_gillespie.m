function check_async_gillespie()
% Small independent test using the project's existing functions and pool.
% Does not save results or change the scenario parameters.
    state = rng;
    restore = onCleanup(@() rng(state)); %#ok<NASGU>
    p = params_default();
    p.nr = 3;
    p.nc = 4;
    p.Ncell = 20*ones(p.nr,p.nc);
    p.open = true(p.nr,p.nc);
    p.riverV = false(p.nr-1,p.nc);
    p.riverH = false(p.nr,p.nc-1);
    p.riverH(:,2) = true;
    p.river_perm = 0;
    p.tmax = 5;
    p.extinct_thresh = 1;
    p.runs = 8;
    p.seeds = (1:80).';
    p.max_attempts = 80;
    p.keep_run_histories = false;
    p.verbose = false;
    initial = zeros(p.nr,p.nc);
    initial(2,1) = 4;
    p.ensemble_workers = 1;
    serial = run_sde_ensemble(p,initial,@gillespie_solver);
    p.ensemble_workers = 6;
    concurrent = run_sde_ensemble(p,initial,@gillespie_solver);
    pool = gcp('nocreate');
    assert(~isempty(pool) && pool.NumWorkers>=6,'Test requires six workers.');
    fields = {'t','seed_runs','totals_runs','arrival_runs','fs_runs','te_runs', ...
        'n_attempts','n_faded','n_invalid','statistics','U'};
    for k = 1:numel(fields)
        name = fields{k};
        assert(isequaln(serial.(name),concurrent.(name)),'Mismatch in %s.',name);
    end
    assert(all(concurrent.conservation_error_runs==0),'Population drift.');
    assert(all(concurrent.U(:,2:4,:,3:4)==0,'all'),'Closed boundary crossed.');
    assert(numel(concurrent.statistics.median.ever_infected)==p.tmax+1);
    assert(all(concurrent.totals_runs>=0,'all'));
    fprintf('Passed: serial and parallel results match on the test grid.\n');
end
