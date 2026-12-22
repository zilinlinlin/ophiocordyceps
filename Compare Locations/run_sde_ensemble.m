function ens = run_sde_ensemble(p, E0grid, solver)
% RUN_SDE_ENSEMBLE Collect exactly p.runs valid, non-faded realisations.
% Failed histories are discarded immediately. A finite p.max_attempts errors
% rather than returning an incomplete ensemble; Inf allows unlimited retries.
% ens's original fields describe the mean field, for existing plotting code.
% ens.mean and ens.median have the same fields as run_grid_scenario.
% ens.statistics contains means/medians of per-run metrics instead. A metric
% of the mean/median field is generally not the mean/median of that metric.
    if nargin < 3 || isempty(solver), solver = @sde45; end
    if ~isfield(p,'verbose'), p.verbose = true; end
    label = upper(func2str(solver));
    [p,y0,tspan] = grid_initial_state(p,E0grid);
    assert(isscalar(p.runs) && isfinite(p.runs) && p.runs>=1 && ...
        p.runs==fix(p.runs),'p.runs must be a positive integer.');
    if ~isfield(p,'max_attempts'), p.max_attempts=max(100,50*p.runs); end
    assert(isscalar(p.max_attempts) && p.max_attempts>=p.runs && ...
        (isinf(p.max_attempts) || p.max_attempts==fix(p.max_attempts)), ...
        'p.max_attempts must be an integer >= p.runs, or Inf.');
    if ~isfield(p,'store_single'), p.store_single=true; end
    assert(isfield(p,'seeds') && ~isempty(p.seeds) && ...
        all(isfinite(p.seeds(:))) && all(p.seeds(:)>=0) && ...
        all(p.seeds(:)<=2^32-1) && all(p.seeds(:)==fix(p.seeds(:))), ...
        'Supply valid integer p.seeds in [0, 2^32-1].');
    assert(any(E0grid(:)>0),'An unseeded model cannot supply non-faded runs.');
    retryStream=RandStream('mt19937ar','Seed', ...
        mod(double(p.seeds(1))+104729,2^32));
    U_runs=cell(p.runs,1);
    te_runs=nan(p.runs,1); fs_runs=te_runs; dt_used=te_runs;
    seed_runs=te_runs; error_runs=te_runs;
    totals_runs=zeros(numel(tspan),4,p.runs);
    arrival_runs=nan(p.nr,p.nc,p.runs);
    usedSeeds=zeros(0,1);
    accepted=0; attempts=0; nFaded=0; nInvalid=0;
    while accepted<p.runs
        if attempts>=p.max_attempts
            error('run_sde_ensemble:maxAttempts', ...
                ['Only %d/%d successful runs after %d attempts (%d faded, %d invalid). ' ...
                 'No incomplete ensemble returned. Increase p.max_attempts or inspect the scenario.'], ...
                accepted,p.runs,attempts,nFaded,nInvalid);
        end
        attempts=attempts+1;
        if attempts<=numel(p.seeds)
            seed=double(p.seeds(attempts));
        else
            seed=randi(retryStream,[0 2^32-1],1);
        end
        % Duplicate input seeds must not accidentally repeat a realisation.
        while any(usedSeeds==seed)
            seed=randi(retryStream,[0 2^32-1],1);
        end
        usedSeeds(end+1,1)=seed;
        p.seed = seed;
        tAttempt = tic;
        [t,y,te,info]=solver(@(tt,yy) sefd_grid_rhs(tt,yy,p),tspan,y0,p);
        if ~info.valid
            nInvalid=nInvalid+1; outcome='INVALID';
        elseif info.faded
            nFaded=nFaded+1; outcome='faded';
        else
            accepted=accepted+1; outcome='SUCCESS';
            U=permute(reshape(y.',p.nr,p.nc,4,numel(t)),[4 3 1 2]);
            r=grid_result(t,U,p);
            te_runs(accepted)=te;
            fs_runs(accepted)=info.finalSize;
            dt_used(accepted)=info.dt_used;
            seed_runs(accepted)=seed;
            error_runs(accepted)=info.conservation_error;
            totals_runs(:,:,accepted)=r.totals;
            arrival_runs(:,:,accepted)=r.arrival;
            if p.store_single, U=single(U); end
            U_runs{accepted}=U;
        end
        if p.verbose
            fprintf('%-9s attempt %3d: %-7s | accepted %d/%d | faded %d | invalid %d | %.1f s\n', ...
                label, attempts, outcome, accepted, p.runs, nFaded, nInvalid, toc(tAttempt));
        end
        % A failed state history is never retained in the ensemble.
        clear y U r
        if mod(attempts,10)==0 && accepted<p.runs
            fprintf('SDE: %d/%d successes, %d faded, %d invalid (%d attempts)\n', ...
                accepted,p.runs,nFaded,nInvalid,attempts);
        end
    end
    % Exact pointwise median across accepted histories, in small blocks.
    % No giant [time, compartment, row, col, run] concatenation is needed.
    shape=[numel(tspan),4,p.nr,p.nc];
    Umean=zeros(shape); Umedian=zeros(shape);
    blockSize=100000;
    for first=1:blockSize:numel(Umean)
        ix=first:min(first+blockSize-1,numel(Umean));
        values=zeros(numel(ix),p.runs);
        for k=1:p.runs
            values(:,k)=double(reshape(U_runs{k}(ix),[],1));
        end
        Umean(ix)=mean(values,2);
        Umedian(ix)=median(values,2);
    end
    meanResult=grid_result(tspan,Umean,p);
    medianResult=grid_result(tspan,Umedian,p);
    ens=meanResult;                 % backward-compatible mean outputs
    ens.mean=meanResult;
    ens.median=medianResult;
    ens.U_runs=U_runs;              % successful histories only
    ens.n_runs=accepted;
    ens.n_attempts=attempts;
    ens.n_faded=nFaded;             % failed-attempt counts, not stored runs
    ens.n_invalid=nInvalid;
    ens.faded_frac=nFaded/attempts;
    ens.success_fraction=accepted/attempts;
    ens.seed_runs=seed_runs;
    ens.te_runs=te_runs;
    ens.fs_runs=fs_runs;
    ens.dt_used=dt_used(1);         % legacy scalar; all use the same step cap
    ens.dt_runs=dt_used;
    ens.conservation_error_runs=error_runs;
    ens.totals_runs=totals_runs;
    ens.arrival_runs=arrival_runs;
    ens.statistics.mean.totals=mean(totals_runs,3);
    ens.statistics.median.totals=median(totals_runs,3);
    ever_runs=(ens.Ntot-reshape(totals_runs(:,1,:),numel(tspan),p.runs))/ens.Ntot;
    ens.statistics.mean.ever_infected=mean(ever_runs,2);
    ens.statistics.median.ever_infected=median(ever_runs,2);
    ens.statistics.mean.final_size=mean(fs_runs);
    ens.statistics.median.final_size=median(fs_runs);
    % Non-faded does not imply reaching 50%. These times are conditional
    % on reaching 50%, and n_reached_50 makes that denominator explicit.
    ens.statistics.n_reached_50=sum(~isnan(te_runs));
    ens.statistics.mean.time_to_50=mean(te_runs,'omitnan');
    ens.statistics.median.time_to_50=median(te_runs,'omitnan');
    ens.statistics.mean.arrival=mean(arrival_runs,3,'omitnan');
    ens.statistics.median.arrival=median(arrival_runs,3,'omitnan');
    ens.statistics.n_arrived=sum(~isnan(arrival_runs),3);
    ens.success_definition='Valid and no global E+F fade-out before the end of tspan';
end
