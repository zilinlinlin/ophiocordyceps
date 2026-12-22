function ens = run_sde_ensemble(p, E0grid, solver)
% RUN_SDE_ENSEMBLE Reject invalid runs and extinction below 1% ever infected.
% A finite cap returns the actual sample size. No successes give NaN curves.
% ens's original fields describe the mean field, for existing plotting code.
% The default compact mode keeps daily totals and the mean grid.
% Set p.keep_run_histories=true for per-run fields and their cellwise median.
% Set p.ensemble_workers=1 to profile solver calls on the MATLAB client.
    if nargin < 3 || isempty(solver), solver = @sde45; end
    if ~isfield(p,'verbose'), p.verbose = true; end
    ensembleTimer=tic;
    p.fade_fraction=0.01;
    label = upper(func2str(solver));
    [p,y0,tspan] = grid_initial_state(p,E0grid);
    assert(isscalar(p.runs) && isfinite(p.runs) && p.runs>=1 && ...
        p.runs==fix(p.runs),'p.runs must be a positive integer.');
    if ~isfield(p,'max_attempts'), p.max_attempts=max(100,5*p.runs); end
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
    if ~isfield(p,'keep_run_histories'), p.keep_run_histories=true; end
    if ~isfield(p,'ensemble_workers'), p.ensemble_workers=6; end
    validateattributes(p.ensemble_workers,{'numeric'},{'scalar','positive','integer','finite'});
    workers = min([6, p.runs, p.ensemble_workers]);
    if workers > 1 && license('test','Distrib_Computing_Toolbox') && ~isempty(ver('parallel'))
        pool = gcp('nocreate');
        if isempty(pool)
            pool = parpool('Processes',workers);
        end
        workers = min(workers,pool.NumWorkers);
    else
        workers = 1;
    end
    if workers > 1 && p.verbose
        p.progressQueue = parallel.pool.DataQueue;
        listener = afterEach(p.progressQueue,@disp); %#ok<NASGU>
    end
    U_runs = [];
    if p.keep_run_histories
        U_runs = cell(p.runs,1);
    end
    fieldSum = zeros(numel(tspan),4,p.nr,p.nc);
    te_runs=nan(p.runs,1); fs_runs=te_runs; dt_used=te_runs;
    seed_runs=te_runs; error_runs=te_runs;
    totals_runs=zeros(numel(tspan),4,p.runs);
    arrival_runs=nan(p.nr,p.nc,p.runs);
    usedSeeds=zeros(0,1);
    accepted=0; attempts=0; nFaded=0; nInvalid=0;
    % A running attempt reserves one success slot until its outcome is known.
    % This prevents a short run from displacing an earlier, slower success.
    submitted = 0;
    successIDs = zeros(p.runs,1);
    elapsed=zeros(0,1);
    statuses=strings(0,1);
    fractions=zeros(0,1);
    ended=false(0,1);
    runningIDs = zeros(1,0);
    guards = cell(1,0);
    if workers > 1
        jobs = parallel.FevalFuture.empty(1,0);
    end
    while accepted < p.runs
        while numel(runningIDs) < min(workers,p.runs-accepted) && submitted < p.max_attempts
            submitted = submitted + 1;
            if submitted <= numel(p.seeds)
                seed = double(p.seeds(submitted));
            else
                seed = randi(retryStream,[0 2^32-1],1);
            end
            while any(usedSeeds == seed)
                seed = randi(retryStream,[0 2^32-1],1);
            end
            usedSeeds(end+1,1) = seed;
            if p.verbose
                fprintf('%s: dispatching attempt %d (seed %d)\n',label,submitted,seed);
            end
            if workers > 1
                job = parfeval(pool,@simulateAttempt,1,p,y0,tspan,solver,seed);
                % Capture this handle only. On interruption cancel our own tasks.
                guards{end+1} = onCleanup(@() cancel(job));
                jobs(end+1) = job;
            end
            runningIDs(end+1) = submitted;
        end
        if isempty(runningIDs)
            warning('run_sde_ensemble:maxAttempts', ...
                'Only %d/%d successful runs in %d attempts (%d faded, %d invalid).', ...
                accepted,p.runs,attempts,nFaded,nInvalid);
            break
        end
        if workers > 1
            [slot,result] = fetchNext(jobs);
            jobs(slot) = [];
            guards(slot) = [];
        else
            slot = 1;
            result = simulateAttempt(p,y0,tspan,solver,usedSeeds(runningIDs(slot)));
        end
        attemptID = runningIDs(slot);
        runningIDs(slot) = [];
        attempts = attempts+1;
        elapsed(attemptID,1)=result.elapsed;
        fractions(attemptID,1)=result.info.finalSize;
        ended(attemptID,1)=result.info.valid && result.info.faded;
        if ~result.info.valid
            nInvalid = nInvalid+1;
            outcome = 'INVALID';
        elseif result.earlyFade
            nFaded = nFaded+1;
            outcome = 'faded';
        else
            accepted = accepted+1;
            outcome = 'SUCCESS';
            if result.info.faded, outcome='completed'; end
            te_runs(accepted) = result.te;
            fs_runs(accepted) = result.info.finalSize;
            dt_used(accepted) = result.info.dt_used;
            seed_runs(accepted) = usedSeeds(attemptID);
            successIDs(accepted) = attemptID;
            error_runs(accepted) = result.info.conservation_error;
            totals_runs(:,:,accepted) = result.totals;
            arrival_runs(:,:,accepted) = result.arrival;
            fieldSum = fieldSum + double(result.U);
            if p.keep_run_histories
                U_runs{accepted} = result.U;
            end
        end
        statuses(attemptID,1)=string(outcome);
        if p.verbose
            fprintf('%-9s attempt %3d: %-7s | accepted %d/%d | faded %d | invalid %d | %.1f s\n', ...
                label, attemptID, outcome, accepted, p.runs, nFaded, nInvalid, result.elapsed);
        elseif mod(attempts,10)==0 && accepted<p.runs
            fprintf('%s: %d/%d successes, %d faded, %d invalid (%d attempts)\n', ...
                label,accepted,p.runs,nFaded,nInvalid,attempts);
        end
        clear result
    end
    % Restore submission order for every per-run array, including the histories.
    assert(attempts==accepted+nFaded+nInvalid && attempts==submitted);
    [ids,order] = sort(successIDs(1:accepted));
    te_runs = te_runs(order);
    fs_runs = fs_runs(order);
    dt_used = dt_used(order);
    seed_runs = seed_runs(order);
    error_runs = error_runs(order);
    totals_runs = totals_runs(:,:,order);
    arrival_runs = arrival_runs(:,:,order);
    if p.keep_run_histories
        U_runs = U_runs(order);
    end
    if accepted==0
        fieldSum(:)=NaN;
    end
    meanResult = grid_result(tspan,fieldSum/max(accepted,1),p);
    clear fieldSum
    if accepted==0
        medianResult=meanResult;
        medianResult.U=[];
    elseif p.keep_run_histories
        Umedian = zeros(size(meanResult.U));
        blockSize = min(100000,max(1,floor(4e6/accepted)));
        for first = 1:blockSize:numel(Umedian)
            ix = first:min(first+blockSize-1,numel(Umedian));
            values = zeros(numel(ix),accepted);
            for k = 1:accepted
                values(:,k) = double(reshape(U_runs{k}(ix),[],1));
            end
            Umedian(ix) = median(values,2);
        end
        medianResult = grid_result(tspan,Umedian,p);
    else
        % Summarise daily population medians using the same t50 interpolation.
        aggregate = struct('nr',1,'nc',1,'Ncell',meanResult.Ntot);
        medianResult = grid_result(tspan,median(totals_runs,3),aggregate);
        medianResult.U = [];
        medianResult.arrival = median(arrival_runs,3,'omitnan');
    end
    ens=meanResult;                 % backward-compatible mean outputs
    ens.mean=meanResult;
    ens.median=medianResult;
    ens.U_runs=U_runs;              % successful histories only
    ens.n_runs=accepted;
    ens.n_attempts=attempts;
    ens.n_faded=nFaded;
    ens.faded_runs = false(accepted,1);
    ens.completed_runs = ended(ids);
    ens.n_completed = nnz(ens.completed_runs);
    ens.n_active = accepted-ens.n_completed;
    ens.n_requested=p.runs;
    ens.target_met=accepted==p.runs;
    ens.fade_fraction=p.fade_fraction;
    ens.attempt_log=table((1:attempts)',usedSeeds,statuses,elapsed,fractions, ...
        'VariableNames',{'Attempt','Seed','Outcome','Seconds','FinalFraction'});
    ens.attempt_seconds=sum(elapsed);
    ens.retained_seconds=elapsed(ids);
    ens.n_invalid=nInvalid;
    ens.faded_frac=nFaded/attempts;
    ens.success_fraction=accepted/attempts;
    ens.seed_runs=seed_runs;
    ens.te_runs=te_runs;
    ens.fs_runs=fs_runs;
    ens.dt_used=NaN;
    if accepted>0, ens.dt_used=dt_used(1); end
    ens.dt_runs=dt_used;
    ens.conservation_error_runs=error_runs;
    ens.totals_runs=totals_runs;
    ens.arrival_runs=arrival_runs;
    ens.success_definition='Valid and either active or at least 1% ever infected';
    if accepted==0
        empty=struct('totals',nan(numel(tspan),4),'ever_infected',nan(numel(tspan),1), ...
            'final_size',NaN,'time_to_50',NaN,'arrival',nan(p.nr,p.nc));
        ens.statistics.mean=empty;
        ens.statistics.median=empty;
        ens.statistics.n_reached_50=0;
        ens.statistics.n_arrived=zeros(p.nr,p.nc);
        ens.runtime=toc(ensembleTimer);
        return
    end
    ens.statistics.mean.totals=mean(totals_runs,3);
    ens.statistics.median.totals=median(totals_runs,3);
    ever_runs=(ens.Ntot-reshape(totals_runs(:,1,:),numel(tspan),accepted))/ens.Ntot;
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
    ens.runtime=toc(ensembleTimer);
end

function result = simulateAttempt(p,y0,tspan,solver,seed)
    started = tic;
    p.seed = seed;
    if isfield(p,'progressQueue')
        p.progressLabel = sprintf('%s seed %d',func2str(solver),seed);
        send(p.progressQueue,[p.progressLabel ' started']);
    end
    rhs = @(tt,yy) sefd_grid_rhs(tt,yy,p);
    [t,y,te,info] = solver(rhs,tspan,y0,p);
    % All four solvers use info.faded for the global inactive state.
    % S is non-increasing, so finalSize also gives the maximum ever infected.
    info.valid=info.valid && isfinite(info.finalSize) && info.finalSize>=0 && ...
        info.finalSize<=1+1e-10 && isfinite(info.conservation_error) && ...
        info.conservation_error<1e-6*sum(p.Ncell(:));
    result.earlyFade=info.valid && info.faded && info.finalSize<p.fade_fraction;
    result.info = info;
    result.te = te;
    if info.valid && ~result.earlyFade
        U = permute(reshape(y.',p.nr,p.nc,4,numel(t)),[4 3 1 2]);
        summary = grid_result(t,U,p);
        result.totals = summary.totals;
        result.arrival = summary.arrival;
        if p.store_single
            U = single(U);
        end
        result.U = U;
    end
    result.elapsed = toc(started);
    if isfield(p,'progressQueue')
        send(p.progressQueue,sprintf('%s finished in %.1f s',p.progressLabel,result.elapsed));
    end
end
