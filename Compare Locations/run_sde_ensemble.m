function ens = run_sde_ensemble(p, E0grid, solver)
% RUN_SDE_ENSEMBLE Collect exactly p.runs valid, non-faded realisations.
% Failed histories are discarded immediately. A finite p.max_attempts errors
% rather than returning an incomplete ensemble; Inf allows unlimited retries.
% ens's original fields describe the mean field, for existing plotting code.
% The default compact mode keeps daily totals and the mean grid.
% Set p.keep_run_histories=true for per-run fields and their cellwise median.
% Set p.ensemble_workers=1 to profile solver calls on the MATLAB client.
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
            error('run_sde_ensemble:maxAttempts', ...
                'Only %d/%d successful runs in %d attempts (%d faded, %d invalid).', ...
                accepted,p.runs,attempts,nFaded,nInvalid);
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
        if ~result.info.valid
            nInvalid = nInvalid+1;
            outcome = 'INVALID';
        elseif result.info.faded
            nFaded = nFaded+1;
            outcome = 'faded';
        else
            accepted = accepted+1;
            outcome = 'SUCCESS';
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
    [~,order] = sort(successIDs);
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
    meanResult = grid_result(tspan,fieldSum/accepted,p);
    clear fieldSum
    if p.keep_run_histories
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

function result = simulateAttempt(p,y0,tspan,solver,seed)
    started = tic;
    p.seed = seed;
    if isfield(p,'progressQueue')
        p.progressLabel = sprintf('%s seed %d',func2str(solver),seed);
        send(p.progressQueue,[p.progressLabel ' started']);
    end
    rhs = @(tt,yy) sefd_grid_rhs(tt,yy,p);
    [t,y,te,info] = solver(rhs,tspan,y0,p);
    result.info = info;
    result.te = te;
    if info.valid && ~info.faded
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
