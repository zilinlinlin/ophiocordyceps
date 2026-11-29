function res = stochastic_model(p, E0, mode, opt)
% STOCHASTIC_MODEL  Shared simulator for the single-node and spatial models.
% Called by run_stochastic_single and run_stochastic_grid; users normally use
% those wrappers. Physical parameters p are shared with the existing ODEs.
% E0 is scalar for 'single', or nr x nc for 'grid'. opt controls numerics.
% Outputs mirror run_grid_scenario: t, U, totals, Ntot, ever_infected,
% time_to_50, final_size, arrival, conservation_error. U=[] unless requested.
% Added fields: final_state, extinct, extinction_time, method, options, stats,
% time_to_50_resolution. final_size means size AT p.tmax, not necessarily infinity.
    if nargin < 4, opt = struct(); end
    opt = stochastic_options(opt);
    [m,X] = stochastic_prepare(p,E0,mode);
    if ~strcmp(opt.method,'ssa')
        assert(exist('binornd','file') ~= 0, ...
            'Binomial/hybrid mode needs Statistics and Machine Learning Toolbox; use method=ssa for small cases.');
    end
    previous_rng = rng; restore_rng = onCleanup(@() rng(previous_rng)); %#ok<NASGU>
    rng(opt.seed,'twister');
    times = (0:opt.output_dt:p.tmax)';
    if times(end) < p.tmax, times(end+1) = p.tmax; end
    T = numel(times); totals = zeros(T,4);
    U = [];
    if opt.store_grid, U = zeros(T,4,m.nr,m.nc); end
    arrival = nan(m.n,1); time_to_50 = NaN; resolution = NaN;
    extinct_time = NaN; t = 0; max_error = 0;
    stats = struct('ssa_events',0,'binomial_steps',0);
    initial_arrivals = m.N > 0 & (m.N-X(:,1)) >= .01*m.N;
    arrival(initial_arrivals) = 0;
    if sum(m.N-X(:,1)) >= .5*m.Ntot, time_to_50 = 0; resolution = 0; end
    if sum(X(:,2)+X(:,3)) == 0, extinct_time = 0; end
    for output = 1:T
        target = times(output);
        while t < target
            active_count = sum(X(:,2)+X(:,3));
            if active_count == 0
                if isnan(extinct_time), extinct_time = t; end
                t = target; break;
            end
            before = t;
            use_ssa = strcmp(opt.method,'ssa') || ...
                (strcmp(opt.method,'hybrid') && active_count <= opt.ssa_threshold);
            if use_ssa
                [X,h,fired] = stochastic_ssa_step(X,m,target-t);
                stats.ssa_events = stats.ssa_events + fired;
            else
                % Bound probability of an event for each source individual.
                % This bounds hazards, not the global numerical error.
                infection_hazard = m.beta .* X(:,3) ./ m.denom;
                infection_hazard(X(:,1)==0) = 0;
                exposed_hazard = m.E_rate; exposed_hazard(X(:,2)==0) = 0;
                finish_hazard = m.gamma * double(any(X(:,3)>0));
                largest_hazard = max([infection_hazard; exposed_hazard; finish_hazard]);
                h = min([opt.max_dt, target-t, ...
                    -log1p(-opt.max_event_probability)/max(largest_hazard,realmin)]);
                X = stochastic_step(X,m,h);
                stats.binomial_steps = stats.binomial_steps+1;
            end
            t = min(target,t+h);
            assert(t > before, 'Time step below floating-point resolution.');
            assert(all(X(:)>=0) && all(X(:)==fix(X(:))), 'Invalid population counts.');
            max_error = max(max_error,abs(sum(X(:))-m.Ntot));
            newly_arrived = isnan(arrival) & m.N>0 & (m.N-X(:,1)) >= .01*m.N;
            arrival(newly_arrived) = t;
            if isnan(time_to_50) && sum(m.N-X(:,1)) >= .5*m.Ntot
                time_to_50 = t;
                if use_ssa, resolution = 0; else, resolution = h; end
            end
            if sum(X(:,2)+X(:,3)) == 0 && isnan(extinct_time), extinct_time = t; end
        end
        totals(output,:) = sum(X,1);
        if opt.store_grid
            U(output,:,:,:) = reshape(X.',1,4,m.nr,m.nc);
        end
    end
    res.t = times; res.U = U; res.totals = totals; res.Ntot = m.Ntot;
    res.time_to_50 = time_to_50;
    res.ever_infected = (m.Ntot-totals(:,1))/m.Ntot;
    res.final_size = res.ever_infected(end);
    res.arrival = reshape(arrival,m.nr,m.nc);
    res.conservation_error = max_error;
    res.final_state = permute(reshape(X,m.nr,m.nc,4),[3 1 2]);
    res.extinct = sum(X(:,2)+X(:,3)) == 0;
    res.extinction_time = extinct_time;
    res.time_to_50_resolution = resolution;
    res.method = opt.method; res.options = opt; res.stats = stats;
end
