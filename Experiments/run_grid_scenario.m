function res = run_grid_scenario(p,E0grid,study)
% RUN_GRID_SCENARIO  ODE reference model with the stochastic result fields.
% The two-argument call returns daily results, as in export_results.m.
    if nargin < 3, study = ''; end
    [p,y0,tspan] = grid_initial_state(p,E0grid);
    nr = p.nr; nc = p.nc; n = nr*nc;
    Ntot = sum(p.Ncell(:));
    if n == 1
        p.N = Ntot;
        rhs = @(t,y) sefd_rhs(t,y,p);
        reltol = 1e-8; abstol = 1e-6;
        if strcmp(study,'baseline')
            tspan = 0:0.1:p.tmax;    % run_single_node and plot_compartments
        end
    else
        rhs = @(t,y) sefd_grid_rhs(t,y,p);
        reltol = 1e-6; abstol = 1e-3;
    end
    if isfield(p,'reltol'), reltol = p.reltol; end
    if isfield(p,'abstol'), abstol = p.abstol; end
    opts = odeset('RelTol',reltol,'AbsTol',abstol, ...
        'Events',@(t,y) half_event(t,y,n,Ntot));

    if n == 1 && strcmp(study,'removal')
        % Match removal_sweep's two-endpoint integration. Also retain the
        % daily samples required for the report and its day-500 checks.
        sol = ode45(rhs,[0 p.tmax],y0,opts);
        t = tspan(:);
        y = deval(sol,t).';
        te = [];
        if isfield(sol,'xe'), te = sol.xe; end
    else
        [t,y,te] = ode45(rhs,tspan,y0,opts);
    end

    T = numel(t);
    U = reshape(y.',nr,nc,4,T);
    res.t = t(:);
    res.U = permute(U,[4 3 1 2]);
    res.totals = reshape(sum(sum(U,1),2),4,T).';
    res.yd = res.totals.';
    res.Ntot = Ntot;
    res.time_to_50 = NaN;
    if ~isempty(te), res.time_to_50 = te(1); end
    res.ever_infected = (Ntot-res.totals(:,1))/Ntot;
    res.final_size = res.ever_infected(end);
    res.conservation_error = max(abs(sum(res.totals,2)-Ntot));

    % Preserve both spatial dimensions even for one row or a single node.
    S = reshape(U(:,:,1,:),n,T);
    N = p.Ncell(:);
    [hit,first] = max((N-S)./max(N,1) >= 0.01,[],2);
    valid = logical(hit) & N > 0;
    res.arrival = nan(nr,nc);
    res.arrival(valid) = res.t(first(valid));
end

function [value,isterminal,direction] = half_event(~,y,n,Ntot)
    value = (Ntot-sum(y(1:n)))-0.5*Ntot;
    isterminal = 0;
    direction = 1;
end
