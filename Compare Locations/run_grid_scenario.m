function res = run_grid_scenario(p, E0grid)
% RUN_GRID_SCENARIO Deterministic grid model; shared output format with SDE.
    [p,y0,tspan] = grid_initial_state(p,E0grid);
    n = p.nr*p.nc;
    Ntot = sum(p.Ncell(:));
    opts = odeset('RelTol',1e-6,'AbsTol',1e-3, ...
        'Events', @(t,y) half_event(t,y,n,Ntot));
    sol = ode45(@(t,y) sefd_grid_rhs(t,y,p),[tspan(1) tspan(end)],y0,opts);
    t = tspan;
    y = deval(sol,t).';
    te = sol.xe;
    U = permute(reshape(y.',p.nr,p.nc,4,numel(t)),[4 3 1 2]);
    res = grid_result(t,U,p);
    % Retain ode45's event accuracy rather than using daily interpolation.
    if ~isempty(te), res.time_to_50=te(1); end
end

function [value,isterminal,direction] = half_event(~,y,n,Ntot)
    value = Ntot-sum(y(1:n))-0.5*Ntot;
    isterminal = 0;
    direction = 1;
end
