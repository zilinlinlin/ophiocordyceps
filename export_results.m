%% EXPORT_RESULTS  Save a small file of the deterministic results.
%  For Person C (statistics) and Stefanos (stochastic comparison).
%  Saves ode_results.mat (well under 1 MB), containing:
%    ode_single, ode_kings_cross, ode_morden - each with
%      .t (days), .totals (time x 4: S E F D), .ever_infected,
%      .time_to_50, .final_size, .peak_E, .peak_E_day, .peak_F, .peak_F_day
%      (grid runs also have .arrival: first day each cell reaches 1% infected)
%    params - every scalar parameter used
clear; clc;

p = params_default();

%% Single node
t = (0:1:p.tmax)';
y0 = [p.N - p.E0; p.E0; 0; 0];
opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-6, 'Events', @(t, y) half(t, y, p.N));
[t, y, te] = ode45(@(t, y) sefd_rhs(t, y, p), t, y0, opts);
ode_single = summarise(t, y, p.N, te);

%% Grid: King's Cross and Morden
ode_kings_cross = run_and_summarise(p, p.kings_cross);
ode_morden      = run_and_summarise(p, p.morden);

%% Scalar parameters only (no big grids)
params = struct();
fn = fieldnames(p);
for k = 1:numel(fn)
    v = p.(fn{k});
    if isnumeric(v) && isscalar(v), params.(fn{k}) = v; end
end
params.kings_cross = p.kings_cross;
params.morden      = p.morden;

save('ode_results.mat', 'ode_single', 'ode_kings_cross', 'ode_morden', 'params');

fprintf('%-14s %12s %11s %16s %16s\n', '', 'time to 50%', 'final size', 'peak E (day)', 'peak F (day)');
show('Single node',   ode_single);
show('King''s Cross', ode_kings_cross);
show('Morden',        ode_morden);
fprintf('Saved ode_results.mat\n');

%% Local functions
function out = run_and_summarise(p, cell_rc)
    E0grid = zeros(p.nr, p.nc);
    E0grid(cell_rc(1), cell_rc(2)) = p.E0;
    res = run_grid_scenario(p, E0grid);
    out = summarise(res.t, res.totals, res.Ntot, res.time_to_50);
    out.arrival = res.arrival;
end

function out = summarise(t, totals, N, t50)
    out.t = t;
    out.totals = totals;
    out.ever_infected = (N - totals(:, 1)) / N;
    out.time_to_50 = NaN;
    if ~isempty(t50) && ~isnan(t50(1)), out.time_to_50 = t50(1); end
    out.final_size = out.ever_infected(end);
    [out.peak_E, i] = max(totals(:, 2));  out.peak_E_day = t(i);
    [out.peak_F, i] = max(totals(:, 3));  out.peak_F_day = t(i);
end

function show(name, r)
    fprintf('%-14s %12.1f %11.4f %9.0f (%4.0f) %9.0f (%4.0f)\n', name, r.time_to_50, ...
            r.final_size, r.peak_E, r.peak_E_day, r.peak_F, r.peak_F_day);
end

function [value, isterminal, direction] = half(~, y, N)
    value = (N - y(1)) - 0.5 * N;
    isterminal = 0;
    direction  = 1;
end
