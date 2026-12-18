%% NUMERICAL_CHECKS  Verification that the solvers are accurate.
%  1. Single node: conservation, solver tolerance, final size vs theory
%  2. Grid: conservation, no negative values, solver tolerance
%  3. Grid with no movement (D_E = 0): infection must stay in the start cell,
%     and that cell must match the single-node theory on its own
%  Prints a PASS/FAIL table. Needs the optional p.reltol / p.abstol fields
%  in run_grid_scenario.m (see the note at the bottom of this file).
clear; clc; close all;

p = params_default();
E0grid = zeros(p.nr, p.nc);
E0grid(p.kings_cross(1), p.kings_cross(2)) = p.E0;
z_theory = fzero(@(z) z - (1 - exp(-p.R0 * z)), [1e-6 1]);
rows = {};

%% 1. Single node
[~, y1, te1] = solve_single(p, 1e-8,  1e-6,  p.tmax);
[~, ~,  te2] = solve_single(p, 1e-10, 1e-8,  p.tmax);
[~, y3]      = solve_single(p, 1e-10, 1e-8,  1000);    % long run: outbreak fully over
rows(end+1,:) = {'Single node: max |S+E+F+D - N| (people)', max(abs(sum(y1,2) - p.N)), 1e-3};
rows(end+1,:) = {'Single node: change in time to 50% with 100x stricter tolerance (days)', abs(te1 - te2), 0.01};
rows(end+1,:) = {'Single node: |final size - theory z = 1 - exp(-R0 z)|', abs((p.N - y3(end,1))/p.N - z_theory), 1e-3};

%% 2. Grid, normal settings
res  = run_grid_scenario(p, E0grid);
p2 = p;  p2.reltol = 1e-7;  p2.abstol = 1e-4;           % 10x stricter
res2 = run_grid_scenario(p2, E0grid);
rows(end+1,:) = {'Grid: max |total - N| (people)', res.conservation_error, 1e-3};
rows(end+1,:) = {'Grid: most negative value in any cell (people, magnitude)', max(0, -min(res.U(:))), 0.05};
rows(end+1,:) = {'Grid: change in time to 50% with 10x stricter tolerance (days)', abs(res.time_to_50 - res2.time_to_50), 0.01};
clear res2;

%% 3. Grid with no movement
p3 = p;  p3.DE = 0;  p3.tmax = 730;
res3 = run_grid_scenario(p3, E0grid);
S_end = squeeze(res3.U(end, 1, :, :));
infected = p.Ncell - S_end;
seed = p.kings_cross;
infected_seed = infected(seed(1), seed(2));
infected(seed(1), seed(2)) = 0;
rows(end+1,:) = {'No movement: people infected outside the start cell', max(abs(infected(:))), 1e-6};
rows(end+1,:) = {'No movement: |start-cell final size - theory|', abs(infected_seed / p.Ncell(seed(1), seed(2)) - z_theory), 1e-3};

%% Report
fprintf('%-75s %12s %10s %6s\n', 'Check', 'Value', 'Limit', '');
fprintf('%s\n', repmat('-', 1, 106));
for k = 1:size(rows, 1)
    pass = rows{k, 2} <= rows{k, 3};
    fprintf('%-75s %12.3g %10.3g %6s\n', rows{k, 1}, rows{k, 2}, rows{k, 3}, ...
            ternary(pass, 'PASS', 'FAIL'));
end
fprintf('\nTime to 50%% (grid, King''s Cross): %.4f days; final-size theory z = %.4f\n', ...
        res.time_to_50, z_theory);

%% Local functions
function [t, y, t50] = solve_single(p, rtol, atol, tmax)
    y0 = [p.N - p.E0; p.E0; 0; 0];
    opts = odeset('RelTol', rtol, 'AbsTol', atol, 'Events', @(t, y) half(t, y, p.N));
    [t, y, te] = ode45(@(t, y) sefd_rhs(t, y, p), 0:1:tmax, y0, opts);
    t50 = NaN;
    if ~isempty(te), t50 = te(1); end
end

function [value, isterminal, direction] = half(~, y, N)
    value = (N - y(1)) - 0.5 * N;
    isterminal = 0;
    direction  = 1;
end

function out = ternary(cond, a, b)
    if cond, out = a; else, out = b; end
end

% NOTE: in run_grid_scenario.m, replace the line
%     opts = odeset('RelTol', 1e-6, 'AbsTol', 1e-3, ...
% with
%     reltol = 1e-6;  abstol = 1e-3;
%     if isfield(p, 'reltol'), reltol = p.reltol; end
%     if isfield(p, 'abstol'), abstol = p.abstol; end
%     opts = odeset('RelTol', reltol, 'AbsTol', abstol, ...
% Nothing else changes; normal runs behave exactly as before.
