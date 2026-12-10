%% COMPARE_LOCATIONS  River-permeability sweep at King's Cross and Morden.
%  For each permeability: ODE + Gillespie, Poisson, binomial, SDE.
%  Only river_perm changes between sweep points.
clear; clc; close all;
start = tic;
rng(1)
p = params_default();

perm_vals = [1 0.2 0.05 0];     % 1 = like land, 0 = all bridges closed

scen(1).name  = 'King''s Cross';
scen(1).seed  = p.kings_cross;
scen(1).apply = @(q) seed_at(q, p.kings_cross);
scen(2).name  = 'Morden';
scen(2).seed  = p.morden;
scen(2).apply = @(q) seed_at(q, p.morden);

sweep.perm_vals = perm_vals;
sweep.names     = {scen.name};
sweep.res       = cell(numel(perm_vals), 1);   % each entry is an all_res struct array

for k = 1:numel(perm_vals)
    pk = p;
    pk.river_perm = perm_vals(k);
    fprintf('\n===== river permeability %.2f =====\n', pk.river_perm);
    try
        sweep.res{k} = run_scenarios(pk, scen);   % optional 3rd arg, e.g. {'poisson','sde'}
    catch err
        warning('sweep:failed', 'river_perm=%.2f: %s', perm_vals(k), err.message);
    end
end

save('river_sweep_results.mat', 'p', 'sweep', '-v7.3');
plot_river_sweep(sweep, p);          % optional 3rd arg: which permeability to show in the curve plot

stop = toc(start);
fprintf('Total simulation time = %.2f', stop)

%% Local functions
function [q, E0grid] = seed_at(q, rc)
    E0grid = zeros(q.nr, q.nc);
    E0grid(rc(1), rc(2)) = q.E0;
end