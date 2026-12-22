%% COMPARE_LOCATIONS  King's Cross vs Morden: ODE + Gillespie, Poisson, binomial, SDE.
%  Same model, same parameters, same seed size - only the start cell changes.
clear; clc; close all;
rng(1)
p = params_default();
fprintf('River permeability: %.2f\n', p.river_perm);

scen(1).name  = 'King''s Cross';
scen(1).seed  = p.kings_cross;
scen(1).apply = @(q) seed_at(q, p.kings_cross);
scen(2).name  = 'Morden';
scen(2).seed  = p.morden;
scen(2).apply = @(q) seed_at(q, p.morden);

all_res = run_scenarios(p, scen);          % optional 3rd arg, e.g. {'poisson','sde'}
save('grid_results.mat', 'p', 'all_res', '-v7.3');
plot_model_comparison(all_res, p, [40 80 120 160]);

%% Local functions
function [q, E0grid] = seed_at(q, rc)
    E0grid = zeros(q.nr, q.nc);
    E0grid(rc(1), rc(2)) = q.E0;
end
