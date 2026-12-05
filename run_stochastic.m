%% RUN_STOCHASTIC  Start here: single-node ensemble compared with the ODE.
% Uses original params_default, wells_riley_beta and sefd_rhs.
% Calls stochastic_ensemble -> stochastic_model -> preparation + SSA/leaps.
% The first example is modest; raise n_runs for more precise probabilities.
p = params_default();
opt = struct('method','hybrid','seed',1001,'output_dt',1);
ens = stochastic_ensemble(p,p.E0,'single',20,opt);
y0 = [p.N-p.E0;p.E0;0;0];
[t,y] = ode45(@(t,y) sefd_rhs(t,y,p),ens.t,y0, ...
    odeset('RelTol',1e-8,'AbsTol',1e-6));
det = struct('t',t,'ever_infected',(p.N-y(:,1))/p.N);
plot_stochastic(ens,det);
fprintf('Reached 50%% by day %.1f: %.1f%% of runs\n', ...
    p.tmax,100*ens.probability_reach_50_by_tmax);
hit = ens.time_to_50(~isnan(ens.time_to_50));
if ~isempty(hit), fprintf('Median crossing day among runs reaching 50%%: %.1f\n',median(hit)); end

%% Optional spatial example (uncomment to run; can take substantially longer)
% E0grid = zeros(p.nr,p.nc);
% E0grid(p.kings_cross(1),p.kings_cross(2)) = p.E0;
% grid_opt = struct('seed',2001,'store_grid',true);
% grid_res = run_stochastic_grid(p,E0grid,grid_opt);
% grid_ens = stochastic_ensemble(p,E0grid,'grid',20,opt);
% ode_res = run_grid_scenario(p,E0grid);
% plot_stochastic(grid_ens,ode_res);
