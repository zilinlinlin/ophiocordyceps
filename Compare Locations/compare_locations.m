%% COMPARE_LOCATIONS  King's Cross vs Morden: ODE + Gillespie, Poisson, binomial, SDE.
%  Same model, same parameters, same seed size - only the start cell changes.
clear; clc; close all;

% Start the pool outside the timed region. Reuse an existing process pool.
pool = gcp('nocreate');
if isempty(pool)
    pool = parpool('Processes',6);
elseif isa(pool,'parallel.ThreadPool')
    error('Use a Processes pool for worker profiling. Close the thread pool first.');
elseif pool.NumWorkers ~= 6
    warning('Reusing the existing pool of %d workers. Up to six will run attempts.',pool.NumWorkers);
end
profile clear;

rng(1)
p = params_default();
p.ensemble_workers = min(6,pool.NumWorkers);
if p.runs < 6
    warning('p.runs is %d. Set p.runs >= 6 in params_default.m to exercise six workers.',p.runs);
end
fprintf('River permeability: %.2f\n', p.river_perm);

scen(1).name  = 'King''s Cross';
scen(1).seed  = p.kings_cross;
scen(1).apply = @(q) seed_at(q, p.kings_cross);
scen(2).name  = 'Morden';
scen(2).seed  = p.morden;
scen(2).apply = @(q) seed_at(q, p.morden);

% Client profiling includes saving and plotting. Worker profiling covers the simulations.
mpiprofile on;
profile on;
try
    start = tic;
    all_res = run_scenarios(p, scen);
    simulationSeconds = toc(start);
    mpiprofile off;
    save('grid_results.mat', 'p', 'all_res', '-v7.3');
    plot_model_comparison(all_res, p, [40 80 120 160]);
    stop = toc(start);
catch failure
    profile off;
    mpiprofile off;
    rethrow(failure);
end
profile off;
fprintf('Simulation wall time = %.2f s. Including save and plots = %.2f s.\n', ...
    simulationSeconds,stop);

profData = profile('info');
workerData = mpiprofile('info');
save('profiler_results.mat','profData');
save('worker_profiler_results.mat','workerData','simulationSeconds','-v7.3');
profsave(profData,'profiler_report');

T = sortrows(struct2table(profData.FunctionTable),'TotalTime','descend');
disp('MATLAB client');
disp(T(:,{'FunctionName','NumCalls','TotalTime'}));

workerTimes = summariseWorkers(workerData);
writetable(workerTimes,'worker_function_times.csv');
disp('Worker timings in seconds, including time in called functions');
disp(workerTimes(:,1:end-1));
profile viewer;
mpiprofile('viewer',workerData);
