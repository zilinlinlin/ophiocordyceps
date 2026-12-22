function sweep=corpse_removal_experiment(methods,runs)
% Well-mixed 61-point sweep. Pass 'all',12 for 12 valid trials per method.
    if nargin<1, methods='ode'; end
    if nargin<2, runs=1; end
    report=run_report_scenarios('removal',methods,runs);
    sweep=report.removal;
end
