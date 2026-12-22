function sweep=river_experiment(methods,runs)
% The default follows the original script's stochastic method list.
% river_experiment('ode') runs just the eight deterministic cases.
    if nargin<1, methods='all'; end
    if nargin<2, runs=1; end
    report=run_report_scenarios('river',methods,runs);
    sweep=report.river;
end
