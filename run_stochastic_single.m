function res = run_stochastic_single(p, opt)
% RUN_STOCHASTIC_SINGLE  Stochastic counterpart of run_single_node.m.
% Called by run_stochastic.m, tests, or directly by the user.
% Example: p=params_default(); res=run_stochastic_single(p,struct('seed',7));
% Unlike the original script, returns res without clearing your workspace.
    if nargin < 2, opt = struct(); end
    res = stochastic_model(p,p.E0,'single',opt);
end
