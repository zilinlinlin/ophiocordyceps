function res = run_stochastic_grid(p, E0grid, opt)
% RUN_STOCHASTIC_GRID  Stochastic counterpart of run_grid_scenario.m.
% Called directly, or from a location/river/ensemble loop.
% E0grid: nr x nc INTEGER initial exposed counts; all others begin in S.
% Example: E0=zeros(p.nr,p.nc); E0(p.kings_cross(1),p.kings_cross(2))=p.E0;
%          res=run_stochastic_grid(p,E0,struct('seed',7));
    if nargin < 3, opt = struct(); end
    res = stochastic_model(p,E0grid,'grid',opt);
end
