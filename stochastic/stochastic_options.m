function opt = stochastic_options(opt)
% STOCHASTIC_OPTIONS  Defaults shared by single-node and grid simulations.
% Called by stochastic_model. Supply only fields you want to change.
% Numerical controls are kept separate from the physical parameters p.
    if nargin == 0, opt = struct(); end
    defaults = struct('method', 'hybrid', 'max_dt', 0.25, ...
        'max_event_probability', 0.2, 'ssa_threshold', 100, ...
        'output_dt', 1, 'store_grid', false, 'seed', 1);
    names = fieldnames(opt);
    for k = 1:numel(names)
        assert(isfield(defaults, names{k}), 'Unknown option: %s', names{k});
    end
    names = fieldnames(defaults);
    for k = 1:numel(names)
        if ~isfield(opt, names{k}), opt.(names{k}) = defaults.(names{k}); end
    end
    opt.method = validatestring(opt.method, {'hybrid','binomial','ssa'});
    validateattributes(opt.max_dt, {'numeric'}, {'scalar','real','finite','positive'});
    validateattributes(opt.max_event_probability, {'numeric'}, ...
        {'scalar','real','finite','>',0,'<',1});
    validateattributes(opt.ssa_threshold, {'numeric'}, ...
        {'scalar','real','finite','integer','nonnegative'});
    validateattributes(opt.output_dt, {'numeric'}, {'scalar','real','finite','positive'});
    validateattributes(opt.seed, {'numeric'}, ...
        {'scalar','real','finite','integer','>=',0,'<=',2^32-1});
    validateattributes(opt.store_grid, {'logical','numeric'}, {'scalar','binary'});
end
