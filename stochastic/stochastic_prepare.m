function [m, X] = stochastic_prepare(p, E0, mode)
% STOCHASTIC_PREPARE  Validate inputs and build fixed rates and neighbours once.
% Called by stochastic_model. Does not run the simulation or draw randomness.
% X is [number of cells x 4], with columns [S E F D]. Counts stay integers.
% m.N is the INITIAL population, retained as the ODE's transmission denominator.
% m.dest(i,d) and m.move_rate(i,d) describe a directed E jump from cell i.
% Directions d=1,2,3,4 mean north, south, west, east. A blocked rate is zero.
    for name = {'beta','sigma','delta','removal'}
        validateattributes(p.(name{1}), {'numeric'}, ...
            {'scalar','real','finite','nonnegative'});
    end
    validateattributes(p.tmax, {'numeric'}, {'scalar','real','finite','nonnegative'});
    m.beta = p.beta; m.sigma = p.sigma;
    m.gamma = p.delta + p.removal;  % total rate at which F stops emitting spores
    m.mode = validatestring(mode, {'single','grid'});
    if strcmp(m.mode, 'single')
        validateattributes(p.N, {'numeric'}, ...
            {'scalar','real','finite','integer','positive','<=',flintmax});
        m.nr = 1; m.nc = 1; m.N = double(p.N);
        mask = true; Kv = zeros(0,1); Kh = zeros(1,0); diffusion = 0;
    else
        validateattributes(p.Ncell, {'numeric'}, ...
            {'2d','real','finite','integer','nonnegative'});
        [m.nr,m.nc] = size(p.Ncell);
        assert(p.nr == m.nr && p.nc == m.nc, 'Grid dimensions disagree with p.Ncell.');
        assert(isequal(size(p.open),size(p.Ncell)), 'p.open has wrong size.');
        validateattributes(p.open, {'numeric','logical'}, {'binary'});
        assert(isequal(size(p.riverV),[m.nr-1,m.nc]), 'riverV has wrong size.');
        assert(isequal(size(p.riverH),[m.nr,m.nc-1]), 'riverH has wrong size.');
        validateattributes(p.riverV, {'numeric','logical'}, {'binary'});
        validateattributes(p.riverH, {'numeric','logical'}, {'binary'});
        validateattributes(p.dx, {'numeric'}, {'scalar','real','finite','positive'});
        validateattributes(p.DE, {'numeric'}, {'scalar','real','finite','nonnegative'});
        validateattributes(p.river_perm, {'numeric'}, {'scalar','real','finite','>=',0,'<=',1});
        mask = logical(p.open);
        N = double(p.Ncell); N(~mask) = 0; m.N = N(:);
        Kv = double(mask(1:end-1,:) & mask(2:end,:));
        Kh = double(mask(:,1:end-1) & mask(:,2:end));
        Kv(logical(p.riverV)) = Kv(logical(p.riverV))*p.river_perm;
        Kh(logical(p.riverH)) = Kh(logical(p.riverH))*p.river_perm;
        diffusion = p.DE / p.dx^2;
    end
    m.n = numel(m.N); m.Ntot = sum(m.N);
    assert(m.Ntot > 0 && m.Ntot <= flintmax, 'Total population must be in (0, flintmax].');
    assert(isequal(size(E0),[m.nr,m.nc]), 'E0 must have the population grid size.');
    validateattributes(E0, {'numeric'}, {'real','finite','integer','nonnegative'});
    assert(all(E0(:) <= m.N), 'Seed exceeds the initial population or occupies a closed/empty cell.');
    X = [m.N-double(E0(:)), double(E0(:)), zeros(m.n,2)];
    m.denom = max(m.N,1); % reproduces the deterministic max(Ncell,1) convention
    m.dest = repmat((1:m.n)',1,4); m.move_rate = zeros(m.n,4);
    ids = reshape(1:m.n,m.nr,m.nc); % MATLAB column-major cell numbering
    upper = ids(1:end-1,:); lower = ids(2:end,:);
    left = ids(:,1:end-1); right = ids(:,2:end);
    m.dest(lower(:),1) = upper(:); m.move_rate(lower(:),1) = diffusion*Kv(:);
    m.dest(upper(:),2) = lower(:); m.move_rate(upper(:),2) = diffusion*Kv(:);
    m.dest(right(:),3) = left(:); m.move_rate(right(:),3) = diffusion*Kh(:);
    m.dest(left(:),4) = right(:); m.move_rate(left(:),4) = diffusion*Kh(:);
    m.E_rate = m.sigma + sum(m.move_rate,2); % competing progression + movement
end
