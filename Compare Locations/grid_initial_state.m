function [p, y0, tspan] = grid_initial_state(p, E0grid)
% GRID_INITIAL_STATE Identical grid setup and validation for both solvers.
    assert(isequal(size(p.Ncell), [p.nr p.nc]) && ...
        isequal(size(p.open), [p.nr p.nc]), 'Grid dimensions do not match.');
    assert(all(isfinite(p.Ncell(:))) && all(p.Ncell(:)>=0), ...
        'Population must be finite and nonnegative.');
    assert(isequal(size(E0grid), [p.nr p.nc]) && ...
        all(isfinite(E0grid(:))) && all(E0grid(:)>=0), 'Invalid E0grid.');
    p.Ncell(~p.open) = 0;
    assert(all(E0grid(:)<=p.Ncell(:)), 'E0grid exceeds the cell population.');
    assert(sum(p.Ncell(:))>0, 'Total population must be positive.');
    assert(isscalar(p.tmax) && isfinite(p.tmax) && p.tmax>0, ...
        'p.tmax must be finite and positive.');
    assert(p.dx>0 && isfinite(p.dx) && ...
        all(isfinite([p.DE p.beta p.sigma p.delta p.removal p.river_perm])) && ...
        all([p.DE p.beta p.sigma p.delta p.removal p.river_perm]>=0) && ...
        p.river_perm<=1, 'Invalid model rates, spacing or river permeability.');
    p.Kv = double(p.open(1:end-1,:) & p.open(2:end,:));
    p.Kh = double(p.open(:,1:end-1) & p.open(:,2:end));
    p.Kv(p.riverV) = p.Kv(p.riverV)*p.river_perm;
    p.Kh(p.riverH) = p.Kh(p.riverH)*p.river_perm;
    S0 = p.Ncell-E0grid;
    y0 = [S0(:); E0grid(:); zeros(2*p.nr*p.nc,1)];
    tspan = (0:1:p.tmax).';
    if tspan(end)<p.tmax, tspan(end+1,1)=p.tmax; end
end
