function [t, y, te, info] = gillespie_solver(odefun, tspan, y0, p)
% GILLESPIE_SOLVER Exact SSA on the SEFD grid, same interface as sde45.
%   Propensities come from sefd_grid_rhs; one event is chosen by gillespie_event.
    t = tspan(:); X = y0(:); nr = p.nr; nc = p.nc; n = nr*nc;
    assert(numel(t)>=2 && all(diff(t)>0), 'tspan must be increasing.');
    assert(numel(X)==4*n && all(isfinite(X)) && all(X>=0), 'Invalid initial state.');
    Ntot = sum(p.Ncell(:));
    guard = rng_guard(p.seed); %#ok<NASGU>
    nV = (nr-1)*nc; nH = nr*(nc-1);
    c = [0 cumsum([n n n nV nV nH nH])];
    maxEv = p.gillespie.max_events;

    y = zeros(numel(t), 4*n); y(1,:) = X.';
    te = NaN; tk = t(1); events = 0; valid = true;
    Ssum = sum(X(1:n)); active = sum(X(n+1:3*n));
    if (Ntot-Ssum)/Ntot >= 0.5, te = tk; end
    faded = active == 0;

    for out = 2:numel(t)
        while tk < t(out) && ~faded && valid
            [mu, a] = odefun(tk, X);
            if any(~isfinite(mu(:))), valid = false; break; end
            rate = [a.infection(:); a.progress(:); a.removal(:); ...
                    max((a.varianceV(:)+a.moveV(:))/2,0); max((a.varianceV(:)-a.moveV(:))/2,0); ...
                    max((a.varianceH(:)+a.moveH(:))/2,0); max((a.varianceH(:)-a.moveH(:))/2,0)];
            [K, tau] = gillespie_event(rate);
            if tk + tau >= t(out), tk = t(out); break; end   % next event is after this output time
            ch = find(K, 1);
            tk = tk + tau; events = events + 1;
            if events > maxEv
                error('gillespie_solver:tooManyEvents', ...
                    'More than %g events. Reduce p.gillespie.pop_scale.', maxEv);
            end
            if ch <= c(2)                       % S -> E
                k = ch - c(1);
                X(k) = X(k) - 1; X(n+k) = X(n+k) + 1;
                Ssum = Ssum - 1; active = active + 1;
            elseif ch <= c(3)                   % E -> F
                k = ch - c(2);
                X(n+k) = X(n+k) - 1; X(2*n+k) = X(2*n+k) + 1;
            elseif ch <= c(4)                   % F -> D
                k = ch - c(3);
                X(2*n+k) = X(2*n+k) - 1; X(3*n+k) = X(3*n+k) + 1;
                active = active - 1;
            else                                % one exposed person moves one cell
                k = ch - c(4);
                if k <= nV                      % down
                    [i,jj] = ind2sub([nr-1 nc], k);      from = i+(jj-1)*nr; to = from+1;
                elseif k <= 2*nV                % up
                    [i,jj] = ind2sub([nr-1 nc], k-nV);   to = i+(jj-1)*nr;   from = to+1;
                elseif k <= 2*nV+nH             % right
                    [i,jj] = ind2sub([nr nc-1], k-2*nV); from = i+(jj-1)*nr; to = from+nr;
                else                            % left
                    [i,jj] = ind2sub([nr nc-1], k-2*nV-nH); to = i+(jj-1)*nr; from = to+nr;
                end
                X(n+from) = X(n+from) - 1; X(n+to) = X(n+to) + 1;
            end
            if isnan(te) && (Ntot-Ssum)/Ntot >= 0.5, te = tk; end
            faded = (active==0 || active<p.extinct_thresh);
        end
        y(out,:) = X.';
        if ~valid, y(out:end,:) = NaN; break; end
    end
    info.finalSize = (Ntot - sum(X(1:n)))/Ntot;
    info.peak = max(sum(y(:,n+1:3*n),2))/Ntot;
    info.faded = faded; info.valid = valid;
    info.dt_used = NaN; info.nSteps = events;
    info.conservation_error = max(abs(sum(y,2) - Ntot));
end