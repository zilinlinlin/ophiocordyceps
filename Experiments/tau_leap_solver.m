function [t, y, te, info] = tau_leap_solver(odefun, tspan, y0, p, method)
% TAU_LEAP_SOLVER Fixed-step tau-leap for the SEFD grid, same interface as sde45.
%   method = 'poisson' or 'binomial'. All rates come from sefd_grid_rhs.
%   Integer counts throughout; donor limits keep positivity and conservation.
    t = tspan(:); X = y0(:); nr = p.nr; nc = p.nc; n = nr*nc;
    assert(numel(t)>=2 && all(diff(t)>0), 'tspan must be increasing.');
    assert(numel(X)==4*n && all(isfinite(X)) && all(X>=0), 'Invalid initial state.');
    assert(isscalar(p.dt) && isfinite(p.dt) && p.dt>0, 'Invalid p.dt.');
    Ntot = sum(p.Ncell(:));
    rateMax = max([p.beta, p.sigma+4*p.DE/p.dx^2, p.delta+p.removal]);
    dt = min(p.dt, 0.9/max(rateMax, eps));
    guard = rng_guard(p.seed); %#ok<NASGU>

    nV = (nr-1)*nc; nH = nr*(nc-1);
    c = [0 cumsum([n n n nV nV nH nH])];     % channel blocks in the rate vector

    y = zeros(numel(t), 4*n); y(1,:) = X.';
    te = NaN; tk = t(1); steps = 0; valid = true;
    frac0 = (Ntot - sum(X(1:n)))/Ntot;
    if frac0 >= 0.5, te = tk; end
    faded = sum(X(n+1:3*n)) == 0;

    for out = 2:numel(t)
        if ~faded && valid && isfield(p,'progressQueue') && mod(out-2,25)==0 && out>2
            send(p.progressQueue,sprintf('%s reached day %g',p.progressLabel,t(out-1)));
        end
        while tk < t(out) && ~faded && valid
            step = min(dt, t(out)-tk);
            [mu, a] = odefun(tk, X);
            if any(~isfinite(mu(:))), valid = false; break; end
            U = reshape(X, nr, nc, 4);
            S = U(:,:,1); E = U(:,:,2); F = U(:,:,3); D = U(:,:,4);

            % Propensity of every channel (directed movement flows from RHS variance/drift)
            rate = [a.infection(:); a.progress(:); a.removal(:); ...
                    max((a.varianceV(:)+a.moveV(:))/2,0); max((a.varianceV(:)-a.moveV(:))/2,0); ...
                    max((a.varianceH(:)+a.moveH(:))/2,0); max((a.varianceH(:)-a.moveH(:))/2,0)];
            K = zeros(size(rate));
            idx = find(rate > 0);
            switch method
                case 'poisson'
                    K(idx) = poisson_events(rate(idx), step);
                case 'binomial'
                    pool = [S(:); E(:); F(:); reshape(E(1:end-1,:),[],1); reshape(E(2:end,:),[],1); ...
                            reshape(E(:,1:end-1),[],1); reshape(E(:,2:end),[],1)];
                    K(idx) = binomial_events(pool(idx), rate(idx)./max(pool(idx),1), step, p.binomial.approx_var);
                otherwise
                    error('tau_leap_solver:method', 'Unknown method "%s".', method);
            end
            infection = reshape(K(c(1)+1:c(2)), nr, nc);
            progress  = reshape(K(c(2)+1:c(3)), nr, nc);
            removal   = reshape(K(c(3)+1:c(4)), nr, nc);
            infection = min(infection, S);
            removal   = min(removal, F);

            if n==1
                progress = min(progress,E);
                E = E-progress+infection;
            else
                dnV = reshape(K(c(4)+1:c(5)), nr-1, nc);   % top -> bottom
                upV = reshape(K(c(5)+1:c(6)), nr-1, nc);   % bottom -> top
                dnH = reshape(K(c(6)+1:c(7)), nr, nc-1);   % left -> right
                upH = reshape(K(c(7)+1:c(8)), nr, nc-1);   % right -> left

                % E's exits (progression + 4 moves) share one budget; scale down and floor
                outg = progress;
                outg(1:end-1,:) = outg(1:end-1,:) + dnV;
                outg(2:end,:)   = outg(2:end,:)   + upV;
                outg(:,1:end-1) = outg(:,1:end-1) + dnH;
                outg(:,2:end)   = outg(:,2:end)   + upH;
                f = ones(nr, nc); lim = outg > E; f(lim) = E(lim)./outg(lim);
                progress = floor(progress.*f);
                dnV = floor(dnV.*f(1:end-1,:)); upV = floor(upV.*f(2:end,:));
                dnH = floor(dnH.*f(:,1:end-1)); upH = floor(upH.*f(:,2:end));

                E = E - progress + infection;
                E(1:end-1,:) = E(1:end-1,:) - dnV + upV;
                E(2:end,:)   = E(2:end,:)   + dnV - upV;
                E(:,1:end-1) = E(:,1:end-1) - dnH + upH;
                E(:,2:end)   = E(:,2:end)   + dnH - upH;
            end
            S = S - infection; F = F + progress - removal; D = D + removal;
            X = [S(:); E(:); F(:); D(:)];
            valid = all(isfinite(X));
            steps = steps + 1;

            frac1 = (Ntot - sum(S(:)))/Ntot;
            if isnan(te) && frac1 >= 0.5
                te = tk + step*(0.5-frac0)/(frac1-frac0);
            end
            tk = tk + step; frac0 = frac1;
            active = sum(E(:)+F(:));
            faded = (active==0 || active<p.extinct_thresh);
        end
        y(out,:) = X.';
        if p.verbose && ~isfield(p,'progressQueue') && mod(out-1, 50) == 0
            fprintf('    [%s, seed %d] day %d | E+F = %d\n', method, p.seed, t(out), sum(X(n+1:3*n)));
        end
        if ~valid, y(out:end,:) = NaN; break; end
    end
    info.finalSize = (Ntot - sum(X(1:n)))/Ntot;
    info.peak = max(sum(y(:,n+1:3*n),2))/Ntot;
    info.faded = faded; info.valid = valid;
    info.dt_used = dt; info.nSteps = steps;
    info.conservation_error = max(abs(sum(y,2) - Ntot));
end