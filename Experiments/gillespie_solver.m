function [t,y,te,info] = gillespie_solver(~,tspan,y0,p)
% GILLESPIE_SOLVER Cached direct method for the SEFD grid.
% The first input preserves the common solver interface. Rates are computed locally.
% Exact direct SSA with one leaf per source cell. The seven hazards are
% infection, removal, progression and four directed movements of E.
    t = tspan(:);
    nr = p.nr;
    n = nr*p.nc;
    assert(numel(t)>=2 && all(diff(t)>0),'tspan must be increasing.');
    assert(numel(y0)==4*n && all(isfinite(y0(:))) && all(y0(:)>=0) ...
        && all(y0(:)==floor(y0(:))),'Gillespie requires integer counts.');
    guard = rng_guard(p.seed); %#ok<NASGU>
    initial = reshape(y0,n,4);
    S = initial(:,1);
    E = initial(:,2);
    F = initial(:,3);
    D = initial(:,4);
    population = sum(p.Ncell(:));
    susceptible = sum(S);
    active = sum(E)+sum(F);
    faded = active==0;
    te = NaN;
    if (population-susceptible)/population >= 0.5, te=t(1); end
    beta = p.beta ./ max(p.Ncell(:),1);
    removal = p.delta+p.removal;
    sigma = p.sigma;
    % A directed jump from i to j has rate edgeWeight(i,j)*E(i).
    vertical = (p.DE/p.dx^2)*p.Kv;
    horizontal = (p.DE/p.dx^2)*p.Kh;
    down = [vertical; zeros(1,p.nc)];
    up = [zeros(1,p.nc); vertical];
    right = [horizontal zeros(nr,1)];
    left = [zeros(nr,1) horizontal];
    % Cumulative per-person E exit rates. Boundary faces have weight zero.
    throughDown = sigma + down(:);
    throughUp = throughDown + up(:);
    throughRight = throughUp + right(:);
    exitRate = throughRight + left(:);
    assert(all(isfinite(exitRate)) && all(isfinite(beta)) && isfinite(removal), ...
        'Nonfinite grid rates.');

    % Pad the binary tree with zero leaves. Recompute parents from children
    % instead of accumulating deltas that could leave residual hazards.
    base = 2^nextpow2(n);
    tree = zeros(2*base-1,1);
    infection = beta.*S.*F;
    throughRemoval = infection + removal*F;
    tree(base:base+n-1) = throughRemoval + exitRate.*E;
    for node = base-1:-1:1
        tree(node) = tree(2*node)+tree(2*node+1);
    end
    y = zeros(numel(t),4*n);
    y(1,:) = y0(:).';
    now = t(1);
    events = 0;
    limit = p.gillespie.max_events;
    threshold = p.extinct_thresh;
    for out = 2:numel(t)
        if ~faded && isfield(p,'progressQueue') && mod(out-2,25)==0 && out>2
            send(p.progressQueue,sprintf('%s reached day %g',p.progressLabel,t(out-1)));
        end
        while now < t(out) && ~faded
            total = tree(1);
            if total==0
                now = t(out);
                break
            end
            if ~isfinite(total) || total < 0
                error('gillespie_solver:rate','Invalid total event rate.');
            end
            next = now - log(max(rand,realmin))/total;
            if next >= t(out)
                % Resampling is exact here because the rates are constant between jumps.
                now = t(out);
                break
            end
            now = next;
            events = events+1;
            if events > limit
                error('gillespie_solver:tooManyEvents','More than %g events.',limit);
            end

            % The residual at the selected leaf is uniform within that cell.
            u = rand*total;
            node = 1;
            while node < base
                child = 2*node;
                if u < tree(child) || tree(child+1)==0
                    node = child;
                else
                    u = u-tree(child);
                    node = child+1;
                end
            end
            i = node-base+1;
            % Guard the upper endpoint against floating-point subtraction.
            u = min(u,max(0,tree(node)-eps(tree(node))));
            j = i;
            if u < infection(i)
                S(i) = S(i)-1;
                E(i) = E(i)+1;
                susceptible = susceptible-1;
                active = active+1;
                if isnan(te) && (population-susceptible)/population >= 0.5
                    te = now;
                end
            elseif u < throughRemoval(i)
                F(i) = F(i)-1;
                D(i) = D(i)+1;
                active = active-1;
            else
                % Compare cumulative hazards in the same order as the leaf sum.
                if u < throughRemoval(i)+sigma*E(i)
                    E(i) = E(i)-1;
                    F(i) = F(i)+1;
                else
                    if u < throughRemoval(i)+throughDown(i)*E(i)
                        j = i+1;
                    elseif u < throughRemoval(i)+throughUp(i)*E(i)
                        j = i-1;
                    elseif u < throughRemoval(i)+throughRight(i)*E(i)
                        j = i+nr;
                    else
                        j = i-nr;
                    end
                    E(i) = E(i)-1;
                    E(j) = E(j)+1;
                end
            end
            faded = active==0 || active<threshold;

            % A jump changes one source and at most one destination.
            infection(i) = beta(i)*S(i)*F(i);
            throughRemoval(i) = infection(i)+removal*F(i);
            tree(node) = throughRemoval(i)+exitRate(i)*E(i);
            other = base+j-1;
            if j~=i
                tree(other) = throughRemoval(j)+exitRate(j)*E(j);
            end
            % Merge the two update paths as soon as they meet.
            while node~=other
                node = floor(node/2);
                other = floor(other/2);
                tree(node) = tree(2*node)+tree(2*node+1);
                tree(other) = tree(2*other)+tree(2*other+1);
            end
            while node>1
                node = floor(node/2);
                tree(node) = tree(2*node)+tree(2*node+1);
            end
        end
        y(out,:) = [S;E;F;D].';
    end
    info.finalSize = (population-susceptible)/population;
    info.peak = max(sum(y(:,n+1:3*n),2))/population;
    info.faded = faded;
    info.valid = true;
    info.dt_used = NaN;
    info.nSteps = events;
    info.conservation_error = max(abs(sum(y,2)-population));
end
