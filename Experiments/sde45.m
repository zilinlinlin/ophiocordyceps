function [t, y, te, info] = sde45(odefun, tspan, y0, p)
% SDE45 Conservative hybrid tau-leap / diffusion SEFD solver.
% [t,y,te,info] = sde45(@(t,y) sefd_grid_rhs(t,y,p),tspan,y0,p)
% t and y follow ode45's orientation. te is the first 50%-ever-infected
% crossing (NaN if absent). The RHS must also return the SEFD rates struct.
% Reactions use paired transfers; movement uses paired face fluxes.
% Small expected event counts use Poisson draws, large counts use Gaussian
% diffusion draws. This avoids Gaussian clipping bias around the one-person
% seed. Donor limits ensure positivity and conservation. This is a fixed-step
% approximation, not an exact event simulation. Check sensitivity to p.dt.
% Only requested outputs are stored, not the whole internal step history.
    t = tspan(:); X = y0(:); n = p.nr*p.nc;
    assert(numel(t)>=2 && all(isfinite(t)) && all(diff(t)>0), ...
        'sde45:tspan','tspan must contain at least two increasing finite times.');
    assert(numel(X)==4*n && all(isfinite(X)) && all(X>=0), ...
        'sde45:y0','Invalid initial state.');
    assert(isscalar(p.dt) && isfinite(p.dt) && p.dt>0 && ...
        isscalar(p.noise_scale) && isfinite(p.noise_scale) && p.noise_scale>=0 && ...
        isscalar(p.extinct_thresh) && isfinite(p.extinct_thresh) && p.extinct_thresh>=0, ...
        'sde45:parameters','Invalid step, noise scale or extinction threshold.');
    Ntot = sum(p.Ncell(:));
    assert(Ntot>0 && abs(sum(X)-Ntot)<=1e-8*Ntot, ...
        'sde45:population','Initial state must match total population.');
    % Includes reaction losses as well as the diffusion stability bound.
    rateMax = max([p.beta, p.sigma+4*p.DE/p.dx^2, p.delta+p.removal]);
    dt = min(p.dt,0.9/max(rateMax,eps));
    % A private stream leaves retry seeds and the caller's RNG unchanged.
    stream = RandStream('mt19937ar','Seed',p.seed);
    y = zeros(numel(t),4*n); y(1,:)=X.';
    te = NaN; tk = t(1); steps = 0; valid = true;
    frac0 = (Ntot-sum(X(1:n)))/Ntot;
    if frac0>=0.5, te=tk; end
    faded = sum(X(n+1:3*n))==0;
    for out = 2:numel(t)
        if ~faded && valid && isfield(p,'progressQueue') && mod(out-2,25)==0 && out>2
            send(p.progressQueue,sprintf('%s reached day %g',p.progressLabel,t(out-1)));
        end
        while tk<t(out) && ~faded && valid
            step = min(dt,t(out)-tk);
            [mu,a] = odefun(tk,X);
            if any(~isfinite(mu(:))), valid=false; break; end
            U = reshape(X,p.nr,p.nc,4);
            S=U(:,:,1); E=U(:,:,2); F=U(:,:,3); D=U(:,:,4);
            if p.noise_scale==0
                infection = a.infection*step;
                progress = a.progress*step;
                removal = a.removal*step;
                v=a.moveV*step; h=a.moveH*step;
            else
                infection=stochastic_count(a.infection*step,p.noise_scale,stream);
                progress=stochastic_count(a.progress*step,p.noise_scale,stream);
                removal=stochastic_count(a.removal*step,p.noise_scale,stream);
                % Opposite directed flows: their difference has exactly the
                % signed drift and summed variance supplied by the RHS.
                v=stochastic_count(max((a.varianceV+a.moveV)/2,0)*step,p.noise_scale,stream) ...
                  -stochastic_count(max((a.varianceV-a.moveV)/2,0)*step,p.noise_scale,stream);
                h=stochastic_count(max((a.varianceH+a.moveH)/2,0)*step,p.noise_scale,stream) ...
                  -stochastic_count(max((a.varianceH-a.moveH)/2,0)*step,p.noise_scale,stream);
            end
            infection=min(max(infection,0),S);
            progress=min(max(progress,0),E);
            removal=min(max(removal,0),F);
            % Progression and movement share E's outgoing budget. Incoming
            % people cannot depart again during this same explicit step.
            budget=E-progress;
            if n==1
                E=budget+infection;
            else
                outgoing=zeros(p.nr,p.nc);
                outgoing(1:end-1,:)=outgoing(1:end-1,:)+max(v,0);
                outgoing(2:end,:)=outgoing(2:end,:)+max(-v,0);
                outgoing(:,1:end-1)=outgoing(:,1:end-1)+max(h,0);
                outgoing(:,2:end)=outgoing(:,2:end)+max(-h,0);
                factor=ones(p.nr,p.nc);
                limited=outgoing>budget;
                factor(limited)=budget(limited)./outgoing(limited);
                v=max(v,0).*factor(1:end-1,:)-max(-v,0).*factor(2:end,:);
                h=max(h,0).*factor(:,1:end-1)-max(-h,0).*factor(:,2:end);
                E=budget+infection;
                E(1:end-1,:)=E(1:end-1,:)-v;
                E(2:end,:)=E(2:end,:)+v;
                E(:,1:end-1)=E(:,1:end-1)-h;
                E(:,2:end)=E(:,2:end)+h;
            end
            S=S-infection; F=F+progress-removal; D=D+removal;
            % Only roundoff can remain negative after the donor limits.
            X=[S(:); max(E(:),0); F(:); D(:)];
            valid=all(isfinite(X));
            steps=steps+1;
            frac1=(Ntot-sum(S(:)))/Ntot;
            if isnan(te) && frac1>=0.5
                te=tk+step*(0.5-frac0)/(frac1-frac0);
            end
            tk=tk+step; frac0=frac1;
            % Extinction is global, never a per-cell cutoff. With zero noise
            % integrate the full deterministic horizon for comparison.
            active=sum(E(:)+F(:));
            faded=p.noise_scale>0 && (active==0 || active<p.extinct_thresh);
        end
        y(out,:)=X.';
        if ~valid
            y(out:end,:)=NaN;
            break;
        end
        % On extinction the residual state is carried forward unchanged.
    end
    info.finalSize=(Ntot-sum(X(1:n)))/Ntot;
    info.peak=max(sum(y(:,n+1:3*n),2))/Ntot;
    info.faded=faded;
    info.valid=valid;
    info.dt_used=dt;
    info.nSteps=steps;
    info.conservation_error=max(abs(sum(y,2)-Ntot));
end

function draw = stochastic_count(expected, noise, stream)
% Mean expected, variance noise^2*expected before donor limiting. At noise=1
% low-count events are integer Poisson draws. Toolbox-free inverse CDF for
% means below 10; Gaussian approximation above that cutoff keeps runs fast.
    scale=noise^2;
    lambda=max(expected,0)/scale;
    draw=zeros(size(lambda));
    low=find(lambda>0 & lambda<10);
    if ~isempty(low)
        lam=lambda(low);
        u=rand(stream,size(lam));
        mass=exp(-lam); cdf=mass; counts=zeros(size(lam));
        active=u>cdf; j=0;
        while any(active)
            j=j+1;
            counts(active)=j;
            mass(active)=mass(active).*lam(active)/j;
            cdf(active)=cdf(active)+mass(active);
            % The cap only handles roundoff at a CDF within eps of one.
            active=u>cdf & cdf<1-eps;
        end
        draw(low)=counts*scale;
    end
    high=find(lambda>=10);
    if ~isempty(high)
        draw(high)=scale*max(0,lambda(high)+sqrt(lambda(high)).*randn(stream,size(high)));
    end
end
