function test_fade_rule()
% Fast, deterministic acceptance test. Uses synthetic counts, no pool or figures.
    p=params_default();
    p.nr=1; p.nc=1; p.open=true; p.Ncell=10000;
    p.riverH=false(1,0); p.riverV=false(0,1);
    p.DE=0; p.tmax=1; p.verbose=false; p.ensemble_workers=1;
    p.runs=3; p.seeds=(1:5)'; p.max_attempts=5;
    p.include_faded=true; % legacy override must have no effect
    a=run_sde_ensemble(p,1,@synthetic);
    assert(a.n_runs==3 && a.n_completed==2 && a.n_active==1);
    assert(a.n_faded==1 && a.n_invalid==1 && a.n_attempts==5);
    assert(isequal(a.seed_runs(:),[2;3;5]));
    assert(abs(a.final_size-(100+9261+1)/30000)<1e-10);
    assert(abs(a.statistics.median.final_size-0.01)<1e-12);
    assert(a.statistics.n_reached_50==1 && a.target_met);
    assert(height(a.attempt_log)==5 && all(a.attempt_log.Seconds>=0));
    assert(a.runtime>=0 && numel(a.retained_seconds)==3);
    state=warning('off','run_sde_ensemble:maxAttempts');
    guard=onCleanup(@()warning(state)); %#ok<NASGU>
    p.max_attempts=3;
    b=run_sde_ensemble(p,1,@synthetic);
    assert(b.n_runs==2 && b.n_faded==1 && ~b.target_met);
    assert(size(b.totals_runs,3)==2 && abs(b.final_size-0.46805)<1e-10);
    p.runs=1; p.max_attempts=1;
    c=run_sde_ensemble(p,1,@synthetic);
    assert(c.n_runs==0 && c.n_faded==1 && isnan(c.final_size));
    assert(all(isnan(c.statistics.median.ever_infected)) && isempty(c.totals_runs));
    fprintf('Fade, completed, active, invalid, partial and empty cases passed.\n');
end

function [t,y,te,info]=synthetic(~,t,y0,p)
    counts=[99 100 9261 1 1];
    infected=counts(p.seed);
    active=double(p.seed==5);
    y=[y0(:).'; p.Ncell-infected,active,0,infected-active];
    te=NaN;
    if infected>=p.Ncell/2, te=1; end
    info=struct('valid',p.seed~=4,'faded',active==0, ...
        'finalSize',infected/p.Ncell,'dt_used',1,'conservation_error',0);
end
