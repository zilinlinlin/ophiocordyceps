function test_stochastic()
% TEST_STOCHASTIC  Run in MATLAB from this folder: test_stochastic
% Verifies conservation, barriers, extinction, RNG and a known SSA law.
% binornd is required for tests of the approximate integrator.
    p = struct('N',100,'E0',3,'beta',.2,'sigma',.4,'delta',1/14, ...
        'removal',0,'tmax',15);
    r = run_stochastic_single(p,struct('seed',12));
    assert(r.conservation_error==0);
    assert(all(r.totals(:)>=0) && all(r.totals(:)==fix(r.totals(:))));
    assert(all(sum(r.totals,2)==p.N));
    assert(all(diff(r.ever_infected)>=0));
    r2 = run_stochastic_single(p,struct('seed',12));
    assert(isequal(r.totals,r2.totals));
    old=rng; run_stochastic_single(p); assert(isequal(old,rng));
    p.E0=0; r=run_stochastic_single(p);
    assert(r.extinct && r.extinction_time==0 && r.final_size==0);

    % One-way stage survival: sigma=1, beta=gamma=0 implies E(t)~Bin(E0,e^-t).
    p.N=10; p.E0=10; p.sigma=1; p.beta=0; p.delta=0; p.tmax=1;
    ens=stochastic_ensemble(p,p.E0,'single',1000,struct('method','ssa'));
    final_E=reshape(ens.totals(end,2,:),[],1);
    se=sqrt(10*exp(-1)*(1-exp(-1))/1000);
    assert(abs(mean(final_E)-10*exp(-1))<5*se);

    % Two cells separated by an entirely closed river: no seed can cross.
    p.Ncell=[100 100]; p.open=true(1,2); p.nr=1; p.nc=2;
    p.riverV=false(0,2); p.riverH=true(1,1); p.river_perm=0;
    p.DE=2.5; p.dx=1; p.beta=.3; p.sigma=.4; p.delta=1/14; p.tmax=20;
    r=run_stochastic_grid(p,[1 0],struct('store_grid',true,'ssa_threshold',0));
    assert(all(r.U(:,1,1,2)==100));
    assert(all(r.U(:,2,1,2)==0));
    assert(r.conservation_error==0);
    assert(isequal(reshape(r.U(end,:,:,:),4,2),reshape(r.final_state,4,2)));

    % Movement only: total E conserved, and an empty open cell can be entered.
    p.Ncell=[100 0]; p.river_perm=1; p.sigma=0; p.beta=0; p.delta=0;
    r=run_stochastic_grid(p,[10 0],struct('store_grid',true,'method','binomial'));
    assert(all(r.totals(:,2)==10) && r.conservation_error==0);
    assert(any(r.U(:,2,1,2)>0));

    % Bounded leap cannot spend the same E twice, even with a very long step.
    [m,X]=stochastic_prepare(p,[10 0],'grid'); m.sigma=.4;
    m.E_rate=m.sigma+sum(m.move_rate,2);
    Xnew=stochastic_step(X,m,100);
    assert(all(Xnew(:)>=0) && sum(Xnew(:))==sum(X(:)));
    fprintf('All MATLAB stochastic tests passed.\n');
end
