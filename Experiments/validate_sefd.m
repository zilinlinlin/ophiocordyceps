function [checks,wave]=validate_sefd(p,solveWave)
% Standalone validation runs the ODE. The report passes its checkpointed
% solver to repeat the same wave experiment for each selected method.
    methods={'ode'};
    if nargin<2
        solveWave=@(grid,initial,method) run_grid_scenario(grid,initial);
    else
        methods=[methods,p.methods];
    end
    q=p;
    q.nr=1; q.nc=1; q.Ncell=p.N; q.open=true;
    q.riverV=false(0,1); q.riverH=false(1,0); q.DE=0;
    q.tmax=365;
    base=run_grid_scenario(q,q.E0);
    exitRate=q.delta+q.removal;
    R=q.beta/exitRate;
    limit=0;
    if R>1, limit=fzero(@(z) z-(1-exp(-R*z)),[1e-6 1]); end
    growth=max(eig([-q.sigma q.beta; q.sigma -exitRate]));
    early=base.t>=15 & base.t<=50;
    fit=polyfit(base.t(early),log(sum(base.totals(early,2:3),2)),1);

    % Normalised air compartment C has steady state C=F. This keeps the
    % calibrated beta unchanged when the instantaneous approximation is relaxed.
    [~,~,air]=wells_riley_beta(q);
    init=[q.N-q.E0;q.E0;0;0;0];
    opts=odeset('RelTol',1e-8,'AbsTol',1e-7);
    [t,y]=ode15s(@(t,x) airRhs(x,q,air.clear_time_min/1440),base.t,init,opts);
    A=1-y(:,1)/q.N;
    idx=find(A>=0.5,1);
    t50=NaN;
    if ~isempty(idx) && idx>1
        t50=interp1(A(idx-1:idx),t(idx-1:idx),0.5);
    end
    assert(max(abs(sum(y(:,1:4),2)-q.N))<q.N*1e-7,'Air model lost population.');

    % wave_speed_check.m uses a plane front and fits arrival vs distance.
    grid=p;
    grid.Ncell=5000*ones(40); grid.open=true(40);
    grid.riverV=false(39,40); grid.riverH=false(40,39);
    [grid.nr,grid.nc]=size(grid.Ncell);
    initial=zeros(grid.nr,grid.nc); initial(1,:)=p.E0;
    dist=((1:grid.nr)'-1)*p.dx;
    col=round(grid.nc/2);
    theorySpeed=wave_speed_theory(grid);
    for k=1:numel(methods)
        method=methods{k};
        fprintf('Wave speed | %s\n',method);
        r=solveWave(grid,initial,method);
        days=r.arrival(:,col);
        use=dist>=5 & dist<=35 & isfinite(days);
        w=struct('distance',dist(use),'arrival',days(use), ...
            'fit',[NaN NaN],'measured',NaN,'theory',theorySpeed);
        if nnz(use)>=2
            w.fit=polyfit(w.distance,w.arrival,1);
            if w.fit(1)>0, w.measured=1/w.fit(1); end
        end
        if strcmp(method,'ode')
            assert(isfinite(w.measured),'Too few ODE arrivals for the wave-speed fit.');
        else
            w.retained=r.n_runs;
            w.requested=r.n_requested;
            w.faded=r.n_faded;
            w.invalid=r.n_invalid;
        end
        wave.(method)=w;
    end

    metric=["Fraction ever infected at 365 vs analytical limit"; ...
        "Early exponential rate (per day)";"Planar wave speed (km/day)"; ...
        "Air model vs instantaneous T50 (days)";"Air model vs instantaneous A365"; ...
        "Maximum absolute population drift (people)"];
    measured=[base.final_size; fit(1);wave.ode.measured;t50;A(end);base.conservation_error];
    reference=[limit;growth;theorySpeed;base.time_to_50;base.final_size;0];
    for k=2:numel(methods)
        metric(end+1,1)=upper(string(methods{k}))+" mean field wave speed (km/day)";
        measured(end+1,1)=wave.(methods{k}).measured;
        reference(end+1,1)=theorySpeed;
    end
    checks=table(metric,measured,reference,measured-reference, ...
        'VariableNames',{'Metric','Measured','Reference','Difference'});
end

function dy=airRhs(x,p,clearanceTime)
    infection=p.beta*x(1)*x(5)/p.N;
    progression=p.sigma*x(2);
    removal=(p.delta+p.removal)*x(3);
    dy=[-infection;infection-progression;progression-removal;removal;(x(3)-x(5))/clearanceTime];
end
