function report = run_report_scenarios(study,methods,runs)
% RUN_REPORT_SCENARIOS ODE report, optionally with stochastic comparisons.
% run_report_scenarios                       % all ODE studies
% run_report_scenarios('river','all',12)    % plus four stochastic methods
% run_report_scenarios('removal',{'sde'},6) % ODE and SDE
% Each selected method also gets the reference figures in figures/<method>.
    totalTimer=tic;
    started=datetime('now');
    if nargin<1, study='all'; end
    if nargin<2, methods={}; end
    study = validatestring(study,{'all','baseline','river','removal','sensitivity','validation'});
    original = rng;
    restore = onCleanup(@() rng(original)); %#ok<NASGU>
    rng(1,'twister');
    assert(isfile('london_grid.mat'),'Set Current Folder to the supplied SEFD_scenarios directory.');
    p = params_default();
    assert(isequal(size(p.Ncell),[46 58]),'Expected the London grid.');
    if nargin<3, runs=p.runs; end
    validateattributes(runs,{'numeric'},{'scalar','finite','integer','positive'});
    if ischar(methods) || isstring(methods), methods=cellstr(methods); end
    if isequal(methods,{'all'}), methods={'gillespie','poisson','binomial','sde'}; end
    if isequal(methods,{'ode'}), methods={}; end
    assert(isempty(methods) || (iscellstr(methods) && all(ismember(methods(:),{'gillespie','poisson','binomial','sde'}))), ...
        'Select ode, all or a cell array of stochastic methods.');
    p.methods=cell(1,0);
    if ~isempty(methods), p.methods=unique(methods(:).','stable'); end
    p.runs=runs;
    p.max_attempts=max(100,5*runs); % per method and case, including rejected trials
    p.fade_fraction=0.01;
    p.include_faded=false;
    rng(1,'twister');
    p.seeds=randi(1e7,runs,1);
    p.current_seed=p.seeds(1);
    p.ensemble_workers=6;
    p.keep_run_histories=false;
    key='ode';
    if ~isempty(p.methods), key=sprintf('%s_%d',strjoin(p.methods,'_'),runs); end
    folder=fullfile('results',[key '_fade1pct']);
    if ~isfolder(folder), mkdir(folder); end
    report=struct();
    if strcmp(study,'all')
        studies={'baseline','removal','river','diffusion','reproduction','validation'};
    elseif strcmp(study,'sensitivity')
        studies={'diffusion','reproduction'};
    else
        studies={study};
    end
    durations=zeros(numel(studies),1);
    for n=1:numel(studies)
        stageTimer=tic;
        name=studies{n};
        if strcmp(name,'validation')
            solveWave=@(q,initial,method) oneCase(q,initial,method,folder,'wave');
            [report.validation,report.wave]=validate_sefd(p,solveWave);
            writetable(report.validation,fullfile(folder,'validation.csv'));
            wave=report.wave;
            save(fullfile(folder,'wave_results.mat'),'wave','p');
            export_model_figures(report,p,name,folder);
            disp(report.validation);
            durations(n)=toc(stageTimer);
            continue
        end
        sweep=runSweep(p,name,folder);
        report.(name)=sweep;
        writetable(sweep.summary,fullfile(folder,[name '.csv']));
        save(fullfile(folder,[name '_sweep_results.mat']),'sweep','p','-v7.3');
        plotName=name;
        if strcmp(name,'diffusion')
            % Wait for the second sweep before drawing the four panels.
            figures=gobjects(0);
        elseif strcmp(name,'reproduction')
            plotName='sensitivity';
            figures=plot_sensitivity_sweep(report.diffusion,report.reproduction);
            savefig(figures,fullfile(folder,'sensitivity_01.fig'));
        elseif strcmp(name,'river')
            figures=plot_river_sweep(sweep,p);
            savefig(figures,fullfile(folder,'river_01.fig'));
        else
            figures=plot_report_sweep(sweep,p);
        end
        for f=1:numel(figures)
            exportgraphics(figures(f),fullfile(folder,sprintf('%s_%02d.png',plotName,f)),'Resolution',180);
        end
        % The four sensitivity panels need both sweeps.
        if ~ismember(name,{'diffusion','river'})
            export_model_figures(report,p,name,folder);
        end
        durations(n)=toc(stageTimer);
        fprintf('%s finished in %.1f seconds.\n',name,durations(n));
    end
    total=toc(totalTimer);
    timing=table([string(studies(:));"TOTAL"],[durations;total], ...
        'VariableNames',{'Study','Seconds'});
    timing.Minutes=timing.Seconds/60;
    timing.Hours=timing.Seconds/3600;
    report.timing=timing;
    report.total_seconds=total;
    report.results_folder=fullfile(pwd,folder);
    tag=char(string(started,'yyyyMMdd_HHmmss_SSS'));
    writetable(timing,fullfile(folder,['runtime_' tag '.csv']));
    save(fullfile(folder,'total_runtime.mat'),'started','timing','total');
    disp(timing);
    fprintf('Total elapsed: %.1f seconds (%.2f minutes, %.3f hours)\n',total,total/60,total/3600);
    fprintf('Results saved in %s\n',fullfile(pwd,folder));
end

function sweep=runSweep(p,name,folder)
    names={'King''s Cross','Morden'};
    seeds={p.kings_cross,p.morden};
    switch name
        case 'baseline'
            values=0;
            names=[{'Well mixed'},names];
            seeds=[{[1 1]},seeds];
        case 'river'
            values=[1 0.2 0.05 0];
            sweep.perm_vals=values;
        case 'removal'
            values=linspace(0,0.3,61);
            names={'Well mixed'};
            seeds={[1 1]};
            sweep.critical_rate=p.beta-p.delta;
            sweep.theory=zeros(size(values));
        case 'diffusion'
            values=[1.3 2.5 3.6];
        case 'reproduction'
            values=[1.4 p.R0 6.49]; % calibrated beta/delta rounds to 2.80
    end
    sweep.name=name;
    sweep.names=names;
    sweep.values=values;
    sweep.methods=[{'ode'},p.methods];
    sweep.res=cell(numel(values),1);
    rows=cell(numel(values),numel(names),numel(sweep.methods));
    for k=1:numel(values)
        q=p;
        v=values(k);
        switch name
            case 'river'
                q.river_perm=v;
            case 'removal'
                q.removal=v;
                q.tmax=3*p.tmax;
                q.R0=q.beta/(q.delta+v);
                if q.R0>1
                    sweep.theory(k)=fzero(@(z) z-(1-exp(-q.R0*z)),[1e-6 1]);
                end
            case 'diffusion'
                q.DE=v;
            case 'reproduction'
                q.exposure_min=p.exposure_min*v/p.R0;
                [q.beta,q.R0]=wells_riley_beta(q);
                q.tmax=1095;
        end
        for s=1:numel(names)
            config=q;
            if strcmp(names{s},'Well mixed')
                config.nr=1; config.nc=1;
                config.Ncell=q.N; config.open=true;
                config.riverV=false(0,1); config.riverH=false(1,0);
                config.DE=0;
            end
            rc=seeds{s};
            initial=zeros(config.nr,config.nc);
            initial(rc(1),rc(2))=config.E0;
            item=struct('name',names{s},'seed',rc);
            for m=1:numel(sweep.methods)
                method=sweep.methods{m};
                fprintf('%s %g | %s | %s\n',name,v,names{s},method);
                caseTimer=tic;
                [r,cached]=oneCase(config,initial,method,folder,name);
                thisCall=toc(caseTimer);
                hasData=strcmp(method,'ode') || r.n_runs>0;
                if cached, fprintf('Loaded checkpoint in %.2f s.\n',thisCall); end
                if ~strcmp(method,'ode')
                    fprintf('Retained %d/%d | completed %d | active %d | faded %d | invalid %d | attempts %d | %.2f s (original)\n', ...
                        r.n_runs,r.n_requested,r.n_completed,r.n_active,r.n_faded,r.n_invalid,r.n_attempts,r.runtime);
                end
                if hasData && strcmp(name,'river') && v==0
                    checkClosedRiver(config,initial,r);
                end
                item.(method)=r;
                [peakE,iE]=max(r.totals(:,2));
                [peakF,iF]=max(r.totals(:,3));
                row=struct('Study',string(name),'Value',v,'Location',string(names{s}), ...
                    'Method',string(method),'Days',config.tmax,'N',r.Ntot,'R0',config.R0, ...
                    'ExposureMinutes',config.exposure_min,'DE',config.DE, ...
                    'T50MeanCurve',r.time_to_50,'A365',interp1(r.t,r.ever_infected,365), ...
                    'FinalFraction',r.final_size,'PeakE',peakE,'PeakDayE',r.t(iE), ...
                    'PeakF',peakF,'PeakDayF',r.t(iF),'ConservationError',r.conservation_error, ...
                    'Retained',NaN,'Attempts',NaN,'Faded',NaN,'Invalid',NaN, ...
                    'Reached50',NaN,'MeanT50Reached',NaN,'MedianT50Reached',NaN, ...
                    'IncludesFades',false,'TheoryLimit',NaN,'Requested',NaN, ...
                    'Completed',NaN,'Active',NaN,'FadeRate',NaN,'Status',"OK", ...
                    'RuntimeSeconds',r.runtime,'AttemptSeconds',NaN, ...
                    'FromCache',cached,'ThisCallSeconds',thisCall);
                if ~strcmp(method,'ode')
                    row.Retained=r.n_runs; row.Attempts=r.n_attempts;
                    row.Faded=r.n_faded; row.Invalid=r.n_invalid;
                    row.Reached50=r.statistics.n_reached_50;
                    row.MeanT50Reached=r.statistics.mean.time_to_50;
                    row.MedianT50Reached=r.statistics.median.time_to_50;
                    row.Requested=r.n_requested;
                    row.Completed=r.n_completed; row.Active=r.n_active;
                    row.FadeRate=r.faded_frac;
                    row.AttemptSeconds=r.attempt_seconds;
                    if ~r.target_met, row.Status="PARTIAL"; end
                    if ~hasData
                        row.Status="NO_ACCEPTED";
                        row.PeakDayE=NaN; row.PeakDayF=NaN;
                    end
                elseif strcmp(name,'removal')
                    row.TheoryLimit=sweep.theory(k);
                end
                rows{k,s,m}=row;
            end
            if s==1
                sweep.res{k}=item;
            else
                sweep.res{k}(s)=item;
            end
        end
    end
    sweep.summary=struct2table(vertcat(rows{:}));
    if numel(names)==2
        % Table 3 uses the Morden crossing day minus the King's Cross day.
        t50=reshape(sweep.summary.T50MeanCurve,numel(values),2,[]);
        lag=t50(:,2,:)-t50(:,1,:);
        sweep.summary.MordenMinusKingsCross=reshape(repmat(lag,1,2,1),[],1);
    end
end

function [r,cached]=oneCase(p,initial,method,folder,study)
    cached=false;
    % Cache each method independently so an interrupted sweep can resume.
    cache=fullfile(folder,'checkpoints');
    if ~isfolder(cache), mkdir(cache); end
    file=sprintf('%s_i%d_D%.12g_b%.12g_r%.12g_p%.12g_T%d_f%d.mat', ...
        method,find(initial,1),p.DE,p.beta,p.removal,p.river_perm,p.tmax,p.include_faded);
    % Keep compatible stochastic checkpoints. Old deterministic files use
    % different output sampling and must not bypass the reference solver.
    if strcmp(method,'ode'), file=['ref2_' file]; end
    if strcmp(study,'wave'), file=['wave_' file]; end
    file=fullfile(cache,file);
    if isfile(file)
        saved=load(file,'config','r');
        if isequaln(saved.config,p)
            r=saved.r; cached=true;
            return
        end
    end
    if strcmp(method,'ode')
        odeTimer=tic;
        r=run_grid_scenario(p,initial,study);
        r.runtime=toc(odeTimer);
        r.method=method; r.Ncell=p.Ncell;
    else
        st=run_stochastic_methods(p,initial,{method});
        r=st.(method);
        r=rmfield(r,{'mean','median','U_runs'});
        clear st
    end
    if strcmp(method,'ode') || r.n_runs>0
        assert(all(isfinite(r.totals(:))) && r.conservation_error<1e-6*r.Ntot, ...
        'Nonfinite totals or population drift detected.');
        assert(all(diff(r.ever_infected)>=-1e-7),'Cumulative infections decreased.');
    end
    r.mapDays=[40 80 120 160 p.tmax];
    [found,idx]=ismember(r.mapDays,r.t);
    assert(all(found),'The solver did not return all requested map days.');
    r.Smaps=reshape(r.U(idx,1,:,:),numel(r.mapDays),p.nr,p.nc);
    r=rmfield(r,'U');
    config=p;
    temporary=[tempname(cache) '.mat'];
    save(temporary,'config','r','-v7.3');
    movefile(temporary,file,'f');
end

function checkClosedRiver(p,initial,r)
    q=grid_initial_state(p,initial);
    reach=initial>0;
    while true
        grow=reach;
        grow(2:end,:)=grow(2:end,:) | (reach(1:end-1,:) & q.Kv>0);
        grow(1:end-1,:)=grow(1:end-1,:) | (reach(2:end,:) & q.Kv>0);
        grow(:,2:end)=grow(:,2:end) | (reach(:,1:end-1) & q.Kh>0);
        grow(:,1:end-1)=grow(:,1:end-1) | (reach(:,2:end) & q.Kh>0);
        if isequal(reach,grow), break; end
        reach=grow;
    end
    north=reach(p.kings_cross(1),p.kings_cross(2));
    south=reach(p.morden(1),p.morden(2));
    assert(xor(north,south),'Closed river did not separate the two starting cells.');
    finalS=squeeze(r.Smaps(end,:,:));
    assert(all(abs(r.Ncell(~reach)-finalS(~reach))<1e-6),'Detected transfer across a closed boundary.');
end
