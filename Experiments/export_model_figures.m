function export_model_figures(report,p,study,folder)
% EXPORT_MODEL_FIGURES  The ten ODE figures, once per selected method.
% Stochastic panels use each method's mean field and actual population.
% Save each plot separately without opening dozens of extra desktop windows.
    switch study
        case 'baseline'
            plots={'population','single_node','spread','snapshots','arrival','compartments'};
        case 'removal'
            plots={'removal'};
        case 'river'
            plots={'river'};
        case 'reproduction'  % both sensitivity sweeps are now available
            plots={'sensitivity'};
        case 'validation'
            plots={'wave_speed'};
        otherwise
            return
    end
    methods=[{'ode'},p.methods];
    for m=1:numel(methods)
        method=methods{m};
        target=fullfile(folder,'figures',method);
        if ~isfolder(target), mkdir(target); end
        for k=1:numel(plots)
            drawFigure(report,p,method,plots{k},target);
        end
    end
end

function drawFigure(report,p,method,kind,target)
    fig=figure('Name',[upper(method) ' | ' kind],'Visible','off', ...
        'Color','w','Units','pixels','Position',[50 50 900 560]);
    cleanup=onCleanup(@() delete(fig)); %#ok<NASGU>
    heading='';
    if ~strcmp(method,'ode') && ~strcmp(kind,'population')
        heading=[upper(method) ' ensemble mean'];
        if strcmp(method,'gillespie'), heading=[heading ' (scaled population)']; end
    end

    switch kind
        case 'population'
            % The original ONS input map is common to all methods.
            imagesc(p.Ncell,'AlphaData',double(p.open)); axis image; colorbar; hold on
            h1=plot(p.river_col,p.river_row,'c-','LineWidth',2);
            h2=plot(p.kings_cross(2),p.kings_cross(1),'r*','MarkerSize',10);
            h3=plot(p.morden(2),p.morden(1),'ro','MarkerSize',8);
            legend([h1 h2 h3],{'Thames','King''s Cross','Morden'},'Location','southwest');
            title('People per 1 km cell (ONS mid-2024)');

        case 'single_node'
            r=report.baseline.res{1}(1).(method);
            lines=plot(r.t,r.totals/r.Ntot,'LineWidth',1.5); hold on
            ever=plot(r.t,r.ever_infected,'k--');
            if isfinite(r.time_to_50)
                xline(r.time_to_50,':',sprintf('50%% at day %.0f',r.time_to_50));
            end
            xlabel('time (days)'); ylabel('fraction of London');
            legend([lines(:);ever],{'S susceptible','E exposed','F fruiting corpses', ...
                'D finished','ever infected (E+F+D)'},'Location','east');
            title(sprintf('Single-node S-E-F-D model (R_0 = %.1f)',p.beta/(p.delta+p.removal)));
            grid on

        case 'spread'
            sites=report.baseline.res{1}(2:3);
            hold on
            for s=1:2
                r=sites(s).(method);
                plot(r.t,r.ever_infected,'LineWidth',1.5,'DisplayName',sites(s).name);
            end
            yline(0.5,':','HandleVisibility','off');
            xlabel('time (days)'); ylabel('fraction of London ever infected');
            legend('Location','southeast'); grid on
            title('Spread from each starting point');

        case 'snapshots'
            set(fig,'Position',[50 50 1370 610]);
            sites=report.baseline.res{1}(2:3);
            days=[40 80 120 160];
            for s=1:2
                r=sites(s).(method);
                for j=1:numel(days)
                    i=find(r.mapDays==days(j),1);
                    S=squeeze(r.Smaps(i,:,:));
                    z=1-S./max(r.Ncell,1);
                    subplot(2,4,(s-1)*4+j);
                    showMap(z,r.Ncell>0,p,sites(s).seed);
                    clim([0 1]);
                    title(sprintf('%s, day %d',sites(s).name,days(j)));
                end
            end
            colorbar('Position',[0.93 0.10 0.02 0.78]);

        case 'arrival'
            set(fig,'Position',[50 50 1120 485]);
            sites=report.baseline.res{1}(2:3);
            for s=1:2
                r=sites(s).(method);
                subplot(1,2,s);
                showMap(r.arrival,isfinite(r.arrival),p,sites(s).seed);
                colorbar
                title(sprintf('%s: arrival day (1%% infected)',sites(s).name));
            end

        case 'compartments'
            set(fig,'Position',[50 50 1000 700]);
            cases=report.baseline.res{1};
            phases={'S: susceptible','E: exposed (infected, walking around)', ...
                    'F: fruiting corpses','D: finished (dead, done fruiting)'};
            for k=1:4
                subplot(2,2,k);
                r=cases(1).(method);
                plot(r.t,r.totals(:,k)/1e6,'k--','LineWidth',1.2); hold on
                for s=2:3
                    r=cases(s).(method);
                    plot(r.t,r.totals(:,k)/1e6,'LineWidth',1.5);
                end
                xlabel('time (days)'); ylabel('people (millions)'); title(phases{k}); grid on
                if k==1
                    legend('single node (no geography)',['grid: ' cases(2).name], ...
                        ['grid: ' cases(3).name],'Location','southwest');
                end
            end
            caption=sprintf('People in each phase over time (R_0 = %.1f, river permeability %.1f)', ...
                p.R0,p.river_perm);
            if isempty(heading), heading=caption; else, heading={heading,caption}; end

        case 'removal'
            set(fig,'Position',[50 50 850 680]);
            sweep=report.removal;
            [t50,fs]=series(sweep,method);
            subplot(2,1,1);
            plot(sweep.values,fs,'o-',sweep.values,sweep.theory,'k--'); hold on
            xline(sweep.critical_rate,':','R_0 = 1','HandleVisibility','off');
            ylabel('final size (fraction infected)');
            legend('model','theory: z = 1 - e^{-R_0 z}');
            title('Effect of corpse removal'); grid on
            subplot(2,1,2);
            plot(sweep.values,t50,'o-'); hold on
            xline(sweep.critical_rate,':','R_0 = 1');
            xlabel('corpse removal rate (per day)'); ylabel('time to 50% infected (days)'); grid on

        case 'river'
            sweep=report.river;
            [t50,fs]=series(sweep,method);
            subplot(1,2,1); plot(sweep.values,t50,'o-'); xlabel('river permeability');
            ylabel('time to 50% (days)'); legend(sweep.names); grid on
            subplot(1,2,2); plot(sweep.values,fs,'o-'); xlabel('river permeability');
            ylabel('final size'); legend(sweep.names); grid on

        case 'sensitivity'
            set(fig,'Position',[50 50 1000 650]);
            names=report.diffusion.names;
            DE=report.diffusion.values; R0=report.reproduction.values;
            tDE=series(report.diffusion,method);
            [tR,fsR]=series(report.reproduction,method);
            subplot(2,2,1); plot(DE,tDE,'o-','LineWidth',1.5);
            xlabel('D_E (km^2/day)'); ylabel('time to 50% (days)'); legend(names,'Location','best');
            title('Time to 50% vs D_E'); grid on
            subplot(2,2,2); plot(DE,tDE(:,2)-tDE(:,1),'ko-','LineWidth',1.5);
            xlabel('D_E (km^2/day)'); ylabel('Morden - King''s Cross (days)');
            title('Effect of start location vs D_E'); grid on
            subplot(2,2,3); plot(R0,tR,'o-','LineWidth',1.5);
            xlabel('R_0'); ylabel('time to 50% (days)'); legend(names,'Location','best');
            title('Time to 50% vs R_0 (missing = never reached)'); grid on
            subplot(2,2,4);
            plot(R0,fsR(:,1),'o-','LineWidth',2.5,'MarkerSize',9); hold on
            plot(R0,fsR(:,2),'s--','LineWidth',1.2,'MarkerSize',5);
            yline(0.5,':','HandleVisibility','off');
            xlabel('R_0'); ylabel('final size'); legend(names,'Location','best');
            title('Final size vs R_0'); grid on

        case 'wave_speed'
            w=report.wave.(method);
            if isfinite(w.measured)
                plot(w.distance,w.arrival,'o',w.distance,polyval(w.fit,w.distance),'-');
                title(sprintf('Front speed: measured %.3f vs theory %.3f km/day',w.measured,w.theory));
            else
                plot(w.distance,w.arrival,'o');
                title('Insufficient arrival data to estimate front speed');
            end
            xlabel('distance from seeded row (km)'); ylabel('arrival day'); grid on
    end
    if ~isempty(heading), sgtitle(fig,heading); end
    exportgraphics(fig,fullfile(target,[kind '.png']),'Resolution',180);
    savefig(fig,fullfile(target,[kind '.fig']));
end

function showMap(z,mask,p,seed)
    imagesc(z,'AlphaData',double(mask & isfinite(z))); axis image off; hold on
    plot(p.river_col,p.river_row,'c-');
    plot(seed(2),seed(1),'r*');
end

function [t50,fs]=series(sweep,method)
    t50=nan(numel(sweep.values),numel(sweep.names)); fs=t50;
    for k=1:numel(sweep.values)
        for s=1:numel(sweep.names)
            r=sweep.res{k}(s).(method);
            t50(k,s)=r.time_to_50;
            fs(k,s)=r.final_size;
        end
    end
end
