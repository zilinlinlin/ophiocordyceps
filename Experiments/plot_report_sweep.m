function figures=plot_report_sweep(sweep,p)
% Each plotted crossing is the first crossing of the method's mean curve.
    methods=sweep.methods;
    figures=gobjects(0);
    switch sweep.name
        case 'baseline'
            figures(1)=figure('Name','Baseline','Position',[60 70 1100 710]);
            tiledlayout(2,2,'TileSpacing','compact');
            cases=sweep.res{1};
            nexttile
            plot(cases(1).ode.t,cases(1).ode.totals,'LineWidth',1.35);
            title('Well mixed | ODE'); xlabel('Days'); ylabel('People'); grid on
            legend('S','E','F','D','Location','best');
            for s=1:numel(cases)
                nexttile; hold on
                for m=1:numel(methods)
                    r=cases(s).(methods{m});
                    plot(r.t,r.ever_infected,'LineWidth',1.4,'DisplayName',upper(methods{m}));
                end
                yline(0.5,':','HandleVisibility','off');
                title(cases(s).name); xlabel('Days'); ylabel('Fraction ever infected');
                grid on; legend('Location','best');
            end
            figures(2)=figure('Name','Arrival and spread','Position',[40 70 1300 540]);
            tiledlayout(2,5,'TileSpacing','compact');
            for s=2:3
                r=cases(s).ode;
                for col=1:5
                    nexttile
                    if col==1
                        z=r.arrival;
                        label='1% arrival (day)';
                        bounds=[0 p.tmax];
                    else
                        z=1-squeeze(r.Smaps(col-1,:,:))./max(1,r.Ncell);
                        label=sprintf('Day %d',r.mapDays(col-1));
                        bounds=[0 1];
                    end
                    z(r.Ncell==0)=NaN;
                    imagesc(z,'AlphaData',double(isfinite(z))); axis image off
                    hold on; plot(p.river_col,p.river_row,'c-');
                    plot(cases(s).seed(2),cases(s).seed(1),'r*');
                    clim(bounds); colorbar; title({cases(s).name,label});
                end
            end
            sgtitle('Spatial ODE | first arrival and fraction ever infected');
        case 'removal'
            figures(1)=figure('Name','Corpse removal','Position',[70 60 1000 720]);
            tiledlayout(2,1,'TileSpacing','compact');
            x=sweep.values;
            for panel=1:2
                nexttile; hold on
                if panel==1
                    plot(x,sweep.theory,'k--','DisplayName','Analytical limit');
                    plot(x,cellfun(@(c)interp1(c(1).ode.t,c(1).ode.ever_infected,365),sweep.res), ...
                        'k:','LineWidth',1.5,'DisplayName','ODE day 365');
                    field='final_size'; ylabel('Fraction ever infected');
                    title(sprintf('Final size at day %g and analytical limit',sweep.res{1}(1).ode.t(end)));
                else
                    field='time_to_50'; ylabel('Days');
                    title(sprintf('Time to 50%% infection | gaps indicate no crossing or no retained runs by day %g', ...
                        sweep.res{1}(1).ode.t(end)));
                end
                for m=1:numel(methods)
                    y=cellfun(@(c)c(1).(methods{m}).(field),sweep.res);
                    plot(x,y,'-o','MarkerSize',3,'DisplayName',upper(methods{m}));
                end
                xline(sweep.critical_rate,'k--','r*','HandleVisibility','off');
                xlabel('Removal rate r (per day)'); grid on; legend('Location','best');
            end
        otherwise
            figures(1)=figure('Name',sweep.name,'Position',[60 100 1100 470]);
            tiledlayout(1,2,'TileSpacing','compact');
            if strcmp(sweep.name,'diffusion')
                axisLabel='D_E (km^2/day)';
                rightLabel='Morden minus King''s Cross (days)';
            else
                axisLabel='R_0';
                rightLabel='Final fraction at day 1095';
            end
            for panel=1:2
                nexttile; hold on
                for m=1:numel(methods)
                    times=nan(numel(sweep.values),2);
                    sizes=times;
                    for k=1:numel(sweep.values)
                        for s=1:2
                            r=sweep.res{k}(s).(methods{m});
                            times(k,s)=r.time_to_50;
                            sizes(k,s)=r.final_size;
                        end
                    end
                    if panel==1
                        y=times;
                    elseif strcmp(sweep.name,'diffusion')
                        y=times(:,2)-times(:,1);
                    else
                        y=sizes;
                    end
                    for s=1:size(y,2)
                        label=upper(methods{m});
                        if size(y,2)>1, label=[label ' | ' sweep.names{s}]; end
                        plot(sweep.values,y(:,s),'-o','DisplayName',label);
                    end
                end
                if panel==1
                    ylabel('Time to 50% infection (days)');
                else
                    ylabel(rightLabel);
                end
                xlabel(axisLabel); grid on; legend('Location','best');
            end
            sgtitle('Sensitivity | gaps indicate no 50% crossing');
    end
end
