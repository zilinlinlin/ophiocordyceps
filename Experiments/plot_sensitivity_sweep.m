function fig=plot_sensitivity_sweep(diffusion,reproduction)
% Plot the two report sweeps together. With no arguments, select the
% results folder containing the two saved sweep files.
    if nargin==0
        folder=uigetdir(pwd,'Select the folder containing both sensitivity sweeps');
        if isequal(folder,0)
            fig=[];
            return
        end
        d=load(fullfile(folder,'diffusion_sweep_results.mat'),'sweep');
        r=load(fullfile(folder,'reproduction_sweep_results.mat'),'sweep');
        diffusion=d.sweep;
        reproduction=r.sweep;
    end
    assert(strcmp(diffusion.name,'diffusion') && strcmp(reproduction.name,'reproduction'), ...
        'Supply the diffusion sweep first and the reproduction sweep second.');
    candidates={'ode','gillespie','poisson','binomial','sde'};
    labels={'ODE','Gillespie','Poisson','Binomial','SDE'};
    markers={'o','s','^','d','v'};
    colours=[35 35 35; 0 114 178; 213 94 0; 0 145 106; 174 75 147]/255;
    styles={'-','--'};
    sites={'King''s Cross','Morden'};
    methods=find(ismember(candidates,[diffusion.methods(:);reproduction.methods(:)]));
    fig=figure('Name','Sensitivity analysis','Color','w','Position',[50 60 1100 720]);
    layout=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
    headings={'Time to 50% vs D_E','Effect of starting location vs D_E', ...
              'Time to 50% vs R_0','Final size vs R_0'};
    xlabels={'D_E (km^2/day)','R_0'};
    ylabels={'Time to 50% (days)','Morden minus King''s Cross (days)', ...
             'Time to 50% (days)','Final fraction ever infected'};
    panels=gobjects(1,4);
    for i=1:4
        panels(i)=nexttile(layout);
        hold(panels(i),'on');
        grid(panels(i),'on');
        title(panels(i),headings{i});
        xlabel(panels(i),xlabels{ceil(i/2)});
        ylabel(panels(i),ylabels{i});
    end
    yline(panels(4),0.5,':','HandleVisibility','off');
    sweeps={diffusion,reproduction};
    for row=1:2
        sweep=sweeps{row};
        [x,order]=sort(sweep.values(:));
        [found,siteIndex]=ismember(sites,sweep.names);
        assert(all(found),'Both starting locations are required.');
        left=panels(2*row-1);
        right=panels(2*row);
        for ax=[left right]
            xticks(ax,unique(x));
            pad=0.06*max(x(end)-x(1),0.1);
            xlim(ax,[x(1)-pad x(end)+pad]);
        end
        for m=methods(:).'
            method=candidates{m};
            if ~ismember(method,sweep.methods), continue; end
            times=nan(numel(x),2);
            fractions=times;
            for k=1:numel(x)
                entry=sweep.res{order(k)};
                for s=1:2
                    idx=siteIndex(s);
                    if numel(entry)>=idx && isfield(entry(idx),method)
                        result=entry(idx).(method);
                        times(k,s)=result.time_to_50;
                        fractions(k,s)=result.final_size;
                    end
                end
            end
            props={'Color',colours(m,:),'Marker',markers{m},'MarkerSize',5, ...
                   'LineWidth',1.4,'HandleVisibility','off'};
            for s=1:2
                plot(left,x,times(:,s),styles{s},props{:});
                if row==2
                    plot(right,x,fractions(:,s),styles{s},props{:});
                end
            end
            if row==1
                plot(right,x,times(:,2)-times(:,1),'-',props{:});
            end
        end
    end
    handles=gobjects(1,2+numel(methods));
    for s=1:2
        handles(s)=plot(panels(1),NaN,NaN,styles{s},'Color',[.2 .2 .2],'LineWidth',2);
    end
    for j=1:numel(methods)
        m=methods(j);
        handles(2+j)=plot(panels(1),NaN,NaN,'-','Color',colours(m,:), ...
            'Marker',markers{m},'MarkerSize',6,'LineWidth',1.4);
    end
    key=legend(panels(1),handles,[sites labels(methods)], ...
        'Orientation','horizontal','AutoUpdate','off');
    key.Layout.Tile='south';
end
