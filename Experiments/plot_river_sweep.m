function fig=plot_river_sweep(sweep,~,varargin)
% PLOT_RIVER_SWEEP Compare both locations and all available solvers.
% The optional third argument is accepted for existing saved-sweep calls.
    rho=sweep.perm_vals(:);
    assert(numel(rho)==numel(sweep.res),'Sweep entries and permeability values differ.');
    [rho,order]=sort(rho);
    candidates={'ode','gillespie','poisson','binomial','sde'};
    labels={'ODE','Gillespie','Poisson','Binomial','SDE'};
    markers={'o','s','^','d','v'};
    available=false(size(candidates));
    for k=1:numel(order)
        entry=sweep.res{order(k)};
        if isstruct(entry)
            available=available | isfield(entry,candidates);
        end
    end
    methods=reshape(find(available),1,[]);
    assert(~isempty(methods),'No completed cases in the river sweep.');

    nSites=numel(sweep.names);
    % Fixed method colours even when only a subset is selected.
    colours=[35 35 35; 0 114 178; 213 94 0; 0 145 106; 174 75 147]/255;
    styles=repmat({'-'},1,nSites);
    for s=1:nSites
        if contains(sweep.names{s},'Morden','IgnoreCase',true)
            styles{s}='--';
        end
    end

    fig=figure('Name','River permeability','Color','w','Position',[60 80 1060 480]);
    layout=tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
    fields={'time_to_50','final_size'};
    ylabels={'Time to 50% ever infected (days)','Final fraction ever infected'};
    for panel=1:2
        ax=nexttile(layout);
        hold(ax,'on');
        for s=1:nSites
            for m=methods
                y=nan(size(rho));
                for k=1:numel(rho)
                    entry=sweep.res{order(k)};
                    if numel(entry)>=s && isfield(entry(s),candidates{m})
                        y(k)=entry(s).(candidates{m}).(fields{panel});
                    end
                end
                plot(ax,rho,y,'LineStyle',styles{s},'Color',colours(m,:), ...
                    'Marker',markers{m},'MarkerSize',5,'LineWidth',1.4, ...
                    'HandleVisibility','off');
            end
        end
        xticks(ax,unique(rho));
        if numel(rho)>1
            pad=0.035*(max(rho)-min(rho));
            xlim(ax,[min(rho)-pad max(rho)+pad]);
        end
        xlabel(ax,'River permeability');
        ylabel(ax,ylabels{panel});
        grid(ax,'on');
        if panel==1, keyAxes=ax; end
    end

    % Shared key identifies methods and locations independently.
    siteKey=gobjects(1,nSites);
    for s=1:nSites
        siteKey(s)=plot(keyAxes,NaN,NaN,styles{s},'Color',[.2 .2 .2],'LineWidth',2);
    end
    methodKey=gobjects(1,numel(methods));
    for j=1:numel(methods)
        m=methods(j);
        methodKey(j)=plot(keyAxes,NaN,NaN,'LineStyle','-','Color',colours(m,:), ...
            'Marker',markers{m},'MarkerSize',6,'LineWidth',1.15);
    end
    key=legend(keyAxes,[siteKey methodKey],[sweep.names(:).' labels(methods)], ...
        'Orientation','horizontal','AutoUpdate','off');
    key.Layout.Tile='south';
    if any(methods~=1)
        caption='Stochastic ensemble means. Missing points indicate no crossing or no retained runs.';
        xlabel(layout,caption,'FontSize',9);
    end
end
