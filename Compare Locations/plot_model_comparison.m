function plot_model_comparison(all_res, p, days)
% Figure 1: ever-infected curves, one panel per scenario (ODE + each method mean/median).
% Figure 2+: per scenario, ever-infected maps (rows = models, columns = days).
% Figure 3+: per scenario, arrival-day maps and difference from the ODE.
    if nargin < 3, days = [40 80 120 160]; end
    models = [{'ode'}, p.methods(:).'];
    nS = numel(all_res); nM = numel(models); nD = numel(days);
    colors = lines(nM);

    %% Figure 1: time curves
    figure; tl = tiledlayout(1, nS, 'TileSpacing', 'compact');
    for s = 1:nS
        nexttile; hold on; h = []; leg = {};
        r = all_res(s).ode;
        h(end+1) = plot(r.t, r.ever_infected, 'k-', 'LineWidth', 2); leg{end+1} = 'ODE';
        for m = 2:nM
            r = all_res(s).(models{m});
            h(end+1) = plot(r.t, r.ever_infected, '--', 'Color', colors(m,:), 'LineWidth', 1.5);
            leg{end+1} = [upper(models{m}) ' mean'];
            h(end+1) = plot(r.t, r.statistics.median.ever_infected, ':', 'Color', colors(m,:), 'LineWidth', 1.8);
            leg{end+1} = [upper(models{m}) ' median'];
        end
        yline(0.5, ':');
        xlabel('time (days)'); ylabel('fraction of London ever infected');
        title(all_res(s).name); grid on; legend(h, leg, 'Location', 'southeast');
    end
    title(tl, sprintf('ODE vs stochastic models (%d successful runs each)', p.runs));

    %% Figure 2+: Individual compartment populations over time
% One figure per scenario, with four subplots comparing
% the ODE and all selected stochastic methods.

compartments = {'Susceptible (S)', ...
                'Exposed (E)', ...
                'Fruiting (F)', ...
                'Dead (D)'};

for s = 1:nS

    figure('Name', [all_res(s).name ' - SEFD populations']);

    tl = tiledlayout(2, 2, ...
        'TileSpacing', 'compact', ...
        'Padding', 'compact');

    % Loop through the four SEFD compartments.
    for c = 1:4

        nexttile;
        hold on;

        h = gobjects(0);
        leg = {};

        % --- Deterministic ODE ---
        r = all_res(s).ode;

        h(end+1) = plot(r.t, r.totals(:,c) ./ r.Ntot, ...
            'k-', ...
            'LineWidth', 2);

        leg{end+1} = 'ODE';

        % --- Stochastic methods ---
        for m = 2:nM

            r = all_res(s).(models{m});

            % Mean population of compartment c.
            h(end+1) = plot(r.t, r.totals(:,c) ./ r.Ntot, ...
                '--', ...
                'Color', colors(m,:), ...
                'LineWidth', 1.5);

            leg{end+1} = [upper(models{m}) ' mean'];

            % Median population of compartment c.
            h(end+1) = plot(r.t, ...
                r.statistics.median.totals(:,c) ./ r.Ntot, ...
                ':', ...
                'Color', colors(m,:), ...
                'LineWidth', 1.8);

            leg{end+1} = [upper(models{m}) ' median'];

        end

        % Formatting.
        xlabel('time (days)');
        ylabel('fraction of total population');
        ylim([0, 1])
        title(compartments{c});

        ylim([0 Inf]);
        grid on;
        box on;

        legend(h, leg, 'Location', 'best');

    end

    title(tl, sprintf( ...
        '%s: SEFD populations (%d successful runs each)', ...
        all_res(s).name, p.runs));

end

    for s = 1:nS
        %% Ever-infected maps
        figure('Name', [all_res(s).name ' - ever infected']);
        tl = tiledlayout(nM, nD, 'TileSpacing', 'compact', 'Padding', 'compact');
        for m = 1:nM
            r = all_res(s).(models{m});
            for d = 1:nD
                nexttile;
                idx = find(r.t >= days(d), 1);
                if isempty(idx), axis off; continue; end
                frac = 1 - squeeze(r.U(idx,1,:,:)) ./ max(r.Ncell, 1);
                frac(r.Ncell == 0) = NaN;
                draw_map(frac, [0 1], p, all_res(s).seed);
                if m == 1, title(sprintf('day %d', days(d))); end
                if d == 1, row_label(upper(models{m})); end
            end
        end
        cb = colorbar; cb.Layout.Tile = 'east'; cb.Label.String = 'fraction ever infected';
        title(tl, [all_res(s).name ': ever infected']);

        %% Arrival maps and difference from ODE
        amax = 0;
        for m = 1:nM
            amax = max(amax, max(all_res(s).(models{m}).arrival(:), [], 'omitnan'));
        end
        figure('Name', [all_res(s).name ' - arrival']);
        tl = tiledlayout(nM, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
        ode_arr = all_res(s).ode.arrival;
        dmax = 1;
        for m = 2:nM
            dmax = max(dmax, max(abs(all_res(s).(models{m}).arrival(:) - ode_arr(:)), [], 'omitnan'));
        end
        for m = 1:nM
            r = all_res(s).(models{m});
            nexttile; draw_map(r.arrival, [0 amax], p, all_res(s).seed);
            colorbar; row_label(upper(models{m}));
            if m == 1, title('arrival day (1% of cell infected)'); end
            nexttile;
            if m == 1
                axis off;
            else
                draw_map(r.arrival - ode_arr, [-dmax dmax], p, []);
                colorbar;
            end
            if m == 1, title('stochastic - ODE (days)'); end
        end
        title(tl, [all_res(s).name ': arrival']);
    end
end

function draw_map(M, lim, p, seed)
    imagesc(M, 'AlphaData', double(~isnan(M))); clim(lim);
    axis image off; hold on;
    if isfield(p, 'river_col'), plot(p.river_col, p.river_row, 'c-'); end
    if ~isempty(seed), plot(seed(2), seed(1), 'r*'); end
end

function row_label(txt)
    text(-0.08, 0.5, txt, 'Units', 'normalized', 'Rotation', 90, ...
         'HorizontalAlignment', 'center', 'FontWeight', 'bold');
end
