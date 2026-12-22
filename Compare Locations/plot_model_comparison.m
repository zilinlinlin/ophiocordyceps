function plot_model_comparison(all_res, p, days)
% PLOT_MODEL_COMPARISON
%
% Line graphs:
%   - One independent figure per scenario for ever infected.
%   - One independent figure per scenario for each SEFD compartment.
%
% Spatial maps:
%   - Ever-infected maps (rows = models, columns = days).
%   - Arrival-day maps and differences from the ODE.

    if nargin < 3
        days = [40 80 120 160];
    end

    models = [{'ode'}, p.methods(:).'];

    nS = numel(all_res);
    nM = numel(models);
    nD = numel(days);

    colors = lines(nM);

    %% EVER-INFECTED LINE GRAPHS
    % One independent figure per starting location.

    for s = 1:nS

        figure('Name', [all_res(s).name ' - ever infected']);
        hold on;

        h = gobjects(0);
        leg = {};

        % --- Deterministic ODE ---
        r = all_res(s).ode;

        h(end+1) = plot(r.t, r.ever_infected, ...
            'k-', 'LineWidth', 2);

        leg{end+1} = 'ODE';

        % --- Stochastic methods ---
        for m = 2:nM

            r = all_res(s).(models{m});

            % Mean
            h(end+1) = plot(r.t, r.ever_infected, ...
                '--', ...
                'Color', colors(m,:), ...
                'LineWidth', 1.5);

            leg{end+1} = [upper(models{m}) ' mean'];

            % Median
            h(end+1) = plot(r.t, ...
                r.statistics.median.ever_infected, ...
                ':', ...
                'Color', colors(m,:), ...
                'LineWidth', 1.8);

            leg{end+1} = [upper(models{m}) ' median'];

        end

        % Formatting
        yline(0.5, ':', 'HandleVisibility', 'off');

        xlabel('Time (days)');
        ylabel('Fraction of population ever infected');

        ylim([0 Inf]);

        title(sprintf('%s: Ever infected (%d successful runs)', ...
            all_res(s).name, p.runs));

        grid on;
        box on;

        legend(h, leg, 'Location', 'southeast');

    end


    %% INDIVIDUAL SEFD COMPARTMENT LINE GRAPHS
    % Four independent figures per starting location.
    % Each figure compares one compartment across all methods.

    compartments = {'Susceptible (S)', ...
                    'Exposed (E)', ...
                    'Fruiting (F)', ...
                    'Dead (D)'};

    for s = 1:nS

        % Loop through the four SEFD compartments.
        for c = 1:4

            % Create a new independent figure for every compartment.
            figure('Name', ...
                [all_res(s).name ' - ' compartments{c}]);

            hold on;

            h = gobjects(0);
            leg = {};

            % --- Deterministic ODE ---
            r = all_res(s).ode;

            h(end+1) = plot(r.t, ...
                r.totals(:,c) ./ r.Ntot, ...
                'k-', ...
                'LineWidth', 2);

            leg{end+1} = 'ODE';

            % --- Stochastic methods ---
            for m = 2:nM

                r = all_res(s).(models{m});

                % Mean population fraction.
                h(end+1) = plot(r.t, ...
                    r.totals(:,c) ./ r.Ntot, ...
                    '--', ...
                    'Color', colors(m,:), ...
                    'LineWidth', 1.5);

                leg{end+1} = [upper(models{m}) ' mean'];

                % Median population fraction.
                h(end+1) = plot(r.t, ...
                    r.statistics.median.totals(:,c) ./ r.Ntot, ...
                    ':', ...
                    'Color', colors(m,:), ...
                    'LineWidth', 1.8);

                leg{end+1} = [upper(models{m}) ' median'];

            end

            % Formatting
            xlabel('Time (days)');
            ylabel('Fraction of total population');

            ylim([0 Inf]);

            title(sprintf('%s: %s (%d successful runs)', ...
                all_res(s).name, compartments{c}, p.runs));

            grid on;
            box on;

            legend(h, leg, 'Location', 'best');

        end

    end


    %% SPATIAL MAPS
    % Retain the original tiled figure structure.

    for s = 1:nS

        %% Ever-infected maps

        figure('Name', [all_res(s).name ' - ever infected maps']);

        tl = tiledlayout(nM, nD, ...
            'TileSpacing', 'compact', ...
            'Padding', 'compact');

        for m = 1:nM

            r = all_res(s).(models{m});

            for d = 1:nD

                nexttile;

                idx = find(r.t >= days(d), 1);

                if isempty(idx)
                    axis off;
                    continue;
                end

                frac = 1 - squeeze(r.U(idx,1,:,:)) ...
                    ./ max(r.Ncell, 1);

                frac(r.Ncell == 0) = NaN;

                draw_map(frac, [0 1], p, all_res(s).seed);

                if m == 1
                    title(sprintf('day %d', days(d)));
                end

                if d == 1
                    row_label(upper(models{m}));
                end

            end

        end

        cb = colorbar;
        cb.Layout.Tile = 'east';
        cb.Label.String = 'fraction ever infected';

        title(tl, [all_res(s).name ': ever infected']);


        %% Arrival maps and difference from ODE

        amax = 0;

        for m = 1:nM

            amax = max(amax, ...
                max(all_res(s).(models{m}).arrival(:), ...
                [], 'omitnan'));

        end

        figure('Name', [all_res(s).name ' - arrival']);

        tl = tiledlayout(nM, 2, ...
            'TileSpacing', 'compact', ...
            'Padding', 'compact');

        ode_arr = all_res(s).ode.arrival;

        dmax = 1;

        for m = 2:nM

            dmax = max(dmax, ...
                max(abs(all_res(s).(models{m}).arrival(:) ...
                - ode_arr(:)), [], 'omitnan'));

        end

        for m = 1:nM

            r = all_res(s).(models{m});

            % Arrival-day map.
            nexttile;

            draw_map(r.arrival, [0 amax], ...
                p, all_res(s).seed);

            colorbar;
            row_label(upper(models{m}));

            if m == 1
                title('arrival day (1% of cell infected)');
            end

            % Difference from the deterministic ODE.
            nexttile;

            if m == 1

                axis off;

            else

                draw_map(r.arrival - ode_arr, ...
                    [-dmax dmax], p, []);

                colorbar;

            end

            if m == 1
                title('stochastic - ODE (days)');
            end

        end

        title(tl, [all_res(s).name ': arrival']);

    end

end


%% HELPER FUNCTION: DRAW MAP

function draw_map(M, lim, p, seed)

    imagesc(M, 'AlphaData', double(~isnan(M)));

    clim(lim);

    axis image off;
    hold on;

    if isfield(p, 'river_col')
        plot(p.river_col, p.river_row, 'c-');
    end

    if ~isempty(seed)
        plot(seed(2), seed(1), 'r*');
    end

end


%% HELPER FUNCTION: ROW LABEL

function row_label(txt)

    text(-0.08, 0.5, txt, ...
        'Units', 'normalized', ...
        'Rotation', 90, ...
        'HorizontalAlignment', 'center', ...
        'FontWeight', 'bold');

end