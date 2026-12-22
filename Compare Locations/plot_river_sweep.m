function plot_river_sweep(sweep, p, kShow)
% PLOT_RIVER_SWEEP  Thames-permeability sweep, ODE vs each stochastic model.
%   Fig 1: time to 50% vs permeability   (one panel per start location)
%   Fig 2: final size vs permeability
%   Fig 3: fraction of attempts that faded vs permeability (stochastic only)
%   Fig 4: ever-infected curves with run-to-run spread at permeability index kShow
%   sweep.res{k}(s).(model) as returned by run_scenarios.
    perm = sweep.perm_vals(:).';
    models = [{'ode'}, p.methods(:).'];
    nP = numel(perm); nL = numel(sweep.names); nM = numel(models);
    colors = lines(nM); colors(1,:) = [0 0 0];

    % ---- collect summary tables [perm x location x model] ----
    t50 = nan(nP,nL,nM); t50run = t50; fs = t50; faded = t50;
    for k = 1:nP
        if isempty(sweep.res{k}), continue; end
        for s = 1:nL
            for m = 1:nM
                r = sweep.res{k}(s).(models{m});
                t50(k,s,m) = r.time_to_50;          % ODE: event time; SDE: 50% of mean field
                if m == 1
                    t50run(k,s,m) = r.time_to_50;
                    fs(k,s,m)     = r.final_size;
                else
                    t50run(k,s,m) = r.statistics.mean.time_to_50;  % conditional on reaching 50%
                    fs(k,s,m)     = r.statistics.mean.final_size;
                    faded(k,s,m)  = r.faded_frac;
                end
            end
        end
    end

    %% Fig 1: time to 50%
    figure; tl = tiledlayout(1, nL, 'TileSpacing', 'compact');
    for s = 1:nL
        nexttile; hold on;
        for m = 1:nM
            plot(perm, t50(:,s,m), '-o', 'Color', colors(m,:), 'LineWidth', 1.6, ...
                 'DisplayName', upper(models{m}));
            if m > 1
                plot(perm, t50run(:,s,m), ':^', 'Color', colors(m,:), 'LineWidth', 1.2, ...
                     'HandleVisibility', 'off');
            end
        end
        set(gca, 'XDir', 'reverse');
        xlabel('river permeability (1 = like land, 0 = closed)');
        ylabel('time to 50% ever infected (days)');
        title(sweep.names{s}); grid on; legend('Location', 'northwest');
    end
    title(tl, 'Time to 50%: solid = ODE / 50% of mean field, dotted = mean of per-run t50');

    %% Fig 2: final size
    figure; tl = tiledlayout(1, nL, 'TileSpacing', 'compact');
    for s = 1:nL
        nexttile; hold on;
        for m = 1:nM
            plot(perm, fs(:,s,m), '-o', 'Color', colors(m,:), 'LineWidth', 1.6, ...
                 'DisplayName', upper(models{m}));
        end
        set(gca, 'XDir', 'reverse');
        xlabel('river permeability'); ylabel('final size (fraction ever infected)');
        title(sweep.names{s}); grid on; legend('Location', 'best');
    end
    title(tl, 'Final size');

    %% Fig 3: fade-out fraction
    figure; tl = tiledlayout(1, nL, 'TileSpacing', 'compact');
    for s = 1:nL
        nexttile; hold on;
        for m = 2:nM
            plot(perm, 100*faded(:,s,m), '-s', 'Color', colors(m,:), 'LineWidth', 1.6, ...
                 'DisplayName', upper(models{m}));
        end
        set(gca, 'XDir', 'reverse');
        xlabel('river permeability'); ylabel('attempts that faded (%)');
        title(sweep.names{s}); grid on; legend('Location', 'best');
    end
    title(tl, 'Fade-out fraction');

    %% Fig 4: ever-infected curves with spread at one permeability
    if nargin < 3 || isempty(kShow)
        kShow = find(perm == p.river_perm, 1);
        if isempty(kShow), kShow = min(2, nP); end
    end
    if isempty(sweep.res{kShow}), warning('No results at index %d.', kShow); return; end
    figure; tl = tiledlayout(1, nL, 'TileSpacing', 'compact');
    for s = 1:nL
        nexttile; hold on;
        ode = sweep.res{kShow}(s).ode;
        plot(ode.t, ode.ever_infected, '-', 'Color', colors(1,:), 'LineWidth', 2, ...
             'DisplayName', 'ODE');
        for m = 2:nM
            ens = sweep.res{kShow}(s).(models{m});
            ever_runs = (ens.Ntot - reshape(ens.totals_runs(:,1,:), numel(ens.t), ens.n_runs)) / ens.Ntot;
            mu = ens.statistics.mean.ever_infected;  band = std(ever_runs, 0, 2);
            fill([ens.t; flipud(ens.t)], [mu+band; flipud(mu-band)], colors(m,:), ...
                 'EdgeColor', 'none', 'FaceAlpha', 0.15, 'HandleVisibility', 'off');
            plot(ens.t, mu, '--', 'Color', colors(m,:), 'LineWidth', 1.5, ...
                 'DisplayName', [upper(models{m}) ' mean']);
            plot(ens.t, ens.statistics.median.ever_infected, ':', 'Color', colors(m,:), ...
                 'LineWidth', 1.5, 'DisplayName', [upper(models{m}) ' median']);
        end
        yline(0.5, 'k:', 'HandleVisibility', 'off');
        xlabel('time (days)'); ylabel('fraction ever infected');
        title(sweep.names{s}); grid on; legend('Location', 'southeast');
    end
    title(tl, sprintf('river permeability %.2f: ODE vs stochastic models (shaded = ±1 SD)', perm(kShow)));
end