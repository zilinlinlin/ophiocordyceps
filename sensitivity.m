%% SENSITIVITY  How the main results depend on the uncertain parameters.
%  Reruns King's Cross vs Morden on the London grid for:
%   (a) D_E across the TfL range      : 1.3, 2.5, 3.6 km^2/day
%   (b) R0 across the COVID-19 range  : 1.4, 2.79, 6.49 (Liu et al. 2020),
%       changed through the Wells-Riley exposure time
%  One parameter is changed at a time; everything else stays at its default.
%  Output: printed tables, one figure, sensitivity_results.mat
%  Run time: about 10 grid runs (the R0 runs simulate 3 years).
clear; clc; close all;

p0 = params_default();
names  = {'King''s Cross', 'Morden'};
starts = {p0.kings_cross, p0.morden};

%% (a) D_E: how far exposed people travel
DE_values = [1.3 2.5 3.6];
t50_DE = nan(numel(DE_values), 2);
fs_DE  = nan(numel(DE_values), 2);
fprintf('--- Sensitivity to D_E (R0 = %.2f) ---\n', p0.R0);
for k = 1:numel(DE_values)
    p = p0;
    p.DE = DE_values(k);
    for s = 1:2
        res = run_from(p, starts{s});
        t50_DE(k, s) = res.time_to_50;
        fs_DE(k, s)  = res.final_size;
    end
    fprintf('D_E = %.1f: KX 50%% at %6.1f d | Morden at %6.1f d | gap %5.1f d | final size %.3f\n', ...
            DE_values(k), t50_DE(k,1), t50_DE(k,2), t50_DE(k,2) - t50_DE(k,1), fs_DE(k,1));
end

%% (b) R0: how infectious corpses are (via exposure time)
R0_values = [1.4 p0.R0 6.49];
t50_R0 = nan(numel(R0_values), 2);
fs_R0  = nan(numel(R0_values), 2);
exposure = nan(size(R0_values));
fprintf('\n--- Sensitivity to R0 (D_E = %.1f) ---\n', p0.DE);
for k = 1:numel(R0_values)
    p = p0;
    p.exposure_min = p0.exposure_min * R0_values(k) / p0.R0;   % beta is proportional to exposure
    [p.beta, p.R0] = wells_riley_beta(p);
    p.tmax = 1095;                                             % 3 years: slow outbreaks at low R0
    exposure(k) = p.exposure_min;
    for s = 1:2
        res = run_from(p, starts{s});
        t50_R0(k, s) = res.time_to_50;
        fs_R0(k, s)  = res.final_size;
    end
    fprintf('R0 = %.2f (exposure %.2f min/day): KX %6.1f d | Morden %6.1f d | gap %5.1f d | final size %.3f\n', ...
            p.R0, exposure(k), t50_R0(k,1), t50_R0(k,2), t50_R0(k,2) - t50_R0(k,1), fs_R0(k,1));
end
fprintf('(NaN = 50%% of London is never reached)\n');

save('sensitivity_results.mat', 'DE_values', 't50_DE', 'fs_DE', ...
     'R0_values', 'exposure', 't50_R0', 'fs_R0', 'names');

%% Plot
figure('Position', [100 100 1000 650]);
subplot(2,2,1); plot(DE_values, t50_DE, 'o-', 'LineWidth', 1.5);
xlabel('D_E (km^2/day)'); ylabel('time to 50% (days)'); legend(names, 'Location', 'best');
title('Time to 50% vs D_E'); grid on;
subplot(2,2,2); plot(DE_values, t50_DE(:,2) - t50_DE(:,1), 'ko-', 'LineWidth', 1.5);
xlabel('D_E (km^2/day)'); ylabel('Morden - King''s Cross (days)');
title('Effect of start location vs D_E'); grid on;
subplot(2,2,3); plot(R0_values, t50_R0, 'o-', 'LineWidth', 1.5);
xlabel('R_0'); ylabel('time to 50% (days)'); legend(names, 'Location', 'best');
title('Time to 50% vs R_0 (missing = never reached)'); grid on;
subplot(2,2,4);
plot(R0_values, fs_R0(:,1), 'o-',  'LineWidth', 2.5, 'MarkerSize', 9); hold on;
plot(R0_values, fs_R0(:,2), 's--', 'LineWidth', 1.2, 'MarkerSize', 5);
yline(0.5, ':');
xlabel('R_0'); ylabel('final size'); legend(names, 'Location', 'best');
title('Final size vs R_0'); grid on;

%% Local function
function res = run_from(p, cell_rc)
    E0grid = zeros(p.nr, p.nc);
    E0grid(cell_rc(1), cell_rc(2)) = p.E0;
    res = run_grid_scenario(p, E0grid);
end
