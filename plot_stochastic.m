function plot_stochastic(ens, deterministic)
% PLOT_STOCHASTIC  Show stochastic uncertainty and an optional ODE trajectory.
% Replaces the uploaded empty placeholder, in this separate distribution.
% Called by run_stochastic.m, or plot_stochastic(ens,det) after any ensemble.
% deterministic needs .t and .ever_infected (the grid ODE already returns them).
    if nargin < 2, deterministic = []; end
    q = ens.quantiles_ever; t = ens.t;
    figure;
    fill([t;flipud(t)],[q(:,1);flipud(q(:,3))],[.8 .88 1], ...
        'EdgeColor','none','DisplayName','95% empirical trajectory range');
    hold on;
    plot(t,q(:,2),'b-','LineWidth',1.5,'DisplayName','stochastic median');
    plot(t,ens.mean_ever,'b--','DisplayName','stochastic mean');
    if ~isempty(deterministic)
        plot(deterministic.t,deterministic.ever_infected,'k-', ...
            'LineWidth',1.5,'DisplayName','ODE');
    end
    yline(.5,':','HandleVisibility','off');
    xlabel('time (days)'); ylabel('fraction ever infected'); grid on;
    title(sprintf('%d runs; P(reach 50%% by final day) = %.2f', ...
        ens.n_runs,ens.probability_reach_50_by_tmax));
    legend('Location','best');
end
