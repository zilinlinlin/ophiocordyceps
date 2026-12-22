function [K, tau] = gillespie_event(a)
% GILLESPIE_EVENT
% Samples one event from a vector of non-negative propensities.
%
% INPUT:
%   a   - column vector of event rates
%
% OUTPUT:
%   K   - vector identifying the selected event
%   tau - waiting time until the selected event

    a = a(:);

    assert(all(isfinite(a) & a >= 0), ...
        'Event rates must be finite and non-negative.');

    K = zeros(size(a));

    % Total rate of all possible events.
    a0 = sum(a);

    % No events are possible.
    if a0 == 0
        tau = Inf;
        return;
    end

    % Sample the exponential waiting time.
    tau = -log(max(rand, realmin)) / a0;

    % Select one event using its relative propensity.
    threshold = rand * a0;

    j = find(cumsum(a) > threshold, 1, 'first');

    % Exactly one event occurs.
    K(j) = 1;

end