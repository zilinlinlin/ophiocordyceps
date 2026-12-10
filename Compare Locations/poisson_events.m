function K = poisson_events(a, dt)
% POISSON_EVENTS
% Samples the number of occurrences of each event during dt.
%
% INPUT:
%   a  - vector of event rates
%   dt - time step
%
% OUTPUT:
%   K  - number of occurrences of each event

    a = a(:);

    assert(all(isfinite(a) & a >= 0), ...
        'Event rates must be finite and non-negative.');

    assert(isfinite(dt) && dt > 0, ...
        'Time step must be positive and finite.');

    % Expected number of events during the interval.
    mu = a .* dt;

    % Independently sample each event count.
    K = poissrnd(mu);

end