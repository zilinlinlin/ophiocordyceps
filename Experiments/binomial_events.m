function K = binomial_events(n, r, dt, approxVar)
% approxVar (optional): where n*p*(1-p) >= approxVar, use a rounded, clamped
% normal draw instead of binornd. Default Inf = always exact.
    if nargin < 4 || isempty(approxVar), approxVar = Inf; end

    n = n(:);
    r = r(:);

    assert(numel(n) == numel(r), ...
        'Population and rate vectors must match.');
    assert(all(isfinite(n) & n >= 0 & n == round(n)), ...
        'Populations must be non-negative integers.');
    assert(all(isfinite(r) & r >= 0), ...
        'Rates must be finite and non-negative.');
    assert(isfinite(dt) && dt > 0, ...
        'Time step must be positive and finite.');

    probability = -expm1(-r .* dt);

    K = zeros(size(n));
    v = n .* probability .* (1 - probability);
    big   = v >= approxVar;
    small = ~big & n > 0 & probability > 0;

    % For large pools with rare events, skip directly between successes.
    % Geometric gaps give a binomial count, including for the complement.
    rare = min(probability,1-probability);
    skip = small & n >= 128 & n.*rare <= 64;
    direct = small & ~skip;
    if any(direct)
        K(direct) = binornd(n(direct),probability(direct));
    end
    if any(skip)
        remaining = n;
        logFailure = log1p(-rare);
        idx = find(skip & rare > 0);
        while ~isempty(idx)
            gap = 1 + floor(log(rand(size(idx)))./logFailure(idx));
            remaining(idx) = remaining(idx) - gap;
            idx = idx(remaining(idx) >= 0);
            K(idx) = K(idx) + 1;
            idx = idx(remaining(idx) > 0);
        end
        complement = skip & probability > 0.5;
        K(complement) = n(complement) - K(complement);
    end
    K(big)   = min(max(round(n(big).*probability(big) + ...
                       sqrt(v(big)).*randn(nnz(big), 1)), 0), n(big));
end
