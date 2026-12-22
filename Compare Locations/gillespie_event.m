function [K,tau] = gillespie_event(a,indexOnly)
% Return a one-hot event vector by default, or its index for the grid solver.
    if nargin < 2, indexOnly = false; end
    a = a(:);
    assert(all(isfinite(a) & a >= 0),'Event rates must be finite and non-negative.');
    cumulative = cumsum(a);
    j = [];
    tau = Inf;
    if ~isempty(cumulative) && cumulative(end) > 0
        total = cumulative(end);
        tau = -log(max(rand,realmin))/total;
        j = find(cumulative > rand*total,1,'first');
        if isempty(j)
            j = find(a > 0,1,'last');
        end
    end
    if indexOnly
        K = j;
    else
        K = zeros(size(a));
        if ~isempty(j), K(j) = 1; end
    end
end
