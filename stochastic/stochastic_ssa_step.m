function [X, elapsed, fired] = stochastic_ssa_step(X, m, limit)
% STOCHASTIC_SSA_STEP  At most one exact continuous-time Markov-chain event.
% Called by stochastic_model in SSA mode, or below the hybrid threshold.
% limit is time to next requested output. If the event lies later, return the
% unchanged state at that output. Exponential memorylessness permits redraw.
% No binomial toolbox is needed for this function or for pure SSA mode.
    rates = [m.beta .* X(:,1) .* X(:,3) ./ m.denom, ...
             m.sigma .* X(:,2), m.gamma .* X(:,3), ...
             bsxfun(@times,X(:,2),m.move_rate)];
    total_rate = sum(rates(:));
    elapsed = limit; fired = false;
    if total_rate == 0, return; end
    wait = -log(max(rand,realmin)) / total_rate;
    if wait > limit, return; end
    elapsed = wait; fired = true;
    cumulative = cumsum(rates(:));
    event = find(cumulative > rand*total_rate,1);
    [cell_id,channel] = ind2sub(size(rates),event);
    if channel <= 3
        X(cell_id,channel) = X(cell_id,channel)-1;
        X(cell_id,channel+1) = X(cell_id,channel+1)+1;
    else
        destination = m.dest(cell_id,channel-3);
        X(cell_id,2) = X(cell_id,2)-1;
        X(destination,2) = X(destination,2)+1;
    end
end
