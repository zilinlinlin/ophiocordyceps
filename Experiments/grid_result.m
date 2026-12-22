function res = grid_result(t, U, p)
% GRID_RESULT Common ODE/SDE summary of a [time, S/E/F/D, row, col] field.
% A componentwise median field need not conserve population; its error is
% reported honestly rather than rescaling it and changing the median.
    T = numel(t);
    res.t = t(:);
    res.U = U;
    res.totals = reshape(sum(sum(double(U),4),3), T, 4);
    res.yd = res.totals';
    res.Ntot = sum(p.Ncell(:));
    res.ever_infected = (res.Ntot-res.totals(:,1))/res.Ntot;
    res.final_size = res.ever_infected(end);
    res.time_to_50 = NaN;
    k = find(res.ever_infected>=0.5, 1);
    if ~isempty(k)
        res.time_to_50 = res.t(k);
        if k>1
            f0 = res.ever_infected(k-1); f1 = res.ever_infected(k);
            res.time_to_50 = res.t(k-1)+(0.5-f0)/(f1-f0)*(res.t(k)-res.t(k-1));
        end
    end
    res.conservation_error = max(abs(sum(res.totals,2)-res.Ntot));
    S = reshape(double(U(:,1,:,:)), T, p.nr*p.nc);
    N = p.Ncell(:).';
    hit = (N-S)./max(N,1)>=0.01;
    [reached, first] = max(hit,[],1);
    arrival = nan(1,numel(N));
    valid = logical(reached) & N>0;
    arrival(valid) = res.t(first(valid));
    res.arrival = reshape(arrival,p.nr,p.nc);
end
