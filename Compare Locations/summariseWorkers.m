function summary = summariseWorkers(data)
    % Worker-local function indices differ. Match by name and source file.
    nWorkers = numel(data);
    rows = cell(nWorkers,1);
    for w = 1:nWorkers
        f = data(w).FunctionTable;
        if isempty(f), continue; end
        names = string({f.FunctionName});
        files = string({f.FileName});
        calls = [f.NumCalls];
        seconds = [f.TotalTime];
        rows{w} = table(names(:),files(:),repmat(w,numel(f),1), ...
            calls(:),seconds(:),'VariableNames', ...
            {'FunctionName','FileName','Worker','Calls','Seconds'});
    end
    active = ~cellfun(@isempty,rows);
    if ~any(active)
        warning('No worker functions recorded. Check p.runs and the parallel ensemble function.');
        summary = table(strings(0,1),strings(0,1),'VariableNames',{'FunctionName','FileName'});
        return
    end
    records = vertcat(rows{active});
    [group,names,files] = findgroups(records.FunctionName,records.FileName);
    times = accumarray([group,records.Worker],records.Seconds,[numel(names),nWorkers]);
    calls = accumarray(group,records.Calls);
    summary = table(names,calls,sum(times,2),max(times,[],2), ...
        'VariableNames',{'FunctionName','NumCalls','WorkerSeconds','MaxWorkerSeconds'});
    for w = 1:nWorkers
        summary.(sprintf('Worker%d_s',w)) = times(:,w);
    end
    summary.FileName = files;
    summary = sortrows(summary,'WorkerSeconds','descend');
end
