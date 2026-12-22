function check_parallel_pool()
% Run at an idle prompt. The second test starts a new worker profile.
    pool = gcp('nocreate');
    if isempty(pool)
        pool = parpool('Processes',6);
    end
    fprintf('Pool has %d workers.\n',pool.NumWorkers);
    mpiprofile off;
    runTest('Worker profiling OFF');
    mpiprofile on;
    cleanup = onCleanup(@() mpiprofile('off')); %#ok<NASGU>
    runTest('Worker profiling ON');
end

function runTest(label)
    fprintf('%s - starting\n',label);
    started = tic;
    result = zeros(1,6);
    parfor (k = 1:6,6)
        result(k) = sum(sqrt(1:10000)) + k;
    end
    assert(all(isfinite(result)) && all(result>0));
    fprintf('%s - passed in %.2f seconds\n',label,toc(started));
end
