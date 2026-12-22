clear;
clc;
close all;

pool = gcp('nocreate');

if isempty(pool)
    pool = parpool('Processes',6);
end

report = run_report_scenarios('all','all',42);

disp(report.timing);