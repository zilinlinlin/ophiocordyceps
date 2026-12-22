function checks=check_report_scenarios()
% Compare the supplied defaults with independent ODE reference calculations.
% Reuses prior ODE checkpoints. Start in the SEFD_scenarios directory.
    report=run_report_scenarios('all','ode');
    ref=readtable(fullfile('reference','spatial_ode.csv'),'TextType','string');
    removal=readtable(fullfile('reference','removal_ode.csv'));
    tests={'river','diffusion','reproduction'};
    refKeys=["river","DE","R0"];
    checks=table();
    for k=1:numel(tests)
        actual=report.(tests{k}).summary;
        expected=ref(ref.scenario==refKeys(k),:);
        for j=1:height(expected)
            mask=actual.Location==expected.location(j) & abs(actual.Value-expected.value(j))<1e-8;
            assert(nnz(mask)==1,'Expected exactly one matching location and parameter value.');
            r=actual(mask,:);
            delta=r.T50MeanCurve-expected.t50_days(j);
            assert((isnan(r.T50MeanCurve) && isnan(expected.t50_days(j))) || ...
                abs(delta)<0.05,'Unexpected crossing time in %s.',tests{k});
            % The supplied high-R0 CSV row is a day-365 observation.
            observed=r.FinalFraction;
            if expected.days(j)==365, observed=r.A365; end
            assert(abs(observed-expected.final_fraction(j))<1e-4,'Fraction mismatch at reference day.');
        end
        checks=[checks;table(string(tests{k}),height(expected),'VariableNames',{'Study','Cases'})]; %#ok<AGROW>
    end
    % Reference values from ODE/ode_results.mat and sensitivity_results.mat.
    base=report.baseline.summary;
    assert(max(abs(base.T50MeanCurve-[173.79876586;184.60615895;191.99233022]))<0.01);
    assert(max(abs(base.FinalFraction-[0.9245285213;0.8565099200;0.8564780163]))<1e-5);
    assert(numel(report.baseline.res{1}(1).ode.t)==3651);
    assert(max(abs(base.A365-base.FinalFraction))<1e-10);
    repro=report.reproduction.summary;
    expectedR0=[0.3760107180 0.3757169287; 0.8565765386 0.8565765179; ...
                0.9905281863 0.9905281853];
    assert(all(repro.Days==1095) && max(abs(repro.FinalFraction-expectedR0(:)))<1e-5);
    x=report.removal.summary;
    assert(height(x)==61 && max(abs(x.Value-removal.r_per_day))<1e-10);
    A500=cellfun(@(c)interp1(c.ode.t,c.ode.ever_infected,500),report.removal.res);
    assert(max(abs(x.A365-removal.A365))<1e-4 && max(abs(A500-removal.A500))<1e-4);
    assert(all(x.Days==1095) && abs(x.FinalFraction(21)-0.2685810255)<1e-4);
    assert(all(x.TheoryLimit(x.R0<=1)==0));
    valid=isfinite(removal.t50_to_day500);
    assert(isequal(valid,x.T50MeanCurve<=500));
    assert(max(abs(x.T50MeanCurve(valid)-removal.t50_to_day500(valid)))<0.05);
    assert(all(diff(x.FinalFraction)<1e-6));
    assert(isequal(report.wave.ode.distance,(5:35)'));
    assert(abs(report.wave.ode.measured-0.60754532)<0.01);
    assert(abs(report.wave.ode.theory-0.54480338)<1e-5);
    names={'population','single_node','spread','snapshots','arrival', ...
        'compartments','removal','river','sensitivity','wave_speed'};
    for k=1:numel(names)
        path=fullfile(report.results_folder,'figures','ode',names{k});
        assert(isfile([path '.png']) && isfile([path '.fig']),'Missing figure %s.',names{k});
    end
    checks=[checks;table("removal",height(x),'VariableNames',{'Study','Cases'})];
    disp(checks);
    fprintf('Passed baseline, sweep, wave-speed and figure checks.\n');
end
