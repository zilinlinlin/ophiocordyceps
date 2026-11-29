function Xnext = stochastic_step(X, m, h)
% STOCHASTIC_STEP  One bounded, approximate binomial/multinomial leap.
% Called by stochastic_model when the selected method permits leaping.
% Every draw uses the OLD state: new infections/migrants wait until next step.
% No person can progress AND move in the same leap. This is an approximation
% to continuous time (where several events per person per interval can occur).
% Requires binornd from Statistics and Machine Learning Toolbox.
    S = X(:,1); E = X(:,2); F = X(:,3);
    infection_probability = -expm1(-m.beta .* F ./ m.denom * h);
    new_E = binornd(S, infection_probability);
    finished_F = binornd(F, -expm1(-m.gamma*h));

    % Each existing E either stays, progresses, or makes ONE neighbouring jump.
    active = find(E > 0 & m.E_rate > 0);
    rate = m.E_rate(active);
    exits = binornd(E(active), -expm1(-rate*h));
    remaining_people = exits;
    weights = [m.sigma*ones(size(active)), m.move_rate(active,:)];
    progressed = zeros(m.n,1); incoming = zeros(m.n,1);

    % Conditional binomials sample a multinomial without a per-person loop.
    % Category 1 = E->F; categories 2..5 = north/south/west/east jumps.
    for category = 1:5
        category_rate = weights(:,category);
        % Re-sum remaining weights rather than subtracting them repeatedly.
        % The last nonzero category then has probability exactly one.
        remaining_rate = sum(weights(:,category:end),2);
        probability = zeros(size(active));
        ok = remaining_rate > 0;
        probability(ok) = category_rate(ok) ./ remaining_rate(ok);
        probability = min(1,max(0,probability)); % roundoff protection only
        count = binornd(remaining_people, probability);
        if category == 1
            progressed(active) = count;
        else
            destination = m.dest(active,category-1);
            incoming = incoming + accumarray(destination,count,[m.n,1]);
        end
        remaining_people = remaining_people - count;
    end
    % Every sampled E exit must be allocated to exactly one category.
    assert(all(remaining_people == 0), 'Multinomial allocation lost an exit.');
    Xnext = X;
    Xnext(:,1) = S - new_E;
    Xnext(:,2) = E + new_E + incoming;
    Xnext(active,2) = Xnext(active,2) - exits;
    Xnext(:,3) = F + progressed - finished_F;
    Xnext(:,4) = X(:,4) + finished_F;
end
