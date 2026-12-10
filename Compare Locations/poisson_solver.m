function [t,y,te,info] = poisson_solver(odefun, tspan, y0, p)
    [t,y,te,info] = tau_leap_solver(odefun, tspan, y0, p, 'poisson');
end