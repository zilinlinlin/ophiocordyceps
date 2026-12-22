function [q, E0grid] = seed_at(q, rc)
    E0grid = zeros(q.nr, q.nc);
    E0grid(rc(1), rc(2)) = q.E0;
end
