function guard = rng_guard(seed)
% Seed the global RNG; the returned onCleanup restores the caller's state.
    old = rng;
    guard = onCleanup(@() rng(old));
    rng(seed, 'twister');
end