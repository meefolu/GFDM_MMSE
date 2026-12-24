function h = draw_taps(Vr, theta, var_pc, rng_stream, n_draws)
%DRAW_TAPS  Draw Rician channel (or LMMSE estimate) taps using an explicit RandStream.
%
%   h = draw_taps(Vr, theta, var_pc, rng_stream) draws an L x 1 complex tap
%   vector h(r) = Vr(r)*exp(1i*theta) + z(r), where Re(z(r)) and Im(z(r))
%   are i.i.d. N(0, var_pc(r)).
%
%   h = draw_taps(Vr, theta, var_pc, rng_stream, n_draws) draws L x n_draws.

    if nargin < 5 || isempty(n_draws)
        n_draws = 1;
    end
    Vr = Vr(:);
    var_pc = var_pc(:);
    L = numel(Vr);
    sd = sqrt(var_pc);

    zr = sd .* stream_randn(rng_stream, L, n_draws);
    zi = sd .* stream_randn(rng_stream, L, n_draws);
    h = (Vr * cos(theta) + zr) + 1i * (Vr * sin(theta) + zi);
end
