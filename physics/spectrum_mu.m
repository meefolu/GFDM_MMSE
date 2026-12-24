function [sv, mu, eps_val] = spectrum_mu(K, S, g)
%SPECTRUM_MU  Closed-form singular values of A, Theorem 1, Eqs. (44)-(45).
%
%   [sv, mu, eps_val] = spectrum_mu(K, S, g) evaluates:
%       mu(t+1, l+1) = sum_{r=0}^{K-1} Ghat[(r*S + t) mod N] * exp(-1i*2*pi*r*l/K)
%   for t = 0..S-1, l = 0..K-1, returning singular values sv = sort(|mu|/sqrt(K), 'descend')
%   and eps_val = max_{t,l} ||mu(t,l)|^2 / K - 1| = ||A'*A - I||_2.

    N = K * S;
    Gh = fft(g(:));
    % Reshape Gh into S x K where row (t+1), col (r+1) holds Ghat[r*S + t]
    G_mat = reshape(Gh, S, K);
    % FFT along dimension 2 computes sum_{r=0}^{K-1} G_mat(t+1, r+1) * exp(-1i*2*pi*r*l/K)
    mu = fft(G_mat, K, 2);
    sv = sort(abs(mu(:)) / sqrt(K), 'descend');
    eps_val = max(abs(sv.^2 - 1));
end
