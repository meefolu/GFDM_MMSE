function A = gfdm_matrix(K, S, g)
%GFDM_MATRIX  GFDM modulation matrix A, Eq. (1).
%
%   A = gfdm_matrix(K, S, g) builds the N x N matrix (N = K*S) with columns
%   indexed by (s, k) with k fastest (s = 0..S-1, k = 0..K-1):
%       A(n, (s, k)) = g[(n - s*K) mod N] * exp(1i * 2 * pi * n * k / K).
%   Each column has unit Euclidean norm when ||g||_2 = 1.

    N = K * S;
    g = g(:);
    assert(numel(g) == N, 'gfdm_matrix:SizeMismatch', 'Prototype length must equal K*S.');

    n = (0:N-1)';
    E = exp(1i * 2 * pi * (n * (0:K-1)) / K); % N x K subcarrier matrix
    A = zeros(N, N);
    for s = 0:S-1
        gs = g(mod(n - s * K, N) + 1);
        col_idx = s * K + (1:K);
        A(:, col_idx) = gs .* E;
    end
end
