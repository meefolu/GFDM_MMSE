function P = mix_weights(A)
%MIX_WEIGHTS  Exact eigenmode mixing weights pi_{j,n} = |[F*A]_{j,n}|^2, Lemma 1.
%
%   P = mix_weights(A) returns the N x N matrix P with P(j, n) = pi_{j,n}.
%   Each column sums to 1 when A has unit-norm columns.

    N = size(A, 1);
    P = abs(fft(A, [], 1) / sqrt(N)).^2;
end
