function Qerr = err_cov(A, st2, N)
%ERR_COV  Closed-form conditional estimation-error output covariance.
%
%   Qerr = err_cov(A, st2, N) computes
%       Qerr = sum_{r=1}^L 2 * st2(r) * S_r * (A * A') * S_r'
%   where S_r is the circular shift by r - 1 samples. Uses direct circular
%   indexing of A*A' rather than forming dense permutation matrices.

    st2 = st2(:);
    L = numel(st2);
    AAH = A * A';
    Qerr = zeros(N, N);
    base = (0:N-1);
    for r = 1:L
        if st2(r) == 0
            continue;
        end
        idx = mod(base - (r - 1), N) + 1;
        Qerr = Qerr + (2 * st2(r)) * AAH(idx, idx);
    end
    Qerr = 0.5 * (Qerr + Qerr'); % enforce exact Hermitian symmetry
end
