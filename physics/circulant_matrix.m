function C = circulant_matrix(c)
%CIRCULANT_MATRIX  Construct the N x N circulant matrix with first column c.

    c = c(:);
    N = numel(c);
    idx = mod((0:N-1)' - (0:N-1), N) + 1;
    C = c(idx);
end
