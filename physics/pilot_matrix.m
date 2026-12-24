function P = pilot_matrix(c, L)
%PILOT_MATRIX  Circular convolution observation matrix of a preamble, Eq. (18).
%
%   P = pilot_matrix(c, L) returns the Np x L matrix
%       P(m, l) = c[(m - l + 1) mod Np], m = 0..Np-1, l = 1..L.

    c = c(:);
    Np = numel(c);
    m = (0:Np-1)';
    idx = mod(m - (0:L-1), Np) + 1;
    P = c(idx);
end
