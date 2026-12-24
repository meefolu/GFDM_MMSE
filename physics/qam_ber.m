function Pb = qam_ber(gam, M)
%QAM_BER  Exact square M-QAM bit error rate at a given SINR (Cho & Yoon).

    sq  = sqrt(M);
    nb  = log2(sq);
    gam = max(gam(:), 0);
    Pb  = zeros(size(gam));
    scale = sqrt(3 * log2(M) * gam / (2 * (M - 1)));

    for l = 1:nb
        i_max = round((1 - 2^(-l)) * sq) - 1;
        for i = 0:i_max
            w = floor(i * 2^(l - 1) / sq);
            c = ((-1)^w) * (2^(l - 1) - floor(i * 2^(l - 1) / sq + 0.5));
            Pb = Pb + c * erfc((2 * i + 1) * scale);
        end
    end
    Pb = Pb / (sq * nb);
end
