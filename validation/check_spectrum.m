function res = check_spectrum(~, ~)
%CHECK_SPECTRUM  Verify Theorem 1 SVD formula, Theorem 2 even-even singularity,
%   Remark 5 condition numbers, and Section II-A time- vs freq-domain RRC check.

    % 1. Theorem 1 vs direct SVD
    pairs_t1 = [3 4; 5 8; 7 8; 3 6; 5 10; 6 9; 9 6; 2 4; 4 4; 4 6];
    max_sv_diff  = 0;
    max_eps_diff = 0;
    for i = 1:size(pairs_t1, 1)
        S = pairs_t1(i, 1); K = pairs_t1(i, 2); N = S * K;
        for a = [0.15, 0.5]
            g = rrc_proto(K, S, a);
            A = gfdm_matrix(K, S, g);
            [svt, ~, eps_t] = spectrum_mu(K, S, g);
            max_sv_diff  = max(max_sv_diff, max(abs(svd(A) - svt)));
            max_eps_diff = max(max_eps_diff, abs(norm(A' * A - eye(N), 2) - eps_t));
        end
    end

    % 2. Theorem 2 cancellation & prototype symmetry at even (S, K)
    pairs_even = [2 4; 4 4; 4 6; 6 6; 2 8];
    max_mu_even = 0;
    max_sym_err = 0;
    max_imag_gh = 0;
    for i = 1:size(pairs_even, 1)
        S = pairs_even(i, 1); K = pairs_even(i, 2);
        for a = [0.15, 0.5, 0.9]
            g = rrc_proto(K, S, a);
            [~, mu] = spectrum_mu(K, S, g);
            max_mu_even = max(max_mu_even, abs(mu(S / 2 + 1, K / 2 + 1)));
            max_sym_err = max(max_sym_err, max(abs(g(2:end) - flipud(g(2:end)))));
            max_imag_gh = max(max_imag_gh, max(abs(imag(fft(g)))));
        end
    end

    % 3. Remark 5 condition numbers at roll-off 0.5
    cond_3_6  = cond(gfdm_matrix(6, 3, rrc_proto(6, 3, 0.5)));
    cond_3_4  = cond(gfdm_matrix(4, 3, rrc_proto(4, 3, 0.5)));
    cond_2_4  = cond(gfdm_matrix(4, 2, rrc_proto(4, 2, 0.5)));

    % 4. Section II-A frequency-domain vs time-domain RRC at (S, K) = (3, 4)
    A_fd = gfdm_matrix(4, 3, rrc_proto(4, 3, 0.15, 'freq'));
    eps_fd_015 = norm(A_fd' * A_fd - eye(12), 2);
    A_td = gfdm_matrix(4, 3, rrc_proto(4, 3, 0.15, 'time'));
    eps_td_015 = norm(A_td' * A_td - eye(12), 2);

    passed = (max_sv_diff < 1e-13) && (max_eps_diff < 1e-13) && ...
             (max_mu_even < 5e-15) && (max_sym_err < 1e-15) && (max_imag_gh < 1e-14) && ...
             (abs(cond_3_6 - cond_3_4) < 1e-10) && (cond_2_4 > 1e14) && ...
             (eps_fd_015 < 1e-13) && (abs(eps_td_015 - 0.291) < 2e-3);

    fprintf('  [Spect.]  Thm1 max|sv|=%.2e, Thm2 |mu|=%.2e, fd eps=%.1e, td eps=%.3f -> %s\n', ...
            max_sv_diff, max_mu_even, eps_fd_015, eps_td_015, pass_str(passed));

    res = struct('passed', passed, 'max_sv_diff', max_sv_diff, 'max_eps_diff', max_eps_diff, ...
                 'max_mu_even', max_mu_even, 'max_sym_err', max_sym_err, ...
                 'eps_fd_015', eps_fd_015, 'eps_td_015', eps_td_015);
end

function s = pass_str(ok)
    if ok, s = 'PASS'; else, s = 'FAIL'; end
end
