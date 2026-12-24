function res = check_snr(cfg, stream_mgr)
%CHECK_SNR  Verify Eq. (8) E[H^H H], exact receive SNR Eq. (11), and controls.

    N = cfg.derived.N;
    L = cfg.channel.L;
    [s2, Vr] = rician_pdp(L, cfg.channel.decay, cfg.channel.V);
    Eh2 = sum(2 * s2 + Vr.^2);

    A = gfdm_matrix(cfg.waveform.K, cfg.waveform.S, ...
                    rrc_proto(cfg.waveform.K, cfg.waveform.S, cfg.waveform.alpha));
    AAH = A * A';

    F = fft(eye(N)) / sqrt(N);
    lamV = fft([Vr; zeros(N - L, 1)]);
    EHH = F' * diag(2 * sum(s2) + abs(lamV).^2) * F;

    % Monte Carlo check of E[H^H H]
    n_mc = cfg.sim.n_mc_snr_check;
    st = stream_mgr.get(102);
    Mc = zeros(N, N);
    for q = 1:n_mc
        h = draw_taps(Vr, cfg.channel.theta, s2, st);
        H = circulant_matrix([h; zeros(N - L, 1)]);
        Mc = Mc + H' * H;
    end
    Mc = Mc / n_mc;
    mc_max_diff = max(abs(Mc(:) - EHH(:)));

    diag_err = max(abs(real(diag(EHH)) - Eh2));
    tr_val   = real(trace(EHH * AAH)) / N;
    delta_pct = (tr_val / Eh2 - 1) * 100;
    delta_db  = 10 * log10(tr_val / Eh2);

    % Rayleigh and unitary-A controls (must equal 1.0 to machine precision)
    EHH_ray = F' * diag(2 * sum(s2) * ones(N, 1)) * F;
    ray_ratio = real(trace(EHH_ray * AAH)) / (N * 2 * sum(s2));

    [U, ~, Vm] = svd(A);
    Ao = U * Vm';
    uni_ratio = real(trace(EHH * (Ao * Ao'))) / (N * Eh2);

    passed = (mc_max_diff < 0.12) && (diag_err < 1e-12) && ...
             (abs(ray_ratio - 1) < 1e-12) && (abs(uni_ratio - 1) < 1e-12) && ...
             (abs(Eh2 - 3.3561) < 5e-4);

    fprintf('  [SNR]     E||h||^2=%.4f, Delta=%+.3f%% (%+.4f dB), MC diff=%.4f, controls err=%.1e -> %s\n', ...
            Eh2, delta_pct, delta_db, mc_max_diff, max(abs(ray_ratio - 1), abs(uni_ratio - 1)), pass_str(passed));

    res = struct('passed', passed, 'Eh2', Eh2, 'tr_over_N', tr_val, ...
                 'delta_pct', delta_pct, 'delta_db', delta_db, ...
                 'mc_max_diff', mc_max_diff, 'ray_ratio', ray_ratio, 'uni_ratio', uni_ratio);
end

function s = pass_str(ok)
    if ok, s = 'PASS'; else, s = 'FAIL'; end
end
