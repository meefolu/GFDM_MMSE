function res = check_extensions(cfg, stream_mgr)
%CHECK_EXTENSIONS  Verify the results added in the revision.
%   1. Error-aware filter, unitary A: alpha = 1 - T, equal to the conditional LMMSE.
%   2. SINR bound gamma <= sum_j pi_j |a_j|^2 / (2*sum(st2)) at every SNR.
%   3. Pointwise fixed-budget loss tends to 1 + L/(NpEp).
%   4. Frequency-domain RRC, odd S, roll-off <= 1/S: A is unitary.
    S = cfg.waveform.S; K = cfg.waveform.K; N = S * K; L = cfg.channel.L;
    A = gfdm_matrix(K, S, rrc_proto(K, S, cfg.waveform.alpha));
    [U, ~, Vm] = svd(A);  Au = U * Vm';  Pu = mix_weights(Au);
    [s2, Vr] = rician_pdp(L, cfg.channel.decay, cfg.channel.V);
    [sh2, st2] = lmmse_split(s2, 1e-2);
    hh = draw_taps(Vr, cfg.channel.theta, sh2, stream_mgr.get(105), 300);
    Q  = err_cov(Au, st2, N);
    sv2 = N / 1e4;  reg = sv2 + 2 * sum(st2);
    a_sim = sim_alpha(hh, Au, Q, sv2, reg);
    [~, T] = ana_alpha(hh, Pu, st2, sv2, reg);
    a_opt = sim_alpha(hh, Au, Q, sv2, 'clmmse');
    d_ea  = max(abs(a_sim(:) - (1 - T(:))));
    d_opt = max(abs(a_sim(:) - a_opt(:)));

    a2 = abs(fft(hh, N, 1)).^2;
    ub = (Pu.' * a2) / (2 * sum(st2));
    viol = 0;
    for snr = 0:20:120
        g = 1 ./ ana_alpha(hh, Pu, st2, N / 10^(snr / 10)) - 1;
        viol = max(viol, max(g(:) ./ ub(:)));
    end

    NpEp = 6;  sv = N / 1e9;
    h0 = draw_taps(Vr, cfg.channel.theta, s2, stream_mgr.get(106), 50);
    [~, stb] = lmmse_split(s2, sv / (2 * NpEp));
    g0 = 1 ./ ana_alpha(h0, Pu, 0 * stb, sv) - 1;
    g1 = 1 ./ ana_alpha(h0, Pu, stb, sv) - 1;
    d_bud = max(abs(g0(:) ./ g1(:) / (1 + L / NpEp) - 1));

    e_fd = 0;
    for S1 = [3, 5, 7, 9]
        for a = [0.05, 0.5 / S1, 1 / S1]
            Af = gfdm_matrix(8, S1, rrc_proto(8, S1, a, 'freq'));
            e_fd = max(e_fd, norm(Af' * Af - eye(8 * S1)));
        end
    end
    passed = d_ea < 1e-12 && d_opt < 1e-12 && viol <= 1 + 1e-12 && d_bud < 1e-2 && e_fd < 1e-12;
    if passed, s = 'PASS'; else, s = 'FAIL'; end
    fprintf('  [Ext.]    EA=%.1e, opt=%.1e, max ratio to bound=%.3f, budget=%.1e, fd eps=%.1e -> %s\n', ...
            d_ea, d_opt, viol, d_bud, e_fd, s);
    res = struct('passed', passed, 'd_ea', d_ea, 'd_opt', d_opt, 'bound_ratio', viol, ...
                 'd_budget', d_bud, 'eps_fd', e_fd);
end
