function tbl = run_blocksize_exp(cfg, stream_mgr, paths, rows)
%RUN_BLOCKSIZE_EXP  Accuracy and fixed-budget loss for larger GFDM blocks.
%
%   The noise variance is that of the nominal case at 40 dB, sv2 = 12/1e4, so every
%   row has the same transmit SNR per symbol (29.2 dB). Pilot budgets are L/2 and 5L,
%   for which the asymptotic loss is 10log10(3) = 4.77 dB and 10log10(1.2) = 0.79 dB.
%   Columns of cfgs: S, K, L, decay, realisations.
    cfgs = [3,  4, 12, -0.48, 50000; ...
            7, 16, 12, -0.48, 10000; ...
            5, 64, 12, -0.48,  2000; ...
            5, 64, 40, -0.10,  2000; ...
            7, 64, 12, -0.48,  1000];
    if nargin < 4 || isempty(rows), rows = 1:size(cfgs, 1); end
    sv2 = 12 / 1e4;  sp2 = 1e-2;  X = [];
    for i = rows
        S = cfgs(i, 1); K = cfgs(i, 2); L = cfgs(i, 3); N = S * K;
        nR = min(cfgs(i, 5), cfg.sim.n_realizations);
        [s2, Vr] = rician_pdp(L, cfgs(i, 4), cfg.channel.V);
        A = gfdm_matrix(K, S, rrc_proto(K, S, cfg.waveform.alpha));
        P = mix_weights(A);
        if i == 1, id = 1000 + find(cfg.est.snr_db_grid == 40); else, id = 3300 + i; end
        z   = draw_taps(zeros(L, 1), 0, ones(L, 1), stream_mgr.get(id), nR);
        los = Vr * exp(1i * cfg.channel.theta);

        [sh2, st2] = lmmse_split(s2, sp2);
        hh  = los + sqrt(sh2) .* z;
        Q   = err_cov(A, st2, N);
        reg = sv2 + 2 * sum(st2);
        aS = sim_alpha(hh, A, Q, sv2);
        aE = sim_alpha(hh, A, Q, sv2, reg);
        aA = ana_alpha(hh, P, st2, sv2);
        aU = ana_alpha(hh, ones(N) / N, st2, sv2);
        [e, ce]  = paired_err(aA, aS);
        [eu, cu] = paired_err(aU, aS);
        [ee, ~]  = paired_err(ana_alpha(hh, P, st2, sv2, reg), aE);
        c = ci95_stats(mean(aS, 1));

        g0 = mean(1 ./ sim_alpha(los + sqrt(s2) .* z, A, zeros(N), sv2) - 1, 1);
        l = zeros(1, 4);
        for q = 1:2
            E = L * [0.5, 5];
            [sb, tb] = lmmse_split(s2, sv2 / (2 * E(q)));
            g1 = mean(1 ./ sim_alpha(los + sqrt(sb) .* z, A, err_cov(A, tb, N), sv2) - 1, 1);
            r  = mean(g0) / mean(g1);
            l(q)     = 10 * log10(r);
            l(q + 2) = 1.96 * std(g0 - r * g1) / (mean(g1) * sqrt(nR) * r) * 10 / log(10);
        end
        X(end + 1, :) = [S, K, L, nR, norm(A' * A - eye(N)), c(1), c(2), mean(aA(:)), e, ce, eu, cu, ...
            100 * (mean(aE(:)) / mean(aS(:)) - 1), ee, l]; %#ok<AGROW>
        fprintf('    (S,K,L) = (%d,%d,%d) complete.\n', S, K, L);
    end
    tbl = make_tbl(X, {'S', 'K', 'L', 'nR', 'epsilon', 'Ea_sim', 'ci95', 'Ea_ana', 'err_pct', 'err_ci', ...
        'err_unif', 'err_unif_ci', 'ea_change_pct', 'ea_err_pct', 'loss_L2', 'loss_5L', 'loss_L2_ci', 'loss_5L_ci'});
    name = 'blocksize';
    if numel(rows) < size(cfgs, 1), name = sprintf('blocksize_%d', rows(1)); end
    write_csv(tbl, fullfile(paths.data, [name '.csv']));
    save(fullfile(paths.data, ['exp_' name '.mat']), 'tbl');
end
