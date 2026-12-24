function val_out = run_validation_exp(cfg, stream_mgr, paths)
%RUN_VALIDATION_EXP  Main (sigma_p^2, SNR) grid, pilot budget, genie and roll-off runs.
%
%   All runs at (S,K,L) = (3,4,12) draw their channels from substream
%   1000 + SNR index, so each operating point has a single simulated value.

    N  = cfg.derived.N;  L = cfg.channel.L;  nR = cfg.sim.n_realizations;
    M  = cfg.waveform.M_qam;
    [s2, Vr] = rician_pdp(L, cfg.channel.decay, cfg.channel.V);
    A = gfdm_matrix(cfg.waveform.K, cfg.waveform.S, ...
        rrc_proto(cfg.waveform.K, cfg.waveform.S, cfg.waveform.alpha, cfg.waveform.proto_domain));
    P = mix_weights(A);
    Pu = ones(N, N) / N;
    sp2_grid = cfg.est.sp2_grid;  snr_grid = cfg.est.snr_db_grid;

    % 1. Main grid ---------------------------------------------------------
    cols = {'sigp2', 'snr', 'Ea_sim', 'Ea_sim_ci95', 'Ea_ana', 'err_pct', 'err_ci95', ...
            'sd_sim', 'sd_ana', 'Ea_unif', 'err_unif_pct', 'err_unif_ci95', 'sd_T', 'sd_T_unif', ...
            'ET', 'EC1', 'EC1_unif', 'Ea_ea_sim', 'Ea_ea_ana', 'Ea_ea_opt', ...
            'ber_sim', 'ber_gamma', 'ber_ea_sim', ...
            'sinr_sim', 'sinr_ana', 'sinr_ea_sim', 'sinr_ea_ana', 'sinr_ceil_ana', 'sinr_bound', ...
            'rate_sim', 'rate_direct', 'rate_gamma', 'rate_ea_sim', 'gamma_kappa', 'gamma_tail_gt1'};
    R_mat = zeros(numel(sp2_grid) * numel(snr_grid), numel(cols));
    r = 0;
    db = @(x) 10 * log10(x);
    for sp2 = sp2_grid
        [sh2, st2] = lmmse_split(s2, sp2);
        Q = err_cov(A, st2, N);
        for isn = 1:numel(snr_grid)
            r   = r + 1;
            sv2 = N / 10^(snr_grid(isn) / 10);
            reg = sv2 + 2 * sum(st2);
            hh  = draw_taps(Vr, cfg.channel.theta, sh2, stream_mgr.get(1000 + isn), nR);
            aS  = sim_alpha(hh, A, Q, sv2);
            [aA, T, C1]    = ana_alpha(hh, P,  st2, sv2);
            [aU, Tu, C1u]  = ana_alpha(hh, Pu, st2, sv2);
            aEa = ana_alpha(hh, P, st2, sv2, reg);
            if sp2 > 0, aE = sim_alpha(hh, A, Q, sv2, reg); else, aE = aS; end
            eopt = NaN;
            if snr_grid(isn) == 40 && sp2 > 0
                aO = sim_alpha(hh, A, Q, sv2, 'clmmse');
                eopt = mean(aO(:));
            end
            c  = ci95_stats(mean(aS, 1));
            [eA, ciA] = paired_err(aA, aS);
            [eU, ciU] = paired_err(aU, aS);
            mA = mean(aA(:));  sA = std(aA(:));
            [kap, ~, v, fv, ~, tail] = gamma_fit(mA, sA);
            bG = trapz(v, fv .* qam_ber(exp(v) - 1, M));
            rG = N * trapz(v, v .* fv) / log(2);
            a2 = abs(fft(hh, N, 1)).^2;
            if sp2 > 0
                ceil_ = 1 ./ (P.' * (2 * sum(st2) ./ a2));
                bnd   = (P.' * a2) / (2 * sum(st2));
            else
                ceil_ = NaN;  bnd = NaN;
            end
            g = @(x) mean(1 ./ x(:) - 1);
            R_mat(r, :) = [sp2, snr_grid(isn), mean(aS(:)), c(2), mA, eA, ciA, ...
                std(aS(:)), sA, mean(aU(:)), eU, ciU, std(T(:)), std(Tu(:)), ...
                mean(T(:)), mean(C1(:)), mean(C1u(:)), mean(aE(:)), mean(aEa(:)), eopt, ...
                mean(qam_ber(1 ./ aS(:) - 1, M)), bG, mean(qam_ber(1 ./ aE(:) - 1, M)), ...
                db(g(aS)), db(g(aA)), db(g(aE)), db(g(aEa)), db(mean(ceil_(:))), db(mean(bnd(:))), ...
                -N * mean(log2(aS(:))), -N * mean(log2(aA(:))), rG, -N * mean(log2(aE(:))), kap, tail];
        end
        fprintf('    sigma_p^2 = %.0e complete.\n', sp2);
    end
    main_tbl = make_tbl(R_mat, cols);
    write_csv(main_tbl, fullfile(paths.data, 'main.csv'));

    % 2. Fixed pilot budget: loss relative to perfect CSI ------------------
    snr_b = cfg.est.budget_snr_db_grid;
    B = [];
    z = draw_taps(zeros(L, 1), 0, ones(L, 1), stream_mgr.get(1000 + numel(snr_grid)), nR);
    los = Vr * exp(1i * cfg.channel.theta);
    for sn = snr_b
        sv2 = N / 10^(sn / 10);
        g0 = mean(1 ./ sim_alpha(los + sqrt(s2) .* z, A, zeros(N), sv2) - 1, 1);
        for E = cfg.est.NpEp_grid
            [sh2, st2] = lmmse_split(s2, sv2 / (2 * E));
            Q  = err_cov(A, st2, N);
            hh = los + sqrt(sh2) .* z;
            g1 = mean(1 ./ sim_alpha(hh, A, Q, sv2) - 1, 1);
            g2 = mean(1 ./ sim_alpha(hh, A, Q, sv2, sv2 + 2 * sum(st2)) - 1, 1);
            [l1, c1] = ratio_db(g0, g1);
            [l2, c2] = ratio_db(g0, g2);
            B(end + 1, :) = [E, sn, db(mean(g0)), db(mean(g1)), db(mean(g2)), l1, c1, l2, c2, db(1 + L / E)]; %#ok<AGROW>
        end
    end
    budget_tbl = make_tbl(B, {'NpEp', 'snr', 'sinr_pcsi', 'sinr_mis', 'sinr_ea', ...
        'loss_mis', 'loss_mis_ci', 'loss_ea', 'loss_ea_ci', 'loss_limit'});
    write_csv(budget_tbl, fullfile(paths.data, 'budget.csv'));

    % 3. Coherent vs genie-aided definition at 40 dB -----------------------
    sv2 = N / 1e4;  D = [];  nd = cfg.sim.n_error_draws_genie;
    for sp2 = [1e-2, 1e-1]
        [sh2, st2] = lmmse_split(s2, sp2);
        hh = draw_taps(Vr, cfg.channel.theta, sh2, stream_mgr.get(1000 + numel(snr_grid)), nR);
        et = draw_taps(zeros(L, 1), 0, st2, stream_mgr.get(2100 + round(-log10(sp2))), nR * nd);
        ag = sim_alpha_genie(hh, A, reshape(et, L, nR, nd), sv2);
        ac = main_tbl.Ea_sim(main_tbl.sigp2 == sp2 & main_tbl.snr == 40);
        D(end + 1, :) = [sp2, ac, mean(ag(:)), (ac / mean(ag(:)) - 1) * 100]; %#ok<AGROW>
    end
    defn_tbl = make_tbl(D, {'sigp2', 'Ea_coherent', 'Ea_genie', 'excess_pct'});
    write_csv(defn_tbl, fullfile(paths.data, 'genie.csv'));

    % 4. Roll-off sensitivity at 40 dB -------------------------------------
    F = [];
    for sp2 = [0, 1e-2]
        [sh2, st2] = lmmse_split(s2, sp2);
        hh = draw_taps(Vr, cfg.channel.theta, sh2, stream_mgr.get(1000 + numel(snr_grid)), nR);
        for a = [0.1, 0.9]
            Aa = gfdm_matrix(cfg.waveform.K, cfg.waveform.S, rrc_proto(cfg.waveform.K, cfg.waveform.S, a));
            x  = sim_alpha(hh, Aa, err_cov(Aa, st2, N), sv2);
            y  = ana_alpha(hh, mix_weights(Aa), st2, sv2);
            F(end + 1, :) = [sp2, a, mean(x(:)), mean(y(:))]; %#ok<AGROW>
        end
    end
    rolloff_tbl = make_tbl(F, {'sigp2', 'rolloff', 'Ea_sim', 'Ea_ana'});
    write_csv(rolloff_tbl, fullfile(paths.data, 'rolloff.csv'));

    val_out = struct('main_tbl', main_tbl, 'budget_tbl', budget_tbl, ...
                     'defn_tbl', defn_tbl, 'rolloff_tbl', rolloff_tbl);
    save(fullfile(paths.data, 'exp_validation.mat'), 'val_out');
end

function [l, ci] = ratio_db(x, y)
%RATIO_DB  10log10(E[x]/E[y]) for paired samples, with a delta-method 95% interval.
    rho = mean(x) / mean(y);
    se  = std(x - rho * y) / (mean(y) * sqrt(numel(x)));
    l   = 10 * log10(rho);
    ci  = 1.96 * se / rho * 10 / log(10);
end
