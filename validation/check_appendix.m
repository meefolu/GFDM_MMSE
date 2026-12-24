function res = check_appendix(cfg, stream_mgr)
%CHECK_APPENDIX  Verify Appendix A three-way decomposition and exactness for unitary A.

    N = cfg.derived.N;
    A = gfdm_matrix(cfg.waveform.K, cfg.waveform.S, ...
                    rrc_proto(cfg.waveform.K, cfg.waveform.S, cfg.waveform.alpha));
    [s2, Vr] = rician_pdp(cfg.channel.L, cfg.channel.decay, cfg.channel.V);
    [sh2, st2] = lmmse_split(s2, 1e-2);
    sv2 = N / 1e4;

    diff_built = 0;
    diff_orth  = 0;
    negmin_all = inf;

    for mode = 1:2
        is_orth = (mode == 2);
        Au = A;
        if is_orth
            [U, ~, Vm] = svd(A);
            Au = U * Vm';
        end
        P    = mix_weights(Au);
        Qerr = err_cov(Au, st2, N);
        st   = stream_mgr.get(103); % same channel draws across built & orth
        dmax = 0;
        for q = 1:300
            hh = draw_taps(Vr, cfg.channel.theta, sh2, st);
            al = sim_alpha(hh, Au, Qerr, sv2);
            [~, T, C1, Sg] = ana_alpha(hh, P, st2, sv2);
            si = Sg - T.^2; % waveform self-interference
            no = T - Sg;    % filtered noise
            negmin_all = min(negmin_all, min([si; no; C1]));
            al_split = (si + no + C1) ./ (T + C1);
            dmax = max(dmax, max(abs(al_split - al)));
        end
        if is_orth
            diff_orth = dmax;
        else
            diff_built = dmax;
        end
    end

    passed = (diff_orth < 1e-13) && (negmin_all >= -1e-14) && (diff_built > 1e-4);

    fprintf('  [App. A]  unitary max|diff|=%.2e, built max|diff|=%.2e, min term=%.2e -> %s\n', ...
            diff_orth, diff_built, negmin_all, pass_str(passed));

    res = struct('passed', passed, 'diff_orth', diff_orth, ...
                 'diff_built', diff_built, 'negmin_all', negmin_all);
end

function s = pass_str(ok)
    if ok, s = 'PASS'; else, s = 'FAIL'; end
end
