function generate_all_tables(paths)
%GENERATE_ALL_TABLES  LaTeX rows for Tables II-VII,
%   written strictly from the saved datasets.
    v = load(fullfile(paths.data, 'exp_validation.mat'), 'val_out');  m = v.val_out.main_tbl;
    t = load(fullfile(paths.data, 'exp_tables.mat'), 'tbl_out');      t = t.tbl_out;
    out = @(n) fullfile(paths.tables, n);

    fid = open_tex(out('Table_II_weights.tex'));
    for sp = unique(m.sigp2)'
        k = arrayfun(@(s) find(m.sigp2 == sp & m.snr == s), [10, 20, 30, 40]);
        fprintf(fid, '%g & Exact   %s \\\\\n', sp, sprintf('& $%+.1f$ ', m.err_pct(k)));
        fprintf(fid, '   & Uniform %s \\\\\n', sprintf('& $%+.1f$ ', m.err_unif_pct(k)));
    end
    fclose(fid);

    fid = open_tex(out('Table_IV_unitarity.tex'));  x = t.table2;  dom = {'Time', 'Frequency'};
    for i = 1:numel(x.S)
        fprintf(fid, '%s & $(%d,%d)$ & $%.2f$ & $%.3f$ & $%.4f$ & $%.4f$ & $%+.1f$\\%% \\\\\n', ...
            dom{1 + x.freq(i)}, x.S(i), x.K(i), x.rolloff(i), x.epsilon(i), x.Ea_sim(i), x.Ea_ana(i), x.err_pct(i));
    end
    fclose(fid);

    fid = open_tex(out('Table_V_factorial.tex'));  x = t.table3;
    for i = 1:numel(x.orth)
        if x.orth(i), l = 'Orthonormalised'; else, l = sprintf('$\\alpha=%.2f$', x.rolloff(i)); end
        fprintf(fid, '%s & $%.2f$ & %g & $%.4f$ & $%+.1f$\\%% \\\\\n', ...
            l, x.epsilon(i), x.sigp2(i), x.Ea_sim(i), x.err_pct(i));
    end
    fclose(fid);

    fid = open_tex(out('Table_VI_generality.tex'));  x = t.table4;
    for i = 1:numel(x.L)
        if isnan(x.K_factor(i)), l = sprintf('$L/N=%.2f$', x.L(i) / 24);
        else, l = sprintf('$K$-factor $%g$', x.K_factor(i)); end
        fprintf(fid, '%s & $%.4f$ & $%.4f$ & $%+.1f$\\%% \\\\\n', l, x.Ea_sim(i), x.Ea_ana(i), x.err_pct(i));
    end
    fclose(fid);

    p = load(fullfile(paths.data, 'exp_prior.mat'), 'tbl');  x = p.tbl;
    fid = open_tex(out('Table_III_prior_rule.tex'));
    for i = 1:numel(x.snr)
        fprintf(fid, '$%.2f$ & $%d$ & $%.4f$ & $%+.1f$ & $%+.1f$ & $%+.1f$ \\\\\n', x.rolloff(i), x.snr(i), ...
            x.Ea_sim(i), x.err_prior(i), x.err_unif(i), x.err_exact_wt(i));
    end
    fclose(fid);
    b = load(fullfile(paths.data, 'exp_blocksize.mat'), 'tbl');  x = b.tbl;
    fid = open_tex(out('Table_VII_blocksize.tex'));
    for i = 1:numel(x.S)
        fprintf(fid, '$(%d,%d)$ & $%d$ & $%d$ & $%.3f$ & $%.4f$ & $%+.1f$ & $%+.1f$ & $%+.1f$ & $%.2f$ & $%.2f$ & $%d$ \\\\\n', ...
            x.S(i), x.K(i), x.S(i) * x.K(i), x.L(i), x.epsilon(i), x.Ea_sim(i), x.err_pct(i), x.err_unif(i), ...
            x.ea_change_pct(i), x.loss_L2(i), x.loss_5L(i), x.nR(i));
    end
    fclose(fid);
    fprintf('  Wrote Tables II-VII to %s\n', paths.tables);
end

function fid = open_tex(f)
    fid = fopen(f, 'w');
    assert(fid ~= -1, 'Cannot open %s', f);
end
