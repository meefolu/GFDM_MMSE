function generate_all_figures(paths, show_figures)
%GENERATE_ALL_FIGURES  Figs. 2-8 from saved data.
%
%   fig_validation, fig_ceiling, fig_budget, fig_ber, fig_rate, fig_modes, fig_cond
    if nargin < 2 || isempty(show_figures), show_figures = false; end
    v = load(fullfile(paths.data, 'exp_validation.mat'), 'val_out');
    f = load(fullfile(paths.data, 'exp_framework.mat'), 'fw_out');
    m = v.val_out.main_tbl;  b = v.val_out.budget_tbl;
    md = f.fw_out.modes_tbl; cd_ = f.fw_out.cond_tbl;
    sp = unique(m.sigp2)';   % ascending: 0, 1e-3, 1e-2, 1e-1
    lab = cell(1, numel(sp));
    for i = 1:numel(sp)
        if sp(i) == 0, lab{i} = '$\sigma_p^2=0$ (perfect CSI)';
        else, lab{i} = sprintf('$\\sigma_p^2=10^{%d}$', round(log10(sp(i)))); end
    end
    snr_lab = 'Transmit block SNR, $p$ (dB)';

    % Fig. 2: \mathbb is not supported by the MATLAB interpreter, hence \mathrm
    [fig, ax, st] = start(2.45, show_figures);  h = [];
    for i = 1:numel(sp)
        s = pick(m, m.sigp2 == sp(i));  c = st.colors(i, :);
        plot(ax, s.snr, s.Ea_ana, '-', 'Color', c, 'LineWidth', st.lw);
        h(i) = plot(ax, s.snr, s.Ea_sim, st.markers{i}, 'Color', c, 'MarkerFaceColor', 'w', 'MarkerSize', st.ms); %#ok<AGROW>
    end
    set(ax, 'YScale', 'log');
    finish(fig, ax, st, h, lab, 'southwest', snr_lab, '$\mathrm{E}[\alpha_n^{\mathrm{eff}}]$', paths, 'fig_validation', show_figures);

    % Fig. 3
    [fig, ax, st] = start(2.70, show_figures);  h = [];
    for i = 1:numel(sp)
        s = pick(m, m.sigp2 == sp(i));  c = st.colors(i, :);
        h(i) = plot(ax, s.snr, s.sinr_sim, ['-' st.markers{i}], 'Color', c, 'MarkerFaceColor', 'w', 'MarkerSize', st.ms, 'LineWidth', st.lw);
        if sp(i) > 0
            plot(ax, s.snr, s.sinr_ea_sim, '--', 'Color', c, 'LineWidth', st.lw);
            plot(ax, [9, 41], s.sinr_ceil_ana(end) * [1, 1], ':', 'Color', c, 'LineWidth', st.lw);
        end
    end
    h = [h, proxy(ax, '-'), proxy(ax, '--'), proxy(ax, ':')];
    ylim(ax, [-2, 42]);
    finish(fig, ax, st, h, [lab, {'mismatched filter', 'error-aware filter', 'ceiling (closed-form limit)'}], ...
        'northwest', snr_lab, 'Mean post-detection SINR (dB)', paths, 'fig_ceiling', show_figures);

    % Fig. 4
    [fig, ax, st] = start(2.30, show_figures);  h = [];  l = {};  E = unique(b.NpEp)';
    for i = 1:numel(E)
        s = pick(b, b.NpEp == E(i));  c = st.colors(3 - i, :);
        h(end + 1) = plot(ax, s.snr, s.loss_mis, ['-' st.markers{3 - i}], 'Color', c, 'MarkerFaceColor', 'w', 'MarkerSize', st.ms, 'LineWidth', st.lw);
        h(end + 1) = plot(ax, s.snr, s.loss_ea, '--', 'Color', c, 'LineWidth', st.lw);
        plot(ax, [8, 62], s.loss_limit(1) * [1, 1], ':', 'Color', c, 'LineWidth', st.lw);
        l = [l, {sprintf('$N_pE_p=%d$, mismatched', E(i)), sprintf('$N_pE_p=%d$, error-aware', E(i))}]; %#ok<AGROW>
    end
    h(end + 1) = proxy(ax, ':');  l{end + 1} = '$10\log_{10}(1+L/N_pE_p)$';
    ylim(ax, [0, 5.3]);
    finish(fig, ax, st, h, l, 'east', snr_lab, 'SINR loss to perfect CSI (dB)', paths, 'fig_budget', show_figures);

    % Fig. 5
    [fig, ax, st] = start(2.60, show_figures);  h = [];
    for i = 1:numel(sp)
        s = pick(m, m.sigp2 == sp(i));  c = st.colors(i, :);
        plot(ax, s.snr, s.ber_gamma, '-', 'Color', c, 'LineWidth', st.lw);
        if sp(i) > 0, plot(ax, s.snr, s.ber_ea_sim, '--', 'Color', c, 'LineWidth', st.lw); end
        h(i) = plot(ax, s.snr, s.ber_sim, st.markers{i}, 'Color', c, 'MarkerFaceColor', 'w', 'MarkerSize', st.ms);
    end
    h = [h, proxy(ax, '-'), proxy(ax, '--')];
    set(ax, 'YScale', 'log');  ylim(ax, [8e-6, 1]);
    finish(fig, ax, st, h, [lab, {'Gamma fit, mismatched', 'error-aware filter (sim.)'}], 'southwest', ...
        snr_lab, '16-QAM bit error rate', paths, 'fig_ber', show_figures);

    % Fig. 6
    [fig, ax, st] = start(2.45, show_figures);  h = [];
    for i = 1:numel(sp)
        s = pick(m, m.sigp2 == sp(i));  c = st.colors(i, :);
        plot(ax, s.snr, s.rate_direct, '-', 'Color', c, 'LineWidth', st.lw);
        plot(ax, s.snr, s.rate_gamma, '--', 'Color', c, 'LineWidth', st.lw);
        h(i) = plot(ax, s.snr, s.rate_sim, st.markers{i}, 'Color', c, 'MarkerFaceColor', 'w', 'MarkerSize', st.ms);
    end
    h = [h, proxy(ax, '-'), proxy(ax, '--')];
    finish(fig, ax, st, h, [lab, {'direct evaluation', 'Gamma-based'}], 'northwest', ...
        snr_lab, 'Rate metric, $R_{\mathrm{G}}$ (bits/block)', paths, 'fig_rate', show_figures);

    % Fig. 7
    [fig, ax, st] = start(2.30, show_figures);  h = [];  l = {};  a = unique(md.rolloff)';
    for i = 1:numel(a)
        s = pick(md, md.rolloff == a(i) & md.K == 8 & mod(md.S, 2) == 1);
        h(i) = plot(ax, s.S, s.effmodes, ['-' st.markers{i}], 'Color', st.colors(i, :), 'MarkerFaceColor', 'w', 'MarkerSize', st.ms, 'LineWidth', st.lw);
        plot(ax, s.S, s.limit, 'k:', 'LineWidth', st.lw);
        l{i} = sprintf('$\\alpha=%.1f$', a(i));
    end
    h(end + 1) = proxy(ax, ':');  l{end + 1} = '$S/(1-\alpha/4)$';
    finish(fig, ax, st, h, l, 'northwest', 'Number of subsymbols, $S$', 'Participation ratio, $\mathrm{PR}_n$', paths, 'fig_modes', show_figures);

    % Fig. 8
    [fig, ax, st] = start(2.40, show_figures);  h = [];
    g = 1 + (cd_.gcd > 1);  g(cd_.botheven == 1) = 3;  [g, o] = sort(g);  cs = pick(cd_, o);
    cols = st.colors([1, 3, 2], :);  mk = {'o', 's', '^'};
    for i = 1:3
        x = find(g == i);
        for q = x', plot(ax, [q, q], [1, cs.cond(q)], '-', 'Color', cols(i, :)); end
        h(i) = plot(ax, x, cs.cond(x), mk{i}, 'Color', cols(i, :), 'MarkerFaceColor', cols(i, :), 'MarkerSize', st.ms);
    end
    tl = arrayfun(@(S, K) sprintf('(%d,%d)', S, K), cs.S, cs.K, 'UniformOutput', false);
    set(ax, 'YScale', 'log', 'XTick', 1:numel(tl), 'XTickLabel', tl, 'XTickLabelRotation', 55);
    xlim(ax, [0.4, numel(tl) + 0.6]);  ylim(ax, [0.7, 1e19]);
    finish(fig, ax, st, h, {'coprime', '$\gcd>1$, not both even', 'both even'}, 'northwest', ...
        'Configuration $(S,K)$', '$\mathrm{cond}(\mathbf{A})$', paths, 'fig_cond', show_figures);
    fprintf('  Rendered 7 figures to %s\n', paths.figures);
end

function [fig, ax, st] = start(height, show)
    [fig, st] = ieee_figure_setup(3.50, height, show);
    ax = axes('Parent', fig);
    hold(ax, 'on');  grid(ax, 'on');  box(ax, 'on');
end

function h = proxy(ax, ls)
    h = plot(ax, NaN, NaN, ls, 'Color', 'k', 'LineWidth', 1.1);
end

function finish(fig, ax, st, h, l, loc, xl, yl, paths, name, show)
    set(ax, 'FontName', st.font, 'FontSize', st.fs, 'TickLabelInterpreter', 'latex');
    xlabel(ax, xl, 'Interpreter', 'latex', 'FontSize', st.fs);
    ylabel(ax, yl, 'Interpreter', 'latex', 'FontSize', st.fs);
    legend(h, l, 'Location', loc, 'Interpreter', 'latex', 'FontSize', st.fs - 1);
    export_ieee_figure(fig, paths.figures, name);
    if ~show, close(fig); end
end
