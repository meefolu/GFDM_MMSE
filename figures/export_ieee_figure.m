function export_ieee_figure(fig, fig_dir, base_name)
%EXPORT_IEEE_FIGURE  Export figure in .fig, vector PDF (-painters), EPS, and 600-DPI PNG.

    set(fig, 'InvertHardcopy', 'off');
    old_fcn = get(fig, 'CreateFcn');
    set(fig, 'CreateFcn', 'set(gcbo,''Visible'',''on'')');
    savefig(fig, fullfile(fig_dir, [base_name '.fig']));
    set(fig, 'CreateFcn', old_fcn);
    print(fig, fullfile(fig_dir, [base_name '.pdf']), '-dpdf',  '-painters');
    print(fig, fullfile(fig_dir, [base_name '.eps']), '-depsc', '-painters');
    print(fig, fullfile(fig_dir, [base_name '.png']), '-dpng',  '-r600');
end
