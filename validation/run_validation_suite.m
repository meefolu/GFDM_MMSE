function [all_passed, report] = run_validation_suite(cfg, stream_mgr)
%RUN_VALIDATION_SUITE  Execute all 9 automated mathematical, physical, and RNG checks.

    report = struct();
    report.weights    = check_weights(cfg, stream_mgr);
    report.modes      = check_modes(cfg, stream_mgr);
    report.snr        = check_snr(cfg, stream_mgr);
    report.pilots     = check_pilots(cfg, stream_mgr);
    report.appendix   = check_appendix(cfg, stream_mgr);
    report.spectrum   = check_spectrum(cfg, stream_mgr);
    report.td_bound   = check_timedomain_and_bound(cfg, stream_mgr);
    report.extensions = check_extensions(cfg, stream_mgr);
    report.rng        = check_rng_isolation(cfg, stream_mgr);

    names = fieldnames(report);
    n_pass = 0;
    for k = 1:numel(names)
        if report.(names{k}).passed
            n_pass = n_pass + 1;
        end
    end
    report.n_total  = numel(names);
    report.n_passed = n_pass;
    report.n_failed = numel(names) - n_pass;
    all_passed      = (report.n_failed == 0);

    fprintf('  Validation summary: %d / %d checks PASSED.\n', report.n_passed, report.n_total);
end
