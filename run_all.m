function out_dir = run_all(varargin)
%RUN_ALL  Master clean-state execution pipeline for the GFDM mismatched-MMSE study.
%
%   out_dir = run_all() executes the entire reproducible pipeline from a clean state:
%     1. Configures deterministic paths and preserves MATLAB's global RNG state
%     2. Builds the single authoritative configuration (config/build_config.m)
%     3. Initializes isolated MRG32k3a random substreams (config/init_rng_streams.m)
%     4. Runs the automated 9-group validation suite (validation/run_validation_suite.m)
%     5. Executes all validation, framework, and table experiments, saving raw
%        .mat/.csv datasets plus config.json, seeds.json, and metadata.json
%     6. Exports Tables II-VII (.csv, .tex)
%     7. Renders the 7 data figures (.fig, .pdf, .eps, 600-DPI .png)
%        strictly from saved .mat files
%
%   Optional name-value pairs:
%     'n_realizations'       : channel realisations for every result (default 50000)
%     'run_tests'            : run automated validation suite first (default true)
%     'run_sims'             : run simulation campaigns and save datasets (default true)
%     'run_tables'           : export CSV/LaTeX tables from saved data (default true)
%     'run_figures'          : render IEEE figures from saved data (default true)
%     'show_figures'         : display figures interactively on screen (default false)
%     'output_root'          : base output directory (default '<repo>/output')

    close all;
    repo_root = fileparts(mfilename('fullpath'));
    subdirs = {'config', 'physics', 'validation', 'experiments', 'tables', 'figures'};
    for k = 1:numel(subdirs)
        addpath(fullfile(repo_root, subdirs{k}));
    end

    p = inputParser;
    addParameter(p, 'n_realizations',       50000, @(x) isnumeric(x) && isscalar(x) && x >= 10);
    addParameter(p, 'run_tests',            true,  @islogical);
    addParameter(p, 'run_sims',             true,  @islogical);
    addParameter(p, 'run_tables',           true,  @islogical);
    addParameter(p, 'run_figures',          true,  @islogical);
    addParameter(p, 'show_figures',         false, @islogical);
    addParameter(p, 'output_root',          fullfile(repo_root, 'output'), @ischar);
    parse(p, varargin{:});
    opts = p.Results;

    % Preserve global MATLAB RNG state across the entire execution
    if ~exist('OCTAVE_VERSION', 'builtin')
        global_rng_before = rng;
        cleanup_obj = onCleanup(@() rng(global_rng_before)); %#ok<NASGU>
    end

    cfg = build_config( ...
        'sim.n_realizations',       opts.n_realizations);
    stream_mgr = init_rng_streams(cfg);

    if opts.run_tests
        fprintf('=== [1/4] Running Automated Clean-Room Validation Suite ===\n');
        [all_ok, val_report] = run_validation_suite(cfg, stream_mgr);
        assert(all_ok, 'run_all:ValidationFailed', ...
               'Automated validation suite failed (%d checks failed).', val_report.n_failed);
    else
        val_report = struct();
    end

    run_stamp = datestr(now, 'yyyymmdd_HHMMSS');
    out_dir   = fullfile(opts.output_root, ['run_' run_stamp]);
    data_dir  = fullfile(out_dir, 'data');
    table_dir = fullfile(out_dir, 'tables');
    fig_dir   = fullfile(out_dir, 'figures');
    mkdir(out_dir);
    mkdir(data_dir);
    mkdir(table_dir);
    mkdir(fig_dir);

    paths = struct('root', out_dir, 'data', data_dir, 'tables', table_dir, 'figures', fig_dir);

    if opts.run_tests
        save(fullfile(paths.data, 'validation_report.mat'), 'val_report');
    end

    if opts.run_sims
        fprintf('\n=== [2/4] Executing Reproducible Simulation Campaigns ===\n');
        run_all_experiments(cfg, stream_mgr, paths);
    end

    if opts.run_tables
        fprintf('\n=== [3/4] Generating Manuscript Tables from Saved Datasets ===\n');
        generate_all_tables(paths);
    end

    if opts.run_figures
        fprintf('\n=== [4/4] Rendering IEEE Transactions Figures from Saved Datasets ===\n');
        generate_all_figures(paths, opts.show_figures);
    end

    fprintf('\n=== Pipeline Complete ===\n');
    fprintf('Output directory: %s\n', out_dir);
end
