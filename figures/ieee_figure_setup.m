function [fig, style] = ieee_figure_setup(width_in, height_in, show_fig)
%IEEE_FIGURE_SETUP  Create an IEEE Transactions formatted figure and style palette.
%
%   Standards enforced:
%     - Single-column width: 3.50 in; double-column width: 7.16 in
%     - Font: Times New Roman, 8 pt axis labels / ticks / legend, LaTeX interpreter
%     - Palette: Okabe-Ito colorblind-safe colors paired with distinct line styles
%       and markers for grayscale legibility
%     - Zero internal figure titles (captions live in LaTeX)

    if nargin < 1 || isempty(width_in),  width_in  = 3.50; end
    if nargin < 2 || isempty(height_in), height_in = 2.45; end
    if nargin < 3 || isempty(show_fig),  show_fig  = false; end

    vis = 'off';
    if show_fig, vis = 'on'; end

    fig = figure('Visible', vis, 'Color', 'w', ...
                 'Units', 'inches', 'Position', [1.0, 1.0, width_in, height_in], ...
                 'PaperUnits', 'inches', 'PaperSize', [width_in, height_in], ...
                 'PaperPosition', [0, 0, width_in, height_in]);

    % Okabe-Ito colorblind-safe palette
    style.colors = [ ...
        0.00, 0.45, 0.70; ... % Blue
        0.84, 0.37, 0.00; ... % Vermilion
        0.00, 0.62, 0.45; ... % Bluish green
        0.80, 0.47, 0.65; ... % Reddish purple
        0.90, 0.62, 0.00; ... % Orange
        0.35, 0.70, 0.90; ... % Sky blue
        0.20, 0.20, 0.20];    % Dark charcoal

    style.lines   = {'-', '--', '-.', ':'};
    style.markers = {'o', 's', 'd', '^', 'v', 'p'};
    style.font    = 'Times New Roman';
    style.fs      = 8;
    style.lw      = 1.15;
    style.ms      = 4.2;
end
