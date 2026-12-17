function adaptive_figures(figDir)
    % ADAPTIVE_FIGURES Export the stored polar experiments in the public figure style.
    % SPDX-License-Identifier: MIT
    if nargin<1, figDir = pwd; end
    S = load(fullfile(figDir,'geometry.mat'), 'geometry');
    o = S.geometry;
    S = load(fullfile(figDir,'bfgs.mat'), 'bfgs');
    b = S.bfgs;
    theta = linspace(0, 2 * pi, 1200)';
    circle = [cos(theta), sin(theta)];
    axisLimit = max(1.2, ceil(10 * max(vecnorm(o.x, 2, 2))) / 10);
    blue = [0, .447, .698];
    red = [.80, .239, .333];
    orange = [.725, .302, 0];
    defaultNames = {'defaultAxesFontName', 'defaultTextFontName', ...
                    'defaultAxesFontSize', 'defaultTextFontSize', 'defaultAxesTickLabelInterpreter', ...
                    'defaultTextInterpreter', 'defaultLegendInterpreter', 'defaultTextColor'};
    oldDefaults = get(groot, defaultNames);
    restoreDefaults = onCleanup(@()set(groot, defaultNames, oldDefaults));
    set(groot, 'defaultAxesFontName', 'Nimbus Sans', 'defaultTextFontName', 'Nimbus Sans', ...
        'defaultAxesFontSize', 8, 'defaultTextFontSize', 8, ...
        'defaultAxesTickLabelInterpreter', 'latex', 'defaultTextInterpreter', 'latex', ...
        'defaultLegendInterpreter', 'latex', 'defaultTextColor', 'k');
    fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', 'Position', [0, 0, 4.75, 2.55], ...
                 'PaperPositionMode', 'auto');
    for j = 1:2
        ax = axes(fig, 'Position', [.105 + (j - 1) * .47, .19, .395, .70]);
        set(ax, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'GridColor', [.5, .5, .5]);
        hold(ax, 'on');
        if j == 1
            plot(ax, o.x(:, 1), o.x(:, 2), 'Color', blue, 'LineWidth', .16, 'HandleVisibility', 'off');
            % A thicker sample keeps the key visible at journal scale.
            h_method = plot(ax, NaN, NaN, 'Color', blue, 'LineWidth', .85, 'DisplayName', 'DFP');
            h_circle = plot(ax, circle(:, 1), circle(:, 2), '--', ...
                'Color', orange, 'LineWidth', 1, 'DisplayName', 'Unit circle');
            plot(ax, o.x(1, 1), o.x(1, 2), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 3.8, 'HandleVisibility', 'off');
            plot(ax, o.x(end, 1), o.x(end, 2), 's', 'Color', blue, ...
                'MarkerFaceColor', 'w', 'MarkerSize', 3.5, 'HandleVisibility', 'off');
        else
            xx = [b.trace.x1, b.trace.x2];
            h_circle = plot(ax, circle(:, 1), circle(:, 2), '--', ...
                'Color', orange, 'LineWidth', 1, 'DisplayName', 'Unit circle');
            h_method = plot(ax, xx(:, 1), xx(:, 2), '-o', 'Color', red, ...
                'LineWidth', .85, 'MarkerFaceColor', red, 'MarkerSize', 2.3, ...
                'DisplayName', 'BFGS');
            plot(ax, xx(1, 1), xx(1, 2), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 3.8, 'HandleVisibility', 'off');
            plot(ax, xx(end, 1), xx(end, 2), 'k*', 'MarkerSize', 6, 'HandleVisibility', 'off');
        end
        lg = legend(ax, [h_method, h_circle], 'Location', 'north', 'NumColumns', 1, ...
                    'FontSize', 8, 'Box', 'on', 'LineWidth', .42, 'AutoUpdate', 'off');
        set(lg, 'Color', 'w', 'TextColor', 'k', 'EdgeColor', [.3, .3, .3]);
        lg.ItemTokenSize = [11, 8];
        ax.Position=[.105 + (j - 1) * .47, .19, .395, .70];
        axis(ax, 'equal');
        xlim(ax, [-axisLimit, axisLimit]);
        ylim(ax, [-axisLimit, axisLimit]);
        xticks(ax, -1:.5:1);
        yticks(ax, -1:.5:1);
        xlabel(ax, '$x_1$');
        ylabel(ax, '$x_2$');
        ax.XTickLabelRotation = 0;
        grid(ax, 'on');
        box(ax, 'on');
        ax.GridAlpha = .18;
        ax.LineWidth = .5;
        start = o.x(1,:);
        plot(ax, [start(1)-.21, start(1)-.035], [start(2)+.12, start(2)+.02], ...
            'Color', 'k', 'LineWidth', .55, 'HandleVisibility', 'off');
        text(ax, start(1)-.23, start(2)+.14, '$x_0$', ...
            'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle', 'FontSize', 8);
        if j == 1
            plot(ax, 0, 0, 'k+', 'MarkerSize', 5, 'LineWidth', .85, 'HandleVisibility', 'off');
            text(ax, -.10, .14, '$0$', 'HorizontalAlignment', 'right', 'FontSize', 8);
            rectangle(ax, 'Position', [-.05, -1.09, .10, .10], ...
                'EdgeColor', [.25, .25, .25], 'LineWidth', .5);
        end
        % Position each key inside the unit circle, clear of the data and inset.
        % The axes are wider than tall, so the square plot uses their full height.
        drawnow;
        heightFraction = [.735, .265];
        a = ax.Position;
        center = a(1:2) + a(3:4) .* [.5, heightFraction(j)];
        lg.Units = 'points';
        keySize = [57, 22.7];
        centerPt = center .* (72 * fig.Position(3:4));
        lg.Position = [centerPt - keySize/2, keySize];
        lg.Units = 'normalized';
    end
    detail = axes(fig, 'Position', [.223, .317, .16, .155]);
    plot(detail, o.x(:, 1), o.x(:, 2), 'Color', blue, 'LineWidth', .4);
    axis(detail, 'equal');
    xlim(detail, [-.05, .05]); ylim(detail, [-1.09, -.99]);
    set(detail, 'XTick', [-.05, .05], 'YTick', [-1.08, -1.04, -1], ...
        'FontSize', 8, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', ...
        'LineWidth', .5, 'XAxisLocation', 'top', 'XTickLabelRotation', 0);
    box(detail, 'on');
    annotation(fig, 'arrow', [.3025, .3025], [.25417, .315], ...
        'Color', [.25, .25, .25], 'LineWidth', .55, ...
        'HeadLength', 4, 'HeadWidth', 4);
    exportgraphics(fig, fullfile(figDir, 'Fig2.pdf'), 'ContentType', 'vector');
    exportgraphics(fig, fullfile(figDir, 'Fig2.png'), 'Resolution', 300);
    close(fig);

    S = load(fullfile(figDir,'dfp.mat'), 'dfp');
    d = S.dfp;
    S = load(fullfile(figDir,'bfgs.mat'), 'bfgs');
    b = S.bfgs;
    fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', 'Position', [0, 0, 3.6, 2.5], ...
                 'PaperPositionMode', 'auto');
    ax = axes(fig, 'Position', [.19, .25, .71, .69]);
    set(ax, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'GridColor', [.5, .5, .5]);
    hold(ax, 'on');
    plot(ax, d.trace.iteration(2:end), d.trace.gradient_norm(2:end), 'Color', blue, 'LineWidth', 1, 'DisplayName', 'DFP');
    plot(ax, b.trace.iteration(2:end), b.trace.gradient_norm(2:end), '--o', 'Color', red, 'LineWidth', 1, ...
         'MarkerSize', 3, 'MarkerIndices', 1:4:(height(b.trace)-1), 'MarkerFaceColor', red, 'DisplayName', 'BFGS');
    plot(ax, [1, max([d.summary.iterations, b.summary.iterations])], [1e-10, 1e-10], ':', 'Color', [.3, .3, .3], 'LineWidth', .8, 'DisplayName', 'Tolerance');
    set(ax, 'XScale', 'log', 'YScale', 'log', 'FontSize', 10, 'XLim', [1, 5000], 'YLim', [min(1e-13,0.5*max(1e-18,min(b.trace.gradient_norm))), 3], ...
        'XTick', [1, 10, 100, 1000, 5000], 'XTickLabel', {'$1$', '$10$', '$100$', '$1{,}000$', '$5{,}000$'}, ...
        'YTick', 10.^(-12:2:0), 'XMinorGrid', 'off', 'YMinorGrid', 'off');
    ax.XTickLabelRotation = 0;
    ax.YTickLabel = compose('$10^{%d}$', -12:2:0);
    xlabel(ax, 'Iteration $k$', 'FontSize', 10);
    ylabel(ax, '$\|g_k\|_2$', 'FontSize', 10, 'Interpreter', 'latex');
    lg = legend(ax, 'Location', 'east', 'FontSize', 9, 'Box', 'on');
    set(lg, 'Color', 'w', 'TextColor', 'k', 'EdgeColor', [.3, .3, .3]);
    grid(ax, 'on');
    box(ax, 'on');
    ax.GridAlpha = .18;
    exportgraphics(fig, fullfile(figDir, 'Fig3.pdf'), 'ContentType', 'vector');
    exportgraphics(fig, fullfile(figDir, 'Fig3.png'), 'Resolution', 300);
    close(fig);
    completed = struct('created', true, 'software', version, ...
                       'source', 'Stored MATLAB iterate data', 'smoothing', false, ...
                       'circle_radius', 1, 'bfgs_iterations', b.summary.iterations);
    AdaptiveDFP.writeJSON(fullfile(figDir, 'figures_complete.json'), completed);
end
