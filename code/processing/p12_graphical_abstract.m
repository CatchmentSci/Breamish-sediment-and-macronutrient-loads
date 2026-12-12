%% Graphical abstract figure: storm sequences and the flows that carry the load
% Two panels:
%   Left   HImid of the classified storms against the time since the previous
%          flow peak (prominence >= 0.5 m3/s; p06_event_analysis.m), with the
%          median HImid of storms that began within, and more than, 7 days
%          of a flow peak.
%   Right  Load-duration curves: cumulative share of the suspended sediment
%          load against the percentage of time the flow is exceeded.
%          Estimated long-term: January 2000 - May 2025, sonde sediment
%          rating applied to the discharge rebuilt from the donor gauges
%          (p10_long_term_loads.m); shares at 1% and 10% marked.
%          Measured: the monitoring period (January 2024 - May 2025),
%          30-min load from the quality-controlled, infilled turbidity
%          (site calibration) and sonde discharge, as in p04_sediment_loads.m.
%          Intervals without discharge (stage gaps outside the TIMS
%          deployment, which were not infilled) are left out; each curve
%          uses the flow record of its own period.
% The statistics shown are recomputed here and printed, so they can be
% checked against Table S1 and the p10 log.
%
% Run p02-p03, p06_event_analysis.m and p10_long_term_loads.m first.
% Outputs: results/figures/Graphical_abstract.png and .jpg (300 dpi),
%   results/figures/Graphical_abstract.tif (600 dpi),
%   results/diagnostics/load_duration_curve_sonde.csv

clear; close all

paths = harehope_setup();
splitDays = 7;                 % days since the previous flow peak
marks = [1 10];                % % of time, shares marked on the curve

ink = hex('#0b0b0b'); ink2 = hex('#52514e'); muted = hex('#8a8984'); gridC = hex('#e4e3df');
sed = hex('#8c5a2b'); sedShade = hex('#f4efe8');
water = hex('#2a78d6'); waterD = hex('#1f5fae'); waterShade = hex('#e8f0fb');
font = 'Calibri';

%% Data

ant = readtable(fullfile(paths.diagnostics, 'event_antecedent.csv'), 'VariableNamingRule', 'preserve');
x = ant.('DaysSincePeak_prom0.5');
y = ant.HImid;
rho = corr(x, y, 'Type', 'Spearman');
early = x < splitDays;
med = [median(y(early)) median(y(~early))];
fprintf('Storms: %d; Spearman rho %.2f; median HImid %.2f within %d d (n = %d), %.2f after (n = %d)\n', ...
    numel(y), rho, med(1), splitDays, sum(early), med(2), sum(~early));

ldc = readtable(fullfile(paths.diagnostics, 'load_duration_curve.csv'));
share = interp1(log10(ldc.PctTimeExceeded), ldc.CumLoadPct, log10(marks));
fprintf('Estimated long-term (2000-2025): share of the load at flows exceeded < %g%% / < %g%% of the time: %.1f%% / %.1f%%\n', marks, share);

% measured load-duration curve for the monitoring period (n cancels in the shares)
qc = load(fullfile(paths.intermediate, 'turbidity_qc.mat'), 'time', 'infilled', 'stage');
site = load(fullfile(paths.intermediate, 'site_calibration.mat'), 'slope');
[stageGrid, Q_grid] = channelRating(paths.sonde, 0.046);
Qs = interp1(stageGrid, Q_grid, qc.stage);
Ls = site.slope * qc.infilled .* Qs;
okS = ~isnan(Ls);
[~, order] = sort(Qs(okS), 'descend');
Lsorted = Ls(okS); Lsorted = Lsorted(order);
pctS = 100 * (1:numel(Lsorted))' / numel(Lsorted);
cumS = 100 * cumsum(Lsorted) / sum(Lsorted);
shareS = interp1(log10(pctS), cumS, log10(marks));
monitored = [qc.time(find(okS, 1)) qc.time(find(okS, 1, 'last'))];
fprintf('Measured (%s to %s, %.1f%% of 30-min intervals with load): share at < %g%% / < %g%%: %.1f%% / %.1f%%\n', ...
    string(monitored(1), 'dd MMM yyyy'), string(monitored(2), 'dd MMM yyyy'), 100 * mean(okS), marks, shareS);
keep = unique(round(logspace(0, log10(numel(pctS)), 600)))';
writetable(table(pctS(keep), cumS(keep), 'VariableNames', {'PctTimeExceeded', 'CumLoadPct'}), ...
    fullfile(paths.diagnostics, 'load_duration_curve_sonde.csv'));

%% Figure

f = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 10 4.3]);
canvas = axes(f, 'Position', [0 0 1 1], 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 1]);
heading(canvas, 0.02, 0.96, 'Storm sequences exhaust the near-channel sediment store', ...
    sprintf('%d classified storms, 2024%s25; Spearman %s = %.2f', numel(y), char(8211), char(961), rho), ink, ink2, font)
heading(canvas, 0.54, 0.96, 'Rare high flows carry most of the sediment', ...
    'Cumulative suspended sediment load by how often the flow is exceeded', ink, ink2, font)

% left: hysteresis strength against time since the previous flow peak
a = axes(f, 'Position', [0.07 0.15 0.38 0.62]);
hold(a, 'on')
xl = [0.5 50]; yl = [-0.4 6.8];
patch(a, [xl(1) splitDays splitDays xl(1)], yl([1 1 2 2]), sedShade, 'EdgeColor', 'none', 'FaceAlpha', 0.75)
seg = [xl(1) splitDays; splitDays xl(2)];
for k = 1:2
    plot(a, seg(k, :) .* [1.08 1 / 1.08], med([k k]), '--', 'Color', sed, 'LineWidth', 1.5)
end
text(a, 0.56, 1.55, sprintf('median %.2f (n = %d)', med(1), sum(early)), 'Color', sed, 'FontSize', 8.5, ...
    'FontName', font, 'VerticalAlignment', 'bottom')
text(a, sqrt(prod(seg(2, :))), med(2) + 0.22, sprintf('median %.2f (n = %d)', med(2), sum(~early)), 'Color', sed, ...
    'FontSize', 8.5, 'FontName', font, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom')
scatter(a, x, y, 26, sed, 'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 0.8)
text(a, 0.6, 6.55, sprintf('Within %d days of a flow peak', splitDays), 'Color', ink2, 'FontSize', 8.5, ...
    'FontName', font, 'VerticalAlignment', 'top')
set(a, 'XScale', 'log', 'XLim', xl, 'YLim', yl, 'XTick', [1 3 7 10 30], 'XTickLabel', {'1', '3', '7', '10', '30'})
styleAxes(a, muted, ink2, gridC, font)
xlabel(a, 'Days since previous flow peak (log scale)'); ylabel(a, 'Hysteresis strength (HImid)')

% right: load-duration curve
b = axes(f, 'Position', [0.58 0.15 0.39 0.62]);
hold(b, 'on')
xl = [0.01 100]; yl = [0 102];
patch(b, [xl(1) 1 1 xl(1)], yl([1 1 2 2]), waterShade, 'EdgeColor', 'none', 'FaceAlpha', 0.75)
hLong = plot(b, ldc.PctTimeExceeded, ldc.CumLoadPct, '-', 'Color', water, 'LineWidth', 2);
hMeas = plot(b, pctS(keep), cumS(keep), '--', 'Color', sed, 'LineWidth', 1.8);
for k = 1:numel(marks)
    scatter(b, marks(k), share(k), 34, waterD, 'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 1)
    text(b, marks(k) * 0.8, share(k) + 3, sprintf('%.0f%% of the long-term load', share(k)), 'Color', waterD, ...
        'FontSize', 8.5, 'FontWeight', 'bold', 'FontName', font, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom')
end
text(b, 0.012, 97, {'Flows exceeded', '<1% of the time'}, 'Color', ink2, 'FontSize', 8.5, 'FontName', font, ...
    'VerticalAlignment', 'top')
legend(b, [hLong hMeas], {sprintf('Estimated long-term, 2000%s2025', char(8211)), ...
    sprintf('Measured at the sonde, %s%s%s', string(monitored(1), 'yyyy'), char(8211), string(monitored(2), 'yy'))}, ...
    'Location', 'southeast', 'Box', 'off', 'FontSize', 8.5, 'FontName', font, 'TextColor', ink2)
set(b, 'XScale', 'log', 'XLim', xl, 'YLim', yl, 'XTick', [0.01 0.1 1 10 100], ...
    'XTickLabel', {'0.01', '0.1', '1', '10', '100'}, 'YTick', 0:25:100)
styleAxes(b, muted, ink2, gridC, font)
xlabel(b, 'Percentage of time the flow is exceeded (log scale)'); ylabel(b, 'Cumulative sediment load (%)')

set(f, 'PaperUnits', 'inches', 'PaperPosition', [0 0 10 4.3], 'PaperSize', [10 4.3], 'InvertHardcopy', 'off')
print(f, fullfile(paths.figures, 'Graphical_abstract.png'), '-dpng', '-r300')
imwrite(imread(fullfile(paths.figures, 'Graphical_abstract.png')), ...
    fullfile(paths.figures, 'Graphical_abstract.jpg'), 'Quality', 95);   % 300 dpi JPG
tmp = [tempname '.png'];
print(f, tmp, '-dpng', '-r600');   % 600 dpi TIFF for submission, LZW-compressed
imwrite(imread(tmp), fullfile(paths.figures, 'Graphical_abstract.tif'), 'Compression', 'lzw', 'Resolution', 600);
delete(tmp)

%% Local functions

function heading(ax, x, y, titleText, subtitleText, ink, ink2, font)
% Bold panel title with a one-line subtitle below it, in figure coordinates.
text(ax, x, y, titleText, 'FontSize', 12, 'FontWeight', 'bold', 'Color', ink, 'FontName', font, ...
    'VerticalAlignment', 'top')
text(ax, x, y - 0.075, subtitleText, 'FontSize', 9, 'Color', ink2, 'FontName', font, 'VerticalAlignment', 'top')
end

function styleAxes(ax, muted, ink2, gridC, font)
% Recessive axes: left and bottom spines, horizontal grid only.
set(ax, 'Box', 'off', 'FontName', font, 'FontSize', 9.5, 'XColor', ink2, 'YColor', ink2, ...
    'XGrid', 'off', 'YGrid', 'on', 'GridColor', gridC, 'GridAlpha', 1, 'Layer', 'bottom', 'TickDir', 'out', ...
    'LineWidth', 0.6, 'XMinorTick', 'on')
ax.XAxis.Color = muted; ax.YAxis.Color = muted;
ax.XAxis.Label.Color = ink2; ax.YAxis.Label.Color = ink2;
ax.XAxis.TickLabelColor = ink2; ax.YAxis.TickLabelColor = ink2;
end

function c = hex(h)
% '#rrggbb' -> RGB triplet in 0-1.
c = sscanf(h(2:end), '%2x%2x%2x', [1 3]) / 255;
end
