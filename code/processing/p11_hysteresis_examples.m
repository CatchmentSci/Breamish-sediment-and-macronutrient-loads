%% Example hysteresis loops for each rule-based class (article Figure 3)
% One event per class from p06_event_analysis.m: the discharge-turbidity
% loop (marker colour runs from dark blue to yellow through the event) and
% the discharge and turbidity series.
% Discharge uses the median Manning's n of the Monte Carlo draws; turbidity
% is the QC-screened record with gaps of up to 3 h interpolated, as used for
% classification. No event is classed anticlockwise (the two candidates in
% October 2024 are not seen at the downstream sonde), so there are three
% panels. The non-discernible example (5 March 2024) is non-discernible
% because turbidity varies by less than 5 NTU.
%
% Run p06_event_analysis.m first.
% Outputs: results/figures/Hysteresis_examples.png, results/diagnostics/hysteresis_examples.csv

clear; close all

paths = harehope_setup();
nRef = 0.046;
examples = {'Clockwise', datetime(2024, 8, 23); 'Clockwise F8', datetime(2024, 3, 15); ...
            'Non-discernible', datetime(2024, 3, 5)};
labels = containers.Map({'Clockwise', 'Clockwise F8', 'Non-discernible'}, ...
    {'Clockwise', 'Clockwise figure-of-eight', 'Non-discernible'});

qc = load(fullfile(paths.intermediate, 'turbidity_qc.mat'));
time = qc.time;
[stageGrid, Q_grid] = channelRating(paths.sonde, nRef);
Q = interp1(stageGrid, Q_grid, qc.stage);
T = fillmissing(qc.screened, 'linear', 'MaxGap', hours(3), 'SamplePoints', time);
ev = detectEvents(time, Q, struct('qScale', nRef / manningNMedian()));
events = readtable(fullfile(paths.diagnostics, 'events_rule_based.csv'), 'TextType', 'string');
assert(isequal(events.Peak, ev.Peak), 'Events differ from p06_event_analysis.m: rerun it')
draws = load(fullfile(paths.intermediate, 'load_bootstrap_draws.mat'), 'n');
nMedian = median(draws.n);
Qm = Q * nRef / nMedian;

nEx = size(examples, 1);
summary = table('Size', [nEx 9], 'VariableTypes', {'string', 'datetime', 'datetime', 'double', 'double', ...
    'double', 'double', 'double', 'double'}, 'VariableNames', {'Class', 'Start', 'End', 'Qpeak_m3s', ...
    'Tmax_FNU', 'Tmin_FNU', 'TurbidityPeakLag_h', 'HImean', 'Load_t_P50'});
figure('Color', 'w', 'Position', [50 50 1182 1000]);
tl = tiledlayout(nEx, 2, 'TileSpacing', 'normal', 'Padding', 'compact');
for i = 1:nEx
    j = find(dateshift(ev.Peak, 'start', 'day') == examples{i, 2});
    assert(isscalar(j) && events.Class(j) == examples{i, 1}, 'Example %d is not a %s event', i, examples{i, 1})
    r = ev.StartIdx(j):ev.EndIdx(j);
    q = Qm(r); t = T(r); h = hours(time(r) - time(r(1)));
    [~, kq] = max(q); [~, kt] = max(t);
    summary(i, :) = {examples{i, 1}, time(r(1)), time(r(end)), max(q), max(t), min(t), h(kt) - h(kq), events.HImean(j), events.Load_t_P50(j)};
    letter = char('A' + i - 1);

    nexttile
    plot(q, t, '-', 'Color', [0.6 0.6 0.6]); hold on
    scatter(q, t, 28, 1:numel(r), 'filled')
    colormap(parula)
    xlabel('Discharge (m^3 s^{-1})'); ylabel('Turbidity (FNU)')
    title(sprintf('%s) %s: %s', letter, labels(examples{i, 1}), string(ev.Peak(j), 'd MMMM yyyy')), 'FontWeight', 'normal')
    grid on; box on; set(gca, 'FontSize', 11)

    nexttile
    yyaxis left
    plot(h, q, '-', 'LineWidth', 1.6, 'Color', [0 0.45 0.74]); ylabel('Discharge (m^3 s^{-1})')
    set(gca, 'YColor', 'k')
    yyaxis right
    plot(h, t, ':', 'LineWidth', 1.6, 'Color', 'k'); ylabel('Turbidity (FNU)')
    set(gca, 'YColor', 'k')
    xlabel(sprintf('Time since %s (h)', string(time(r(1)), 'd MMM yyyy HH:mm')))
    xlim([0 h(end)]); grid on; box on; set(gca, 'FontSize', 11)
end
lg = legend({'Discharge', 'Turbidity'}, 'Orientation', 'horizontal', 'FontSize', 11);
lg.Layout.Tile = 'south';
arrayfun(@(a) set(a.Toolbar, 'Visible', 'off'), findall(gcf, 'Type', 'axes'));
exportgraphics(gcf, fullfile(paths.figures, 'Hysteresis_examples.png'), 'Resolution', 200)
disp(summary)
writetable(summary, fullfile(paths.diagnostics, 'hysteresis_examples.csv'));
