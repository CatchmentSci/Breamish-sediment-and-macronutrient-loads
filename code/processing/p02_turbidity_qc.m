%% Quality-controlled turbidity record for the upstream sonde
% Applies turbidityQC.m to the delivered record (US_QC_data.mat) from
% 10 January 2024, the start of the TIMS deployment, to 31 May 2025. Readings
% that fail a corroborated test are removed; the tests and the evidence for
% them are documented in turbidityQC.m and Turbidity_QC.md.
%
% Measured stage starts on 31 January 2024. Gaps in the stage record during
% the TIMS deployment (10 Jan-22 Oct 2024) are filled with stage modelled
% from EA flow gauges (p01_stage_infill.m; run it first). Modelled readings are
% marked (stageModelled), left out of the stage-turbidity rating fit, and
% excluded from the clean-storm infill check and the storm inventory.
%
% Suspect windows are adjudicated with the EA sonde about 5 km downstream
% (E01530A, lagged 1 h, nearest reading within 20 min): a window reading
% more than twice the downstream sonde is removed (turbidityQC.m). So are
% the first 6 h after a gap of a day or more if they fail the same test. The
% matched downstream series is saved for p06_event_analysis.m.
%
% Turbidity series written for the loads (p04_sediment_loads.m):
%   screened    removed readings set to NaN, nothing filled (lower bound)
%   infilled   removed, censored and missing readings replaced by the mean
%              stage-turbidity rating where stage exists (best estimate)
%   noSuspect  as infilled, with Suspect readings also replaced
%   upper      as delivered, with censored readings set to 2000 NTU
% Low-stage readings are retained in all of them.
%
% Outputs:
%   results/diagnostics/US_turbidity_QC.csv   every reading with its flag and the series
%   results/intermediate/turbidity_qc.mat           the same, for p04_sediment_loads.m
%   results/diagnostics/qc_windows.csv             each candidate window with its evidence
%   results/diagnostics/storm_inventory.csv        storms, their data quality, whether selected
%   results/diagnostics/table5_event_qc.csv        data quality within each selected storm
%   results/diagnostics/qc_sensitivity.csv         removals and loads under alternative settings
%   results/figures/Turbidity_QC_overview.png, Turbidity_QC_windows.png,
%   results/figures/Turbidity_stage_rating.png

clear; close all

paths = harehope_setup();

startDate = datetime(2024, 1, 10);   % TIMS deployment (measured stage starts 31 Jan)
flagNames = {'Good', 'Low stage', 'Suspect', 'Spike', 'Below floor', 'Fouling', ...
             'Low-reading malfunction', 'Censored', 'Missing'};
removedFlags = 3:6;

timsDates = datetime({'10/01/2024', '20/02/2024', '19/03/2024', '04/06/2024', '06/08/2024', '22/10/2024'}, ...
    'InputFormat', 'dd/MM/yyyy');
table5 = {1 '09/02/24' '10/02/24'; 2 '11/02/24' '12/02/24'; 3 '15/02/24' '16/02/24'; 4 '18/02/24' '18/02/24';
          5 '21/02/24' '22/02/24'; 6 '03/03/24' '03/03/24'; 7 '10/03/24' '11/03/24'; 8 '09/07/24' '11/07/24';
          9 '14/07/24' '14/07/24'; 10 '23/08/24' '24/08/24'; 11 '02/12/24' '03/12/24'; 12 '05/12/24' '06/12/24';
          13 '20/02/25' '21/02/25'; 14 '23/03/25' '23/03/25'};

%% Data

matFile = fullfile(tempdir, 'US_QC_data.mat');
if ~isfile(matFile), unzip(fullfile(paths.sonde, 'US_QC_data.zip'), tempdir); end
s = load(matFile);
time = datetime(s.US_QC_data.Time, 'ConvertFrom', 'datenum');
keep = time >= startDate;
time = time(keep);
stage = s.US_QC_data.Level(keep);
turbidity = s.US_QC_data.Turbidity(keep);

% Modelled stage in the gaps within the TIMS deployment
fill = load(fullfile(paths.intermediate, 'stage_infill.mat'), 'time', 'stageModel');
[found, loc] = ismember(time, fill.time);
stageMeasured = stage;
stageModelled = false(size(stage));
stageModelled(found) = isnan(stage(found)) & ~isnan(fill.stageModel(loc(found))) & time(found) < timsDates(end);
stage(stageModelled) = fill.stageModel(loc(stageModelled));
fprintf('Modelled stage: %d readings (%.1f days) in the TIMS deployment\n', sum(stageModelled), sum(stageModelled) / 48);

[stageGrid, Q_grid] = channelRating(paths.sonde);
Q = interp1(stageGrid, Q_grid, stage);

% Downstream EA sonde, lagged 1 h, nearest reading within 20 min
d = readtable(fullfile(paths.ea, 'EA_E01530A_Till_Harehope_downstream_turbidity_2022-2025.csv'), 'TextType', 'string');
dTime = datetime(d.DateTime_UTC, 'InputFormat', "yyyy-MM-dd'T'HH:mm:ss");
ok = ~isnan(d.Turbidity_NTU) & ~isnat(dTime);
[dTime, iu] = unique(dTime(ok));
dTurb = d.Turbidity_NTU(ok); dTurb = dTurb(iu);
target = time + hours(1);
iNear = interp1(datenum(dTime), 1:numel(dTime), datenum(target), 'nearest');
downstream = nan(size(time));
hit = ~isnan(iNear);
hit(hit) = abs(dTime(iNear(hit)) - target(hit)) <= minutes(20);
downstream(hit) = dTurb(iNear(hit));
fprintf('Downstream sonde readings matched: %.1f%%\n', 100 * mean(hit));

%% Quality control

[flag, windows, expected, interpolated, opt, expectedMean] = turbidityQC(time, stage, turbidity, ...
    struct('ratingExclude', stageModelled, 'downstream', downstream));
[screened, infilled, noSuspect, upper] = turbiditySeries(turbidity, flag, expectedMean, removedFlags);

windows.Start.Format = 'dd-MMM-yyyy HH:mm';
windows.End.Format = 'dd-MMM-yyyy HH:mm';
disp(windows)
writetable(windows, fullfile(paths.diagnostics, 'qc_windows.csv'));

inTims = time < timsDates(end);
counts = histcounts(flag, -0.5:1:numel(flagNames) - 0.5)';
countsTims = histcounts(flag(inTims), -0.5:1:numel(flagNames) - 0.5)';
flagSummary = table(flagNames', (0:numel(flagNames) - 1)', counts, round(100 * counts / numel(flag), 1), ...
    countsTims, round(100 * countsTims / sum(inTims), 1), 'VariableNames', ...
    {'Flag', 'Code', 'Readings', 'Pct', 'Readings_TIMS', 'Pct_TIMS'});
disp(flagSummary)
fprintf('Interpolated (hourly logging) readings: %d (%.1f%%)\n', sum(interpolated), 100 * mean(interpolated));

%% Infill uncertainty: how well the mean rating predicts clean storm loads

valid = find(~isnan(stage) & ~stageModelled);
[peakStage, loc] = findpeaks(stage(valid), 'MinPeakProminence', 0.3, 'MinPeakDistance', 48);
loc = valid(loc);
nStorms = numel(loc);
[stormRatio, pctRemoved, pctSuspect, pctNoData, maxNTU, inTable5] = deal(nan(nStorms, 1));
table5Starts = datetime(table5(:,2), 'InputFormat', 'dd/MM/yy');
for j = 1:nStorms
    w = time >= time(loc(j)) - hours(24) & time <= time(loc(j)) + hours(72);
    w24 = time >= time(loc(j)) - hours(24) & time <= time(loc(j)) + hours(24);
    pctRemoved(j) = 100 * mean(ismember(flag(w24), removedFlags));
    pctSuspect(j) = 100 * mean(flag(w24) == 2);
    pctNoData(j) = 100 * mean(flag(w24) >= 7);
    maxNTU(j) = max(screened(w24));
    inTable5(j) = any(abs(days(table5Starts - dateshift(time(loc(j)), 'start', 'day'))) <= 1);
    clean = flag(w) <= 1 & ~isnan(Q(w)) & ~stageModelled(w);
    if all(flag(w) <= 1 | flag(w) == 8) && mean(clean) > 0.9
        k = find(w); k = k(clean);
        stormRatio(j) = sum(turbidity(k) .* Q(k)) / sum(expectedMean(k) .* Q(k));
    end
end
infillRange = [min(stormRatio) max(stormRatio)];
fprintf('Clean storms: observed / mean-rating load %.2f-%.2f (median %.2f, n = %d)\n', ...
    infillRange, median(stormRatio, 'omitnan'), sum(~isnan(stormRatio)));

storms = table(time(loc), peakStage, maxNTU, pctRemoved, pctSuspect, pctNoData, stormRatio, logical(inTable5), ...
    'VariableNames', {'PeakTime', 'PeakStage_m', 'MaxScreenedTurbidity_NTU', 'PctRemoved_24h', ...
    'PctSuspect_24h', 'PctNoData_24h', 'CleanLoadRatio', 'SelectedStorm'});
disp(storms)
writetable(storms, fullfile(paths.diagnostics, 'storm_inventory.csv'));

%% Data quality within each selected storm

nEv = size(table5, 1);
[evRemoved, evSuspect, evNoData, evInterp, evLowStage] = deal(zeros(nEv, 1));
for j = 1:nEv
    w = time >= datetime(table5{j,2}, 'InputFormat', 'dd/MM/yy') & ...
        time < datetime(table5{j,3}, 'InputFormat', 'dd/MM/yy') + days(1);
    evRemoved(j) = 100 * mean(ismember(flag(w), removedFlags));
    evSuspect(j) = 100 * mean(flag(w) == 2);
    evNoData(j) = 100 * mean(flag(w) >= 7);
    evInterp(j) = 100 * mean(interpolated(w));
    evLowStage(j) = 100 * mean(flag(w) == 1);
end
eventQC = table(cell2mat(table5(:,1)), table5(:,2), table5(:,3), evRemoved, evSuspect, evNoData, evInterp, evLowStage, ...
    'VariableNames', {'Storm', 'Start', 'End', 'PctRemoved', 'PctSuspect', 'PctNoData', 'PctInterpolated', 'PctLowStage'});
disp(eventQC)
writetable(eventQC, fullfile(paths.diagnostics, 'table5_event_qc.csv'));

%% Save the quality-controlled record

flagName = string(flagNames(flag + 1))';
writetable(table(time, stage, stageModelled, turbidity, screened, infilled, flag, flagName, interpolated, 'VariableNames', ...
    {'Time', 'Stage_m', 'StageModelled', 'Turbidity_delivered_NTU', 'Turbidity_screened_NTU', ...
     'Turbidity_infilled_NTU', 'Flag', 'FlagName', 'Interpolated'}), fullfile(paths.diagnostics, 'US_turbidity_QC.csv'));
save(fullfile(paths.intermediate, 'turbidity_qc.mat'), 'time', 'stage', 'stageMeasured', 'stageModelled', 'turbidity', 'screened', 'infilled', ...
     'noSuspect', 'upper', 'flag', 'flagNames', 'interpolated', 'expected', 'expectedMean', 'opt', 'infillRange', 'downstream')

%% Sensitivity of removals and loads to the QC settings

toTonnes = @(ntu) ntu .* Q * 1000 * 1800 * 1e-9;
periodOf = discretize(time, timsDates);   % TIMS period 1-5, NaN outside

variants = {'Default', struct();
    'Anomaly 5x', struct('anomalyLog', log10(5));
    'Anomaly 20x', struct('anomalyLog', log10(20));
    'Anomaly window 6 h', struct('anomalyWindow', 12);
    'Anomaly window 24 h', struct('anomalyWindow', 48);
    'Min window 3 h', struct('minAnomalyHours', 3);
    'Min window 12 h', struct('minAnomalyHours', 12);
    'Merge 12 h', struct('mergeHours', 12);
    'Merge 72 h', struct('mergeHours', 72);
    'Storm rise 2 cm', struct('riseThreshold', 0.02);
    'Storm rise 10 cm', struct('riseThreshold', 0.10);
    'After rise 3 h', struct('afterRiseReadings', 6);
    'After rise 12 h', struct('afterRiseReadings', 24);
    'Roughness 0.05', struct('erraticThreshold', 0.05);
    'Roughness 0.15', struct('erraticThreshold', 0.15);
    'Erratic fraction 0.4', struct('erraticFraction', 0.4);
    'Erratic fraction 0.6', struct('erraticFraction', 0.6);
    'Step ratio 3', struct('stepRatio', 3);
    'Step ratio 10', struct('stepRatio', 10);
    'Floor 0.3 NTU', struct('floorNTU', 0.3);
    'Floor 0.8 NTU', struct('floorNTU', 0.8);
    'Spike 25 NTU', struct('spikeNTU', 25);
    'Spike 100 NTU', struct('spikeNTU', 100);
    'Hampel k 2', struct('hampelK', 2);
    'Hampel k 5', struct('hampelK', 5);
    'Downstream ratio 3', struct('maxUpDown', 3);
    'No downstream check', struct('maxUpDown', Inf)};
nV = size(variants, 1);
[removedHours, screenedTotal, infilledTotal, noSuspectTotal] = deal(zeros(nV, 1));
infilledPeriods = zeros(nV, 5);
for v = 1:nV
    variantOpt = variants{v, 2};
    variantOpt.ratingExclude = stageModelled;
    variantOpt.downstream = downstream;
    [f, ~, ~, ~, ~, em] = turbidityQC(time, stage, turbidity, variantOpt);
    [r, b, ns] = turbiditySeries(turbidity, f, em, removedFlags);
    removedHours(v) = sum(ismember(f(inTims), removedFlags)) / 2;
    Lb = toTonnes(b);
    screenedTotal(v) = sum(toTonnes(r .* inTims), 'omitnan');
    infilledTotal(v) = sum(Lb(inTims), 'omitnan');
    noSuspectTotal(v) = sum(toTonnes(ns .* inTims), 'omitnan');
    for p = 1:5, infilledPeriods(v, p) = sum(Lb(periodOf == p), 'omitnan'); end
end
sensitivity = [table(variants(:,1), removedHours, round(screenedTotal), round(infilledTotal), round(noSuspectTotal), ...
    'VariableNames', {'Setting', 'RemovedHours_TIMS', 'Load_screened_t', 'Load_infilled_t', 'Load_noSuspect_t'}) ...
    array2table(round(infilledPeriods), 'VariableNames', compose('Infilled_P%d_t', 1:5))];
disp(sensitivity)
writetable(sensitivity, fullfile(paths.diagnostics, 'qc_sensitivity.csv'));

%% Figures

colours = containers.Map(0:8, {[0.6 0.6 0.6], [0 0.45 0.74], [0.49 0.18 0.56], [0.93 0.69 0.13], ...
    [0.9 0 0.9], [0.8 0 0], [0.55 0.27 0.07], [0.85 0.33 0.1], [0 0 0]});

% Overview
figure('Color', 'w', 'Position', [50 50 1800 900]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile;
plot(time, stage, 'b'); hold on
plot(time(loc(inTable5 == 1)), peakStage(inTable5 == 1), 'kv', 'MarkerFaceColor', 'g', 'MarkerSize', 8)
plot(time(loc(inTable5 == 0)), peakStage(inTable5 == 0), 'kv', 'MarkerFaceColor', 'r', 'MarkerSize', 8)
ylabel('Stage (m)'); grid on; xline(timsDates, 'k--', 'HandleVisibility', 'off')
legend('Stage', 'Selected storm', 'Other storm', 'Location', 'northeast')
set(gca, 'FontSize', 16)
ax2 = nexttile;
plotFlags(time, turbidity, expected, flag, flagNames, colours)
xline(timsDates, 'k--', 'HandleVisibility', 'off')
linkaxes([ax1 ax2], 'x'); xlim([time(1) time(end)])
exportgraphics(gcf, fullfile(paths.figures, 'Turbidity_QC_overview.png'), 'Resolution', 200)

% Problem windows
windowsToPlot = [datetime(2024,4,3) datetime(2024,5,3); datetime(2024,7,1) datetime(2024,9,1);
                 datetime(2024,9,1) datetime(2024,10,1); datetime(2024,10,5) datetime(2024,11,5)];
figure('Color', 'w', 'Position', [50 50 1800 1400]);
tiledlayout(4, 1, 'TileSpacing', 'compact');
for i = 1:size(windowsToPlot, 1)
    nexttile
    k = time >= windowsToPlot(i,1) & time <= windowsToPlot(i,2);
    yyaxis right; plot(time(k), stage(k), 'Color', [0.3 0.3 1], 'LineWidth', 1); ylabel('Stage (m)')
    ax = gca; ax.YColor = [0.3 0.3 1];
    yyaxis left; ax.YColor = 'k';
    plotFlags(time(k), turbidity(k), expected(k), flag(k), flagNames, colours)
    if i > 1, legend off, end
    xline(timsDates, 'k--', 'HandleVisibility', 'off'); xlim(windowsToPlot(i,:))
end
exportgraphics(gcf, fullfile(paths.figures, 'Turbidity_QC_windows.png'), 'Resolution', 150)

% Stage-turbidity relation
figure('Color', 'w', 'Position', [100 100 1000 750]);
k = flag <= 1 & turbidity > 0;
loglog(stage(k), turbidity(k), '.', 'Color', [0.6 0.6 0.6], 'MarkerSize', 4); hold on
shown = {'Retained'};
for f = [2 3 4 5 6]
    k = flag == f & turbidity > 0;
    loglog(stage(k), turbidity(k), '.', 'Color', colours(f), 'MarkerSize', 6)
    if f == 2, shown{end+1} = 'Retained: Suspect'; else, shown{end+1} = ['Removed: ' flagNames{f + 1}]; end %#ok<SAGROW>
end
[~, order] = sort(stage); ok = ~isnan(expected(order));
loglog(stage(order(ok)), expected(order(ok)), 'k-', 'LineWidth', 2.5)
loglog(stage(order(ok)), expectedMean(order(ok)), 'k--', 'LineWidth', 2)
xlabel('Stage (m)', 'FontSize', 20); ylabel('Turbidity (NTU)', 'FontSize', 20)
legend([shown {'Rating: median', 'Rating: mean (used to infill)'}], 'Location', 'northwest', 'FontSize', 13)
set(gca, 'FontSize', 18); grid on; xlim([0.001 4]); ylim([0.01 3000])
exportgraphics(gcf, fullfile(paths.figures, 'Turbidity_stage_rating.png'), 'Resolution', 200)

%% Helpers

function [screened, infilled, noSuspect, upper] = turbiditySeries(turbidity, flag, expectedMean, removedFlags)
% Removed readings as NaN; infilled from the mean rating; upper bound for censoring.
screened = turbidity;
screened(ismember(flag, removedFlags)) = NaN;
infilled = screened;
fill = isnan(screened);
infilled(fill) = expectedMean(fill);   % stays NaN where there is no stage
noSuspect = infilled;
noSuspect(flag == 2) = expectedMean(flag == 2);
upper = turbidity;
upper(flag == 7) = 2000;
end

function plotFlags(time, turbidity, expected, flag, flagNames, colours)
% Log-scale turbidity coloured by flag, with the rating expectation.
% Every class is drawn (empty if absent) so each panel has the full legend
semilogy(time, max(turbidity, 0.01), '-', 'Color', [0.8 0.8 0.8]); hold on
semilogy(time, expected, '-', 'Color', [0.2 0.6 0.2], 'LineWidth', 1)
names = {'Delivered', 'Expected from stage (median)'};
for f = [1 2 3 4 5 6]
    k = flag == f;
    if ~any(k), k = 1; y = NaN; else, y = max(turbidity(k), 0.01); end   % empty class: invisible point
    semilogy(time(k), y, '.', 'Color', colours(f), 'MarkerSize', 7)
    label = flagNames{f + 1};
    if f >= 3, label = ['Removed: ' label]; else, label = ['Retained: ' label]; end
    names{end+1} = label; %#ok<AGROW>
end
yMark = 2500;
for f = [7 8]
    k = flag == f;
    if ~any(k), k = 1; y = NaN; else, y = repmat(yMark, sum(k), 1); end
    semilogy(time(k), y, '|', 'Color', colours(f), 'MarkerSize', 6)
    names{end+1} = ['No reading: ' flagNames{f + 1}]; %#ok<AGROW>
    yMark = yMark * 0.6;
end
ylim([0.01 4000]); ylabel('Turbidity (NTU)'); grid on
legend(names, 'Location', 'northeastoutside')
set(gca, 'FontSize', 14)
end
