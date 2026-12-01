%% Monte Carlo uncertainty of the sediment, N and P loads
% Propagates three sources of uncertainty into the loads for each TIMS
% sampling period, the loads of the selected storms and specific sediment yield:
%   1. Turbidity to SSC: the site calibration SSC = slope x turbidity from
%      EA suspended solids samples at the sonde (p03_site_calibration.m); the
%      slope is drawn from its bootstrap distribution.
%   2. Manning's n: one draw from manningN.m (Cowan, Version B). Discharge,
%      and every load, scales by 0.046/n.
%   3. Turbidity QC (p02_turbidity_qc.m):
%        Infill  - removed, censored and missing readings with stage are
%                  filled from the mean stage-turbidity rating. Each infill
%                  episode (runs less than 24 h apart) is multiplied by an
%                  observed / mean-rating load ratio resampled from the
%                  clean storms in results/diagnostics/storm_inventory.csv.
%        Suspect - each suspect episode is either kept as measured or
%                  replaced by the infill, with equal probability.
%   4. Analytical uncertainty of the TIMS total N and total P
%      concentrations (Lab_method_uncertainty.md): precision independent for
%      each sample, and for total N a bias shared by all samples. Total P
%      is taken as reported by the digest (not corrected for recovery).
% The calibration slope and n are drawn once per replicate and shared by every
% period and event: the same sensor and the same channel apply throughout,
% so their errors do not average out when periods are summed. n is constant
% through the year. The QC draws are independent between episodes.
%   5. Modelled stage (p01_stage_infill.m) fills the stage gaps in the TIMS
%      deployment. The load of each modelled episode (runs less than 24 h
%      apart) is divided by a storm load ratio, modelled / measured flow,
%      resampled from the out-of-month predictions for measured storms. Where
%      an episode's turbidity is mostly infilled from the rating, it is also
%      multiplied by a clean-storm ratio (applied to the load).
%
% Not included:
%   - Discharge errors other than n (slope, cross-section, datum).
%   - Scatter about each published calibration.
%   - How representative the TIMS samples are of the suspended load.
% Hysteresis indices are not affected by a constant n and stay outside.
%
% Run p02_turbidity_qc.m first. Results are reported as the median and the
% 5th-95th percentile of nDraws replicates.
%
% Outputs:
%   results/tables/load_bootstrap_periods.csv - sediment, total N and total P per
%                                        period and in total, with SSY
%   results/tables/load_bootstrap_events.csv  - loads of the 14 selected storms (whole days)
%   results/diagnostics/load_bootstrap_variance.csv     - share of the variance of log load
%                                        from each source
%   results/intermediate/load_bootstrap_draws.mat        - every replicate, including the loads of
%                                        the rule-based events (detectEvents.m)
%                                        used by p06_event_analysis.m
%   results/figures/Load_bootstrap.png

clear; close all

paths = harehope_setup();
qcFile = fullfile(paths.intermediate, 'turbidity_qc.mat');
assert(isfile(qcFile), 'Run p02_turbidity_qc.m first')

nDraws = 1e4;
nRef = 0.046;           % reference n: loads are computed at nRef, then scaled by nRef/n
catchmentArea = 99.3;     % km2 to the monitoring point
mergeReadings = 48;       % QC runs less than 24 h apart form one episode
precisionN = 0.05;        % RSD of one total N determination (Dumas; ISO 13878)
precisionP = 0.04;        % RSD of one total P determination (H2SO4/H2O2 digest; Grimshaw 1987)
biasN = 0.03;             % SD of the total N bias shared by all samples
% Total P is taken as reported (operationally defined by the H2SO4/H2O2
% digest). The digest fully recovers apatite but may under-recover P in some
% silicate minerals (Grimshaw 1987); this possible low bias is not corrected.
pct = [5 50 95];
site = 2;                 % mid-reach TIMS
rng(1)                    % reproducible draws

%% Sampling periods and selected storms

deployDate = datetime('10/01/2024', 'InputFormat', 'dd/MM/yyyy');
sampleDates = datetime({'20/02/2024', '19/03/2024', '04/06/2024', ...
                        '06/08/2024', '22/10/2024'}, 'InputFormat', 'dd/MM/yyyy');
periodStart = [deployDate sampleDates(1:end-1)]';
periodEnd = sampleDates';
periodDays = days(periodEnd - periodStart);
nP = numel(periodStart);

% Events as p02_turbidity_qc.m; each runs from 00:00 on the start date to the
% end of the end date.
table5 = {1 '09/02/24' '10/02/24'; 2 '11/02/24' '12/02/24'; 3 '15/02/24' '16/02/24'; 4 '18/02/24' '18/02/24';
          5 '21/02/24' '22/02/24'; 6 '03/03/24' '03/03/24'; 7 '10/03/24' '11/03/24'; 8 '09/07/24' '11/07/24';
          9 '14/07/24' '14/07/24'; 10 '23/08/24' '24/08/24'; 11 '02/12/24' '03/12/24'; 12 '05/12/24' '06/12/24';
          13 '20/02/25' '21/02/25'; 14 '23/03/25' '23/03/25'};
eventStart = datetime(table5(:,2), 'InputFormat', 'dd/MM/yy');
eventEnd = datetime(table5(:,3), 'InputFormat', 'dd/MM/yy') + days(1);
nE = size(table5, 1);

winStart = [periodStart; eventStart];
winEnd = [periodEnd; eventEnd];
nW = nP + nE;

%% Data

qc = load(qcFile);
time = qc.time;
[stageGrid, Q_grid] = channelRating(paths.sonde, nRef);
Q = interp1(stageGrid, Q_grid, qc.stage);
toTonnes = Q * 1.8e-3;   % t per (mg/L) per 30-min reading: m3/s x 1000 L x 1800 s x 1e-9

% Rule-based storm events (detectEvents.m) on the gap-filled discharge, for
% p06_event_analysis.m; their loads are computed alongside the selected storms
objEvents = detectEvents(time, Q, struct('qScale', nRef / manningNMedian()));   % measured and modelled (gap) discharge; thresholds at the median n
nO = height(objEvents);
winStart = [winStart; objEvents.Start];
winEnd = [winEnd; objEvents.End + minutes(30)];
nW = nP + nE + nO;

inWin = false(numel(time), nW);
for w = 1:nW
    inWin(:,w) = time >= winStart(w) & time < winEnd(w);
end

hasQ = ~isnan(Q);
modelled = qc.stageModelled & hasQ & ~isnan(qc.infilled);
measured = ~isnan(qc.screened) & qc.flag ~= 2 & hasQ & ~modelled;
suspect = qc.flag == 2 & hasQ & ~modelled;
infill = isnan(qc.screened) & ~isnan(qc.expectedMean) & hasQ & ~modelled;
infillEp = episodes(infill, mergeReadings);
suspectEp = episodes(suspect, mergeReadings);
modelEp = episodes(modelled, mergeReadings);
nI = max(infillEp);
nS = max(suspectEp);
nM = max(modelEp);
modelTurbInfilled = accumarray(modelEp(modelled), isnan(qc.screened(modelled)), [nM 1], @mean) > 0.5;

% Error of modelled flow: storm load ratio, modelled (month left out) /
% measured flow, for measured storms (24 h before to 72 h after each peak)
fill = load(fullfile(paths.intermediate, 'stage_infill.mat'), 'time', 'Qcv');
[found, loc] = ismember(time, fill.time);
Qcv = nan(size(time));
Qcv(found) = fill.Qcv(loc(found));
Qmeas = interp1(stageGrid, Q_grid, qc.stageMeasured);
valid = find(~isnan(Qmeas));
[~, pk] = findpeaks(Qmeas(valid), 'MinPeakProminence', 3, 'MinPeakDistance', 96);
pk = valid(pk);
stormRatio = nan(numel(pk), 1);
for j = 1:numel(pk)
    k = time >= time(pk(j)) - hours(24) & time < time(pk(j)) + hours(72);
    if sum(k) == 192 && all(~isnan(Qmeas(k)) & ~isnan(Qcv(k)) & ~isnan(qc.infilled(k)))
        stormRatio(j) = sum(qc.infilled(k) .* Qcv(k)) / sum(qc.infilled(k) .* Qmeas(k));
    end
end
stormRatio = stormRatio(~isnan(stormRatio))';
nR = numel(stormRatio);
fprintf('%d modelled-stage episodes (%.1f days); storm load ratio modelled/measured, %d storms: median %.2f (%.2f-%.2f)\n', ...
    nM, sum(modelled) / 48, nR, median(stormRatio), min(stormRatio), max(stormRatio));

storms = readtable(fullfile(paths.diagnostics, 'storm_inventory.csv'));
ratios = storms.CleanLoadRatio(~isnan(storms.CleanLoadRatio))';
nK = numel(ratios);
fprintf('%d infill episodes, %d suspect episodes; %d clean-storm ratios (%.2f-%.2f)\n', ...
    nI, nS, nK, min(ratios), max(ratios));

%% Loads at n = 0.046 for every calibration and QC state

% Loads are computed in turbidity-equivalent units (SSC = turbidity) and
% scaled by the site calibration slope for each replicate. The calibration
% is linear, so this is exact.
calibrations = {'Turbidity-equivalent', @(t) t};
nC = 1;
siteCal = load(fullfile(paths.intermediate, 'site_calibration.mat'), 'slope', 'slopeDraws');
base = zeros(nC, nW);                   % measured readings, not suspect
infillRef = zeros(nC, nW);              % infill at ratio 1 (check only)
infillLoad = zeros(nI, nK, nC, nW);     % each infill episode at each ratio
suspectKept = zeros(nS, nC, nW);        % each suspect episode as measured
suspectInfill = zeros(nS, nK, nC, nW);  % ... or replaced by the infill
modelRef = zeros(nM, nC, nW);           % each modelled-stage episode, as computed
for c = 1:nC
    ssc = calibrations{c, 2};
    measuredLoad = ssc(qc.screened) .* toTonnes;
    refLoad = ssc(qc.expectedMean) .* toTonnes;
    for w = 1:nW
        base(c, w) = sum(measuredLoad(measured & inWin(:,w)));
        infillRef(c, w) = sum(refLoad(infill & inWin(:,w)));
        r = suspect & inWin(:,w);
        suspectKept(:, c, w) = accumarray(suspectEp(r), measuredLoad(r), [nS 1]);
        r = modelled & inWin(:,w);
        modelRef(:, c, w) = accumarray(modelEp(r), ssc(qc.infilled(r)) .* toTonnes(r), [nM 1]);
    end
    for k = 1:nK
        load_k = ssc(ratios(k) * qc.expectedMean) .* toTonnes;
        for w = 1:nW
            r = infill & inWin(:,w);
            infillLoad(:, k, c, w) = accumarray(infillEp(r), load_k(r), [nI 1]);
            r = suspect & inWin(:,w);
            suspectInfill(:, k, c, w) = accumarray(suspectEp(r), load_k(r), [nS 1]);
        end
    end
end

% Check: ratio 1 with suspect readings kept reproduces p04_sediment_loads.m
reference = base + infillRef + reshape(sum(suspectKept, 1), nC, nW) + reshape(sum(modelRef, 1), nC, nW);
byPeriod = readtable(fullfile(paths.tables, 'sediment_loads_by_period.csv'));
assert(max(abs(reference(1:nP)' - byPeriod.Load_infilled_t)) < 0.1, ...
    'Loads do not match p04_sediment_loads.m: rerun it after p02_turbidity_qc.m')

%% Draws

cal = randi(nC, nDraws, 1);
n = manningN(nDraws);
kInfill = randi(nK, nDraws, nI);
keepSuspect = rand(nDraws, nS) < 0.5;
kSuspect = randi(nK, nDraws, nS);
modelFactor = 1 ./ stormRatio(randi(nR, nDraws, nM));
tFactor = ratios(randi(nK, nDraws, nM));
modelFactor(:, modelTurbInfilled) = modelFactor(:, modelTurbInfilled) .* tFactor(:, modelTurbInfilled);

idxInfill = sub2ind([nI nK nC], repmat(1:nI, nDraws, 1), kInfill, repmat(cal, 1, nI));
idxKept = sub2ind([nS nC], repmat(1:nS, nDraws, 1), repmat(cal, 1, nS));
idxSuspect = sub2ind([nS nK nC], repmat(1:nS, nDraws, 1), kSuspect, repmat(cal, 1, nS));
idxModel = sub2ind([nM nC], repmat(1:nM, nDraws, 1), repmat(cal, 1, nM));
loads0 = zeros(nDraws, nW);   % at n = 0.046
for w = 1:nW
    A = infillLoad(:,:,:,w);
    B = suspectKept(:,:,w);
    S = suspectInfill(:,:,:,w);
    M = modelRef(:,:,w);
    loads0(:, w) = base(cal, w) + sum(A(idxInfill), 2) + ...
        sum(keepSuspect .* B(idxKept) + ~keepSuspect .* S(idxSuspect), 2) + ...
        sum(M(idxModel) .* modelFactor, 2);
end
nFactor = nRef ./ n;
slope = siteCal.slopeDraws(randi(numel(siteCal.slopeDraws), nDraws, 1));
loads = loads0 .* nFactor .* slope;

sediment = loads(:, 1:nP);
eventLoad = loads(:, nP+1:nP+nE);
objEventLoad = loads(:, nP+nE+1:end);
total = sum(sediment, 2);
ssy = total / catchmentArea;

%% N and P (TIMS total concentrations, site 2)

cehFile = fullfile(paths.tims, 'Harehope_Sediment_Monitoring_2024_raw data.xlsx');
totals = siteRows(readcell(cehFile, 'Sheet', 'Raw Data - C, N, P, metals', 'Range', 'A3:F17'), ...
                  site, sampleDates);
concN = toNumber(totals(:,5))' * 1e4;   % mass % -> mg/kg (g/t)
concP = toNumber(totals(:,6))';         % mg/kg; NaN where not analysed
% Measured concentration x error factor: lognormal precision (mean 1) for
% each sample, and for N a normal bias shared by all samples.
logNormal = @(cv, sz) exp(sqrt(log(1 + cv^2)) * randn(sz) - log(1 + cv^2) / 2);
factorN = logNormal(precisionN, [nDraws nP]) .* (1 + biasN * randn(nDraws, 1));
factorP = logNormal(precisionP, [nDraws nP]);
nitrogen = sediment .* concN .* factorN / 1000;   % kg
phosphorus = sediment .* concP .* factorP / 1000;
totalN = sum(nitrogen, 2);
totalP = sum(phosphorus, 2, 'omitnan');   % periods with P analysed

%% Convergence: the two halves of the draws should agree

half = nDraws / 2;
drift = max(abs(prctile(total(1:half), pct) ./ prctile(total(half+1:end), pct) - 1));
fprintf('Convergence: halves of the draws differ by up to %.1f%% in the total-load percentiles\n', 100 * drift);

%% Summary per period

coverage = 100 * sum(~isnan(qc.infilled) & ~qc.stageModelled & inWin(:, 1:nP))' ./ (periodDays * 48);   % measured stage
p3 = @(x) prctile(x, [50 5 95])';   % median first, for the printed summaries
labels = [string(periodStart, 'dd/MM/yyyy') + "-" + string(periodEnd, 'dd/MM/yyyy'); "TIMS total"];
summary = table(cellstr(labels), [periodDays; sum(periodDays)], ...
    round([coverage; sum(coverage .* periodDays) / sum(periodDays)], 1), ...
    'VariableNames', {'Period', 'Days', 'Coverage_pct'});
blocks = {'Sediment_t', [sediment total]; 'TotalN_t', [nitrogen totalN] / 1000; ...
          'TotalP_t', [phosphorus totalP] / 1000; ...
          'TotalN_kg_day', [nitrogen ./ periodDays' totalN / sum(periodDays)]; ...
          'TotalP_kg_day', [phosphorus ./ periodDays' totalP / sum(periodDays(~isnan(concP)))]};
for b = 1:size(blocks, 1)
    q = prctile(blocks{b, 2}, pct)';
    summary = [summary array2table(q, 'VariableNames', ...
        compose([blocks{b, 1} '_P%d'], pct))]; %#ok<AGROW>
end
disp(summary)
writetable(summary, fullfile(paths.tables, 'load_bootstrap_periods.csv'));
fprintf('Total P is for the periods with P analysed (%s).\n', strjoin(string(periodEnd(~isnan(concP)), 'dd/MM/yyyy'), ', '));
fprintf('TIMS-period sediment %.0f t (%.0f-%.0f); SSY %.1f t/km2 (%.1f-%.1f) over %d days\n', ...
    p3(total), p3(ssy), sum(periodDays));
fprintf('Total N %.1f t (%.1f-%.1f); total P %.1f t (%.1f-%.1f)\n', p3(totalN / 1000), p3(totalP / 1000));

%% Selected storms (whole-day windows)

eventCoverage = 100 * sum(~isnan(qc.infilled) & inWin(:, nP+1:nP+nE))' ./ (days(eventEnd - eventStart) * 48);
infilledShare = 100 * median(infillRef(:, nP+1:nP+nE) ./ reference(:, nP+1:nP+nE), 1)';
eventTable = table(cell2mat(table5(:,1)), table5(:,2), table5(:,3), round(eventCoverage, 1), ...
    round(infilledShare, 1), 'VariableNames', ...
    {'Storm', 'Start', 'End', 'Coverage_pct', 'Infilled_pct'});
eventTable = [eventTable array2table(prctile(eventLoad, pct)', 'VariableNames', compose('Load_t_P%d', pct))];
disp(eventTable)
writetable(eventTable, fullfile(paths.tables, 'load_bootstrap_events.csv'));
fprintf('Mean load of the %d selected storms: %.1f t (%.1f-%.1f)\n', nE, p3(mean(eventLoad, 2)));

%% Share of the variance of log load from each source
% log L = log(slope) + log(0.046/n) + log L0(QC, modelled gap flow), with the
% three drawn independently, so their variances add.

targets = [sediment total eventLoad];
targetNames = [compose('Period_%s', string(periodEnd, 'dd/MM/yyyy')); {'TIMS total'}; ...
               compose('Storm_%d', cell2mat(table5(:,1)))];
logL0 = log(targets ./ nFactor ./ slope);
parts = [repmat(var(log(slope)), 1, size(targets, 2)); var(logL0); repmat(var(log(nFactor)), 1, size(targets, 2))];
share = 100 * parts ./ sum(parts);
share = round(share, 1);
variance = table(targetNames, share(1,:)', share(2,:)', share(3,:)', 'VariableNames', ...
    {'Target', 'Calibration_pct', 'QC_and_gap_flow_pct', 'ManningN_pct'});
disp(variance)
writetable(variance, fullfile(paths.diagnostics, 'load_bootstrap_variance.csv'));

%% Censored readings: infilled here, compare with the 2,000 NTU they exceeded

censored = qc.flag == 7 & hasQ & time < periodEnd(end);
fprintf('Censored readings in the TIMS periods: %d; turbidity-equivalent load %.0f t infilled vs %.0f t at 2,000 NTU\n', ...
    sum(censored), sum(qc.expectedMean(censored) .* toTonnes(censored), 'omitnan'), ...
    sum(2000 * toTonnes(censored)));

save(fullfile(paths.intermediate, 'load_bootstrap_draws.mat'), 'cal', 'n', 'sediment', 'eventLoad', 'objEvents', 'objEventLoad', 'nitrogen', ...
    'phosphorus', 'periodStart', 'periodEnd', 'table5', 'slope', 'ratios', 'factorN', 'factorP')

%% Figure

central = siteCal.slope * reference(1, 1:nP)';   % site slope, n = 0.046, no QC draws
figure('Color', 'w', 'Position', [100 100 1700 600]);
tiledlayout(1, 3, 'TileSpacing', 'compact');

nexttile
h = rangePlot(prctile(sediment, [5 25 50 75 95])', central);
xticks(1:nP); xticklabels(string(periodEnd, 'dd/MM/yy'))
xlabel('Collection date (end of period)', 'FontSize', 16)
ylabel('Sediment load (t)', 'FontSize', 16)
legend(h, '5-95%', '25-75%', 'Median', 'Site slope at n = 0.046', 'Location', 'southoutside', ...
    'Orientation', 'horizontal', 'NumColumns', 2, 'FontSize', 12)
set(gca, 'YScale', 'log', 'FontSize', 14); grid on; box on

nexttile
histogram(total, 60, 'FaceColor', [0.2 0.45 0.8], 'EdgeColor', 'none'); hold on
xline(prctile(total, pct), 'k-', {'5%', 'Median', '95%'}, 'LineWidth', 1.2, 'FontSize', 12)
xline(sum(central), 'r--', 'n = 0.046', 'LineWidth', 1.5, 'FontSize', 12)
xlabel('TIMS-period sediment load (t)', 'FontSize', 16); ylabel('Replicates', 'FontSize', 16)
set(gca, 'FontSize', 14); box on

nexttile
h = rangePlot(prctile(eventLoad, [5 25 50 75 95])');
xticks(1:nE); xticklabels(string(cell2mat(table5(:,1))))
xlabel('Selected storm', 'FontSize', 16); ylabel('Event sediment load (t)', 'FontSize', 16)
ylim([0.1 300])
legend(h, '5-95%', '25-75%', 'Median', 'Location', 'southoutside', ...
    'Orientation', 'horizontal', 'NumColumns', 2, 'FontSize', 12)
set(gca, 'YScale', 'log', 'FontSize', 14); grid on; box on
arrayfun(@(a) set(a.Toolbar, 'Visible', 'off'), findall(gcf, 'Type', 'axes'));
exportgraphics(gcf, fullfile(paths.figures, 'Load_bootstrap.png'), 'Resolution', 200)

%% Helpers

function id = episodes(mask, maxGap)
% Episode number of each flagged reading (0 elsewhere). Runs separated by
% fewer than maxGap unflagged readings join one episode.
idx = find(mask);
id = zeros(size(mask));
id(idx) = cumsum([true; diff(idx) > maxGap]);
end

function h = rangePlot(q, reference)
% Percentile bars (columns of q: 5, 25, 50, 75, 95), with an optional
% reference marker; returns one handle per style for the legend.
x = (1:size(q, 1))';
hold on
h1 = plot([x x]', q(:, [1 5])', '-', 'Color', [0.2 0.45 0.8], 'LineWidth', 1.5);
h2 = plot([x x]', q(:, [2 4])', '-', 'Color', [0.2 0.45 0.8], 'LineWidth', 7);
h3 = plot(x, q(:, 3), 'ko', 'MarkerFaceColor', 'w', 'MarkerSize', 7);
h = [h1(1) h2(1) h3];
if nargin > 1
    h(4) = plot(x, reference, 'rd', 'MarkerFaceColor', 'r', 'MarkerSize', 7);
end
xlim([0.4 numel(x) + 0.6])
end

function rows = siteRows(c, site, sampleDates)
% Rows of a Date/Site/... block for one site, one per sampling date in order.
siteCol = cell2mat(c(:,2));
c = c(siteCol == site, :);
[found, row] = ismember(sampleDates, [c{:,1}]);
assert(all(found), 'Missing site %d sample for one or more dates', site)
rows = c(row, :);
end

function x = toNumber(c)
% Numeric cells as doubles; text such as 'NA' or '<LOD' becomes NaN.
x = nan(size(c));
isNum = cellfun(@isnumeric, c);
x(isNum) = cell2mat(c(isNum));
end
