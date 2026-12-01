%% Upstream sonde suspended sediment loads per TIMS sampling period
%   1. Discharge. Manning's equation with the hydraulic radius R = A/P
%      (channelRating.m), at the reference n = 0.046.
%   2. Turbidity. The quality-controlled record from p02_turbidity_qc.m
%      (run it first):
%        Delivered - as delivered
%        Screened  - readings failing a corroborated QC test removed, nothing
%                    filled (lower bound)
%        Infilled  - removed, censored and missing readings replaced by the
%                    mean stage-turbidity rating where stage exists (best
%                    estimate)
%        NoSuspect - as Infilled, with Suspect readings also replaced
%        Upper     - as delivered, with censored readings set to 2000 NTU
%   3. Periods are half-open [start, end) so no reading is counted twice, and
%      the data coverage of each period is reported. Stage gaps within the
%      deployment are filled with stage modelled from EA flow gauges
%      (p01_stage_infill.m, via p02_turbidity_qc.m); ModelledStage_pct gives the
%      share of each period that relies on it.
% The infilled share of each load is reported with the range implied by how
% far the mean rating under- or over-predicts the loads of clean storms
% (infillRange, from p02_turbidity_qc.m).
%
% Turbidity (FNU) to suspended sediment concentration (SSC, mg/L): the site
% calibration from EA suspended solids samples at the sonde,
% SSC = slope x turbidity (p03_site_calibration.m; run it first). Low and high
% combine the slope's 95% interval with the QC range. Loads with each
% published field calibration of the same sensor (YSI EXO) are written as a
% sensitivity test (sediment_loads_by_calibration.csv; see
% Turbidity_SSC_calibration.md). The Load_*_t columns without "SSC" are
% turbidity-equivalent (1 mg/L per FNU). Uncertainty in n and the other
% sources is propagated in p05_load_bootstrap.m.
%
% Outputs: results/tables/sediment_loads_by_period.csv,
%   results/tables/sediment_loads_by_calibration.csv,
%   results/figures/Sediment_rating_curve.png, Sediment_cumulative_load.png

clear; close all

paths = harehope_setup();
qcFile = fullfile(paths.intermediate, 'turbidity_qc.mat');
assert(isfile(qcFile), 'Run p02_turbidity_qc.m first')

%% Sampling periods (as p07_nutrient_composition.m)

deployDate = datetime('10/01/2024', 'InputFormat', 'dd/MM/yyyy');
sampleDates = datetime({'20/02/2024', '19/03/2024', '04/06/2024', ...
                        '06/08/2024', '22/10/2024'}, 'InputFormat', 'dd/MM/yyyy');
periodStart = [deployDate sampleDates(1:end-1)]';
periodEnd = sampleDates';

%% Discharge

[stageGrid, Q_grid] = channelRating(paths.sonde);
qc = load(qcFile);
infillRange = qc.infillRange;
time = qc.time;
stage = qc.stage;
Q = interp1(stageGrid, Q_grid, stage);

%% Loads per period (t)

toTonnes = @(ntu, q) ntu .* q * 1000 * 1800 * 1e-9;   % mg/L x L/s x s/30 min -> t
series = {toTonnes(qc.turbidity, Q), toTonnes(qc.screened, Q), toTonnes(qc.infilled, Q), ...
          toTonnes(qc.noSuspect, Q), toTonnes(qc.upper, Q)};
seriesNames = {'Load_delivered_t', 'Load_screened_t', 'Load_infilled_t', ...
               'Load_noSuspect_t', 'Load_upper_t'};
iInfilled = 3;
iNoSuspect = 4;
infilledReading = isnan(qc.screened) & ~isnan(qc.infilled);

nPeriods = numel(periodStart);
[days_, coverage, modelledPct, infillShare, infillLow, infillHigh] = deal(zeros(nPeriods, 1));
tonnes = zeros(nPeriods, numel(series));
for p = 1:nPeriods
    r = time >= periodStart(p) & time < periodEnd(p);
    days_(p) = days(periodEnd(p) - periodStart(p));
    % coverage counts against every 30-min slot (the QC record starts 31 Jan)
    coverage(p) = 100 * sum(~isnan(series{iInfilled}(r))) / (days_(p) * 48);
    modelledPct(p) = 100 * sum(qc.stageModelled(r)) / (days_(p) * 48);
    tonnes(p,:) = cellfun(@(x) sum(x(r), 'omitnan'), series);
    infilledPart = sum(series{iInfilled}(r & infilledReading), 'omitnan');
    infillShare(p) = 100 * infilledPart / tonnes(p,iInfilled);
    infillLow(p) = tonnes(p,iInfilled) + (infillRange(1) - 1) * infilledPart;
    infillHigh(p) = tonnes(p,iInfilled) + (infillRange(2) - 1) * infilledPart;
end

%% Suspended sediment loads with the site calibration (t)

site = load(fullfile(paths.intermediate, 'site_calibration.mat'), 'slope', 'ci');
sscCentral = site.slope * tonnes(:, iInfilled);
sscLow = site.ci(1) * min(infillLow, tonnes(:, iNoSuspect));
sscHigh = site.ci(2) * max(infillHigh, tonnes(:, iNoSuspect));

%% Sensitivity: published EXO calibrations (t)

calibrations = exoCalibrations();
nCal = size(calibrations, 1);
calBest = zeros(nPeriods, nCal);
for c = 1:nCal
    best = toTonnes(calibrations{c, 2}(qc.infilled), Q);
    for p = 1:nPeriods
        r = time >= periodStart(p) & time < periodEnd(p);
        calBest(p, c) = sum(best(r), 'omitnan');
    end
end
writetable([table(cellstr(string(periodEnd, 'dd/MM/yyyy')), 'VariableNames', {'End'}) ...
    array2table(round(calBest, 1), 'VariableNames', matlab.lang.makeValidName(calibrations(:,1)'))], ...
    fullfile(paths.tables, 'sediment_loads_by_calibration.csv'));

loads = [table(cellstr(string(periodStart, 'dd/MM/yyyy')), cellstr(string(periodEnd, 'dd/MM/yyyy')), ...
    days_, coverage, modelledPct, 'VariableNames', {'Start', 'End', 'Days', 'Coverage_pct', 'ModelledStage_pct'}) ...
    array2table(tonnes, 'VariableNames', seriesNames) ...
    table(infillShare, infillLow, infillHigh, sscCentral, sscLow, sscHigh, 'VariableNames', ...
    {'Infilled_share_pct', 'Load_infilled_low_t', 'Load_infilled_high_t', ...
     'Load_SSC_central_t', 'Load_SSC_low_t', 'Load_SSC_high_t'})];
disp(loads)
fprintf('TIMS-period SSC load (site calibration, n = 0.046): central %.0f t (range %.0f-%.0f t); turbidity-equivalent %.0f t\n', ...
    sum(sscCentral), sum(sscLow), sum(sscHigh), sum(tonnes(:,iInfilled)));
fprintf('Sensitivity, published EXO calibrations: %.0f-%.0f t\n', min(sum(calBest)), max(sum(calBest)));
writetable(loads, fullfile(paths.tables, 'sediment_loads_by_period.csv'));

%% Figures

figure('Color', 'w', 'Position', [100 100 900 650]);
plot(Q_grid, stageGrid, 'b', 'LineWidth', 1.5)
ylim([0 3.2])
xlabel('Discharge (m^3/s)', 'FontSize', 22)
ylabel('Stage (m)', 'FontSize', 22)
set(gca, 'FontSize', 20); grid on; box on
yline(max(stage), 'k--', 'Highest recorded stage', 'FontSize', 16, 'HandleVisibility', 'off');
exportgraphics(gcf, fullfile(paths.figures, 'Sediment_rating_curve.png'), 'Resolution', 300)

window = time < sampleDates(end);
figure('Color', 'w', 'Position', [100 100 1400 600]);
hold on
colours = {[0.6 0.6 0.6], [0.3 0.6 1], 'b', [0 0.6 0.6], [0 0 0.4]};
for i = 2:5
    plot(time(window), cumsum(series{i}(window), 'omitnan'), 'Color', colours{i}, 'LineWidth', 1.5)
end
xline([deployDate sampleDates], 'k--', 'HandleVisibility', 'off')
ylabel('Cumulative sediment load (t)', 'FontSize', 20)
legend('Screened (removed, not filled)', 'Infilled (best estimate)', ...
       'Infilled, suspect excluded', 'Upper', 'Location', 'northwest', 'FontSize', 16)
set(gca, 'FontSize', 18); grid on; box on
exportgraphics(gcf, fullfile(paths.figures, 'Sediment_cumulative_load.png'), 'Resolution', 200)
