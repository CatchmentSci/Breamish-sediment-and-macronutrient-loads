%% Site turbidity-SSC calibration from EA suspended solids samples
% The EA samples the Breamish at Harehope Hall (Water Quality Archive point
% NE-41000098, NU 07641 20395), at the sonde, roughly weekly for suspended
% solids at 105 C (determinand 0135). Each sample since the sonde was
% installed (May 2022) is paired with the sonde's turbidity at the sample
% time, and SSC = slope x turbidity is fitted through the origin.
%
% Screening (the sonde record before 2024 has not been quality-controlled):
%   - samples below the limit of detection are excluded;
%   - readings removed by p02_turbidity_qc.m (2024-25) are excluded;
%   - pairs where the sonde reads >= 3 x, or <= 0.25 x, the independent EA
%     sonde 5 km downstream (E01530A; median 0.5-2.5 h after the sample) are
%     excluded as likely fouling or malfunction (normal ratio about 0.8).
% The slope is fitted on turbidity > 5 NTU and its uncertainty taken from
% 10,000 bootstrap resamples of the pairs; p05_load_bootstrap.m draws from them.
%
% EA sample times are taken as UK local clock time and converted to UTC.
% Run p02_turbidity_qc.m first.
%
% Outputs: results/intermediate/site_calibration.mat, results/diagnostics/ea_ss_turbidity_pairs.csv,
%   results/figures/Site_calibration.png

clear; close all

paths = harehope_setup();
fitAbove = 5;       % NTU
ratioLimits = [0.25 3];
nBoot = 1e4;
rng(2)

%% EA suspended solids samples

f = fullfile(paths.ea, 'EA_WQA_NE-41000098_Breamish_HarehopeHall_suspended_solids.csv');
o = setvartype(detectImportOptions(f, 'TextType', 'string'), {'SampleTime', 'Result_raw'}, 'string');
ea = readtable(f, o);
sampleTime = datetime(ea.SampleTime, 'InputFormat', "yyyy-MM-dd'T'HH:mm:ss");
bst = isdst(datetime(sampleTime, 'TimeZone', 'Europe/London'));
sampleTime(bst) = sampleTime(bst) - hours(1);   % local clock -> UTC
ss = ea.SuspendedSolids_105C_mgL;
belowLOD = startsWith(ea.Result_raw, "<");

%% Sonde turbidity at the sample times (raw record, May 2022 onwards)

matFile = fullfile(tempdir, 'US_QC_data.mat');
if ~isfile(matFile), unzip(fullfile(paths.sonde, 'US_QC_data.zip'), tempdir); end
s = load(matFile);
rawTime = datetime(s.US_QC_data.Time, 'ConvertFrom', 'datenum');
turbidity = interp1(rawTime, s.US_QC_data.Turbidity, sampleTime);
inRecord = sampleTime >= rawTime(1) & sampleTime <= rawTime(end) & ~isnan(turbidity) & ~isnan(ss);

qc = load(fullfile(paths.intermediate, 'turbidity_qc.mat'), 'time', 'flag');
nearestFlag = interp1(datenum(qc.time), double(qc.flag), datenum(sampleTime), 'nearest');
qcRemoved = nearestFlag >= 3 & nearestFlag <= 6;

% Independent downstream EA sonde
d = readtable(fullfile(paths.ea, 'EA_E01530A_Till_Harehope_downstream_turbidity_2022-2025.csv'), 'TextType', 'string');
dTime = datetime(d.DateTime_UTC, 'InputFormat', "yyyy-MM-dd'T'HH:mm:ss");
downstream = nan(size(sampleTime));
for i = find(inRecord)'
    k = dTime >= sampleTime(i) + minutes(30) & dTime <= sampleTime(i) + minutes(150);
    if any(k), downstream(i) = median(d.Turbidity_NTU(k)); end
end
ratio = turbidity ./ max(downstream, 0.5);
fouled = ratio >= ratioLimits(2) | ratio <= ratioLimits(1);

clean = inRecord & ~belowLOD & ~qcRemoved & turbidity > 0.5 & ~isnan(downstream) & ~fouled;
fitMask = clean & turbidity > fitAbove;
fprintf('Samples in the sonde record: %d (%d below LOD); QC-removed %d; downstream ratio outside %g-%g: %d; clean %d (%d above %g NTU)\n', ...
    sum(inRecord), sum(inRecord & belowLOD), sum(inRecord & ~belowLOD & qcRemoved), ratioLimits, ...
    sum(inRecord & ~belowLOD & ~qcRemoved & fouled), sum(clean), sum(fitMask), fitAbove);

%% Fit and bootstrap

x = turbidity(fitMask);
y = ss(fitMask);
slope = x \ y;
slopeDraws = bootstrp(nBoot, @(a, b) a \ b, x, y);
ci = prctile(slopeDraws, [2.5 97.5]);
r2 = 1 - sum((ss(clean) - slope * turbidity(clean)).^2) / sum((ss(clean) - mean(ss(clean))).^2);
fprintf('SSC = %.3f x turbidity (95%% CI %.2f-%.2f; n = %d above %g NTU; R2 %.2f for all %d clean pairs)\n', ...
    slope, ci, numel(x), fitAbove, r2, sum(clean));

cal = exoCalibrations();
publishedRatio = cellfun(@(g) median(g(x) ./ y), cal(:, 2));
disp(table(cal(:, 1), round(publishedRatio, 2), 'VariableNames', {'PublishedCalibration', 'MedianPredictedOverObserved'}))

pairs = table(sampleTime(inRecord), turbidity(inRecord), downstream(inRecord), round(ratio(inRecord), 2), ss(inRecord), ...
    belowLOD(inRecord), qcRemoved(inRecord), fouled(inRecord), clean(inRecord), fitMask(inRecord), 'VariableNames', ...
    {'SampleTime_UTC', 'SondeTurbidity_NTU', 'DownstreamTurbidity_NTU', 'UpDownRatio', 'SS_mgL', 'SS_belowLOD', ...
     'QC_removed', 'DownstreamScreen_fail', 'Clean', 'UsedInFit'});
writetable(pairs, fullfile(paths.diagnostics, 'ea_ss_turbidity_pairs.csv'));
save(fullfile(paths.intermediate, 'site_calibration.mat'), 'slope', 'slopeDraws', 'ci', 'fitAbove', 'pairs')

%% Figure

figure('Color', 'w', 'Position', [100 100 900 750]);
k = inRecord & ~belowLOD & (qcRemoved | fouled);
loglog(turbidity(k), ss(k), 'x', 'Color', [0.8 0.2 0.2], 'MarkerSize', 8, 'LineWidth', 1.2); hold on
loglog(turbidity(clean), ss(clean), 'o', 'Color', [0.2 0.45 0.8], 'MarkerFaceColor', [0.2 0.45 0.8], 'MarkerSize', 6)
t = logspace(-0.3, 3, 100);
fill([t fliplr(t)], [ci(1) * t fliplr(ci(2) * t)], [0.2 0.45 0.8], 'FaceAlpha', 0.15, 'EdgeColor', 'none')
loglog(t, slope * t, 'b', 'LineWidth', 2)
uk = contains(cal(:, 1), 'Coln');
for c = 1:size(cal, 1)
    style = {'-', 'Color', [0.6 0.6 0.6]};
    if uk(c), style = {'--', 'Color', [0.9 0.6 0.1]}; end
    loglog(t, max(cal{c, 2}(t), 0.01), style{:}, 'LineWidth', 0.8, 'HandleVisibility', 'off')
end
plot(nan, nan, '--', 'Color', [0.9 0.6 0.1]); plot(nan, nan, '-', 'Color', [0.6 0.6 0.6]);
xlabel('Sonde turbidity (FNU)', 'FontSize', 16); ylabel('EA suspended solids at 105 °C (mg/L)', 'FontSize', 16)
legend('Excluded (QC-removed or fouled vs downstream sonde)', 'Clean pairs', 'Site fit 95% CI', ...
    sprintf('Site: SSC = %.2f T', slope), 'Published EXO, UK (R. Coln)', 'Published EXO, US', ...
    'Location', 'northwest', 'FontSize', 11)
xlim([0.5 1000]); ylim([1 2000]); grid on; box on; set(gca, 'FontSize', 13)
arrayfun(@(a) set(a.Toolbar, 'Visible', 'off'), findall(gcf, 'Type', 'axes'));
exportgraphics(gcf, fullfile(paths.figures, 'Site_calibration.png'), 'Resolution', 200)
