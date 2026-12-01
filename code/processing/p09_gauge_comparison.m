%% Sonde discharge compared with the EA gauge on the Till at Weetwood Bridge
% Tests the Manning rating at the sonde (channelRating.m) against gauged flow
% downstream, estimates flow in the sonde's stage gaps, and places the
% monitoring period in the long-term flow record.
%
% Gauge: River Till at Weetwood Bridge, EA station 021035 (NU 01857 29474),
% 15-min flow, downloaded from the EA Hydrology API (data/ea/ folder; UTC).
% Weetwood is downstream of the sonde: it adds Roddam Burn, Lilburn Burn and
% local drainage, so its catchment is larger. No catchment area is published
% for it. The water bodies upstream of it in the Catchment Data Explorer
% sum to about 170-200 km2. Flows are compared as a ratio, sonde/Weetwood,
% which would equal the catchment area ratio if specific runoff were the
% same in both catchments.
%
% Outputs (qc/): gauge_comparison_bands.csv, gauge_gap_fill.csv,
%   gauge_flow_context.csv; results/figures/Gauge_comparison.png

clear; close all

paths = harehope_setup();

nRef = 0.046;
nMedian = 0.068;          % median of the adopted Cowan distribution (manningN.m)
sondeArea = 99.3;         % km2, as used for SSY
weetwoodArea = [170 200]; % km2, approximate (see header)
timsDates = datetime({'10/01/2024', '20/02/2024', '19/03/2024', '04/06/2024', '06/08/2024', '22/10/2024'}, ...
    'InputFormat', 'dd/MM/yyyy');

%% Data

qc = load(fullfile(paths.intermediate, 'turbidity_qc.mat'), 'time', 'stageMeasured');
[stageGrid, Q_grid] = channelRating(paths.sonde, nRef);
time = qc.time;
Qs = interp1(stageGrid, Q_grid, qc.stageMeasured);   % sonde, n = 0.046

g = readtable(fullfile(paths.ea, 'Weetwood_flow_15min_2023-2025.csv'), 'TextType', 'string');
gTime = datetime(g.DateTime_UTC, 'InputFormat', "yyyy-MM-dd'T'HH:mm:ss");
gFlow = g.Flow_m3s;
gFlow(g.Quality == "Missing") = NaN;
fprintf('Weetwood 15-min: %s to %s; %.1f%% Good, %.1f%% Suspect\n', string(gTime(1)), string(gTime(end)), ...
    100 * mean(g.Quality == "Good"), 100 * mean(g.Quality == "Suspect"));
weetwoodAt = @(t) interp1(gTime, gFlow, t);

%% Travel time: lag that best aligns the two records

lags = hours(0:0.25:24);
both = ~isnan(Qs);
r = zeros(size(lags));
for k = 1:numel(lags)
    w = weetwoodAt(time + lags(k));
    ok = both & ~isnan(w);
    r(k) = corr(log(Qs(ok)), log(w(ok)));
end
[rBest, kBest] = max(r);
lag = lags(kBest);
Qw = weetwoodAt(time + lag);
fprintf('Best lag sonde -> Weetwood: %.2f h (r = %.3f for log flows)\n', hours(lag), rBest);

% Peak-to-peak lag for distinct storms
valid = find(~isnan(Qs));
[~, pk] = findpeaks(Qs(valid), 'MinPeakProminence', 3, 'MinPeakDistance', 96);
pk = valid(pk);
peakLag = nan(numel(pk), 1);
peakRatio = nan(numel(pk), 1);
for j = 1:numel(pk)
    win = gTime >= time(pk(j)) - hours(2) & gTime <= time(pk(j)) + hours(30);
    [qwPeak, m] = max(gFlow(win));
    tw = gTime(win);
    if ~isempty(m) && ~isnan(qwPeak)
        peakLag(j) = hours(tw(m) - time(pk(j)));
        peakRatio(j) = Qs(pk(j)) / qwPeak;
    end
end
fprintf('Storm peaks (n = %d): lag median %.1f h (IQR %.1f-%.1f); peak ratio sonde/Weetwood median %.2f\n', ...
    sum(~isnan(peakLag)), median(peakLag, 'omitnan'), prctile(peakLag, [25 75]), median(peakRatio, 'omitnan'));

% Storm volumes: peaks are attenuated by floodplain storage between the
% sites, so compare the volume of each storm (24 h before to 72 h after the
% sonde peak; Weetwood shifted by the lag). Storms with any gap are skipped.
[evVolS, evVolW, evPeak] = deal(nan(numel(pk), 1));
for j = 1:numel(pk)
    k = time >= time(pk(j)) - hours(24) & time < time(pk(j)) + hours(72);
    if sum(k) == 192 && all(~isnan(Qs(k))) && all(~isnan(Qw(k)))
        evVolS(j) = sum(Qs(k)) * 1800;
        evVolW(j) = sum(Qw(k)) * 1800;
        evPeak(j) = Qs(pk(j));
    end
end
evRatio = evVolS ./ evVolW;
okEv = ~isnan(evRatio);
fprintf('Storm volumes (n = %d): ratio sonde (n = 0.046) / Weetwood median %.2f (range %.2f-%.2f)\n', ...
    sum(okEv), median(evRatio(okEv)), min(evRatio(okEv)), max(evRatio(okEv)));
fprintf('n implied by storm volumes, if specific runoff is equal: %.3f (Weetwood 170 km2) to %.3f (200 km2)\n', ...
    nRef * median(evRatio(okEv)) ./ (sondeArea ./ weetwoodArea));
storms = table(time(pk(okEv)), round(evPeak(okEv), 1), round(evVolS(okEv) / 1e6, 2), round(evVolW(okEv) / 1e6, 2), ...
    round(evRatio(okEv), 2), 'VariableNames', {'SondePeakTime', 'SondePeakQ_n0046', 'SondeVolume_Mm3', ...
    'WeetwoodVolume_Mm3', 'VolumeRatio'});
disp(storms)
writetable(storms, fullfile(paths.diagnostics, 'gauge_storm_volumes.csv'));

%% Ratio by flow band, and the n it implies

ok = ~isnan(Qs) & ~isnan(Qw);
ratio = Qs ./ Qw;
edgesPct = [0 5 10 25 50 75 90 95 99 100];   % exceedance percentiles of Weetwood flow
qEdges = prctile(Qw(ok), 100 - edgesPct);
band = discretize(Qw, flip(qEdges));
nb = numel(qEdges) - 1;
bandLabel = compose('Q%g-Q%g', flip(edgesPct(1:end-1))', flip(edgesPct(2:end))');
[bMed, bLo, bHi, bQw, bStage, bN] = deal(nan(nb, 1));
for b = 1:nb
    k = ok & band == b;
    bN(b) = sum(k);
    bMed(b) = median(ratio(k));
    bLo(b) = prctile(ratio(k), 25);
    bHi(b) = prctile(ratio(k), 75);
    bQw(b) = median(Qw(k));
    bStage(b) = median(qc.stageMeasured(k));
end
areaRatio = sondeArea ./ weetwoodArea;   % [high low]
nImplied = nRef * bMed ./ areaRatio;   % columns: Weetwood area 170, 200 km2
bands = table(flip(bandLabel), bN, round(bQw, 2), round(bStage, 2), round(bMed, 2), round(bLo, 2), round(bHi, 2), ...
    round(nImplied(:,1), 3), round(nImplied(:,2), 3), 'VariableNames', {'WeetwoodFlowBand', 'Readings', ...
    'WeetwoodQ_median', 'SondeStage_median_m', 'Ratio_median', 'Ratio_P25', 'Ratio_P75', ...
    'nImplied_Weetwood170', 'nImplied_Weetwood200'});
bands = flipud(bands);   % low flows first
disp(bands)
writetable(bands, fullfile(paths.diagnostics, 'gauge_comparison_bands.csv'));

volRatio = sum(Qs(ok)) / sum(Qw(ok));
fprintf('Volume ratio sonde (n = 0.046) / Weetwood: %.2f; area ratio %.2f-%.2f\n', volRatio, flip(areaRatio));
fprintf('n implied by volume, if specific runoff is equal: %.3f-%.3f\n', nRef * volRatio ./ areaRatio);

% Stage offset that would make the sonde flow equal to the area-scaled
% Weetwood flow, by band: a constant value would point to a datum error
rising = [true; diff(Q_grid) > 0];
offset = nan(nb, 2);
for b = 1:nb
    target = bQw(b) * flip(areaRatio);
    offset(b, :) = interp1(Q_grid(rising), stageGrid(rising), target) - bStage(b);
end
offset = flipud(offset);
disp(table(bands.WeetwoodFlowBand, bands.SondeStage_median_m, round(offset(:,1), 3), round(offset(:,2), 3), ...
    'VariableNames', {'WeetwoodFlowBand', 'SondeStage_m', 'StageOffset_Weetwood200', 'StageOffset_Weetwood170'}))

% Share of the turbidity-equivalent load carried at low flows
qcl = load(fullfile(paths.intermediate, 'turbidity_qc.mat'), 'infilled');
load05 = qcl.infilled .* Qs * 1.8e-3;
inTims = time < timsDates(end) & ok;
for thr = prctile(Qw(ok), [50 25])
    fprintf('Load carried when Weetwood flow < %.2f m3/s: %.1f%% (%.0f%% of the time)\n', thr, ...
        100 * sum(load05(inTims & Qw < thr), 'omitnan') / sum(load05(inTims), 'omitnan'), 100 * mean(Qw(inTims) < thr));
end

%% Flow in the sonde's stage gaps, from Weetwood

% log Qs = a + b log Qw, fitted on all overlapping readings; skill tested by
% leaving out one calendar month at a time
month = dateshift(time, 'start', 'month');
X = log(Qw(ok)); Y = log(Qs(ok)); M = month(ok);
p = polyfit(X, Y, 1);
months = unique(M);
pred = nan(size(Y));
for m = months'
    test = M == m;
    pm = polyfit(X(~test), Y(~test), 1);
    pred(test) = polyval(pm, X(test));
end
qObs = exp(Y); qPred = exp(pred);
nse = 1 - sum((qObs - qPred).^2) / sum((qObs - mean(qObs)).^2);
monthVol = splitapply(@(o, s) [sum(o) sum(s)], qObs, qPred, findgroups(M));
volErr = 100 * (monthVol(:,2) ./ monthVol(:,1) - 1);
fprintf('Gap model log Qs = %.2f + %.2f log Qw; leave-one-month-out NSE %.2f; monthly volume error median %.0f%% (5-95%% %.0f to %.0f%%)\n', ...
    p(2), p(1), nse, median(volErr), prctile(volErr, [5 95]));

% The regression is too weak to fill gaps reliably (see its skill above),
% so the size of each gap is measured instead by the share of the period's
% Weetwood flow volume (lagged) that falls in the sonde's stage gaps.
tAll = (timsDates(1):minutes(30):timsDates(end) - minutes(30))';
[isObs, loc] = ismember(tAll, time);
qAll = nan(size(tAll));
qAll(isObs) = Qs(loc(isObs));
observed = ~isnan(qAll);
wAll = weetwoodAt(tAll + lag);
qEst = exp(polyval(p, log(wAll)));
period = discretize(tAll, timsDates);
nP = numel(timsDates) - 1;
[coverage, gapShare, gapShareFit] = deal(zeros(nP, 1));
for q = 1:nP
    k = period == q;
    coverage(q) = 100 * mean(observed(k));
    gapShare(q) = 100 * sum(wAll(k & ~observed), 'omitnan') / sum(wAll(k), 'omitnan');
    gapShareFit(q) = 100 * sum(qEst(k & ~observed), 'omitnan') / ...
        (sum(qAll(k & observed)) + sum(qEst(k & ~observed), 'omitnan'));
end
gapFill = table(string(timsDates(1:end-1), 'dd/MM/yyyy')' + "-" + string(timsDates(2:end), 'dd/MM/yyyy')', ...
    round(coverage, 1), round(gapShare, 1), round(gapShareFit, 1), 'VariableNames', ...
    {'Period', 'StageCoverage_pct', 'GapShareOfWeetwoodFlow_pct', 'GapShareFromRegression_pct'});
disp(gapFill)
writetable(gapFill, fullfile(paths.diagnostics, 'gauge_gap_fill.csv'));

% Storms at Weetwood during the deployment, and whether the sonde has stage
inT = gTime >= timsDates(1) & gTime < timsDates(end);
[wPeak, wi] = findpeaks(gFlow(inT), 'MinPeakProminence', 5, 'MinPeakDistance', 4 * 48);
wt = gTime(inT);
wt = wt(wi) - lag;   % estimated time at the sonde
stageTimes = time(~isnan(Qs));
covered = arrayfun(@(t) any(abs(stageTimes - t) < hours(1)), wt);
gapStorms = table(wt, round(wPeak, 1), covered, 'VariableNames', {'TimeAtSonde_est', 'WeetwoodPeak_m3s', 'SondeStageAvailable'});
disp(gapStorms)
writetable(gapStorms, fullfile(paths.diagnostics, 'gauge_storms_deployment.csv'));

% Near-zero sonde stage at Weetwood baseflow: does it coincide with the
% turbidity readings removed as below the floor?
qcf = load(fullfile(paths.intermediate, 'turbidity_qc.mat'), 'flag');
low = qc.stageMeasured < 0.02;
fprintf('Sonde stage < 0.02 m: %.1f%% of readings; of readings removed as below the turbidity floor, %.1f%% have stage < 0.02 m\n', ...
    100 * mean(low), 100 * mean(low(qcf.flag == 4)));

%% Long-term context at Weetwood (daily mean flow, 1999-2025)

d = readtable(fullfile(paths.ea, 'Weetwood_flow_daily_1999-2025.csv'), 'TextType', 'string');
dDate = dateshift(datetime(d.DateTime_UTC, 'InputFormat', "yyyy-MM-dd'T'HH:mm:ss"), 'start', 'day');
dFlow = d.Flow_m3s;
dFlow(d.Quality == "Missing" | d.Completeness == "Incomplete") = NaN;
yr = year(dDate);
years = (2000:2024)';
[annualMean, annualMax, annualCover] = deal(nan(numel(years), 1));
for i = 1:numel(years)
    k = yr == years(i);
    annualCover(i) = 100 * sum(~isnan(dFlow(k))) / (365 + (mod(years(i), 4) == 0));
    annualMean(i) = mean(dFlow(k), 'omitnan');
    annualMax(i) = max(dFlow(k));
end
full = annualCover >= 95;
longTermMean = mean(annualMean(full & years < 2024));
q = prctile(dFlow(dDate < datetime(2024, 1, 1)), [95 50 10 1]);   % exceedance Q5 Q50 Q90 Q99
tims = dDate >= timsDates(1) & dDate < timsDates(end);
k24 = years == 2024;
fprintf('Weetwood long-term (complete years 2000-2023): mean flow %.2f m3/s; Q99 %.2f, Q90 %.2f, Q50 %.2f, Q5 %.2f\n', ...
    longTermMean, q(4), q(3), q(2), q(1));
fprintf('2024: mean %.2f m3/s (%.0f%% of long-term; rank %d of %d complete years, 1 = wettest); max daily mean %.1f (rank %d)\n', ...
    annualMean(k24), 100 * annualMean(k24) / longTermMean, sum(annualMean(full) >= annualMean(k24)), sum(full), ...
    annualMax(k24), sum(annualMax(full) >= annualMax(k24)));
doy = day(dDate, 'dayofyear');
sameDays = doy >= day(timsDates(1), 'dayofyear') & doy < day(timsDates(end), 'dayofyear') & ...
    yr < 2024 & ismember(yr, years(full));
fprintf('TIMS deployment (10 Jan-22 Oct 2024): mean %.2f m3/s; same days in 2000-2023 averaged %.2f m3/s\n', ...
    mean(dFlow(tims), 'omitnan'), mean(dFlow(sameDays), 'omitnan'));
context = table(years, round(annualMean, 3), round(annualMax, 2), round(annualCover, 1), 'VariableNames', ...
    {'Year', 'MeanFlow_m3s', 'MaxDailyMeanFlow_m3s', 'Coverage_pct'});
writetable(context, fullfile(paths.diagnostics, 'gauge_flow_context.csv'));

%% Figure

figure('Color', 'w', 'Position', [100 100 1700 950]);
tiledlayout(2, 2, 'TileSpacing', 'compact');

nexttile([1 2])
inTims = tAll;
semilogy(tAll, weetwoodAt(tAll + lag), 'Color', [0.6 0.6 0.6], 'LineWidth', 1); hold on
semilogy(tAll, qAll, 'b', 'LineWidth', 1)
semilogy(tAll, qAll * nRef / nMedian, 'Color', [0.85 0.5 0.1], 'LineWidth', 1)
d = diff([false; ~observed; false]);
gapStart = tAll(d(1:end-1) == 1);
gapEnd = tAll(find(d(2:end) == -1));
xregion(gapStart, gapEnd + minutes(30), 'FaceColor', [0.9 0.3 0.3], 'FaceAlpha', 0.15)
xline(timsDates, 'k--', 'HandleVisibility', 'off')
ylabel('Discharge (m^3/s)', 'FontSize', 15)
legend(sprintf('Weetwood gauge (lagged %.1f h)', hours(lag)), 'Sonde, Manning n = 0.046', ...
    'Sonde, Manning n = 0.068 (median)', 'No sonde stage', 'Location', 'northwest', 'FontSize', 12)
set(gca, 'FontSize', 13); grid on; box on
xlim(timsDates([1 end]))

nexttile
k = ok & mod((1:numel(Qs))', 4) == 0;   % thin for plotting
loglog(Qw(k), Qs(k), '.', 'Color', [0.2 0.45 0.8], 'MarkerSize', 4); hold on
x = logspace(log10(0.1), log10(150), 50);
fill([x fliplr(x)], [x * areaRatio(2) fliplr(x * areaRatio(1))], [0.3 0.7 0.3], 'FaceAlpha', 0.25, 'EdgeColor', 'none')
xlabel('Weetwood gauged flow (m^3/s)', 'FontSize', 15); ylabel('Sonde Manning flow, n = 0.046 (m^3/s)', 'FontSize', 15)
legend('30-min pairs', 'Area ratio 90/(170-200 km^2)', 'Location', 'northwest', 'FontSize', 12)
set(gca, 'FontSize', 13); grid on; box on; axis tight

nexttile
errorbar(1:nb, bands.Ratio_median, bands.Ratio_median - bands.Ratio_P25, bands.Ratio_P75 - bands.Ratio_median, ...
    'o-', 'Color', [0.2 0.45 0.8], 'MarkerFaceColor', 'w', 'LineWidth', 1.5); hold on
yregion(areaRatio(2), areaRatio(1), 'FaceColor', [0.3 0.7 0.3], 'FaceAlpha', 0.25)
yline(areaRatio(2) * nMedian / nRef, 'k:', sprintf('n = %.3f at area ratio %.2f', nMedian, areaRatio(2)), 'FontSize', 11)
xticks(1:nb); xticklabels(bands.WeetwoodFlowBand)
xlabel('Weetwood flow band (exceedance percentile)', 'FontSize', 15)
ylabel('Flow ratio sonde (n = 0.046) / Weetwood', 'FontSize', 15)
set(gca, 'FontSize', 12); grid on; box on
arrayfun(@(a) set(a.Toolbar, 'Visible', 'off'), findall(gcf, 'Type', 'axes'));
exportgraphics(gcf, fullfile(paths.figures, 'Gauge_comparison.png'), 'Resolution', 200)
