%% Independent load check and long-term context from the EA suspended-solids record
% The EA has sampled suspended solids (SS, 105 C) at the sonde site roughly
% weekly since 2000 (WQA point NE-41000098, 982 samples). A sediment rating
% fitted to those samples gives loads that do not use the sonde turbidity
% at all, and, with discharge rebuilt for 2000-2025, places 2024 in the
% long-term record.
%
% Discharge. Breamish discharge is rebuilt every 30 min from three of the
% donor gauges with the p01_stage_infill.m model (same lags; coefficients
% refitted for whichever donors are available). Weetwood Bridge is left
% out: its flow relative to the other three donors rises steadily over the
% record (annual mean Weetwood/Shillmoor about 4-5 in 2000-09, 7 in
% 2021-23 and 9.6 in 2024, while Wooler/Shillmoor and Rothbury/Shillmoor
% show no trend), so a coefficient fitted in 2024-25 would under-predict
% the Breamish in earlier years. The model, not the sonde
% rating, is the discharge used throughout, so samples and predictions are
% on the same footing; it reproduces sonde flows above 1 m3/s (n = 0.046).
%
% Ratings.
%   EA rating     log SS = a + b log Q, fitted by maximum likelihood with
%                 samples below the limit of detection treated as censored;
%                 mean concentration = exp(mu + s^2/2). Interval from 1,000
%                 bootstrap resamples of the samples. Variants: quadratic in
%                 log Q; samples since 2014 only.
%   Sonde rating  mean SSC (site calibration x QC'd turbidity) in bins of
%                 modelled discharge, 2024-25 measured stage only; power law
%                 through the top bins above the largest binned flow.
% Weekly sampling seldom catches storms, so the EA rating is expected to
% under-predict storm concentrations (Walling & Webb 1981, 1988).
%
% Loads are at n = 0.046 and are compared as ratios with the turbidity
% loads on the same discharge (p04_sediment_loads.m), so Manning's n cancels;
% the ratios are then applied to the bootstrap median.
%
% Run p01_stage_infill.m, p02_turbidity_qc.m, p03_site_calibration.m, p04_sediment_loads.m
% and p05_load_bootstrap.m first. The 2000-2023 donor flows are read from
% data/ea/donor_flow_15min_2000-2023.zip (code/download/download_donor_flow.py).
%
% Outputs: results/intermediate/long_term_flow.mat, results/tables/long_term_annual_loads.csv,
%   results/tables/ea_rating_check.csv, results/diagnostics/load_duration_curve.csv,
%   results/figures/Long_term_loads.png

clear; close all

paths = harehope_setup();
area = 99.3;                           % km2, to the monitoring point
gridStart = datetime(2000, 1, 1);
gridEnd = datetime(2025, 6, 1);
timsStart = datetime(2024, 1, 10);
timsEnd = datetime(2024, 10, 22);
years = (2000:2024)';
minCoverage = 90;                      % % of a year with modelled discharge
recentFrom = 2014;
nBoot = 1000;
rng(3)
toTonnes = @(c, q) c .* q * 1.8e-3;    % mg/L x m3/s over 30 min -> t

%% Breamish discharge from the donor gauges, 2000-2025

inf = load(fullfile(paths.intermediate, 'stage_infill.mat'), 'time', 'Qs', 'donorNames', 'bestLag', 'fitAbove');
useDonor = ~strcmp(inf.donorNames, 'Weetwood');   % not stationary, see above
inf.donorNames = inf.donorNames(useDonor);
inf.bestLag = inf.bestLag(useDonor);
assert(isequal(inf.donorNames, {'Shillmoor', 'Wooler', 'Rothbury'}))
donorFiles = {'UswayBurn_Shillmoor', 'WoolerWater_Wooler', 'Coquet_Rothbury'};
time = (gridStart:minutes(30):gridEnd - minutes(30))';
nT = numel(time);
nD = numel(donorFiles);
X = nan(nT, nD);
donorZip = fullfile(paths.ea, 'donor_flow_15min_2000-2023.zip');
unzipDir = fullfile(tempdir, 'harehope_donor_flow');
if ~all(cellfun(@(f) isfile(fullfile(unzipDir, [f '_flow_15min_2000-2023.csv'])), donorFiles))
    unzip(donorZip, unzipDir);
end
for i = 1:nD
    gt = []; gq = [];
    for part = {fullfile(unzipDir, [donorFiles{i} '_flow_15min_2000-2023.csv']), ...
                fullfile(paths.ea, [donorFiles{i} '_flow_15min_2023-2025.csv'])}
        g = readtable(part{1}, 'TextType', 'string');
        q = g.Flow_m3s;
        q(g.Quality == "Missing") = NaN;
        gt = [gt; datetime(g.DateTime_UTC, 'InputFormat', "yyyy-MM-dd'T'HH:mm:ss")]; %#ok<AGROW>
        gq = [gq; q]; %#ok<AGROW>
    end
    % exact 15-min index, so gaps are never bridged by interpolation
    k = round(minutes(gt - gridStart) / 15) + 1;
    ok = k >= 1 & mod(minutes(gt - gridStart), 15) == 0;
    v = nan(max(k(ok)) + 200, 1);
    v(k(ok)) = gq(ok);
    kq = round(minutes(time + inf.bestLag(i) - gridStart) / 15) + 1;
    inside = kq >= 1 & kq <= numel(v);
    X(inside, i) = log(max(v(kq(inside)), 1e-3));   % max() turns NaN into 1e-3, so restore the gaps
    X(inside & isnan(v(min(max(kq, 1), numel(v)))), i) = NaN;
end

% Refit the model for every combination of available donors
[~, iFit] = ismember(inf.time, time);
yFit = log(inf.Qs);
fitRows = inf.Qs > inf.fitAbove;
avail = ~isnan(X);
pattern = avail * (2 .^ (0:nD-1))';
Qmodel = nan(nT, 1);
patterns = setdiff(unique(pattern), 0);
patternSkill = nan(numel(patterns), 3);   % pattern, % of record, NSE above 1 m3/s
for j = 1:numel(patterns)
    use = logical(bitget(patterns(j), 1:nD));
    rows = pattern == patterns(j);
    A = [ones(sum(fitRows), 1) X(iFit(fitRows), use)];
    okFit = all(~isnan(A), 2);
    yy = yFit(fitRows);
    b = A(okFit, :) \ yy(okFit);
    Qmodel(rows) = exp([ones(sum(rows), 1) X(rows, use)] * b);
    pred = exp(A(okFit, :) * b);
    obs = exp(yy(okFit));
    patternSkill(j, :) = [patterns(j), 100 * mean(rows), 1 - sum((obs - pred).^2) / sum((obs - mean(obs)).^2)];
end
names = string(inf.donorNames);
for j = 1:numel(patterns)
    fprintf('Donors %-40s %5.1f%% of 2000-2025, fit NSE (Q > 1) %.2f\n', ...
        strjoin(names(logical(bitget(patterns(j), 1:nD))), '+'), patternSkill(j, 2), patternSkill(j, 3));
end
fprintf('No donors: %.1f%% of 2000-2025\n', 100 * mean(pattern == 0));
[stageGrid, Q_grid] = channelRating(paths.sonde, 0.046);

save(fullfile(paths.intermediate, 'long_term_flow.mat'), 'time', 'Qmodel', 'pattern', 'patternSkill')

%% EA samples with modelled discharge

f = fullfile(paths.ea, 'EA_WQA_NE-41000098_Breamish_HarehopeHall_suspended_solids.csv');
o = setvartype(detectImportOptions(f, 'TextType', 'string'), {'SampleTime', 'Result_raw'}, 'string');
ea = readtable(f, o);
sampleTime = datetime(ea.SampleTime, 'InputFormat', "yyyy-MM-dd'T'HH:mm:ss");
bst = isdst(datetime(sampleTime, 'TimeZone', 'Europe/London'));
sampleTime(bst) = sampleTime(bst) - hours(1);   % local clock -> UTC
ss = ea.SuspendedSolids_105C_mgL;
censored = startsWith(ea.Result_raw, "<");
Qsample = interp1(time, Qmodel, sampleTime);
okS = ~isnan(Qsample) & ~isnan(ss) & ss > 0;
fprintf('EA samples with modelled discharge: %d of %d (%d below LOD)\n', sum(okS), numel(ss), sum(okS & censored));

% Where the samples sit on the flow-duration curve
haveQ = ~isnan(Qmodel);
Qsorted = sort(Qmodel(haveQ));
exceed = 100 * (1 - (arrayfun(@(q) sum(Qsorted < q), Qsample(okS))) / numel(Qsorted));
Qload = Qmodel(haveQ);
fprintf('Samples at flows exceeded <10%% of the time: %d (%.1f%%); <1%%: %d; highest sample at %.1f m3/s (exceeded %.2f%% of the time)\n', ...
    sum(exceed < 10), 100 * mean(exceed < 10), sum(exceed < 1), max(Qsample(okS)), min(exceed));

%% Ratings

x = log(Qsample(okS)); y = log(ss(okS)); c = censored(okS); yr = year(sampleTime(okS));
fits = struct('name', {'EA rating (all samples)', 'EA rating, quadratic', sprintf('EA rating, samples %d-2025', recentFrom)}, ...
              'degree', {1, 2, 1}, 'rows', {true(size(x)), true(size(x)), yr >= recentFrom});
for j = 1:numel(fits)
    r = fits(j).rows;
    fits(j).theta = censoredFit(x(r), y(r), c(r), fits(j).degree);
    fits(j).n = sum(r);
    fits(j).boot = nan(nBoot, numel(fits(j).theta));
    idx = find(r);
    for bI = 1:nBoot
        bs = idx(randi(numel(idx), numel(idx), 1));
        fits(j).boot(bI, :) = censoredFit(x(bs), y(bs), c(bs), fits(j).degree, fits(j).theta);
    end
end
ratingMean = @(theta, Q) exp(polyval(theta(1:end-1), log(Q)) + exp(theta(end))^2 / 2);
fprintf('EA rating: SS = %.2f Q^%.2f, residual sd %.2f (log units), n = %d\n', ...
    exp(fits(1).theta(2) + exp(fits(1).theta(3))^2 / 2), fits(1).theta(1), exp(fits(1).theta(3)), fits(1).n);

% Sonde rating: binned mean SSC against modelled discharge, 2024-25
qc = load(fullfile(paths.intermediate, 'turbidity_qc.mat'), 'time', 'screened', 'stageMeasured');
site = load(fullfile(paths.intermediate, 'site_calibration.mat'), 'slope');
ssc = site.slope * qc.screened;
Qq = interp1(time, Qmodel, qc.time);
okB = ~isnan(ssc) & ~isnan(qc.stageMeasured) & ~isnan(Qq);
edges = logspace(log10(min(Qq(okB))), log10(max(Qq(okB))), 31);
edges([1 end]) = [0 Inf];
bin = discretize(Qq(okB), edges);
binQ = accumarray(bin, Qq(okB), [30 1], @mean, NaN);
binC = accumarray(bin, ssc(okB), [30 1], @mean, NaN);
binN = accumarray(bin, 1, [30 1]);
good = binN >= 5;
binQ = binQ(good); binC = binC(good);
top = numel(binQ) - 4:numel(binQ);
pTop = polyfit(log(binQ(top)), log(binC(top)), 1);
sondeRating = @(Q) (Q <= binQ(end)) .* exp(interp1(log(binQ), log(binC), log(min(max(Q, binQ(1)), binQ(end))))) + ...
                   (Q > binQ(end)) .* exp(polyval(pTop, log(Q)));
fprintf('Sonde rating: %d bins, 2024-25; slope above %.0f m3/s %.2f\n', numel(binQ), binQ(end), pTop(1));
qExceed = prctile(Qload, [90 99]);
loadAll = toTonnes(sondeRating(Qload), Qload);
fprintf('Share of 2000-2025 load (sonde rating) at flows exceeded <10%% / <1%% of the time: %.0f%% / %.0f%%\n', ...
    100 * sum(loadAll(Qload >= qExceed(1))) / sum(loadAll), 100 * sum(loadAll(Qload >= qExceed(2))) / sum(loadAll));

% Load-duration curve: cumulative share of the 2000-2025 load carried at or
% above each flow, against the % of time that flow is exceeded (for the
% graphical abstract, p12_graphical_abstract.m). Thinned to log-spaced ranks.
[qDesc, order] = sort(Qload, 'descend');
pctTime = 100 * (1:numel(qDesc))' / numel(qDesc);
cumLoadPct = 100 * cumsum(loadAll(order)) / sum(loadAll);
keep = unique(round(logspace(0, log10(numel(qDesc)), 600)))';
writetable(table(pctTime(keep), qDesc(keep), cumLoadPct(keep), 'VariableNames', ...
    {'PctTimeExceeded', 'Q_m3s_n0046', 'CumLoadPct'}), fullfile(paths.diagnostics, 'load_duration_curve.csv'));

% Independent check of the sonde storm concentrations: EA samples at high
% flow from before the sonde (2000-2021; the site calibration uses 2022-25)
highFlow = okS & ~censored & Qsample >= prctile(Qmodel(haveQ), 90);
early = highFlow & year(sampleTime) <= 2021;
obsOverSonde = ss(highFlow) ./ sondeRating(Qsample(highFlow));
obsOverEA = ss(highFlow) ./ ratingMean(fits(1).theta, Qsample(highFlow));
fprintf(['EA samples at flows exceeded <10%% of the time: %d (%d from 2000-2021). Observed / sonde rating: median %.2f ' ...
    '(2000-2021: %.2f; IQR %.2f-%.2f); observed / EA rating: median %.2f\n'], sum(highFlow), sum(early), median(obsOverSonde), ...
    median(ss(early) ./ sondeRating(Qsample(early))), prctile(obsOverSonde, [25 75]), median(obsOverEA));
hi = find(highFlow);
sumRatio = @(k) sum(ss(k)) / sum(sondeRating(Qsample(k)));
sumRatioBoot = arrayfun(@(bI) sumRatio(hi(randi(numel(hi), numel(hi), 1))), 1:nBoot);
he = find(early);
sumRatioEarly = arrayfun(@(bI) sumRatio(he(randi(numel(he), numel(he), 1))), 1:nBoot);
fprintf('Mean observed / mean sonde-rating SS: %.2f (90%% CI %.2f-%.2f); 2000-2021 only %.2f (%.2f-%.2f)\n', sumRatio(hi), ...
    prctile(sumRatioBoot, [5 95]), sumRatio(he), prctile(sumRatioEarly, [5 95]));
highFlowTable = table(sampleTime(highFlow), round(Qsample(highFlow), 1), ss(highFlow), round(sondeRating(Qsample(highFlow)), 1), ...
    round(ratingMean(fits(1).theta, Qsample(highFlow)), 1), 'VariableNames', ...
    {'SampleTime_UTC', 'Qmodel_m3s', 'SS_mgL', 'SondeRating_mgL', 'EArating_mgL'});
writetable(highFlowTable, fullfile(paths.diagnostics, 'ea_high_flow_samples.csv'));

%% Check against the turbidity loads, TIMS periods (n = 0.046)

per = readtable(fullfile(paths.tables, 'sediment_loads_by_period.csv'), 'TextType', 'string');
pStart = datetime(per.Start, 'InputFormat', 'dd/MM/yyyy');
pEnd = datetime(per.End, 'InputFormat', 'dd/MM/yyyy');
turbLoad = per.Load_infilled_t * site.slope;
qcFull = load(fullfile(paths.intermediate, 'turbidity_qc.mat'), 'stage');
QsondeT = interp1(stageGrid, Q_grid, qcFull.stage);   % gap-filled sonde discharge, as in the loads
QmT = interp1(time, Qmodel, qc.time);
nP = numel(pStart);
eaLoad = nan(nP + 1, numel(fits)); eaLo = nan(nP + 1, 1); eaHi = nan(nP + 1, 1); sondeLoad = nan(nP + 1, 1);
for p = 1:nP + 1
    if p <= nP, w = qc.time >= pStart(p) & qc.time < pEnd(p);
    else, w = qc.time >= timsStart & qc.time < timsEnd; end
    w = w & ~isnan(QsondeT) & ~isnan(QmT);
    for j = 1:numel(fits)
        eaLoad(p, j) = sum(toTonnes(ratingMean(fits(j).theta, QmT(w)), QsondeT(w)));
    end
    bootL = arrayfun(@(bI) sum(toTonnes(ratingMean(fits(1).boot(bI, :), QmT(w)), QsondeT(w))), 1:nBoot);
    eaLo(p) = prctile(bootL, 5); eaHi(p) = prctile(bootL, 95);
    sondeLoad(p) = sum(toTonnes(sondeRating(QmT(w)), QsondeT(w)));
end
turbAll = [turbLoad; sum(turbLoad)];
boot = readtable(fullfile(paths.tables, 'load_bootstrap_periods.csv'), 'TextType', 'string');
ratio = eaLoad(:, 1) ./ turbAll;
check = table([compose('%s-%s', string(pStart, 'dd/MM/yyyy'), string(pEnd, 'dd/MM/yyyy')); "TIMS total"], ...
    round(turbAll), round(eaLoad(:, 1)), round(eaLo), round(eaHi), round(eaLoad(:, 2)), round(eaLoad(:, 3)), ...
    round(ratio, 2), round(ratio .* boot.Sediment_t_P50), round(sondeLoad), ...
    'VariableNames', {'Period', 'Turbidity_t_n046', 'EArating_t_n046', 'EArating_P5', 'EArating_P95', ...
    'EArating_quadratic_t', 'EArating_recent_t', 'EA_over_turbidity', 'EArating_at_bootstrap_median_t', 'SondeRating_t_n046'});
disp(check)
writetable(check, fullfile(paths.tables, 'ea_rating_check.csv'));

%% Annual loads 2000-2024

[runoff, cover, LEA, LEAlo, LEAhi, LSonde] = deal(nan(numel(years), 1));
for iy = 1:numel(years)
    w = year(time) == years(iy);
    have = w & ~isnan(Qmodel);
    cover(iy) = 100 * sum(have) / sum(w);
    scale = sum(w) / sum(have);   % pro rata for short gaps
    runoff(iy) = sum(Qmodel(have)) * 1800 * scale / (area * 1e3);   % mm
    LEA(iy) = sum(toTonnes(ratingMean(fits(1).theta, Qmodel(have)), Qmodel(have))) * scale;
    bootL = arrayfun(@(bI) sum(toTonnes(ratingMean(fits(1).boot(bI, :), Qmodel(have)), Qmodel(have))), 1:nBoot) * scale;
    LEAlo(iy) = prctile(bootL, 5); LEAhi(iy) = prctile(bootL, 95);
    LSonde(iy) = sum(toTonnes(sondeRating(Qmodel(have)), Qmodel(have))) * scale;
end
complete = cover >= minCoverage;
annual = table(years, round(cover, 1), complete, round(runoff), round(LEA), round(LEAlo), round(LEAhi), round(LEA / area, 1), ...
    round(LSonde), round(LSonde / area, 1), 'VariableNames', {'Year', 'Coverage_pct', 'Used', 'Runoff_mm', ...
    'EArating_t', 'EArating_P5', 'EArating_P95', 'EArating_t_km2', 'SondeRating_t', 'SondeRating_t_km2'});
disp(annual)
writetable(annual, fullfile(paths.tables, 'long_term_annual_loads.csv'));

i24 = years == 2024;
ref = complete & ~i24;
fprintf('Complete years: %d. 2024 runoff %.0f mm vs median %.0f mm (rank %d of %d)\n', sum(complete), runoff(i24), ...
    median(runoff(ref)), sum(runoff(complete) >= runoff(i24)), sum(complete));
fprintf('2024 / median year: EA rating %.2f, sonde rating %.2f\n', LEA(i24) / median(LEA(ref)), LSonde(i24) / median(LSonde(ref)));

% Calendar-year 2024 from the TIMS period: factor = rating load (2024) / rating load (TIMS)
w24 = year(time) == 2024 & ~isnan(Qmodel);
wT = time >= timsStart & time < timsEnd & ~isnan(Qmodel);
fEA = sum(toTonnes(ratingMean(fits(1).theta, Qmodel(w24)), Qmodel(w24))) / sum(toTonnes(ratingMean(fits(1).theta, Qmodel(wT)), Qmodel(wT)));
fSonde = sum(toTonnes(sondeRating(Qmodel(w24)), Qmodel(w24))) / sum(toTonnes(sondeRating(Qmodel(wT)), Qmodel(wT)));
fprintf('Calendar 2024 / TIMS period (286 days): EA rating %.2f, sonde rating %.2f (pro rata 365/286 = %.2f)\n', ...
    fEA, fSonde, 365 / days(timsEnd - timsStart));
fprintf('Median year / 2024 (calendar): EA rating %.2f, sonde rating %.2f\n', median(LEA(ref)) / LEA(i24), median(LSonde(ref)) / LSonde(i24));
fprintf('2024 rank of 25 (1 = largest): runoff %d, EA-rating load %d, sonde-rating load %d\n', ...
    sum(runoff >= runoff(i24)), sum(LEA >= LEA(i24)), sum(LSonde >= LSonde(i24)));

% Annual specific yields: bootstrap TIMS loads x (rating load over the year
% / rating load over the sampled window). The sonde rating is central; the
% EA rating is a sensitivity. N and P assume the flux-weighted sediment N
% and P content of the sampled periods applies to the rest of the year.
pWindow = time >= datetime(2024, 3, 19) & time < timsEnd & ~isnan(Qmodel);
yearLoad = @(r, w) sum(toTonnes(r(Qmodel(w)), Qmodel(w)));
rS = sondeRating; rE = @(Q) ratingMean(fits(1).theta, Q);
medS = median(LSonde(ref)); medE = median(LEA(ref));
fac = [yearLoad(rS, w24) / yearLoad(rS, wT), yearLoad(rE, w24) / yearLoad(rE, wT);                 % sediment, N
       yearLoad(rS, w24) / yearLoad(rS, pWindow), yearLoad(rE, w24) / yearLoad(rE, pWindow)];      % P
typ = [medS / LSonde(i24), medE / LEA(i24)];
tot = boot(end, :);
q = {'Sediment (t/km2/yr)', 'Sediment-associated TN (kg/km2/yr)', 'Sediment-associated TP (kg/km2/yr)'};
base = [tot.Sediment_t_P5 tot.Sediment_t_P50 tot.Sediment_t_P95; ...
        1e3 * [tot.TotalN_t_P5 tot.TotalN_t_P50 tot.TotalN_t_P95; tot.TotalP_t_P5 tot.TotalP_t_P50 tot.TotalP_t_P95]] / area;
fRow = [1 1 2];
yields = table(q', round(base(:, 2), 1), round(fac(fRow, 1), 2), round(base(:, 2) .* fac(fRow, 1), 1), ...
    round(base(:, 1) .* fac(fRow, 1), 1), round(base(:, 3) .* fac(fRow, 1), 1), round(base(:, 2) .* fac(fRow, 2), 1), ...
    round(base(:, 2) .* fac(fRow, 1) * typ(1), 1), round(base(:, 1) .* fac(fRow, 1) * typ(1), 1), ...
    round(base(:, 3) .* fac(fRow, 1) * typ(1), 1), round(base(:, 2) .* fac(fRow, 2) * typ(2), 1), ...
    'VariableNames', {'Quantity', 'SampledWindow_P50', 'Factor_to_year', 'Year2024_P50', 'Year2024_P5', 'Year2024_P95', ...
    'Year2024_EArating', 'MedianYear_P50', 'MedianYear_P5', 'MedianYear_P95', 'MedianYear_EArating'});
disp(yields)
writetable(yields, fullfile(paths.tables, 'annual_yields.csv'));

%% Figure

figure('Color', 'w', 'Position', [100 100 1500 1000]);
tiledlayout(2, 2, 'TileSpacing', 'compact');
nexttile
loglog(exp(x(~c)), exp(y(~c)), 'o', 'Color', [0.2 0.45 0.8], 'MarkerSize', 4); hold on
loglog(exp(x(c)), exp(y(c)), 'v', 'Color', [0.6 0.6 0.6], 'MarkerSize', 4)
qq = logspace(-1.5, log10(max(Qmodel)), 100)';
loglog(qq, ratingMean(fits(1).theta, qq), 'b', 'LineWidth', 2)
loglog(qq, ratingMean(fits(2).theta, qq), 'b--', 'LineWidth', 1)
loglog(binQ, binC, 's', 'Color', [0.85 0.4 0.1], 'MarkerFaceColor', [0.85 0.4 0.1], 'MarkerSize', 5)
loglog(qq, sondeRating(qq), '-', 'Color', [0.85 0.4 0.1], 'LineWidth', 1.5)
xlabel('Modelled discharge (m^3/s)', 'FontSize', 13); ylabel('Suspended sediment (mg/L)', 'FontSize', 13)
legend('EA samples', 'EA samples < LOD (at LOD)', 'EA rating', 'EA rating, quadratic', 'Sonde, binned mean SSC 2024-25', ...
    'Sonde rating', 'Location', 'northwest', 'FontSize', 9)
title('(a) Sediment ratings', 'FontWeight', 'normal'); grid on; box on; xlim([0.03 200]); ylim([0.3 3000])
nexttile
semilogx(sort(Qmodel(haveQ), 'descend'), 100 * (1:sum(haveQ)) / sum(haveQ), 'k'); hold on
Ld = sort(Qload, 'descend'); cumLoad = cumsum(toTonnes(sondeRating(Ld), Ld)); cumLoad = 100 * cumLoad / cumLoad(end);
semilogx(Ld, cumLoad, 'Color', [0.85 0.4 0.1], 'LineWidth', 1.5)
semilogx(sort(Qsample(okS), 'descend'), 100 * (1:sum(okS)) / sum(okS), 'b', 'LineWidth', 1.5)
xlabel('Modelled discharge (m^3/s)', 'FontSize', 13); ylabel('% at or above this discharge', 'FontSize', 13)
legend('Time (2000-2025)', 'Sediment load (sonde rating)', 'EA samples', 'Location', 'southwest', 'FontSize', 10)
title('(b) Which flows the samples represent', 'FontWeight', 'normal'); grid on; box on; xlim([0.03 200])
nexttile([1 2])
yyaxis left
hb = bar(years(complete), [LEA(complete) LSonde(complete)] / area, 'grouped'); hold on
hb(1).FaceColor = [0.2 0.45 0.8]; hb(2).FaceColor = [0.85 0.4 0.1];
set(gca, 'YColor', 'k')
errorbar(years(complete) - 0.15, LEA(complete) / area, (LEA(complete) - LEAlo(complete)) / area, (LEAhi(complete) - LEA(complete)) / area, ...
    'k.', 'HandleVisibility', 'off')
ylabel('Sediment yield (t/km^2/yr)', 'FontSize', 13)
yyaxis right
plot(years(complete), runoff(complete), 'k-o', 'MarkerFaceColor', 'k', 'MarkerSize', 4)
ylabel('Modelled runoff, n = 0.046 (mm)', 'FontSize', 13); set(gca, 'YColor', 'k')
legend('EA rating', 'Sonde rating', 'Modelled runoff', 'Location', 'northwest', 'FontSize', 10)
title(sprintf('(c) Annual yield, years with >= %d%% modelled discharge', minCoverage), 'FontWeight', 'normal'); grid on; box on
arrayfun(@(a) set(a.Toolbar, 'Visible', 'off'), findall(gcf, 'Type', 'axes'));
exportgraphics(gcf, fullfile(paths.figures, 'Long_term_loads.png'), 'Resolution', 200)

%% Local functions

function theta = censoredFit(x, y, c, degree, theta0)
% Maximum likelihood fit of y = polyval(p, x) + e, e ~ N(0, s^2), with y
% left-censored where c is true (y is then the log detection limit).
% theta = [p, log s].
if nargin < 5
    p0 = polyfit(x, y, degree);
    theta0 = [p0, log(std(y - polyval(p0, x)))];
end
nll = @(t) -sum(~c .* (-log(exp(t(end))) - 0.5 * ((y - polyval(t(1:end-1), x)) / exp(t(end))).^2) + ...
                 c .* log(max(normcdf((y - polyval(t(1:end-1), x)) / exp(t(end))), realmin)));
theta = fminsearch(nll, theta0, optimset('MaxFunEvals', 5000, 'MaxIter', 5000, 'Display', 'off'));
end
