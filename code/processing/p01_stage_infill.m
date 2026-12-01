%% Modelled sonde stage for the gaps in the stage record
% The sonde has no stage before 31 January 2024 and for several days at a
% time afterwards (27 Mar-5 Apr and 25-30 May 2024 within the TIMS
% deployment). This script estimates discharge at the sonde from four EA
% flow gauges and converts it back to stage with the Manning rating
% (n = 0.046, as for the measured record), so the gaps can be carried
% through the turbidity QC and the load calculations.
%
% Donor gauges (15-min flow, EA Hydrology API, data/ea/ folder):
%   Usway Burn at Shillmoor (21.4 km2, Cheviot upland)
%   Wooler Water at Wooler (Cheviot upland, adjacent to the Breamish)
%   River Till at Weetwood Bridge (downstream of the sonde)
%   River Coquet at Rothbury (346 km2)
% Model: log Q_sonde = b0 + sum(b_i log Q_i(t + lag_i)), each lag chosen by
% the highest correlation with the sonde, fitted on sonde flows above
% 1 m3/s (the flows that carry the sediment; the sonde rating is unreliable
% at low flow, see Gauge_comparison.md). Skill is measured by leaving out
% one calendar month at a time; those out-of-month predictions (Qcv) are
% saved so that p05_load_bootstrap.m can draw the error of the modelled storms.
%
% Outputs: results/intermediate/stage_infill.mat, results/figures/Stage_infill.png,
%   results/diagnostics/stage_infill_skill.csv (out-of-month NSE with and
%   without Weetwood Bridge)

clear; close all

paths = harehope_setup();
nRef = 0.046;
fitAbove = 1;   % m3/s
donorFiles = {'UswayBurn_Shillmoor_flow_15min_2023-2025.csv', 'WoolerWater_Wooler_flow_15min_2023-2025.csv', ...
              'Weetwood_flow_15min_2023-2025.csv', 'Coquet_Rothbury_flow_15min_2023-2025.csv'};
donorNames = {'Shillmoor', 'Wooler', 'Weetwood', 'Rothbury'};
modelStart = datetime(2024, 1, 10);   % TIMS deployment
modelEnd = datetime(2025, 6, 1);

%% Sonde record

matFile = fullfile(tempdir, 'US_QC_data.mat');
if ~isfile(matFile), unzip(fullfile(paths.sonde, 'US_QC_data.zip'), tempdir); end
s = load(matFile);
time = datetime(s.US_QC_data.Time, 'ConvertFrom', 'datenum');
keep = time >= modelStart & time < modelEnd;
time = time(keep);
stage = s.US_QC_data.Level(keep);
assert(all(minutes(diff(time)) == 30), 'Sonde record is not continuous at 30 min')
[stageGrid, Q_grid] = channelRating(paths.sonde, nRef);
Qs = interp1(stageGrid, Q_grid, stage);

%% Donors, each at its best lag

nD = numel(donorFiles);
X = nan(numel(time), nD);
lags = hours(-24:0.5:24);
bestLag = hours(zeros(1, nD));
high = Qs > fitAbove;
for i = 1:nD
    g = readtable(fullfile(paths.ea, donorFiles{i}), 'TextType', 'string');
    gt = datetime(g.DateTime_UTC, 'InputFormat', "yyyy-MM-dd'T'HH:mm:ss");
    gq = g.Flow_m3s;
    gq(g.Quality == "Missing") = NaN;
    r = nan(size(lags));
    for k = 1:numel(lags)
        v = log(max(interp1(gt, gq, time + lags(k)), 1e-3));
        ok = high & ~isnan(v);
        r(k) = corr(log(Qs(ok)), v(ok));
    end
    [~, kb] = max(r);
    bestLag(i) = lags(kb);
    X(:, i) = log(max(interp1(gt, gq, time + bestLag(i)), 1e-3));
    X(isnan(interp1(gt, gq, time + bestLag(i))), i) = NaN;   % max() turns NaN into 1e-3
end
A = [ones(numel(time), 1) X];
haveDonors = all(~isnan(X), 2);

%% Fit, and out-of-month predictions

fitMask = high & haveDonors;
b = A(fitMask, :) \ log(Qs(fitMask));
Qmodel = nan(size(time));
Qmodel(haveDonors) = exp(A(haveDonors, :) * b);

month = dateshift(time, 'start', 'month');
observed = ~isnan(Qs) & haveDonors;
Qcv = outOfMonth(A, Qs, fitMask, observed, month);
k = observed & Qs > fitAbove;
nse = @(q) 1 - sum((Qs(k) - q(k)).^2) / sum((Qs(k) - mean(Qs(k))).^2);
nseHigh = nse(Qcv);
fprintf('Donor lags (h): %s\n', strjoin(compose('%s %+.1f', string(donorNames'), hours(bestLag')), ', '));
fprintf('Coefficients: b0 %.2f; %s\n', b(1), strjoin(compose('%s %.2f', string(donorNames'), b(2:end)), ', '));
fprintf('Out-of-month NSE for sonde flows > %g m3/s: %.2f\n', fitAbove, nseHigh);

% Skill without Weetwood Bridge (the donor set of the 2000-2024
% reconstruction in p10_long_term_loads.m), scored on the same readings
noWeetwood = [true ~strcmp(donorNames, 'Weetwood')];
nseNoWeetwood = nse(outOfMonth(A(:, noWeetwood), Qs, fitMask, observed, month));
fprintf('Out-of-month NSE without Weetwood: %.2f\n', nseNoWeetwood);
writetable(table({'All four donors'; 'Without Weetwood Bridge'}, round([nseHigh; nseNoWeetwood], 3), ...
    'VariableNames', {'Model', sprintf('OutOfMonthNSE_Q_above_%g', fitAbove)}), ...
    fullfile(paths.diagnostics, 'stage_infill_skill.csv'));

%% Modelled stage

rising = [true; diff(Q_grid) > 0];
stageModel = interp1(Q_grid(rising), stageGrid(rising), Qmodel, 'linear', 'extrap');
stageModel = max(stageModel, 0);
gap = isnan(stage) & haveDonors;
fprintf('Readings without measured stage that can be modelled: %d (%.1f days)\n', sum(gap), sum(gap) / 48);

save(fullfile(paths.intermediate, 'stage_infill.mat'), 'time', 'stage', 'stageModel', 'Qs', 'Qmodel', 'Qcv', ...
    'donorNames', 'bestLag', 'b', 'fitAbove', 'nseHigh')

%% Figure

figure('Color', 'w', 'Position', [100 100 1600 800]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
nexttile
semilogy(time, Qs, 'b', 'LineWidth', 1); hold on
semilogy(time, Qcv, 'Color', [0.85 0.5 0.1], 'LineWidth', 0.8)
qg = Qmodel; qg(~gap) = NaN;
semilogy(time, qg, 'r', 'LineWidth', 1.2)
ylabel('Discharge, n = 0.046 (m^3/s)', 'FontSize', 14)
legend('Sonde (measured stage)', 'Model, month left out', 'Model in stage gaps', 'Location', 'northwest', 'FontSize', 12)
xlim([modelStart datetime(2024, 10, 22)]); ylim([0.05 150]); grid on; box on
set(gca, 'FontSize', 12)
nexttile
loglog(Qs(observed), Qcv(observed), '.', 'MarkerSize', 3); hold on
plot([0.05 150], [0.05 150], 'k')
xline(fitAbove, 'k:')
xlabel('Sonde discharge, measured stage (m^3/s)', 'FontSize', 14)
ylabel('Modelled, month left out (m^3/s)', 'FontSize', 14)
title(sprintf('Out-of-month NSE above %g m^3/s: %.2f', fitAbove, nseHigh), 'FontWeight', 'normal')
grid on; box on; axis([0.05 150 0.05 150]); set(gca, 'FontSize', 12)
arrayfun(@(a) set(a.Toolbar, 'Visible', 'off'), findall(gcf, 'Type', 'axes'));
exportgraphics(gcf, fullfile(paths.figures, 'Stage_infill.png'), 'Resolution', 200)

%% Helpers

function Qcv = outOfMonth(A, Qs, fitMask, observed, month)
% Predict each calendar month from the model fitted to the other months.
Qcv = nan(size(Qs));
for m = unique(month(observed))'
    tr = fitMask & month ~= m;
    te = observed & month == m;
    bm = A(tr, :) \ log(Qs(tr));
    Qcv(te) = exp(A(te, :) * bm);
end
end
