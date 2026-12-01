%% Discharge uncertainty from Manning's n
% Assesses the uncertainty in discharge, and in the sediment loads, that
% comes from Manning's n alone. Everything else (cross-section, slope, stage,
% turbidity, SSC calibration) is held at its current value.
%
% The single-value estimate n = 0.046 comes from Cowan's (1956) method:
%   n = (nb + n1 + n2 + n3 + n4) m
% with the classes the authors chose (gravel bed; severe irregularity;
% gradual cross-section change; minor obstructions; small vegetation;
% minor meandering). The published value ranges for those classes
% (Arcement & Schneider 1989, USGS WSP 2339, tables 1-2) are sampled here:
%   A  the authors' classes, each component uniform within its range
%      (vegetation capped at 0.005, the maximum for wide channels without
%      vegetation on the bed)
%   B  as A, also allowing the adjacent class where the description is
%      borderline (gravel or cobble bed; moderate or severe irregularity;
%      gradual or occasionally alternating section; negligible or minor
%      obstructions; small vegetation). Adopted by the authors for the load
%      bootstrap; the draws come from manningN.m.
% Because Q = A R^(2/3) S^(1/2) / n, a constant n scales every discharge,
% and every load, by 0.046/n.
%
% n is treated as constant with stage. A depth-dependent n (e.g. Limerinos
% 1970) needs the bed d84, which has not been measured for this reach.
%
% Outputs (results/diagnostics/): manning_n_samples.csv (for bootstrapping), discharge_n_scenarios.csv
%   results/figures/Discharge_n_uncertainty.png

clear; close all

paths = harehope_setup();
nRef = 0.046;
nSamples = 1e5;
rng(1)   % reproducible samples

%% Monte Carlo of Cowan's n

U = @(a, b) a + (b - a) * rand(nSamples, 1);
nA = U(0.028, 0.035) + U(0.011, 0.020) + 0 + U(0.005, 0.015) + U(0.002, 0.005);
nB = manningN(nSamples);   % adopted for the bootstrap
pct = [5 50 95];
fprintf('Cowan n, authors'' classes (A): min %.3f, 5/50/95%% %.3f / %.3f / %.3f, max %.3f\n', ...
    0.046, prctile(nA, pct), 0.075);
fprintf('Cowan n, adjacent classes (B):  min %.3f, 5/50/95%% %.3f / %.3f / %.3f, max %.3f\n', ...
    0.036, prctile(nB, pct), 0.100);
writetable(table(nB(1:1e4), nA(1:1e4), 'VariableNames', {'n_adopted_B', 'n_classesA_reference'}), ...
    fullfile(paths.diagnostics, 'manning_n_samples.csv'));

%% Loads at the reference n = 0.046 (SSC from the site calibration, p03_site_calibration.m)

qc = load(fullfile(paths.intermediate, 'turbidity_qc.mat'));
timsDates = datetime({'10/01/2024', '20/02/2024', '19/03/2024', '04/06/2024', '06/08/2024', '22/10/2024'}, ...
    'InputFormat', 'dd/MM/yyyy');
period = discretize(qc.time, timsDates);
site = load(fullfile(paths.intermediate, 'site_calibration.mat'), 'slope');
calibrations = {'Site calibration', @(t) site.slope * t};
ssc = cellfun(@(f) f(qc.infilled), calibrations(:,2), 'UniformOutput', false);
periodLoads = @(Q) median(cell2mat(cellfun(@(c) accumarray(period(~isnan(period)), ...
    c(~isnan(period)) .* Q(~isnan(period)) * 1.8e-3, [5 1], @(v) sum(v, 'omitnan')), ...
    ssc', 'UniformOutput', false)), 2);   % t per period

[stageGrid, Q_grid] = channelRating(paths.sonde, nRef);
Q0 = interp1(stageGrid, Q_grid, qc.stage);
L0 = periodLoads(Q0);

%% Scenario table

scenarios = {'Single estimate n = 0.046', nRef;
             'A: 5th percentile', prctile(nA, 5);
             'A: median', prctile(nA, 50);
             'A: 95th percentile', prctile(nA, 95);
             'A: maximum', 0.075;
             'B: 5th percentile', prctile(nB, 5);
             'B: median', prctile(nB, 50);
             'B: 95th percentile', prctile(nB, 95)};
nSc = size(scenarios, 1);
stagesOfInterest = [0.1 0.5 1.0 2.0 2.69];
Q0at = interp1(stageGrid, Q_grid, stagesOfInterest);
rows = cell(nSc, 1);
for s = 1:nSc
    f = nRef / scenarios{s, 2};
    rows{s} = [{scenarios{s, 1}, scenarios{s, 2}, f}, num2cell(Q0at * f), num2cell(L0' * f), {sum(L0) * f}];
end
out = cell2table(vertcat(rows{:}), 'VariableNames', [{'Scenario', 'n', 'LoadFactor'}, ...
    compose('Q_at_%.2fm', stagesOfInterest), compose('SSC_load_P%d_t', 1:5), {'SSC_load_total_t'}]);
disp(out)
writetable(out, fullfile(paths.diagnostics, 'discharge_n_scenarios.csv'));

%% Figure

figure('Color', 'w', 'Position', [100 100 1500 650]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile
histogram(nA, 60, 'Normalization', 'pdf', 'FaceColor', [0.2 0.45 0.8], 'EdgeColor', 'none'); hold on
histogram(nB, 60, 'Normalization', 'pdf', 'FaceColor', [0.85 0.5 0.1], 'EdgeColor', 'none', 'FaceAlpha', 0.5)
xline(nRef, 'k-', 'Single estimate 0.046', 'LineWidth', 1.5, 'FontSize', 14)
xlabel('Manning''s n', 'FontSize', 18); ylabel('Probability density', 'FontSize', 18)
legend('A: authors'' Cowan classes', 'B: including adjacent classes', 'Location', 'northeast', 'FontSize', 13)
set(gca, 'FontSize', 16); box on
nexttile
hold on
qA = nRef ./ prctile(nA, [95 5]);
fill([Q_grid * qA(1); flipud(Q_grid * qA(2))], [stageGrid; flipud(stageGrid)], [0.2 0.45 0.8], ...
    'FaceAlpha', 0.3, 'EdgeColor', 'none')
qB = nRef ./ prctile(nB, [95 5]);
plot(Q_grid * qB(1), stageGrid, '--', 'Color', [0.85 0.5 0.1], 'LineWidth', 1.2)
plot(Q_grid * qB(2), stageGrid, '--', 'Color', [0.85 0.5 0.1], 'LineWidth', 1.2, 'HandleVisibility', 'off')
plot(Q_grid, stageGrid, 'k', 'LineWidth', 2)
ylim([0 3.1]); xlim([0 120])
xlabel('Discharge (m^3/s)', 'FontSize', 18); ylabel('Stage (m)', 'FontSize', 18)
legend('A: 5-95%', 'B: 5-95%', 'Single estimate n = 0.046', 'Location', 'southeast', 'FontSize', 13)
set(gca, 'FontSize', 16); grid on; box on
arrayfun(@(a) set(a.Toolbar, 'Visible', 'off'), findall(gcf, 'Type', 'axes'));
exportgraphics(gcf, fullfile(paths.figures, 'Discharge_n_uncertainty.png'), 'Resolution', 200)
