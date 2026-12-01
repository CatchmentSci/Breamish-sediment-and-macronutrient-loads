%% Mid-reach TIMS sediment N and P composition loads (kg/day)
% Converts concentrations measured in the mid-reach (site 2) time-integrated
% sediment sampler into loads for each sampling period and plots them as
% stacked bars.
%
%   load per period (kg) = concentration (mg/kg = ug/g = g/t) x sediment load (t) / 1000
%   load rate (kg/day)   = load per period / period length (days)
%
% Concentrations are the authoritative UKCEH values (Olszewska et al., 2025,
% Harehope Sediment Monitoring report), read from
% "Harehope_Sediment_Monitoring_2024_raw data.xlsx":
%   Raw data - P and N compounds - NO3+NO2 and NH4 (ug N/g d.w.), sequential
%                                  P fractions (ug P/g d.w.)
%   Raw Data - C, N, P, metals   - total N (mass %), total P (mg/kg d.w.)
% UKCEH site numbering: 1 = downstream, 2 = mid-reach, 3 = upstream.
%
% Sediment load per sampling period (tonnes) is the median of the Monte
% Carlo replicates in results/tables/load_bootstrap_periods.csv (run p02_turbidity_qc.m,
% p03_site_calibration.m then p05_load_bootstrap.m first): the quality-controlled
% turbidity record converted to SSC with the site calibration, with
% Manning's n drawn from manningN.m. The *_Total figures show the 5th-95th
% percentile of total N and total P from the same replicates. See
% Turbidity_QC.md and Turbidity_SSC_calibration.md.
%
% Figures go to results/figures and the loads to results/tables.
% Two versions of each figure are produced:
%   *_Composition       - KCl-extractable N species / sequential P fractions only
%   *_Composition_Total - as above plus the remainder of total N (mainly organic)
%                         or total P (not recovered by the fractionation), so
%                         bars reach the total load

clear; close all

paths = harehope_setup();
cehFile = fullfile(paths.tims, 'Harehope_Sediment_Monitoring_2024_raw data.xlsx');
fluxFile = fullfile(paths.tables, 'load_bootstrap_periods.csv');

site = 2;   % mid-reach TIMS
remainderColour = [0.75 0.75 0.75];

%% Sampling schedule
% Each sample covers the period since the previous retrieval (or deployment).

deployDate = datetime('10/01/2024', 'InputFormat', 'dd/MM/yyyy');
sampleDates = datetime({'20/02/2024', '19/03/2024', '04/06/2024', ...
                        '06/08/2024', '22/10/2024'}, 'InputFormat', 'dd/MM/yyyy');

periodDays = days(diff([deployDate sampleDates]))';   % 41 28 77 63 77
dateLabels = cellstr(string(sampleDates, 'dd/MM/yyyy'));
nDates = numel(sampleDates);

%% Sediment load per sampling period (tonnes)

% Median and 5th-95th percentile of the Monte Carlo replicates
sed = readtable(fluxFile, 'TextType', 'char');
sed = sed(1:nDates, :);   % last row is the TIMS total
periodEndLabel = extractAfter(sed.Period, '-');
assert(isequal(periodEndLabel', dateLabels), 'Sediment load periods do not match the sampling dates')
sedimentT = sed.Sediment_t_P50;
sedimentLow = sed.Sediment_t_P5;
sedimentHigh = sed.Sediment_t_P95;

%% UKCEH concentrations

species = siteRows(readcell(cehFile, 'Sheet', 'Raw data - P and N compounds', ...
                            'Range', 'A4:J18'), site, sampleDates);
totals = siteRows(readcell(cehFile, 'Sheet', 'Raw Data - C, N, P, metals', ...
                           'Range', 'A3:F17'), site, sampleDates);

% Nitrogen species (ug N/g). UKCEH report <LOD values as 0 in the raw data
% (Table 3.4 of the report shows these as <LOD).
nitrateConc = toNumber(species(:,3));
ammoniumConc = toNumber(species(:,4));
ammoniumLOD = ammoniumConc == 0;

% Phosphorus fractions (ug P/g), NaN where not analysed
components = {'Labile', 'Reductant soluble', 'Metal adsorbed', ...
              'Organic', 'Apatite', 'Residual'};
P_conc = toNumber(species(:,5:10));

% Totals: N mass % -> ug/g; P already mg/kg (NaN where not analysed)
totalN_conc = toNumber(totals(:,5)) * 1e4;
totalP_conc = toNumber(totals(:,6));

%% Loads (kg/day)

toKgDay = @(conc) conc .* sedimentT / 1000 ./ periodDays;

N_kg_day = toKgDay([nitrateConc ammoniumConc]);
P_kg_day = toKgDay(P_conc);
P_missing = all(isnan(P_kg_day), 2);
% Totals are the Monte Carlo medians, which include the
% analytical uncertainty of the concentrations
totalN_kg_day = sed.TotalN_kg_day_P50;
totalP_kg_day = sed.TotalP_kg_day_P50;
assert(max(abs(totalN_kg_day ./ toKgDay(totalN_conc) - 1)) < 0.1, 'Total N does not match the TIMS concentrations')

% Remainder of each total not captured by the speciation / fractionation.
% Where P was not fractionated the whole of total P is the remainder.
otherN_kg_day = totalN_kg_day - sum(N_kg_day, 2);
unextractedP_kg_day = totalP_kg_day - sum(P_kg_day, 2, 'omitnan');

%% Summary table

loads = table(dateLabels', periodDays, sedimentT, ...
    N_kg_day(:,1), N_kg_day(:,2), otherN_kg_day, totalN_kg_day, ...
    'VariableNames', {'Date', 'PeriodDays', 'Sediment_t', ...
    'NO3_NO2_kg_day', 'NH4_kg_day', 'OtherN_kg_day', 'TotalN_kg_day'});
loads = [loads array2table(P_kg_day, 'VariableNames', ...
    strcat('P_', matlab.lang.makeValidName(components), '_kg_day'))];
loads.UnextractedP_kg_day = unextractedP_kg_day;
loads.TotalP_kg_day = totalP_kg_day;
% Ranges as fractions of the median, from the replicates (they include the
% analytical uncertainty of total N and total P); where P was not analysed,
% the sediment range applies to the sum of the fractions.
sedRange = [sedimentLow sedimentHigh] ./ sedimentT;
N_range = [sed.TotalN_kg_day_P5 sed.TotalN_kg_day_P95] ./ sed.TotalN_kg_day_P50;
P_range = [sed.TotalP_kg_day_P5 sed.TotalP_kg_day_P95] ./ sed.TotalP_kg_day_P50;
P_range(isnan(P_range)) = sedRange(isnan(P_range));
loads.Sediment_low_t = sedimentLow;
loads.Sediment_high_t = sedimentHigh;
loads.TotalN_low_kg_day = totalN_kg_day .* N_range(:,1);
loads.TotalN_high_kg_day = totalN_kg_day .* N_range(:,2);
loads.TotalP_low_kg_day = totalP_kg_day .* P_range(:,1);
loads.TotalP_high_kg_day = totalP_kg_day .* P_range(:,2);
disp(loads)
writetable(loads, fullfile(paths.tables, 'composition_loads_kg_day.csv'));

%% Nitrogen figures

N_names = {'Nitrate/nitrite (NO_3^- + NO_2^-)', 'Ammonium (NH_4^+)'};
N_notes = repmat({''}, nDates, 1);
N_notes(ammoniumLOD) = {'NH_4^+ < LOD'};

% Inorganic-only figure: also print the value of bars too small to see
inorganicN = sum(N_kg_day, 2);
inorganicNotes = N_notes;
for i = find(inorganicN < 0.01 * max(inorganicN))'
    inorganicNotes{i} = {N_notes{i}, sprintf('%.1g', inorganicN(i)), 'kg N d^{-1}'};
end

plotLoads(N_kg_day, N_names, 'KCl-extractable N load (kg N d^{-1})', dateLabels, inorganicNotes, 18);
saveFigure(fullfile(paths.figures, 'Paper_N_kgday_Composition'))

b = plotLoads([N_kg_day otherN_kg_day], [N_names {'Other N (mainly organic)'}], ...
              'N load (kg N d^{-1})', dateLabels, N_notes, 18);
b(end).FaceColor = remainderColour;
addRange(gca, totalN_kg_day, N_range(:,1), N_range(:,2))
saveFigure(fullfile(paths.figures, 'Paper_N_kgday_Composition_Total'))

%% Phosphorus figures

P_notes = repmat({''}, nDates, 1);
P_notes(P_missing) = {'No data'};

plotLoads(P_kg_day, components, 'P load (kg P d^{-1})', dateLabels, P_notes, 16);
saveFigure(fullfile(paths.figures, 'Paper_P_kgday_Composition'))

% Total version: the remainder of total P is split into P not recovered by
% the fractionation and, where the sample was not fractionated, the whole of
% total P (drawn hatched so the two are not confused).
notRecoveredP = unextractedP_kg_day;
notRecoveredP(P_missing) = NaN;
notFractionatedP = nan(nDates, 1);
notFractionatedP(P_missing) = totalP_kg_day(P_missing);

P_notes = repmat({''}, nDates, 1);
P_notes(isnan(totalP_kg_day)) = {{'Sum of', 'fractions', '(TP n/a)'}};

b = plotLoads([P_kg_day notRecoveredP notFractionatedP], ...
              [components {'Not recovered by fractionation', 'Total P (not fractionated)'}], ...
              'P load (kg P d^{-1})', dateLabels, P_notes, 16);
b(end-1).FaceColor = remainderColour;
b(end).FaceColor = [0.92 0.92 0.92];
addRange(gca, sum([P_kg_day notRecoveredP notFractionatedP], 2, 'omitnan'), P_range(:,1), P_range(:,2))
for i = find(~isnan(notFractionatedP))'
    hatchBar(gca, i, 0, notFractionatedP(i), b(end).BarWidth)
end
saveFigure(fullfile(paths.figures, 'Paper_P_kgday_Composition_Total'))

%% Helpers

function rows = siteRows(c, site, sampleDates)
% Rows of a Date/Site/... block for one site, one per sampling date in order.
siteCol = cell2mat(c(:,2));
c = c(siteCol == site, :);
[found, row] = ismember(sampleDates, [c{:,1}]);
assert(all(found), 'Missing site %d sample for one or more dates', site)
rows = c(row, :);
end

function b = plotLoads(Y, names, yLabelText, dateLabels, notes, legendFontSize)
% Stacked bar chart of loads per sampling date, with optional text above bars.
figure('Color', 'w', 'Position', [100 100 1200 600]);
b = bar(Y, 'stacked');

ax = gca;
ax.FontSize = 20;
ax.YGrid = 'on';
ax.XGrid = 'off';
ax.LineWidth = 1.2;

xlabel('Collection date (end of sampling period)', 'FontSize', 22)
ylabel(yLabelText, 'FontSize', 22)
xticks(1:numel(dateLabels))
xticklabels(dateLabels)
xlim([0.3 numel(dateLabels) + 0.7])   % tighter left/right spacing

legend(names, 'Location', 'northeastoutside', 'FontSize', legendFontSize)
box on

barTops = sum(Y, 2, 'omitnan');
yOffset = 0.03 * max(barTops);
for i = find(~cellfun(@isempty, notes))'
    text(i, barTops(i) + yOffset, notes{i}, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 18);
end
ax.YLim(2) = max(ax.YLim(2), 1.15 * max(barTops));   % headroom for labels
end

function addRange(ax, tops, rangeLow, rangeHigh)
% Range bars on the bar totals (sediment-load uncertainty), with headroom.
hold(ax, 'on')
y = tops;
y(abs(rangeHigh - rangeLow) < 0.01) = NaN;   % no visible range: no bar
errorbar(ax, 1:numel(tops), y, y .* (1 - rangeLow), y .* (rangeHigh - 1), 'k', ...
    'LineStyle', 'none', 'LineWidth', 1.5, 'CapSize', 12, 'DisplayName', ['Total: 5th ' char(8211) ' 95th percentile']);
ax.YLim(2) = max(ax.YLim(2), 1.1 * max(tops .* rangeHigh));
% lift bar labels clear of the range bars
for txt = findobj(ax, 'Type', 'text')'
    i = round(txt.Position(1));
    txt.Position(2) = max(txt.Position(2), tops(i) * rangeHigh(i) + 0.03 * max(tops));
end
end

function hatchBar(ax, x, yBottom, yTop, barWidth)
% Diagonal (45 degree on screen) hatching over the bar centred at x.
% Call after the axis limits are final.
pos = getpixelposition(ax);
yPerX = diff(ax.YLim) / diff(ax.XLim) * pos(3) / pos(4);
xLeft = x - barWidth/2;
xRight = x + barWidth/2;
dx = (yTop - yBottom) / yPerX;   % x extent of one full-height hatch line
for x0 = xLeft - dx : barWidth/8 : xRight
    % Clip the segment from (x0, yBottom) to (x0 + dx, yTop) to the bar
    t = [max(0, (xLeft - x0) / dx), min(1, (xRight - x0) / dx)];
    if t(1) >= t(2), continue, end
    line(ax, x0 + t * dx, yBottom + t * (yTop - yBottom), ...
        'Color', [0.35 0.35 0.35], 'LineWidth', 1, 'HandleVisibility', 'off');
end
end

function saveFigure(fileStem)
savefig([fileStem '.fig'])
exportgraphics(gcf, [fileStem '.png'], 'Resolution', 300)
end

function x = toNumber(c)
% Numeric cells as doubles; text such as 'NA' or '<LOD' becomes NaN.
x = nan(size(c));
isNum = cellfun(@isnumeric, c);
x(isNum) = cell2mat(c(isNum));
end
