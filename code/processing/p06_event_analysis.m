%% Storm events and discharge-turbidity hysteresis
% Selects storm events and classifies their hysteresis loops with fixed
% rules, applied to the whole record (31 Jan 2024 - 31 May 2025):
%
% Events  detectEvents.m on discharge, with its 1 m3/s thresholds applied at
%         the adopted median n (manningNMedian.m, about 0.068), the n at which
%         discharge is reported (a constant n does not change event timing
%         or hysteresis indices, only which storms pass the thresholds),
%         including the discharge modelled for stage gaps in the TIMS
%         deployment (p01_stage_infill.m), so that storms in those gaps are
%         counted and given loads. Events with any modelled discharge are not
%         classified; the section "Test: can modelled discharge stand in"
%         below measures how well classes and HImid survive on modelled
%         discharge (results/diagnostics/modelled_discharge_test.csv).
%         Each event is also checked against the
%         Weetwood Bridge gauge (lagged downstreamLag); events with no
%         downstream rise are kept but flagged.
% Data    an event is not classified if its rise was not observed, its
%         falling limb never returns to Qmid, turbidity is missing at
%         Qmid, it contains any reading removed as fouling or malfunction, or
%         more than maxPoorPct of its readings have no usable turbidity
%         (removed below the floor, censored, or missing after gaps of up to
%         3 h are interpolated; hourly logging and single spikes therefore do
%         not count). The 3 h limit bridges, for example, the rising limb of
%         the 9 October 2024 storm, where the EA telemetry of this sonde
%         shows smooth readings missing from the delivered file. Nor is an
%         event classified if its turbidity is not seen at the EA sonde
%         about 5 km downstream: summed over the event, upstream turbidity
%         more than maxUpDown (2x) the downstream sonde's (lagged 1 h; the
%         test applies where the downstream sonde covers at least half of
%         the event). Classified storms are 0.55-1.40.
%         Events with more than maxPoorPct suspect readings are classified
%         but marked.
% HImid   Lawler et al. (2006): turbidity on the rising (T_RL) and falling
%         (T_FL) limbs at Qmid = Qstart + (Qpeak - Qstart)/2;
%         HImid = T_RL/T_FL - 1 if T_RL > T_FL, else 1 - T_FL/T_RL.
% Loop    Lloyd et al. (2016)-type index: discharge and turbidity normalised
%         to 0-1 within the event; HI_k = T_rising - T_falling at each
%         discharge level k = 0.3, 0.4, ... 0.9 of the rise (the falling
%         limb is followed to 0.25 of the rise). HImean is their mean.
% Class   Non-discernible: turbidity varies by < minTurbRise NTU within the
%         event, or every |HI_k| < hiTol. Clockwise: every HI_k >= -hiTol and HImean > 0.
%         Anticlockwise: every HI_k <= hiTol and HImean < 0. Otherwise
%         figure-of-eight, clockwise or anticlockwise by the sign of HImean.
% Loads   event sediment loads from p05_load_bootstrap.m (site calibration,
%         Manning's n and QC uncertainty; median and 5th-95th percentile).
%
% Run p05_load_bootstrap.m first.
% Storms that fall in stage gaps outside the TIMS deployment (not infilled)
% are listed from the Weetwood gauge record.
%
% Table 5 lists the selected storms (p05_load_bootstrap.m) that are rule-based
% events, numbered in date order, with the dates, indices and loads of the
% matching event. Two selected storms (18 Feb 2024, 23 Mar 2025) do not pass
% the event rules and are omitted.
%
% Antecedent  HImid of the classified events against the time since the
%         previous flow peak in a continuous discharge record, and other
%         measures of antecedent flow (section "Antecedent conditions").
%
% Outputs: results/diagnostics/events_rule_based.csv, results/diagnostics/storms_in_unfilled_gaps.csv,
%   results/diagnostics/modelled_discharge_test.csv, results/diagnostics/event_antecedent.csv,
%   results/tables/table4_hysteresis_classes.csv, results/tables/table5_events.csv,
%   results/tables/tableS1_antecedent_hysteresis.csv, results/figures/Event_hysteresis.png

clear; close all

paths = harehope_setup();
nRef = 0.046;
minTurbRise = 5;      % NTU, about twice base-flow turbidity (2-4 NTU)
hiTol = 0.1;          % normalised turbidity
maxPoorPct = 10;      % %
levels = 0.3:0.1:0.9;
pct = [5 50 95];
downstreamLag = hours(10.5);   % sonde -> Weetwood Bridge (p09_gauge_comparison.m)
minDownstreamRise = 0.1;       % m3/s

%% Data and events

qc = load(fullfile(paths.intermediate, 'turbidity_qc.mat'));
time = qc.time;
[stageGrid, Q_grid] = channelRating(paths.sonde, nRef);
Q = interp1(stageGrid, Q_grid, qc.stage);   % measured, and modelled for gaps in the deployment
ev = detectEvents(time, Q, struct('qScale', nRef / manningNMedian()));   % thresholds at the median n
draws = load(fullfile(paths.intermediate, 'load_bootstrap_draws.mat'), 'objEvents', 'objEventLoad', 'eventLoad', 'n', 'table5');
assert(isequal(draws.objEvents.Start, ev.Start), 'Events differ from p05_load_bootstrap.m: rerun it')
nEv = height(ev);

% turbidity for loops: QC-screened, short gaps (<= 3 h) interpolated
T = fillmissing(qc.screened, 'linear', 'MaxGap', hours(3), 'SamplePoints', time);
poor = ismember(qc.flag, [4 7]) | isnan(T);   % below floor, censored, or still missing
fouling = ismember(qc.flag, [5 6]);
maxUpDown = qc.opt.maxUpDown;

%% Hysteresis per event

[HImid, HImean, Trl, Tfl, Qmid, Tstart, Tpeak, Tlow, poorPct, suspectPct, upDown] = deal(nan(nEv, 1));
[cls, quality] = deal(strings(nEv, 1));
HIk = nan(nEv, numel(levels));
for j = 1:nEv
    r = ev.StartIdx(j):ev.EndIdx(j);
    poorPct(j) = 100 * mean(poor(r));
    suspectPct(j) = 100 * mean(qc.flag(r) == 2);
    both = ~isnan(T(r)) & ~isnan(qc.downstream(r));
    if mean(~isnan(qc.downstream(r))) >= 0.5
        upDown(j) = sum(T(r(both))) / sum(max(qc.downstream(r(both)), 0.5));
    end
    notSeen = upDown(j) > maxUpDown;
    q = Q(r); t = T(r); k = ev.PeakIdx(j) - ev.StartIdx(j) + 1;
    Tstart(j) = t(1); Tpeak(j) = max(t); Tlow(j) = min(t);
    [HImid(j), HImean(j), HIk(j, :), Trl(j), Tfl(j), Qmid(j), reachedRise, reachedFall, loopClass] = ...
        loopIndices(q, t, k, levels, minTurbRise, hiTol);

    modelledQ = any(qc.stageModelled(r));
    if modelledQ || ~ev.RiseObserved(j) || isnan(Tfl(j)) || isnan(Trl(j)) || any(fouling(r)) || poorPct(j) > maxPoorPct || notSeen
        quality(j) = "not classified";
        if modelledQ
            quality(j) = quality(j) + ": discharge modelled (stage gap)";
            if mean(isnan(qc.screened(r))) > 0.5, quality(j) = quality(j) + ", no turbidity"; end
            [HImid(j), HImean(j), Trl(j), Tfl(j)] = deal(NaN);
        elseif ~ev.RiseObserved(j), quality(j) = quality(j) + ": rise not observed";
        elseif any(fouling(r)), quality(j) = quality(j) + ": sensor fouling or malfunction";
        elseif notSeen, quality(j) = quality(j) + sprintf(": turbidity %.1fx the downstream sonde", upDown(j));
        elseif poorPct(j) > maxPoorPct, quality(j) = quality(j) + sprintf(": %.0f%% of turbidity removed or missing", poorPct(j));
        elseif ~(reachedRise && reachedFall), quality(j) = quality(j) + ": falling limb does not reach Qmid";
        else, quality(j) = quality(j) + ": turbidity missing at Qmid";
        end
        cls(j) = "Not classified";
        continue
    end
    quality(j) = "good";
    if suspectPct(j) > maxPoorPct, quality(j) = sprintf("suspect turbidity (%.0f%%)", suspectPct(j)); end
    cls(j) = loopClass;
end

%% Test: can modelled discharge stand in for measured discharge?
% Events with any modelled discharge are not classified. The test: every
% classified event (measured stage throughout) is classified again with the
% out-of-month predictions of the gap model (p01_stage_infill.m, Qcv: each
% month predicted by a model fitted without it), over the same window and
% with the model's own peak. Class agreement and HImid agreement measure how
% far a classification on modelled discharge could be trusted.

fill = load(fullfile(paths.intermediate, 'stage_infill.mat'), 'time', 'Qcv');
[found, loc] = ismember(time, fill.time);
Qcv = nan(size(time));
Qcv(found) = fill.Qcv(loc(found));
tested = find(cls ~= "Not classified");
[clsCv, HImidCv] = deal(strings(numel(tested), 1), nan(numel(tested), 1));
for i = 1:numel(tested)
    j = tested(i);
    r = ev.StartIdx(j):ev.EndIdx(j);
    q = Qcv(r);
    if any(isnan(q)), clsCv(i) = "no model"; continue, end
    [~, k] = max(q);
    if k == 1 || k == numel(q), clsCv(i) = "no model peak"; continue, end
    [HImidCv(i), ~, ~, ~, ~, ~, ~, ~, clsCv(i)] = loopIndices(q, T(r), k, levels, minTurbRise, hiTol);
end
cmp = ~startsWith(clsCv, "no");
sameClass = clsCv(cmp) == cls(tested(cmp));
okHI = cmp & ~isnan(HImidCv) & ~isnan(HImid(tested));
hiMeas = HImid(tested(okHI)); hiMod = HImidCv(okHI);
fprintf(['Modelled-discharge test, %d classified events: same class %d of %d (%.0f%%); HImid r = %.2f ' ...
    '(Spearman %.2f), same sign %.0f%%, median |difference| %.2f\n'], numel(tested), sum(sameClass), sum(cmp), ...
    100 * mean(sameClass), corr(hiMeas, hiMod), corr(hiMeas, hiMod, 'Type', 'Spearman'), ...
    100 * mean(sign(hiMeas) == sign(hiMod)), median(abs(hiMeas - hiMod)));
modelTest = table(tested, ev.Peak(tested), cls(tested), clsCv, round(HImid(tested), 2), round(HImidCv, 2), ...
    'VariableNames', {'Event', 'Peak', 'Class_measured', 'Class_modelled', 'HImid_measured', 'HImid_modelled'});
writetable(modelTest, fullfile(paths.diagnostics, 'modelled_discharge_test.csv'));

%% Downstream check: does Weetwood Bridge respond?

g = readtable(fullfile(paths.ea, 'Weetwood_flow_15min_2023-2025.csv'), 'TextType', 'string');
gTime = datetime(g.DateTime_UTC, 'InputFormat', "yyyy-MM-dd'T'HH:mm:ss");
W = interp1(gTime, g.Flow_m3s, time + downstreamLag);
downstreamRise = nan(nEv, 1);
modelledPct = zeros(nEv, 1);
for j = 1:nEv
    r = ev.StartIdx(j):ev.EndIdx(j);
    modelledPct(j) = 100 * mean(qc.stageModelled(r));
    w = W(r);
    if mean(~isnan(w)) > 0.8
        [wMax, kMax] = max(w);
        downstreamRise(j) = wMax - min(w(1:kMax));
    end
end
noResponse = downstreamRise < minDownstreamRise;
fprintf('Events with no downstream rise (< %.1f m3/s at Weetwood): %s\n', minDownstreamRise, ...
    strjoin(string(ev.Peak(noResponse), 'dd MMM yyyy'), ', '));

%% Event table with loads and discharge at the adopted n

nFactor = nRef ./ prctile(draws.n, [50 95 5]);   % median, low, high
L = prctile(draws.objEventLoad, pct)';
timsEnd = datetime(2024, 10, 22);
inTims = ev.Peak >= datetime(2024, 1, 10) & ev.Peak < timsEnd;
events = table((1:nEv)', ev.Start, ev.Peak, ev.End, inTims, round(ev.Qstart * nFactor(1), 2), ...
    round(ev.Qpeak * nFactor(1), 1), round(ev.Qpeak * nFactor(2), 1), round(ev.Qpeak * nFactor(3), 1), ...
    round(qc.stage(ev.PeakIdx), 2), round(Tstart, 1), round(Tpeak, 1), round(Trl, 1), round(Tfl, 1), ...
    round(HImid, 2), round(HImean, 2), cls, quality, round(poorPct, 1), round(L(:, 2), 3), round(L(:, 1), 3), round(L(:, 3), 3), ...
    'VariableNames', {'Event', 'Start', 'Peak', 'End', 'InTIMS', 'Qstart_m3s', 'Qpeak_m3s', 'Qpeak_P5', 'Qpeak_P95', ...
    'PeakStage_m', 'Tstart_NTU', 'Tmax_NTU', 'T_RL_NTU', 'T_FL_NTU', 'HImid', 'HImean', 'Class', 'DataQuality', ...
    'PoorTurbidity_pct', 'Load_t_P50', 'Load_t_P5', 'Load_t_P95'});
events.ModelledDischarge_pct = round(modelledPct, 1);
events.WeetwoodRise_m3s = round(downstreamRise, 2);
events.DownstreamResponse = ~noResponse;
events.UpDownTurbidity = round(upDown, 2);

% match the selected storms (peak within the storm's start-end days)
t5 = draws.table5;
d5s = datetime(t5(:,2), 'InputFormat', 'dd/MM/yy');
d5e = datetime(t5(:,3), 'InputFormat', 'dd/MM/yy') + days(1);
stormRow = nan(nEv, 1);
for i = 1:size(t5, 1)
    k = find(ev.Peak >= d5s(i) & ev.Peak < d5e(i), 1);
    if ~isempty(k), stormRow(k) = t5{i, 1}; end
end
events.SelectedStorm = stormRow;
writetable(events, fullfile(paths.diagnostics, 'events_rule_based.csv'));
disp(events(:, {'Event', 'Peak', 'Qpeak_m3s', 'Tmax_NTU', 'HImid', 'HImean', 'Class', 'DataQuality', 'Load_t_P50', 'SelectedStorm'}))

%% Table 4: classes, counts and mean load

classes = ["Clockwise", "Anticlockwise", "Clockwise F8", "Anticlockwise F8", "Non-discernible", "Not classified"];
nC = numel(classes);
[cnt, cntTims, medianLoad, share] = deal(zeros(nC, 1));
meanLoad = nan(nC, 3);
allLoad = sum(draws.objEventLoad, 2);
for c = 1:nC
    k = cls == classes(c);
    cnt(c) = sum(k);
    cntTims(c) = sum(k & inTims);
    if any(k)
        meanLoad(c, :) = prctile(mean(draws.objEventLoad(:, k), 2), pct);
        medianLoad(c) = median(events.Load_t_P50(k));
        share(c) = 100 * median(sum(draws.objEventLoad(:, k), 2) ./ allLoad);
    else
        medianLoad(c) = NaN;
    end
end
table3 = table(classes', cnt, cntTims, round(meanLoad(:, 2), 1), round(meanLoad(:, 1), 1), round(meanLoad(:, 3), 1), ...
    round(medianLoad, 1), round(share, 1), 'VariableNames', {'Class', 'Events', 'EventsInTIMS', ...
    'MeanLoad_t_P50', 'MeanLoad_t_P5', 'MeanLoad_t_P95', 'MedianEventLoad_t', 'ShareOfEventLoad_pct'});
disp(table3)
writetable(table3, fullfile(paths.tables, 'table4_hysteresis_classes.csv'));

%% Table 5: hysteresis and loads of the selected storms that are rule-based events

idx = arrayfun(@(e) find(stormRow == e, 1), cell2mat(t5(:,1)), 'UniformOutput', false);
idx = cellfun(@(x) ifEmpty(x), idx);
idx = idx(~isnan(idx));   % storms that pass the event rules
n5 = numel(idx);
pick = @(v) arrayfun(@(i) pickOne(v, i), idx);
evStart = ev.Start(idx); evEnd = ev.End(idx);
evStart.Format = 'dd/MM/yy HH:mm'; evEnd.Format = 'dd/MM/yy HH:mm';
L5 = [pick(events.Load_t_P5) pick(events.Load_t_P50) pick(events.Load_t_P95)];
table5 = table((1:n5)', evStart, evEnd, idx, ...
    pick(events.Qstart_m3s), pick(events.Qpeak_m3s), round(pick(events.Qstart_m3s) + (pick(events.Qpeak_m3s) - pick(events.Qstart_m3s)) / 2, 2), ...
    pick(events.T_RL_NTU), pick(events.T_FL_NTU), pick(events.HImid), pick(events.HImean), ...
    arrayfun(@(i) pickStr(events.Class, i), idx), round(L5(:, 2), 3), round(L5(:, 1), 3), round(L5(:, 3), 3), ...
    'VariableNames', {'Table5Event', 'Start', 'End', 'RuleBasedEvent', ...
    'Qmin_m3s', 'Qmax_m3s', 'Qmid_m3s', 'T_RL_NTU', 'T_FL_NTU', 'HImid', 'HImean', 'Class', ...
    'Load_t_P50', 'Load_t_P5', 'Load_t_P95'});
disp(table5)
writetable(table5, fullfile(paths.tables, 'table5_events.csv'));

%% Storms in stage gaps that were not infilled (outside the TIMS deployment)

[wPeak, wIdx] = findpeaks(W, 'MinPeakProminence', 1, 'MinPeakDistance', 48);
inGap = arrayfun(@(i) mean(isnan(Q(max(1, i - 24):min(numel(Q), i + 24)))) > 0.5, wIdx);
gapStorms = table(time(wIdx(inGap)), round(wPeak(inGap), 1), 'VariableNames', {'TimeAtSonde_est', 'WeetwoodPeak_m3s'});
disp(gapStorms)
writetable(gapStorms, fullfile(paths.diagnostics, 'storms_in_unfilled_gaps.csv'));

%% Storms that carry the sediment

big = events(events.Load_t_P50 >= 10, :);
big = sortrows(big, 'Load_t_P50', 'descend');
fprintf('\nEvents with median load >= 10 t: %d, carrying %.0f%% of all event load\n', height(big), ...
    100 * sum(big.Load_t_P50) / sum(events.Load_t_P50));
disp(big(:, {'Event', 'Peak', 'Qpeak_m3s', 'Class', 'DataQuality', 'Load_t_P50', 'SelectedStorm'}))

%% Antecedent conditions and hysteresis strength
% Does HImid of the classified events depend on the flow that preceded them?
% Antecedent flow is taken from a continuous record: discharge as above
% (measured, and modelled for gaps in the deployment), with the remaining
% stage gaps filled by the same donor-gauge model (p01_stage_infill.m,
% Qmodel), at the median n. The primary measure is the time from the
% previous flow peak to the event start, a flow peak being any local maximum
% with prominence >= antecedentProminence (0.5 m3/s, half the event
% threshold), so rises too small to be events, and storms in unfilled stage
% gaps, count. Alternatives test sensitivity to that definition. Spearman
% correlation, two-sided p from nPerm permutations of HImid.
% Outputs: results/diagnostics/event_antecedent.csv (per event),
%   results/tables/tableS1_antecedent_hysteresis.csv (correlations).

antecedentProminence = 0.5;   % m3/s at the median n
nPerm = 20000;
qMed = nRef / manningNMedian();                 % reference n -> median n
infill = load(fullfile(paths.intermediate, 'stage_infill.mat'), 'time', 'Qmodel');
[found, loc] = ismember(time, infill.time);
Qgap = nan(size(time));
Qgap(found) = infill.Qmodel(loc(found));
Qa = Q;
Qa(isnan(Qa)) = Qgap(isnan(Qa));
Qa = Qa * qMed;
fprintf('\nAntecedent flow: %.1f%% of the record from the donor-gauge model, %d readings missing\n', ...
    100 * mean(isnan(Q) | qc.stageModelled), sum(isnan(Qa)));

ca = find(cls ~= "Not classified");
nA = numel(ca);
startIdx = ev.StartIdx(ca);
qPeakA = ev.Qpeak(ca) * qMed;

% {column name, description, values}
defs = cell(0, 3);
for prom = [antecedentProminence 0.25 1]
    [~, pk] = findpeaks(Qa, 'MinPeakProminence', prom);
    isPk = false(size(Qa)); isPk(pk) = true;
    defs(end + 1, :) = {sprintf('DaysSincePeak_prom%g', prom), ...
        sprintf('Time since previous flow peak, prominence >= %g m3/s (d)', prom), ...
        daysSinceLast(time, startIdx, repmat({isPk}, nA, 1))}; %#ok<SAGROW>
end
for f = [0.5 1]
    defs(end + 1, :) = {sprintf('DaysSinceQ_%gxPeak', f), sprintf('Time since Q last >= %g x event peak (d)', f), ...
        daysSinceLast(time, startIdx, arrayfun(@(j) Qa >= f * qPeakA(j), (1:nA)', 'UniformOutput', false))}; %#ok<SAGROW>
end
for e = [10 5]
    thr = prctile(Qa, 100 - e);
    defs(end + 1, :) = {sprintf('DaysSinceQ%d', e), sprintf('Time since Q last >= Q%d (%.1f m3/s) (d)', e, thr), ...
        daysSinceLast(time, startIdx, repmat({Qa >= thr}, nA, 1))}; %#ok<SAGROW>
end
for d = [3 7 14]
    w = round(d * 48);
    defs(end + 1, :) = {sprintf('MeanQ_prev%dd', d), sprintf('Mean Q over previous %d d (m3/s)', d), ...
        arrayfun(@(s) mean(Qa(max(1, s - w):s - 1), 'omitnan'), startIdx)}; %#ok<SAGROW>
end
isEnd = false(size(Qa)); isEnd(ev.EndIdx) = true;
defs(end + 1, :) = {'DaysSincePrevEventEnd', 'Time since end of previous detected event (d)', ...
    daysSinceLast(time, startIdx, repmat({isEnd}, nA, 1))};
defs(end + 1, :) = {'Qstart', 'Discharge at event start, Qstart (m3/s)', ev.Qstart(ca) * qMed};
defs(end + 1, :) = {'Qpeak', 'Peak discharge, Qpeak (m3/s)', qPeakA};
defs(end + 1, :) = {'Load_t_P50', 'Event sediment load, median (t)', events.Load_t_P50(ca)};

hA = HImid(ca);
rng(1)
nD = size(defs, 1);
[nUsed, vMin, vMed, vMax, rho, pPerm] = deal(nan(nD, 1));
for i = 1:nD
    v = defs{i, 3}; ok = ~isnan(v) & ~isnan(hA);
    nUsed(i) = sum(ok);
    vMin(i) = min(v(ok)); vMed(i) = median(v(ok)); vMax(i) = max(v(ok));
    [rho(i), pPerm(i)] = spearmanPerm(v(ok), hA(ok), nPerm);
end
tableS1 = table(defs(:, 2), nUsed, round(vMin, 2), round(vMed, 2), round(vMax, 2), round(rho, 2), round(pPerm, 4), ...
    'VariableNames', {'Measure', 'N', 'Min', 'Median', 'Max', 'SpearmanRho', 'P_permutation'});
disp(tableS1)
writetable(tableS1, fullfile(paths.tables, 'tableS1_antecedent_hysteresis.csv'));

gap = defs{1, 3};
early = gap < 7;
mon = month(ev.Start(ca));
winter = mon >= 10 | mon <= 3;
fprintf(['Primary interval %.2f-%.2f d (median %.2f). Median HImid %.2f within 7 d of a flow peak (n = %d), ' ...
    '%.2f after longer intervals (n = %d)\n'], min(gap), max(gap), median(gap), median(hA(early)), sum(early), ...
    median(hA(~early)), sum(~early));
fprintf('Median HImid %.2f October-March (n = %d), %.2f April-September (n = %d)\n', ...
    median(hA(winter)), sum(winter), median(hA(~winter)), sum(~winter));
[~, pkAll] = findpeaks(Qa, 'MinPeakProminence', antecedentProminence);
inEvent = arrayfun(@(p) any(ev.StartIdx <= p & p <= ev.EndIdx), pkAll);
fprintf('Flow peaks with prominence >= %g m3/s: %d, of which %d lie within a detected event\n', ...
    antecedentProminence, numel(pkAll), sum(inEvent));
antecedent = table(ca, ev.Start(ca), round(hA, 2), cls(ca), 'VariableNames', {'Event', 'Start', 'HImid', 'Class'});
for i = 1:nD
    antecedent.(defs{i, 1}) = round(defs{i, 3}, 3);
end
writetable(antecedent, fullfile(paths.diagnostics, 'event_antecedent.csv'));

%% Figure: loops of the largest classified events, and HImean against size

classified = cls ~= "Not classified";
[~, order] = sort(events.Load_t_P50 .* classified, 'descend');
show = order(1:min(9, sum(classified)));
figure('Color', 'w', 'Position', [50 50 1700 1000]);
tl = tiledlayout(3, 4, 'TileSpacing', 'compact');
for i = 1:numel(show)
    j = show(i);
    r = ev.StartIdx(j):ev.EndIdx(j);
    nexttile
    scatter(Q(r) * nFactor(1), T(r), 18, 1:numel(r), 'filled'); hold on
    plot(Q(r) * nFactor(1), T(r), '-', 'Color', [0.7 0.7 0.7])
    colormap(parula)
    title(sprintf('%s: %s', string(ev.Peak(j), 'dd MMM yyyy'), cls(j)), 'FontSize', 11, 'FontWeight', 'normal')
    xlabel('Q (m^3/s, n = median)'); ylabel('Turbidity (FNU)'); grid on; box on
end
nexttile([1 4 - mod(numel(show), 4) + (mod(numel(show), 4) == 0) * 0])
colours = containers.Map(cellstr(classes), {[0 0.45 0.74], [0.85 0.33 0.1], [0.3 0.75 0.93], [0.93 0.69 0.13], [0.5 0.5 0.5], [0.8 0.8 0.8]});
hold on
for c = 1:nC - 1
    k = cls == classes(c);
    if any(k)
        scatter(events.Qpeak_m3s(k), events.HImean(k), 30 + 8 * sqrt(events.Load_t_P50(k)), colours(char(classes(c))), 'filled', ...
            'MarkerEdgeColor', 'k', 'DisplayName', sprintf('%s (%d)', classes(c), sum(k)));
    end
end
yline(0, 'k:', 'HandleVisibility', 'off')
set(gca, 'XScale', 'log'); grid on; box on
xlabel('Peak discharge (m^3/s, n = median)'); ylabel('HImean (normalised)')
legend('Location', 'eastoutside', 'FontSize', 10)
title('All classified events (marker size: sediment load)', 'FontWeight', 'normal')
arrayfun(@(a) set(a.Toolbar, 'Visible', 'off'), findall(gcf, 'Type', 'axes'));
exportgraphics(gcf, fullfile(paths.figures, 'Event_hysteresis.png'), 'Resolution', 200)

%% Helpers

function [HImid, HImean, HIk, Trl, Tfl, Qmid, reachedRise, reachedFall, cls] = loopIndices(q, t, k, levels, minTurbRise, hiTol)
% HImid, the HI_k loop index and the class of one event; k is the peak index in q.
Qmid = q(1) + 0.5 * (q(k) - q(1));
[Trl, reachedRise] = crossing(q(1:k), t(1:k), Qmid);
[Tfl, reachedFall] = crossing(q(k:end), t(k:end), Qmid);
if Trl > Tfl, HImid = Trl / Tfl - 1; else, HImid = 1 - Tfl / Trl; end
qn = (q - q(1)) / (q(k) - q(1));
tn = (t - min(t)) / (max(t) - min(t));
HIk = nan(1, numel(levels));
for m = 1:numel(levels)
    HIk(m) = crossing(qn(1:k), tn(1:k), levels(m)) - crossing(qn(k:end), tn(k:end), levels(m));
end
HImean = mean(HIk, 'omitnan');
h = HIk(~isnan(HIk));
if max(t) - min(t) < minTurbRise || all(abs(h) < hiTol)
    cls = "Non-discernible";
elseif all(h >= -hiTol) && HImean > 0
    cls = "Clockwise";
elseif all(h <= hiTol) && HImean < 0
    cls = "Anticlockwise";
elseif HImean >= 0
    cls = "Clockwise F8";
else
    cls = "Anticlockwise F8";
end
end

function [v, reached] = crossing(q, t, level)
% Turbidity where discharge first crosses level (linear in discharge);
% q runs from the start to the peak (rising) or from the peak on (falling).
% reached is true if discharge crosses the level, even where turbidity is
% missing there (v NaN).
v = NaN;
reached = false;
if numel(q) < 2, return, end
rising = q(end) >= q(1);
for i = 1:numel(q) - 1
    a = q(i); b = q(i+1);
    if (rising && a <= level && b >= level) || (~rising && a >= level && b <= level)
        reached = true;
        if any(isnan([t(i) t(i+1)])), return, end
        if b == a, v = t(i); else, v = t(i) + (level - a) / (b - a) * (t(i+1) - t(i)); end
        return
    end
end
end

function d = daysSinceLast(time, startIdx, masks)
% Days from the last true element of masks{j} before startIdx(j) to
% time(startIdx(j)); NaN if there is none.
d = nan(numel(startIdx), 1);
for j = 1:numel(startIdx)
    i = find(masks{j}(1:startIdx(j) - 1), 1, 'last');
    if ~isempty(i), d(j) = days(time(startIdx(j)) - time(i)); end
end
end

function [rho, p] = spearmanPerm(x, y, nPerm)
% Spearman correlation with a two-sided permutation p-value.
rho = corr(x(:), y(:), 'Type', 'Spearman');
rx = tiedrank(x(:)); ry = tiedrank(y(:));
rx = rx - mean(rx); ry = ry - mean(ry);
ny = numel(ry);
[~, perm] = sort(rand(ny, nPerm));   % each column a random permutation
r = (rx' * ry(perm)) ./ (norm(rx) * norm(ry));
p = (sum(abs(r) >= abs(rho) - 1e-12) + 1) / (nPerm + 1);
end

function i = ifEmpty(x)
if isempty(x), i = NaN; else, i = x; end
end

function v = pickOne(col, i)
if isnan(i), v = NaN; else, v = col(i); end
end

function s = pickStr(col, i)
if isnan(i), s = ""; else, s = col(i); end
end
