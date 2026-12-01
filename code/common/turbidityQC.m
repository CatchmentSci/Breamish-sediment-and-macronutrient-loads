function [flag, windows, expected, interpolated, opt, expectedMean] = turbidityQC(time, stage, turbidity, opt)
% Flag every 30-min turbidity reading of the upstream sonde.
%
%   [flag, windows, expected, interpolated, opt, expectedMean] = turbidityQC(time, stage, turbidity, opt)
%
% opt is optional; missing fields take the defaults below. flag codes:
%   Retained                       Removed                       No reading
%   0 Good                         3 Spike                       7 Censored (> 2000 NTU
%   1 Low stage (information)      4 Below floor                   deleted by earlier QC)
%   2 Suspect (kept; loads are     5 Fouling / obstruction       8 Missing
%     also given without them)     6 Low-reading malfunction
% interpolated marks readings that are exact midpoints of their neighbours:
% from August 2024 to March 2025 the logger mostly recorded hourly and the
% delivered 30-min values in between are interpolated. Spike and erratic
% tests use measured readings only.
%
% Tests
%   Censored   missing runs next to a reading > censorNeighbourNTU
%   Spike      Hampel-type test on measured readings, applied in storms too:
%              reading > (1 + spikeRatio) x 5-point median, > spikeNTU above
%              it, and > hampelK scaled MADs above it. Interpolated readings
%              next to a spike are removed with it.
%   Floor      reading < floorNTU. Nowhere else in three years of record
%              (2022-25, including three low-flow summers) does turbidity
%              fall below 0.5 NTU (minimum 0.62 NTU). Readings below
%              episodeNTU within episodeHours of a sub-floor reading belong to
%              the same malfunction and are removed too.
%   Anomaly    the 12-h moving median of log10(turbidity) departs from the
%              stage-turbidity rating by more than anomalyLog (10x) for at
%              least minAnomalyHours. High windows outside storm responses
%              (stage riseThreshold above its 6-h minimum, and the 6 h after)
%              are fouling candidates; low windows are malfunction
%              candidates. Windows closer than mergeHours merge.
%   Erratic    6-h moving median of roughness, |measured reading - its
%              5-point median| / max(median, 1 NTU), above erraticThreshold.
%              Roughness is near zero on smooth storm rises and recessions
%              (clean storm medians 0.003-0.08) and high when readings jump
%              up and down. Used to corroborate candidates and refine onsets.
% Window extent: a fouling window is extended back over contiguous erratic
% readings (but not into a storm response, where turbidity is naturally
% variable), and forward while readings stay erratic or more than anomalyLog
% above the rating, bridging up to bridgeReadings missing readings (a fouled
% sensor stays fouled until it reads normally again). Windows closer than
% mergeHours after extension are one episode.
% A candidate window is removed only when an independent line of evidence
% corroborates it:
%   fouling      erratic for >= erraticFraction of the window (true of no
%                clean 24-h block at stage >= 0.05 m), OR it ends in
%                an abrupt step (6-h median falls by stepRatio at a stage
%                change < 2 cm, from 3 h before to 24 h after the end), OR it
%                contains readings >= saturationNTU at stage < 0.5 m or
%                censored readings
%   malfunction  >= floorFraction of its readings are below the floor
% Uncorroborated candidates are Suspect. Two further patterns are Suspect:
%   sustained    48-h median more than suspectRatio (3x) above the rating for
%                at least suspectHours (72 h); nowhere in the record outside
%                October 2024 does this happen
%   plateau      >= plateauHours of readings > 10x the rating that end in a
%                drop of more than stepRatio between consecutive measured
%                readings at a stage change < 5 cm
% A Suspect window within mergeHours of removed fouling is part of the same
% episode and is removed with it.
% Downstream sonde: opt.downstream (one per reading, already lagged to the
% upstream sonde) adjudicates the remaining high Suspect windows. Where it
% covers at least downstreamCoverage of the window and the window's median
% is more than maxUpDown (2x) the downstream median, the window is removed
% as an obstruction. In clean periods upstream/downstream is 0.79 (IQR
% 0.53-1.00), and over every classified storm outside October 2024 it is
% at most 1.40. The same test is applied to the afterGapHours (6 h) of
% readings after every gap of at least minGapHours (24 h) in the turbidity
% record, when the sensor may still be settling after redeployment (on
% 5 April 2024 it read 800 NTU at constant stage while the downstream sonde
% read 50 NTU); these windows are not otherwise Suspect. Without
% opt.downstream no window is adjudicated.
% The rating (expected) is the median of log10(turbidity) in stage bands,
% refitted without removed readings (two passes). expectedMean is the band
% mean instead of the median (a band-wise smearing estimate); use it to
% infill loads, which need the conditional mean. opt.ratingExclude (logical,
% one per reading) leaves readings out of the rating fit, e.g. where stage
% is modelled; they are still tested and infilled.

defaults = struct('censorNeighbourNTU', 1000, 'spikeNTU', 50, 'spikeRatio', 1, 'hampelK', 3, ...
    'floorNTU', 0.5, 'episodeNTU', 1, 'episodeHours', 24, 'lowStage', 0.05, ...
    'anomalyLog', 1, 'anomalyWindow', 24, 'minAnomalyHours', 6, 'mergeHours', 36, ...
    'afterRiseReadings', 12, 'riseThreshold', 0.05, 'bridgeReadings', 6, 'erraticThreshold', 0.08, 'erraticHours', 6, ...
    'erraticFraction', 0.5, 'stepRatio', 5, 'saturationNTU', 1900, 'floorFraction', 0.1, ...
    'suspectRatio', 3, 'suspectHours', 72, 'plateauHours', 3, 'maxUpDown', 2, 'downstreamCoverage', 0.5, 'minGapHours', 24, 'afterGapHours', 6, ...
    'stageEdges', [0.05 0.075 0.1 0.15 0.2 0.25 0.3 0.4 0.5 0.6 0.8 1 1.25 1.5 2 3.1]);
if nargin < 4, opt = struct(); end
for f = fieldnames(defaults)'
    if ~isfield(opt, f{1}), opt.(f{1}) = defaults.(f{1}); end
end
if ~isfield(opt, 'ratingExclude'), opt.ratingExclude = false(size(turbidity)); end
if ~isfield(opt, 'downstream'), opt.downstream = nan(size(turbidity)); end

n = numel(turbidity);
missing = isnan(turbidity);
% Storm response: stage at least riseThreshold above its minimum over the
% previous 6 h, and the afterRiseReadings that follow
riseAbove = stage - movmin(stage, [12 0], 'omitnan');
afterRise = movmax(riseAbove > opt.riseThreshold, [opt.afterRiseReadings 0]);

% Interpolated readings (exact midpoints of non-flat neighbours)
interpolated = false(n, 1);
i = (2:n-1)';
interpolated(i) = abs(turbidity(i) - (turbidity(i-1) + turbidity(i+1)) / 2) <= 0.006 ...
    & abs(turbidity(i+1) - turbidity(i-1)) > 0.02;
measured = find(~missing & ~interpolated);

% Censoring
censored = false(n, 1);
[s, e] = runs(missing);
for j = 1:numel(s)
    neighbours = turbidity([max(s(j) - 1, 1) min(e(j) + 1, n)]);
    censored(s(j):e(j)) = any(neighbours > opt.censorNeighbourNTU);
end

% Spikes (Hampel-type, measured readings)
um = turbidity(measured);
medM = movmedian(um, 5);
madM = 1.4826 * movmedian(abs(um - medM), 5);
spikeM = um - medM > max(opt.spikeNTU, opt.spikeRatio * medM) & um - medM > opt.hampelK * madM;
spike = false(n, 1);
spike(measured(spikeM)) = true;
spike = spike | (interpolated & ([spike(2:end); false] | [false; spike(1:end-1)]));

% Floor and low-reading episodes
belowFloor = turbidity < opt.floorNTU;
nearSubFloor = movmax(belowFloor, opt.episodeHours * 2 * [1 1]);
belowFloor = belowFloor | (turbidity < opt.episodeNTU & nearSubFloor);

% Erratic signal (roughness) from measured readings, carried to every reading
relM = abs(um - medM) ./ max(medM, 1);
erraticM = movmedian(relM, hours(opt.erraticHours), 'omitnan', 'SamplePoints', time(measured));
erraticStat = interp1(datenum(time(measured)), erraticM, datenum(time), 'previous');
erratic = erraticStat > opt.erraticThreshold;

% Rating anomalies, two passes
removed = spike | belowFloor;
for pass = 1:2
    use = ~missing & ~removed & stage >= opt.lowStage & ~opt.ratingExclude;
    [rs, rl] = stageRating(stage, turbidity, use, opt.stageEdges);
    expectedLog = interp1(rs, rl, min(max(stage, rs(1)), rs(end)));
    expectedLog(isnan(stage)) = NaN;   % max() ignores NaN, so restore it
    % Window detection must not exclude the windows themselves, so only
    % spikes (and, for high windows, floor readings) are masked
    residualRaw = log10(max(turbidity, 0.01)) - expectedLog;
    residualRaw(missing) = NaN;
    residual = residualRaw;
    residual(spike | belowFloor) = NaN;
    residualLow = residualRaw;
    residualLow(spike) = NaN;
    medHigh = movmedian(residual, opt.anomalyWindow, 'omitnan');
    medLow = movmedian(residualLow, opt.anomalyWindow, 'omitnan');
    medHigh(isnan(stage)) = NaN;
    medLow(isnan(stage)) = NaN;

    highCand = runsAtLeast(medHigh > opt.anomalyLog & ~afterRise, opt.minAnomalyHours, opt.mergeHours);
    lowCand = runsAtLeast(medLow < -opt.anomalyLog & stage >= opt.lowStage, opt.minAnomalyHours, opt.mergeHours);
    [fouling, suspectHigh, wHigh] = assessHigh(highCand, erratic, afterRise, residual, turbidity, ...
                                               stage, censored, missing, time, opt);
    [malfunction, suspectLow, wLow] = assessLow(lowCand, belowFloor, turbidity, stage, time, opt);
    removed = spike | belowFloor | fouling | malfunction;
end
expected = 10 .^ expectedLog;

% Further suspect patterns; a suspect window within mergeHours of removed
% fouling is part of the same episode and is removed with it
[sustained, wSustained] = sustainedAnomaly(residual, removed, time, stage, opt);
[plateau, wPlateau] = stormPlateau(residual, turbidity, stage, measured, removed, time, opt);
nearFouling = movmax(fouling, opt.mergeHours * 2 * [1 1]);
[fouling, sustained, wSustained] = absorb(fouling, sustained, nearFouling, wSustained, time);
[fouling, plateau, wPlateau] = absorb(fouling, plateau, nearFouling, wPlateau, time);
[afterGap, wGap] = afterDataGap(missing, turbidity, stage, time, opt);
windows = [wHigh; wLow; wSustained; wPlateau; wGap];
[fouling, windows] = downstreamCheck(fouling, suspectHigh | sustained | plateau | afterGap, windows, turbidity, time, opt);
suspectHigh = suspectHigh & ~fouling; sustained = sustained & ~fouling; plateau = plateau & ~fouling;
removed = spike | belowFloor | fouling | malfunction;

% Rating of the mean, for infilling: each band's median scaled by its
% mean/median ratio (a band-wise smearing estimate), since loads need the
% conditional mean, not the median
use = ~missing & ~removed & stage >= opt.lowStage & ~opt.ratingExclude;
[rs, ~, meanLog] = stageRating(stage, turbidity, use, opt.stageEdges);
expectedMeanLog = interp1(rs, meanLog, min(max(stage, rs(1)), rs(end)));
expectedMeanLog(isnan(stage)) = NaN;
expectedMean = 10 .^ expectedMeanLog;

flag = zeros(n, 1);
flag(stage < opt.lowStage) = 1;
flag(suspectHigh | suspectLow | sustained | plateau) = 2;
flag(spike) = 3;
flag(belowFloor) = 4;
flag(malfunction) = 6;
flag(fouling) = 5;
flag(missing) = 8;
flag(censored) = 7;
end

%% Window assessment

function [removeMask, suspectMask, w] = assessHigh(cand, erratic, afterRise, residual, turbidity, ...
                                                    stage, censored, missing, time, opt)
n = numel(cand);
[s, e] = runs(cand);
for j = 1:numel(s)
    % onset: back over erratic readings, but not into the 6 h after a rise
    while s(j) > 1 && erratic(s(j) - 1) && ~afterRise(s(j) - 1), s(j) = s(j) - 1; end
    % end: forward while erratic or still far above the rating, bridging
    % gaps of up to bridgeReadings missing readings
    while e(j) < n
        nxt = e(j) + (1:opt.bridgeReadings + 1); nxt = nxt(nxt <= n);
        stillBad = erratic(nxt) | residual(nxt) > opt.anomalyLog;
        firstBad = find(stillBad, 1);
        if ~isempty(firstBad) && all(missing(nxt(1:firstBad - 1)))
            e(j) = nxt(firstBad);
        else
            break
        end
    end
end
% merge windows that now overlap or are closer than mergeHours
[s, e] = mergeClose(s, e, opt.mergeHours * 2);
[removeMask, suspectMask] = deal(false(n, 1));
w = windowTable(numel(s));
for j = 1:numel(s)
    k = s(j):e(j);
    stepEnd = false;
    for i = max(e(j) - 6, 13):min(e(j) + 48, n - 12)
        before = i - (1:12); after = i + (0:11);
        if median(turbidity(after), 'omitnan') < median(turbidity(before), 'omitnan') / opt.stepRatio ...
                && abs(median(stage(after), 'omitnan') - median(stage(before), 'omitnan')) < 0.02
            stepEnd = true; break
        end
    end
    % A data break after the window is reported (it may mark a service
    % visit) but is not counted as corroboration
    gapAfter = e(j) + (1:12); gapAfter = gapAfter(gapAfter <= n);
    endsAtGap = all(missing(gapAfter)) || all(isnan(stage(gapAfter)));
    near = max(s(j) - 2, 1):min(e(j) + 2, n);
    saturated = any(turbidity(k) >= opt.saturationNTU & stage(k) < 0.5) || any(censored(near));
    erraticFrac = mean(erratic(k));
    corroborated = erraticFrac >= opt.erraticFraction || stepEnd || saturated;
    if corroborated, removeMask(k) = true; else, suspectMask(k) = true; end
    w(j,:) = {"High (fouling)", time(s(j)), time(e(j)), (e(j) - s(j) + 1) / 2, ...
        median(turbidity(k), 'omitnan'), min(stage(k)), max(stage(k)), erraticFrac, stepEnd, ...
        endsAtGap, saturated, NaN, corroborated};
end
end

function [removeMask, suspectMask, w] = assessLow(cand, belowFloor, turbidity, stage, time, opt)
n = numel(cand);
[s, e] = runs(cand);
[removeMask, suspectMask] = deal(false(n, 1));
w = windowTable(numel(s));
for j = 1:numel(s)
    k = s(j):e(j);
    floorFrac = mean(belowFloor(k(~isnan(turbidity(k)))));
    corroborated = floorFrac >= opt.floorFraction;
    if corroborated, removeMask(k) = true; else, suspectMask(k) = true; end
    w(j,:) = {"Low (malfunction)", time(s(j)), time(e(j)), (e(j) - s(j) + 1) / 2, ...
        median(turbidity(k), 'omitnan'), min(stage(k)), max(stage(k)), NaN, false, false, false, ...
        floorFrac, corroborated};
end
end

function [mask, w] = sustainedAnomaly(residual, removed, time, stage, opt)
% 48-h median residual above suspectRatio for at least suspectHours.
r = residual; r(removed) = NaN;
med48 = movmedian(r, 96, 'omitnan');
med48(isnan(stage)) = NaN;
mask = runsAtLeast(med48 > log10(opt.suspectRatio) & ~removed, opt.suspectHours, 0);
[s, e] = runs(mask);
w = windowTable(numel(s));
for j = 1:numel(s)
    k = s(j):e(j);
    w(j,:) = {"Suspect (sustained >3x)", time(s(j)), time(e(j)), (e(j) - s(j) + 1) / 2, ...
        10^median(r(k), 'omitnan'), min(stage(k)), max(stage(k)), NaN, false, false, false, NaN, false};
end
end

function [mask, w] = stormPlateau(residual, turbidity, stage, measured, removed, time, opt)
% Runs of readings > 10x the rating ending in an abrupt drop at near-constant stage.
n = numel(turbidity);
mask = false(n, 1);
high = residual > 1 & ~removed;
% a single dip below 10x does not end a plateau
high(2:end-1) = high(2:end-1) | (high(1:end-2) & high(3:end));
[s, e] = runs(high);
w = windowTable(0);
for j = 1:numel(s)
    if (e(j) - s(j) + 1) / 2 < opt.plateauHours, continue, end
    nextM = measured(find(measured > e(j), 1));
    lastM = measured(find(measured <= e(j), 1, 'last'));
    if isempty(nextM) || isempty(lastM) || nextM - lastM > 2, continue, end
    if turbidity(nextM) < turbidity(lastM) / opt.stepRatio && abs(stage(nextM) - stage(lastM)) < 0.05
        k = s(j):e(j);
        mask(k) = true;
        w(end+1,:) = {"Suspect (storm plateau)", time(s(j)), time(e(j)), (e(j) - s(j) + 1) / 2, ...
            median(turbidity(k), 'omitnan'), min(stage(k)), max(stage(k)), NaN, true, false, false, NaN, false}; %#ok<AGROW>
    end
end
end

function w = windowTable(m)
w = table('Size', [m 13], 'VariableTypes', {'string', 'datetime', 'datetime', 'double', 'double', ...
    'double', 'double', 'double', 'logical', 'logical', 'logical', 'double', 'logical'}, ...
    'VariableNames', {'Type', 'Start', 'End', 'Hours', 'MedianNTU', 'StageMin', 'StageMax', ...
    'ErraticFraction', 'EndsInStep', 'EndsAtDataBreak', 'SaturatedOrCensored', 'BelowFloorFraction', 'Removed'});
end

%% Helpers

function [s, e] = runs(x)
% Start and end indices of runs of true values.
d = diff([0; x(:); 0]);
s = find(d == 1);
e = find(d == -1) - 1;
end

function [s, e] = mergeClose(s, e, maxGap)
% Merge index windows that overlap or are separated by fewer than maxGap readings.
j = 1;
while j < numel(s)
    if s(j+1) - e(j) - 1 < maxGap
        e(j) = max(e(j), e(j+1)); s(j+1) = []; e(j+1) = [];
    else
        j = j + 1;
    end
end
end

function out = runsAtLeast(x, minHours, mergeHours)
% Runs of x lasting at least minHours, merging runs closer than mergeHours.
[s, e] = runs(x);
keep = (e - s + 1) / 2 >= minHours;
s = s(keep); e = e(keep);
j = 1;
while j < numel(s)
    if (s(j+1) - e(j)) / 2 < mergeHours
        e(j) = e(j+1); s(j+1) = []; e(j+1) = [];
    else
        j = j + 1;
    end
end
out = false(size(x));
for j = 1:numel(s), out(s(j):e(j)) = true; end
end

function [centres, medianLog, meanLog] = stageRating(stage, turbidity, use, edges)
% Median log10 turbidity, and log10 of the mean turbidity, in stage bands.
centres = (edges(1:end-1) + edges(2:end))' / 2;
[medianLog, meanLog] = deal(nan(size(centres)));
for i = 1:numel(centres)
    k = use & stage >= edges(i) & stage < edges(i+1);
    medianLog(i) = median(log10(turbidity(k)));
    meanLog(i) = log10(mean(turbidity(k)));
end
ok = ~isnan(medianLog);
centres = centres(ok); medianLog = medianLog(ok); meanLog = meanLog(ok);
end

function [mask, w] = afterDataGap(missing, turbidity, stage, time, opt)
% The first afterGapHours of readings after a turbidity gap of at least minGapHours.
n = numel(missing);
mask = false(n, 1);
[s, e] = runs(missing);
long = find((e - s + 1) / 2 >= opt.minGapHours & e < n);
w = windowTable(numel(long));
for j = 1:numel(long)
    k = e(long(j)) + 1:min(e(long(j)) + opt.afterGapHours * 2, n);
    mask(k) = true;
    w(j,:) = {"After data gap", time(k(1)), time(k(end)), numel(k) / 2, median(turbidity(k), 'omitnan'), ...
        min(stage(k)), max(stage(k)), NaN, false, false, false, NaN, false};
end
end

function [fouling, w] = downstreamCheck(fouling, suspect, w, turbidity, time, opt)
% High Suspect windows that read more than maxUpDown x the downstream sonde become fouling.
w.UpDownRatio = nan(height(w), 1);
for j = 1:height(w)
    if w.Removed(j) || startsWith(w.Type(j), "Low"), continue, end
    k = suspect & time >= w.Start(j) & time <= w.End(j);
    down = opt.downstream(k);
    if ~any(k) || mean(~isnan(down)) < opt.downstreamCoverage, continue, end
    w.UpDownRatio(j) = median(turbidity(k), 'omitnan') / max(median(down, 'omitnan'), 0.5);
    if w.UpDownRatio(j) > opt.maxUpDown
        fouling(k) = true;
        w.Type(j) = w.Type(j) + " -> not seen downstream";
        w.Removed(j) = true;
    end
end
end

function [fouling, suspect, w] = absorb(fouling, suspect, nearFouling, w, time)
% Suspect windows touching the neighbourhood of removed fouling become fouling.
[s, e] = runs(suspect);
for j = 1:numel(s)
    if any(nearFouling(s(j):e(j)))
        fouling(s(j):e(j)) = true;
        suspect(s(j):e(j)) = false;
        row = w.Start == time(s(j));
        w.Type(row) = w.Type(row) + " -> same episode as fouling";
        w.Removed(row) = true;
    end
end
end
