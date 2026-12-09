function ev = detectEvents(time, Q, opt)
% Storm events from a 30-min discharge record, by fixed rules.
%
%   ev = detectEvents(time, Q, opt)
%
% Rules (opt fields, defaults in brackets):
%   Peak   a local maximum with prominence >= minProminence (1 m3/s), at
%          least minSeparationHours (24 h) from a larger peak.
%   Start  the onset of the rise: the last time before the peak that
%          discharge is within startFraction (0.05) of the rise above the
%          lowest discharge in the maxRiseHours (48 h) before the peak,
%          searched no further back than the previous peak.
%   End    the first time after the peak that discharge falls to
%          Qstart + endFraction (0.25) x (Qpeak - Qstart); or, if the next
%          storm arrives first, the trough before the next peak; or
%          maxEventHours (96 h) after the start.
%   Keep   events whose rise (Qpeak - Qstart) is at least minRise (1 m3/s)
%          and at least minRelRise (0.25) x Qstart, so that small bumps on
%          the recession of a larger storm are not counted as events.
% The thresholds are in m3/s of Q x qScale (default 1). Pass
% qScale = 0.046 / manningNMedian() when Q is at the reference n (0.046), so
% the thresholds apply to discharge at the adopted median n, as reported in
% the article; the returned Qstart and Qpeak stay in the units of Q.
% Missing discharge is never bridged: peaks are sought separately in each
% gap-free stretch of the record. RiseObserved is false where a gap
% cuts the search for the start (e.g. the rise fell in a stage gap);
% FallComplete is false where the event ends at the next storm, a gap or
% the time limit rather than the recession threshold.
% Q may include modelled discharge for stage gaps; the caller marks such
% events.

defaults = struct('minProminence', 1, 'minSeparationHours', 24, 'maxRiseHours', 48, ...
    'endFraction', 0.25, 'maxEventHours', 96, 'minRise', 1, 'minRelRise', 0.25, 'startFraction', 0.05, 'qScale', 1);
if nargin < 3, opt = struct(); end
for f = fieldnames(defaults)'
    if ~isfield(opt, f{1}), opt.(f{1}) = defaults.(f{1}); end
end
Q = Q * opt.qScale;
step = median(minutes(diff(time))) / 60;   % hours
% Peaks are found within each gap-free stretch, so that the values either
% side of a gap are never treated as neighbours.
Q = Q(:);
edge = diff([false; ~isnan(Q); false]);
runStart = find(edge == 1);
runEnd = find(edge == -1) - 1;
minDist = round(opt.minSeparationHours / step);
pk = zeros(0, 1);
for r = 1:numel(runStart)
    idx = (runStart(r):runEnd(r))';
    if numel(idx) < 3, continue; end
    [~, p] = findpeaks(Q(idx), 'MinPeakProminence', opt.minProminence, ...
        'MinPeakDistance', min(minDist, numel(idx) - 2));
    pk = [pk; idx(p(:))];
end
n = numel(pk);
[s, e] = deal(nan(n, 1));
[riseObserved, fallComplete] = deal(false(n, 1));
for j = 1:n
    lo = max(pk(j) - round(opt.maxRiseHours / step), 1);
    if j > 1, lo = max(lo, pk(j-1) + 1); end
    w = lo:pk(j);
    gap = find(isnan(Q(w)), 1, 'last');
    if ~isempty(gap), w = w(gap+1:end); end
    [qLow, k] = min(Q(w));
    riseObserved(j) = isempty(gap) || k > 1;
    onset = find(Q(w) <= qLow + opt.startFraction * (Q(pk(j)) - qLow), 1, 'last');
    s(j) = w(onset);
    hi = min(numel(Q), s(j) + round(opt.maxEventHours / step));
    if j < n
        between = pk(j):pk(j+1);
        [~, kt] = min(Q(between));
        hi = min(hi, between(kt));
    end
    thr = Q(s(j)) + opt.endFraction * (Q(pk(j)) - Q(s(j)));
    after = pk(j)+1:hi;
    f = find(Q(after) <= thr | isnan(Q(after)), 1);
    if isempty(f)
        e(j) = hi;
    elseif isnan(Q(after(f)))
        e(j) = after(f) - 1;
    else
        e(j) = after(f);
        fallComplete(j) = true;
    end
end
keep = Q(pk) - Q(s) >= opt.minRise & Q(pk) - Q(s) >= opt.minRelRise * Q(s);
ev = table(s(keep), pk(keep), e(keep), time(s(keep)), time(pk(keep)), time(e(keep)), Q(s(keep)) / opt.qScale, Q(pk(keep)) / opt.qScale, ...
    riseObserved(keep), fallComplete(keep), 'VariableNames', {'StartIdx', 'PeakIdx', 'EndIdx', 'Start', 'Peak', ...
    'End', 'Qstart', 'Qpeak', 'RiseObserved', 'FallComplete'});
end
