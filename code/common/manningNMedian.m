function m = manningNMedian()
%MANNINGNMEDIAN Median of the adopted Manning's n distribution (manningN.m).
%
%   m = manningNMedian()
%
% Taken from a fixed sample of 10^6 draws in a private random stream, so it
% is the same in every step and does not disturb the caller's draws.
% Event thresholds (detectEvents.m) are applied to discharge at this n, the
% n at which the article reports discharge (about 0.068).

persistent cached
if isempty(cached)
    previous = RandStream.setGlobalStream(RandStream('mt19937ar', 'Seed', 0));
    restore = onCleanup(@() RandStream.setGlobalStream(previous));
    cached = median(manningN(1e6));
end
m = cached;
end
