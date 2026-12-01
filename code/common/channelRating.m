function [stageGrid, Q] = channelRating(folder, n)
% Manning stage-discharge rating at the upstream sonde, on a 1 mm stage grid.
%
%   [stageGrid, Q] = channelRating(folder)
%   [stageGrid, Q] = channelRating(folder, n)
%
% Q uses the hydraulic radius R = A/P on the cross-section resampled to 1 cm.
% n is Manning's n: a scalar (default 0.046, the single-value estimate from
% Cowan's method) or a function handle n(R) of the hydraulic radius in
% metres, for a stage-dependent roughness. The cross-section (surveyed +
% LIDAR) is area_rating.xlsx, columns J:K, tied to the sensor datum by the
% stage reading at the survey.

if nargin < 2, n = 0.046; end
if isnumeric(n), nOf = @(R) n; else, nOf = n; end
slope = 0.0062;
surveyedWaterLevel = 112.545;   % water surface elevation at survey (m)
sensorLevelAtSurvey = 0.02;     % sonde stage reading at survey (m)

xs = readmatrix(fullfile(folder, 'area_rating.xlsx'), 'Sheet', 'area_rating', 'Range', 'J2:K129');
dist = xs(:,1);
bed = xs(:,2) - (surveyedWaterLevel - sensorLevelAtSurvey);   % to sensor datum

stageGrid = (0:0.001:ceil(max(bed)))';
x = (dist(1):0.01:dist(end))';
zFine = interp1(dist, bed, x);
segLength = hypot(diff(x), diff(zFine));
Q = zeros(size(stageGrid));
for i = 1:numel(stageGrid)
    depth = max(stageGrid(i) - zFine, 0);
    A = trapz(x, depth);
    P = sum(segLength(depth(1:end-1) > 0 & depth(2:end) > 0));
    if P > 0
        R = A / P;
        Q(i) = A * R^(2/3) * sqrt(slope) / nOf(R);
    end
end
end
