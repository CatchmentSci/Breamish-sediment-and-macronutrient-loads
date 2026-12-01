function n = manningN(nDraws)
% Random draws of Manning's n for the load bootstrap.
%
%   n = manningN(nDraws)
%
% Cowan's (1956) method, n = (nb + n1 + n2 + n3 + n4) m, with each component
% drawn uniformly from the published range (Arcement & Schneider 1989, USGS
% WSP 2339, tables 1-2) for the classes chosen for the reach and, where the description
% is borderline, the adjacent class:
%   nb  gravel or cobble bed              0.028-0.050
%   n1  moderate or severe irregularity   0.006-0.020
%   n2  gradual or occasional change      0-0.005
%   n3  negligible or minor obstructions  0-0.015
%   n4  small vegetation                  0.002-0.010
%   m   minor meandering                  1.00
% This gives n 0.053-0.083 (5th-95th percentile), median 0.068; adopted by
% the authors for the bootstrap. Discharge, and every load, scales by 0.046/n
% relative to the single-value estimate n = 0.046. Seed the generator (rng) before calling
% for reproducible draws.

U = @(a, b) a + (b - a) * rand(nDraws, 1);
n = U(0.028, 0.050) + U(0.006, 0.020) + U(0, 0.005) + U(0, 0.015) + U(0.002, 0.010);
end
