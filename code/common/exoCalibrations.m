function cal = exoCalibrations()
% Published field calibrations of the YSI EXO turbidity sensor.
%
%   cal = exoCalibrations()
%
% Returns an n-by-2 cell array: {name, @(T) SSC}, with SSC in mg/L and T in
% FNU. Sources and calibrated ranges are in Turbidity_SSC_calibration.md;
% all are extrapolated at Breamish storm peaks (up to ~1600 FNU).

cal = {
    'R. Coln, Fosse Bridge, UK (Tye et al. 2024)',       @(t) max(1.052 * t - 1.27, 0)   % T 2-124
    'R. Coln, Bibury, UK (Tye et al. 2024)',             @(t) 0.976 * t + 3.09           % T to ~124
    'Big River, MO, USA (Markland & Buckley 2024)',      @(t) 2.7435 * t.^0.999          % T 0.6-551
    'Little Arkansas R., Sedgwick, KS (USGS 07144100)',  @(t) 1.347 * t.^1.13            % SSC 2-1790
    'Little Arkansas R., Halstead, KS (USGS 07143672)',  @(t) 1.418 * t.^1.10            % T >= 24
    'Cottonwood R., KS (USGS SIR 2021-5037)',            @(t) 2.49 * t.^1.04             % T <= 355
    'Neosho R., Neosho Rapids, KS (USGS SIR 2021-5037)', @(t) 1.30 * t.^1.13             % T 8-951
    'Neosho R., Burlington, KS (USGS 07182510)',         @(t) 2.48 * t.^0.896};          % T 6.6-169
end
