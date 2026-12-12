function run_all()
%RUN_ALL Run the full analysis, in order, from the files in data/.
%
%   addpath('<repository>/code'); run_all
%
% Each step is a script in code/processing that runs in its own workspace,
% so its "clear; close all" does not affect the others. Outputs go to
% results/ (see harehope_setup). Takes about 2-3 minutes.

paths = harehope_setup();
steps = {
    'p01_stage_infill'           % discharge for stage gaps, from EA gauges
    'p02_turbidity_qc'           % quality control of the turbidity record
    'p03_site_calibration'       % turbidity-SSC calibration from EA samples
    'p04_sediment_loads'         % period loads (turbidity-equivalent and SSC)
    'p05_load_bootstrap'         % Monte Carlo loads: periods, events, N and P
    'p06_event_analysis'         % rule-based events and hysteresis
    'p07_nutrient_composition'   % N and P composition figures and table
    'p08_discharge_uncertainty'  % Manning's n scenarios
    'p09_gauge_comparison'       % check against the Weetwood Bridge gauge
    'p10_long_term_loads'        % EA suspended-solids check; 2000-2024 context; annual yields
    'p11_hysteresis_examples'    % example loops for the article's hysteresis figure (Figure 3)
    'p12_graphical_abstract'     % graphical abstract figure: storm sequences and load-duration curve
    };
timing = zeros(numel(steps), 1);
for i = 1:numel(steps)
    fprintf('\n===== %d/%d %s =====\n', i, numel(steps), steps{i});
    t0 = tic;
    runStep(fullfile(paths.root, 'code', 'processing', [steps{i} '.m']));
    timing(i) = toc(t0);
    close all
end
disp(table(steps, round(timing), 'VariableNames', {'Step', 'Seconds'}))
end

function runStep(file)
% Run a script in this function's workspace (isolated from the caller).
run(file);
end
