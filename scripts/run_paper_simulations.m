% RUN_PAPER_SIMULATIONS  Runs every simulation used in the paper and saves
% one .mat file per run in the current folder (the names the figure scripts
% expect). Works in MATLAB (R2020b or later) and GNU Octave (8 or later).
%
%   scout_gauges.mat     laboratory protocol (Figures 9, 10, S9, S10, S11)
%   scout_75pct.mat ...  initial-stress ladder, 75/80/85/90/95% (Figures 11,
%   scout_95pct.mat      S12-S14)
%   scout_dc0260.mat ... Dc sensitivity at 85% (Figure S15)
%   scout_dc2000.mat
%
% Run time: a few minutes per simulation on a laptop (Octave is slower).
% Set RUN below to choose which groups to run.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'model'));
RUN = struct('lab', true, 'ladder', true, 'dc', true);

if RUN.lab
    % laboratory protocol: dry stick-slip events, reload to ~95% of peak
    % strength, injection 5 s later; gauges at four standoffs for Figure S9
    R = rsf_scout(struct('T_AFTER', 1000, 'T_MAX', 2000, 'gauge_y', [0.010 0.015 0.020 0.030]));
    save('-v7', 'scout_gauges.mat', 'R');
end

if RUN.ladder
    % absolute arming stress (mean shear stress at which loading stops);
    % criticality is quoted locally at the injector (local peak ~0.63 MPa)
    crit = [75 80 85 90 95];
    tau_arm = [0.47 0.50 0.54 0.57 0.60]*1e6;
    for k = 1:numel(crit)
        R = rsf_scout(struct('TAU_ARM', tau_arm(k), 'NDRY', 0, 'TAU_PEAK_REF', 0.736e6, ...
                             'T_AFTER', 900, 'T_MAX', 2000));
        save('-v7', sprintf('scout_%dpct.mat', crit(k)), 'R');
    end
end

if RUN.dc
    % characteristic slip distance at the 85% stress state
    dc = [0.26 0.5 1.0 2.0]*1e-6;
    for k = 1:numel(dc)
        R = rsf_scout(struct('TAU_ARM', 0.54e6, 'NDRY', 0, 'TAU_PEAK_REF', 0.736e6, ...
                             'Dc', dc(k), 'T_AFTER', 900, 'T_MAX', 2000));
        save('-v7', sprintf('scout_dc%04d.mat', round(dc(k)*1e9)), 'R');
    end
end
