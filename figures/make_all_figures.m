% MAKE_ALL_FIGURES  Draw every model figure of the paper from the .mat files
% written by scripts/run_paper_simulations.m. Run it from the folder holding
% those files. Output: Figure9, Figure10, Figure11, FigureS9, FigureS11-S15
% (.png and .pdf) and the two CSV files plotted in Figure S10.
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here, '..', 'model'));

S = load('scout_gauges.mat'); R = S.R;      % laboratory-protocol run
fig09_sensor_timeseries(R, 'Figure9');      % time series at the laboratory sensor positions
fig10_spacetime(R, 'Figure10');             % space-time slip rate, pressure, stressing rate, k/kc
figS9_standoff(R);                          % gauge distance from the fault
figS11_stress_history(R);                   % stress and injector pressure through the whole run
figS10_model_taps;                          % model pressure curves for Figure S10 (CSV)

labels = {'FigureS12', 75; 'FigureS13', 85; 'FigureS14', 95};   % initial-stress runs
for k = 1:3
    S = load(sprintf('scout_%dpct.mat', labels{k,2}));
    fig10_spacetime(S.R, labels{k,1});
end
fig11_overshoot;                            % Figure 11
figS15_dc_sensitivity;                      % Figure S15
