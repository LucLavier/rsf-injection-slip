% RUN_SHARP_FRONT  Sensitivity test of Text S5 / Figure S16: the laboratory
% protocol with a much sharper pressure front. The closed-fault diffusivity is
% set to the lowest value measured in the experiment (1.6e-6 m^2/s); advection
% and leak-off vary linearly between the monitoring wells (prof4_*.txt, from
% fit4.py). Because the front is only millimetres wide, pressure is solved on
% a grid 4x finer than the friction grid (cfg.PSUB) and averaged onto it.
% Writes scout_sharpfront.mat in the current folder.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, '..', 'model'));
c = struct('T_AFTER', 700, 'T_MAX', 2000, 'PSUB', 4, 'N', 250);
c.Dp     = load(fullfile(here, 'prof4_Dp.txt'));
c.lam    = load(fullfile(here, 'prof4_lam.txt'));
c.V_OPEN = load(fullfile(here, 'prof4_V.txt'));
run(fullfile(here, 'prof4_scalars.m'));      % D_OPEN, P_ON, TAU_PW, H_WELL
R = rsf_scout(c);
save('-v7', 'scout_sharpfront.mat', 'R');
