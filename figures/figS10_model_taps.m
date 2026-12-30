function figS10_model_taps()
% FIGS10_MODEL_TAPS  Model pore-pressure time series for the laboratory-
% versus-model comparison of Figure S10, written as two CSV files:
%   model_taps_aperture.csv   calibrated pressure-dependent-aperture model
%                             (from scout_gauges.mat)
%   model_taps_constantD.csv  best-fitting constant-diffusivity baseline
%                             (computed here with the same solver/forcing)
% Columns: t_s (seconds, relative to injection onset), p_inj_MPa,
% p_PT4_MPa, p_PT3_MPa, p_PT2_MPa, p_PT1_MPa.
% Needs scout_gauges.mat (the injection history is read from cfg.CSV_FILE).
S = load('scout_gauges.mat');  R = S.R;  cfg = R.cfg;
N = cfg.N; L = cfg.L; dx = L/N; xc = ((1:N)-0.5)*dx;
sn = cfg.sn_mean*(1 - cfg.SIGMA_TILT*(xc/L - 0.5));  pamb = cfg.pamb;
tap_x = R.tap_x;  tap_i = round(tap_x/dx);  i0 = round(cfg.x0/dx);

% ---------- calibrated model, resampled every 0.5 s
tm = R.t - R.t_inj;
w  = tm >= -30;
tt = tm(w);  P = double(R.p(w, [i0 tap_i]))/1e6;
keep = [true; diff(tt) >= 0];           % monotone guard
tt = tt(keep); P = P(keep,:);
tg = (ceil(tt(1)):0.5:floor(tt(end))).';
Pg = interp1(tt, P, tg);
fid = fopen('model_taps_aperture.csv','w');
fprintf(fid,'t_s,p_inj_MPa,p_PT4_MPa,p_PT3_MPa,p_PT2_MPa,p_PT1_MPa\n');
fprintf(fid,'%.1f,%.5f,%.5f,%.5f,%.5f,%.5f\n',[tg Pg].');
fclose(fid);
fprintf('wrote model_taps_aperture.csv (%d rows)\n', numel(tg));

% ---------- constant-diffusivity baseline: same solver and forcing, no opening.
% The diffusivity is picked from a grid to best fit the PT3-PT1 arrivals.
csvf = cfg.CSV_FILE;            % fall back to the repository copy if the run was made elsewhere
if ~exist(csvf, 'file'), csvf = fullfile(fileparts(mfilename('fullpath')), '..', 'data', 'InjectionPressureMaster.csv'); end
if exist('readmatrix','file') == 2, Mcsv = readmatrix(csvf); else, Mcsv = csvread(csvf, 1, 0); end
tcsv = Mcsv(:,1)-873.3; pcsv = Mcsv(:,2)*1e6;
w_inj = exp(-((xc - cfg.x0)/cfg.W_INJ).^2); w_inj([1 N]) = 0; w_inj = w_inj/max(w_inj);
lab_arr = [55 146 282];                % lab 1% arrivals at PT3, PT2, PT1 (s)
best = []; bestsc = inf;
for Db = [1e-6 3e-6 1e-5 3e-5 1e-4 3e-4]
    [tb, Pb] = const_run(Db, cfg, sn, pamb, w_inj, tcsv, pcsv, [i0 tap_i], N, dx);
    thr = pamb + 0.01*pamb;  sc = 0;   % front: 1% above the initial pore pressure
    for j = 3:5                        % columns: inj, PT4, PT3, PT2, PT1
        kk = find(Pb(:,j) > thr, 1, 'first');
        if isempty(kk), sc = sc + 25; else, sc = sc + log(tb(kk)/lab_arr(j-2))^2; end
    end
    if sc < bestsc, bestsc = sc; best = {Db, tb, Pb}; end
end
fprintf('baseline constant D = %.0e m^2/s\n', best{1});
fid = fopen('model_taps_constantD.csv','w');
fprintf(fid,'t_s,p_inj_MPa,p_PT4_MPa,p_PT3_MPa,p_PT2_MPa,p_PT1_MPa\n');
fprintf(fid,'%.1f,%.5f,%.5f,%.5f,%.5f,%.5f\n',[best{2} best{3}/1e6].');
fclose(fid);
fprintf('wrote model_taps_constantD.csv (D = %.0e m^2/s)\n', best{1});
end

function [ts, rec] = const_run(Db, cfg, sn, pamb, w_inj, tcsv, pcsv, cols, N, dx)
% implicit constant-diffusivity pressure solve with leak-off and drained ends
dt = 0.05; T = 900; p = pamb*ones(1,N); Pw = pamb;
ts = []; rec = [];
for k = 0:round(T/dt)
    t = k*dt;
    pw = interp1(tcsv, pcsv, t, 'linear');
    if isnan(pw), if t <= 0, pw = pamb; else, pw = pcsv(end); end, end
    Pw = pw + (Pw - pw)*exp(-dt/cfg.TAU_PW);
    rD = Db*dt/dx^2;
    lo = -rD*ones(1,N); up = -rD*ones(1,N);
    ma = (1 + 2*rD + cfg.lam*dt)*ones(1,N);
    rhs = p + cfg.lam*dt*pamb;
    lo(1)=0; ma(1)=1; up(1)=0; rhs(1)=pamb;
    lo(N)=0; ma(N)=1; up(N)=0; rhs(N)=pamb;
    ma = ma + cfg.H_WELL*dt*w_inj;  rhs = rhs + cfg.H_WELL*dt*w_inj*Pw;
    cp=zeros(1,N); dq=zeros(1,N); cp(1)=up(1)/ma(1); dq(1)=rhs(1)/ma(1);
    for j=2:N, m2=ma(j)-lo(j)*cp(j-1); cp(j)=up(j)/m2; dq(j)=(rhs(j)-lo(j)*dq(j-1))/m2; end
    p(N)=dq(N); for j=N-1:-1:1, p(j)=dq(j)-cp(j)*p(j+1); end
    p = min(p, cfg.P_CAP*sn);
    if mod(k,10)==0, ts(end+1,1) = t; rec(end+1,:) = p(cols); end %#ok<AGROW>
end
end
