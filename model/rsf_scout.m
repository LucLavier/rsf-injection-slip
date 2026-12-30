function R = rsf_scout(cfg)
% RSF_SCOUT  Rate-and-state model of fluid injection on a finite laboratory fault.
%
%   R = rsf_scout()       runs the laboratory protocol with the calibrated
%                         parameters used in the paper
%   R = rsf_scout(cfg)    same, with any field of cfg overriding the default
%                         (see "Default parameters" below)
%
% MODEL
%   A one-dimensional fault of length L (the 0.86 m PMMA laboratory fault) is
%   discretized into N cells. On each cell:
%   * Friction: regularized rate-and-state friction with the aging law,
%       tau = sigma' * a * asinh( V/(2 Vc) * exp((mus + b ln(Vc theta/Dc))/a) ),
%     with the effective normal stress sigma' = sigma_n - p.
%   * Elasticity: quasi-dynamic. The shear stress is the machine-spring load
%     minus the elastic stress change due to slip, minus radiation damping
%     eta*V. With KERNEL = 'mirror' (default) the fault has traction-free ends,
%     represented by mirroring the slip and applying the spectral kernel
%     0.5*mu*|k| with an FFT; 'embedded' uses a dense kernel for a fault
%     segment in an infinite medium.
%   * Normal stress: tilted linearly by SIGMA_TILT along the fault (lower on
%     the injector side), as calibrated against the laboratory.
%   * Pore pressure: one-dimensional diffusion, advection and leak-off along
%     the fault, solved implicitly. The fault "opens" once the overpressure
%     exceeds a threshold: the opening w (0 to 1) raises the diffusivity
%     (D = Dp + D_OPEN*w^N_OPEN) and switches on advection away from the
%     injector (V_OPEN*w). Pressure is capped at P_CAP*sigma_n. The measured
%     injection-well pressure (CSV_FILE), low-pass filtered with TAU_PW, feeds
%     the fault through a Gaussian source of half-width W_INJ (Robin condition
%     with exchange coefficient H_WELL). The fault ends are drained (p = pamb)
%     unless SEALED = true.
%
% PROTOCOL (as in the experiment)
%   The ram loads the fault at v0. After NDRY stick-slip events without fluid,
%   loading continues until the mean shear stress reaches ARM_FRAC of its
%   running peak (or the absolute stress TAU_ARM, used for the initial-stress
%   ladder); the ram then stops and injection starts INJ_DELAY seconds later.
%   The run ends T_AFTER seconds after the start of injection.
%
% OUTPUT  R, a structure with
%   t (Nt x 1, s), x (1 x N, m)    record times and cell centres
%   logV (Nt x N)                  log10 slip rate (m/s)
%   tau  (Nt x N)                  shear stress (MPa)
%   p    (Nt x N, single)          pore pressure (Pa)
%   taps (Nt x 4), tap_x           pore pressure at the monitoring wells PT4-PT1 (Pa)
%   gauges, gauge_x, gauge_y       synthetic strain-gauge shear stress (MPa), one block
%                                  of numel(gauge_x) columns per standoff in gauge_y
%   stations, station_x            log10 slip rate at fixed stations
%   events                         catalog: onset t0 and end t1 (s), extent x1-x2 and
%                                  len (m), x_nuc (m), peak slip rate Vpk (m/s), mean
%                                  stress drop dtau (Pa), moment per unit width M0w,
%                                  pressurized length at onset (Lpp1, Lpp5), fluid
%                                  (true after injection), injector pressure pinj0,
%                                  mean stress / peak at onset crit0
%   t_inj, t_stop, tau_pk, cfg     injection start, ram stop, peak mean stress, config
%
% Works in MATLAB (R2020b or later) and GNU Octave (8 or later).

%% ------------------------------------------------------------------ Default parameters
% Geometry and elasticity
d.KERNEL     = 'mirror';  % 'mirror' (laboratory fault, free ends) | 'embedded'
d.N          = 250;       % number of cells
d.L          = 0.86;      % fault length (m)
d.x0         = 0.723;     % injector position (m)
d.mu         = 1.7e9;     % shear modulus (Pa)
d.rho        = 1180;      % density (kg/m^3)
d.Hdrive     = 1.7;       % machine stiffness k_m = mu/Hdrive (Pa/m)

% Stresses
d.sn_mean    = 2.0e6;     % mean normal stress (Pa)
d.SIGMA_TILT = 0.30;      % relative normal-stress tilt along the fault (lower at the injector side)
d.pamb       = 1e5;       % initial pore pressure (Pa)

% Rate-and-state friction (PMMA)
d.a  = 0.011;  d.b = 0.014;  d.Dc = 0.26e-6;   % rate and state parameters, Dc in m
d.mus = 0.36;                                   % reference friction at Vc
d.Vc  = 1e-6;                                   % reference slip rate (m/s)
d.v0  = 7.5e-6;                                 % loading rate (m/s), as in the experiment

% Delayed response of friction to changes in effective normal stress
% (Prakash-Clifton type memory): sigma' relaxes toward its current value with a
% time constant that shortens at high slip rate.
d.USE_PC = true;
d.PC = struct('Vfast',3e-4, 'Vw',2e-4, 'tau_min',5e-4, 'tau_slow',5e-2, 'Lfac',2);

% Hydraulics (calibrated against the four monitoring wells, Text S2)
% Dp, lam and V_OPEN may be scalars or 1 x N profiles along the fault
% (cell centres x = ((1:N)-0.5)*L/N).
d.Dp     = 4e-5;      % closed-fault diffusivity (m^2/s)
d.lam    = 4e-3;      % leak-off rate out of the fault (1/s)
d.Vad    = 0;         % background advection (m/s)
d.D_OPEN = 1.5e-4;    % extra diffusivity of the fully open fault (m^2/s)
d.N_OPEN = 3;         % exponent of the opening (cubic law)
d.V_OPEN = 4e-3;      % advection away from the injector when fully open (m/s)
d.P_ON   = 0.05;      % opening threshold: w = clip((p - p_on)/(P_CAP*sn - p_on), 0, 1),
                      % p_on = pamb + P_ON*(P_CAP*sn - pamb)
d.P_CAP  = 0.78;      % pressure cap, fraction of the local normal stress (PT4 plateau)
d.SEALED = false;     % false: drained fault ends (p = pamb); true: no flow through the ends
d.P_FRONT = 0.01;     % pressure front: overpressure above P_FRONT*pamb (1% of the initial
                      % pore pressure, the laboratory definition)

% Injector
d.CSV_FILE  = fullfile(fileparts(mfilename('fullpath')), '..', 'data', 'InjectionPressureMaster.csv');
                      % measured injection-well pressure: column 1 time (s), column 2 pressure (MPa)
d.INJ_ROBIN = true;   % true: Gaussian Robin source; false: fixed pressure at the injector cell
d.H_WELL    = 15;     % well-fault exchange coefficient (1/s)
d.W_INJ     = 0.004;  % half-width of the source on the fault (m)
d.TAU_PW    = 45;     % time constant of the well pressure seen by the fault (s)

% Loading protocol
d.NDRY      = 3;      % number of stick-slip events before injection
d.ARM_FRAC  = 0.955;  % stop loading at this fraction of the running peak mean stress
d.TAU_ARM   = [];     % if set (Pa): stop loading at this absolute mean stress instead
                      % (initial-stress ladder, e.g. 0.54e6 for 85% at the injector)
d.TAU_PEAK_REF = [];  % peak stress used to report crit0 (Pa); empty: running peak
d.INJ_DELAY = 5;      % time between ram stop and start of injection (s)
d.T_AFTER   = 200;    % run length after the start of injection (s)
d.T_MAX     = 900;    % absolute time limit (s)

% Numerics
d.FAC        = 0.1;   % slip per time step <= FAC*Dc
d.DT_MAX     = 2e-2;  % largest time step (s)
d.DT_FLOOR   = 1e-7;  % smallest time step (s)
d.MIDPOINT   = true;  % second-order midpoint predictor-corrector
d.NEWTON_TOL = 1e-2;  % stress residual tolerance of the slip-rate solve (Pa)
d.NEWTON_IT  = 60;    % maximum Newton iterations
d.PSUB       = 1;     % pressure solved on a grid PSUB times finer than the friction grid
                      % and averaged onto it (use > 1 for very sharp pressure fronts)

% Event detection
d.EV_ON = 1e-3;       % an event starts when two adjacent cells exceed this slip rate (m/s)
d.EV_OFF = 1e-4;      % and ends when the peak slip rate falls below this (m/s)
d.EV_MINLEN = 0.05;   % minimum extent for an event to be reported in figures (m)

% Synthetic sensors
d.gauge_x   = [0.030 0.130 0.230 0.330 0.430 0.526 0.626 0.724];  % laboratory gauge positions (m)
d.gauge_y   = 0.015;                                              % standoff(s) from the fault (m)
d.station_x = 0.06:0.10:0.76;                                     % slip-rate stations (m)

if nargin == 0, cfg = struct; end
fn = fieldnames(d);
for k = 1:numel(fn), if ~isfield(cfg, fn{k}), cfg.(fn{k}) = d.(fn{k}); end, end

%% ------------------------------------------------------------------ Set-up
N = cfg.N; L = cfg.L; dx = L/N; xc = ((1:N)-0.5)*dx; mu = cfg.mu;
Cs = sqrt(mu/cfg.rho); eta = mu/(2*Cs);          % radiation damping
k_m = mu/cfg.Hdrive;                             % machine stiffness
sn = cfg.sn_mean*(1 - cfg.SIGMA_TILT*(xc/L - 0.5));
ae = xc - dx/2;  be = xc + dx/2;                 % cell edges

% Elastic kernel
use_dense = strcmpi(cfg.KERNEL, 'embedded');
if use_dense
    KD = (mu/(2*pi))*(1./(xc(:)-ae) - 1./(xc(:)-be));
else
    % spectral kernel on the mirrored fault (length 2L): free ends
    N2 = 2*N; k2 = (2*pi/(N2*dx))*[0:floor(N2/2), -ceil(N2/2)+1:-1];
    Kk2 = 0.5*mu*(2/dx)*abs(sin(0.5*dx*k2)); Kk2(1) = 0; Kk2(N2/2+1) = 0;
end
if use_dense, KD_or0 = KD; Kk2_or0 = 0; else, KD_or0 = 0; Kk2_or0 = Kk2; end

% Off-fault strain gauges: exact antiplane stress of uniform slip on each cell,
% evaluated at distance gauge_y from the fault (one block of rows per standoff)
xg = cfg.gauge_x(:);  G = [];
for iy = 1:numel(cfg.gauge_y)
    yg = cfg.gauge_y(iy);
    G = [G; (mu/(2*pi)) * ( (xg-ae)./((xg-ae).^2 + yg^2) - (xg-be)./((xg-be).^2 + yg^2) )]; %#ok<AGROW>
end

% Injection history (time shifted so that t = 0 is the start of injection)
i0 = round(cfg.x0/dx); pamb = cfg.pamb;
if exist('readmatrix', 'file') == 2
    Mcsv = readmatrix(cfg.CSV_FILE);
else
    Mcsv = csvread(cfg.CSV_FILE, 1, 0);          % GNU Octave
end
tcsv = Mcsv(:,1) - 873.3; pcsv = Mcsv(:,2)*1e6;

% Pressure grid (PSUB times finer than the friction grid) and hydraulic properties on it
Mp = cfg.PSUB; Nf = Mp*N; dxf = L/Nf; xf = ((1:Nf)-0.5)*dxf;
snf = cfg.sn_mean*(1 - cfg.SIGMA_TILT*(xf/L - 0.5));
w_inj = exp(-((xf - cfg.x0)/cfg.W_INJ).^2); w_inj([1 Nf]) = 0; w_inj = w_inj/max(w_inj);
i0f = round(cfg.x0/dxf);
onf = @(v) v(:)'.*ones(1,Nf);                    % scalar -> pressure grid
if numel(cfg.Dp) == N,     Dpf  = interp1(xc, cfg.Dp, xf, 'linear', 'extrap');     else, Dpf  = onf(cfg.Dp);     end
if numel(cfg.lam) == N,    lamf = interp1(xc, cfg.lam, xf, 'linear', 'extrap');    else, lamf = onf(cfg.lam);    end
if numel(cfg.V_OPEN) == N, Vopf = interp1(xc, cfg.V_OPEN, xf, 'linear', 'extrap'); else, Vopf = onf(cfg.V_OPEN); end
Vopf = 0.5*(Vopf(1:end-1) + Vopf(2:end));         % advection speed on cell faces
blk = @(v) mean(reshape(v, Mp, N), 1);           % pressure grid -> friction grid
Pw_eff = pamb;

% Monitoring wells PT4, PT3, PT2, PT1 and slip-rate stations
tap_x = [0.698 0.520 0.340 0.164]; tap_if = max(1, round(tap_x/dxf));
[~, st_i] = arrayfun(@(s) min(abs(xc-s)), cfg.station_x);

%% ------------------------------------------------------------------ Initial state
p = pamb*ones(1,N); pf = pamb*ones(1,Nf);        % pore pressure, friction and pressure grids
th = ones(1,N); del = zeros(1,N); V = 1e-9*ones(1,N);   % state, slip, slip rate
sp_pc = max(1e4, sn - p);                        % effective normal stress seen by friction
S0 = 0.25e6/k_m;                                 % load-point displacement (initial stress 0.25 MPa)
t = 0; drive = cfg.v0; dt = 1e-3; dtp_acc = 0;
nev = 0; inevent = false; armed = false; tau_pk = 0; t_inj = inf; t_stop = inf;
Trec = zeros(0,1); Vrec = zeros(0,N); Srec = zeros(0,N); Prec = zeros(0,N,'single');
Taps = zeros(0,4); Gg = zeros(0,size(G,1)); last = -1;
catalog = struct('t0',{},'t1',{},'x1',{},'x2',{},'len',{},'x_nuc',{},'Vpk',{}, ...
                 'dtau',{},'M0w',{},'Lpp1',{},'Lpp5',{},'fluid',{},'pinj0',{},'crit0',{});
act = false(1,N); tau_pre = []; del_pre = []; ev = struct;

%% ------------------------------------------------------------------ Time loop
while true
    % effective normal stress, lightly smoothed, with the delayed friction response
    sp = max(1e4, sn - p);
    sp = 0.25*[sp(1), sp(1:end-1)] + 0.5*sp + 0.25*[sp(2:end), sp(end)];
    if cfg.USE_PC
        w = 0.5*(1 + tanh((V - cfg.PC.Vfast)/cfg.PC.Vw));
        Lpc = cfg.PC.Lfac*cfg.Dc;
        rate = (1-w)/cfg.PC.tau_slow + w.*min(V/Lpc, 1/cfg.PC.tau_min);
        sp_pc = sp + (sp_pc - sp).*exp(-rate*dt);
        sp_f = sp_pc;
    else
        sp_f = sp;
    end

    % slip rate from stress balance (predictor), then adaptive time step
    tau = tau_op(del, S0, use_dense, KD_or0, Kk2_or0, k_m, N);
    V1 = solveV(tau, sp_f, th, V, eta, cfg);
    Vmax = max(V1);
    dt = min([cfg.FAC*cfg.Dc/Vmax, cfg.DT_MAX, dt*2]); dt = max(dt, cfg.DT_FLOOR);
    if cfg.MIDPOINT
        % midpoint corrector (second order)
        del_m = del + 0.5*dt*V1;
        ths1  = cfg.Dc./V1;  th_m = ths1 + (th - ths1).*exp(-V1*(0.5*dt)/cfg.Dc);
        S0_m  = S0 + 0.5*drive*dt;
        tau_m = tau_op(del_m, S0_m, use_dense, KD_or0, Kk2_or0, k_m, N);
        V = solveV(tau_m, sp_f, th_m, V1, eta, cfg);
        Vmax = max(V);
    else
        V = V1;
    end

    % advance slip, state (exact aging-law update at fixed V) and load point
    del = del + V*dt;
    ths = cfg.Dc./V;  th = ths + (th - ths).*exp(-V*dt/cfg.Dc);
    S0 = S0 + drive*dt;  t = t + dt;

    % pore pressure (sub-cycled: updated every >= 1 ms, or every step when slow)
    dtp_acc = dtp_acc + dt;
    if dtp_acc >= 1e-3 || Vmax < 1e-4
        dtp = dtp_acc; dtp_acc = 0;
        % opening, diffusivity and advection on the pressure grid
        pon = pamb + cfg.P_ON*(cfg.P_CAP*snf - pamb);
        wop = min(max((pf - pon)./(cfg.P_CAP*snf - pon), 0), 1);
        Dop = Dpf + 0.5*abs(cfg.Vad)*dxf + cfg.D_OPEN*wop.^cfg.N_OPEN;
        Dfc = 0.5*(Dop(1:end-1) + Dop(2:end));    % diffusivity on cell faces
        wfc = 0.5*(wop(1:end-1) + wop(2:end));
        % implicit finite-volume system (tridiagonal): diffusion, upwind advection
        % toward -x, leak-off toward pamb
        rDlo = [0, Dfc]*dtp/dxf^2;
        rDup = [Dfc, 0]*dtp/dxf^2;
        rAup = [(abs(cfg.Vad) + Vopf.*wfc), 0]*dtp/dxf;
        lo = -rDlo;  up = -(rDup + rAup);
        ma = 1 + rDlo + rDup + rAup + lamf*dtp;
        rhs = pf + lamf*dtp*pamb;
        if ~cfg.SEALED
            % drained ends: p = pamb
            lo(1) = 0; ma(1) = 1; up(1) = 0; rhs(1) = pamb;
            lo(Nf) = 0; ma(Nf) = 1; up(Nf) = 0; rhs(Nf) = pamb;
        end
        % (sealed ends need nothing: the end faces carry no flux)
        % injection-well pressure, low-pass filtered
        if t > t_inj
            pw = interp1(tcsv, pcsv, t - t_inj, 'linear');
            if isnan(pw), if t - t_inj < 0, pw = pamb; else, pw = pcsv(end); end, end
        else
            pw = pamb;
        end
        Pw_eff = pw + (Pw_eff - pw)*exp(-dtp/cfg.TAU_PW);
        if cfg.INJ_ROBIN
            ma = ma + cfg.H_WELL*dtp*w_inj;
            rhs = rhs + cfg.H_WELL*dtp*w_inj*Pw_eff;
        else
            lo(i0f) = 0; ma(i0f) = 1; up(i0f) = 0; rhs(i0f) = Pw_eff;
        end
        A = spdiags([[lo(2:end) 0]', ma', [0 up(1:end-1)]'], [-1 0 1], Nf, Nf);
        pf = (A \ rhs')';
        pf = min(pf, cfg.P_CAP*snf);              % pressure cap
        p = blk(pf);                              % friction sees the cell-averaged pressure
    end

    % event detection and catalog
    mtau = mean(tau);  tau_pk = max(tau_pk, mtau);
    on2 = any(V(1:end-1) > cfg.EV_ON & V(2:end) > cfg.EV_ON);
    if ~inevent && on2
        inevent = true; act = false(1,N); nev = nev + 1;
        tau_pre = tau; del_pre = del;
        ev.t0 = t;  [~, jn] = max(V);  ev.x_nuc = xc(jn);
        dpz = find(p - pamb > cfg.P_FRONT*pamb);        % pressurized length, laboratory front
        if isempty(dpz), ev.Lpp1 = 0; else, ev.Lpp1 = (max(dpz)-min(dpz)+1)*dx; end
        dpz = find(p - pamb > 0.05*cfg.sn_mean);        % and with a 5%-of-sigma_n threshold
        if isempty(dpz), ev.Lpp5 = 0; else, ev.Lpp5 = (max(dpz)-min(dpz)+1)*dx; end
        ev.Vpk = Vmax;
        ev.pinj0 = p(i0);
        if isempty(cfg.TAU_PEAK_REF), cref = max(tau_pk, eps); else, cref = cfg.TAU_PEAK_REF; end
        ev.crit0 = mtau/cref;
    end
    if inevent
        act = act | (V > cfg.EV_ON);  ev.Vpk = max(ev.Vpk, Vmax);
        if Vmax < cfg.EV_OFF
            inevent = false;  ii = find(act);
            c.t0 = ev.t0; c.t1 = t; c.x1 = xc(min(ii)); c.x2 = xc(max(ii));
            c.len = (max(ii)-min(ii)+1)*dx;  c.x_nuc = ev.x_nuc;  c.Vpk = ev.Vpk;
            c.dtau = mean(tau_pre(act) - tau(act));
            c.M0w  = mu*sum((del(act)-del_pre(act)))*dx;
            c.Lpp1 = ev.Lpp1;  c.Lpp5 = ev.Lpp5;  c.fluid = ev.t0 > t_inj;
            c.pinj0 = ev.pinj0;  c.crit0 = ev.crit0;
            catalog(end+1) = c; %#ok<AGROW>
            if nev >= cfg.NDRY, armed = true; end
        end
    end

    % stop loading and schedule injection
    if isempty(cfg.TAU_ARM)
        arm_ok = armed && mtau >= cfg.ARM_FRAC*tau_pk;      % laboratory protocol
    else
        arm_ok = (nev >= cfg.NDRY) && mtau >= cfg.TAU_ARM;  % initial-stress ladder
    end
    if arm_ok && ~inevent && isinf(t_inj) && Vmax < 1e-5
        drive = 0;  t_stop = t;  t_inj = t + cfg.INJ_DELAY;
    end

    % record every 0.2 s between events and every 1 ms during them
    if t - last > (0.20*(Vmax < cfg.EV_OFF) + 1e-3)
        Trec(end+1,1) = t; Vrec(end+1,:) = log10(max(V,1e-12)); Srec(end+1,:) = tau/1e6; %#ok<AGROW>
        Taps(end+1,:) = pf(tap_if); %#ok<AGROW>
        Prec(end+1,:) = single(p); %#ok<AGROW>
        gsig = k_m*(S0-mean(del)) + (G*(-(del(:)-mean(del)))).';
        Gg(end+1,:) = gsig/1e6; %#ok<AGROW>
        last = t;
    end
    if (t > t_inj + cfg.T_AFTER) || t > cfg.T_MAX || size(Vrec,1) > 70000, break; end
end

R = struct('t',Trec,'x',xc,'logV',Vrec,'tau',Srec,'p',Prec,'taps',Taps,'tap_x',tap_x, ...
    'gauges',Gg,'gauge_x',cfg.gauge_x,'gauge_y',cfg.gauge_y,'stations',Vrec(:,st_i),'station_x',cfg.station_x, ...
    'events',catalog,'t_inj',t_inj,'t_stop',t_stop,'tau_pk',tau_pk,'cfg',cfg);
end

%% ------------------------------------------------------------------ Helpers
function tau = tau_op(dl, S0v, use_dense, KD, Kk2, k_m, N)
% Shear stress on the fault: machine-spring load minus the elastic stress
% change due to slip dl (mean slip removed; it is carried by the spring).
if use_dense
    tau = k_m*(S0v - mean(dl)) - (KD*dl(:)).';
else
    fl = [dl, fliplr(dl)] - mean(dl);                % mirrored slip: free ends
    tmp = real(ifft(Kk2 .* fft(fl)));
    tau = k_m*(S0v - mean(dl)) + (-tmp(1:N));
end
end

function V = solveV(tau, sp_f, th, Vinit, eta, cfg)
% Slip rate V that balances shear stress, radiation damping and friction:
%   tau - eta*V = sigma' * a * asinh(V*C),  C = exp((mus + b ln(Vc th/Dc))/a)/(2 Vc),
% solved cell by cell with a safeguarded Newton iteration.
E = exp((cfg.mus + cfg.b.*log(cfg.Vc*th/cfg.Dc))/cfg.a);  C = E/(2*cfg.Vc);
V = max(1e-16, Vinit);
for it = 1:cfg.NEWTON_IT
    g  = tau - eta*V - sp_f.*cfg.a.*asinh(C.*V);
    gp = -eta - sp_f.*cfg.a.*C./sqrt(1+(C.*V).^2);
    dV = -g./gp;
    V  = max(1e-16, V + max(-0.9*V, min(dV, 10*V + 1e-9)));
    if max(abs(g)) < cfg.NEWTON_TOL, break; end
end
end
