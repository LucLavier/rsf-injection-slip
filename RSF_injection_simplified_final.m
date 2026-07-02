% =========================================================================
%  RSF_injection_simplified.m
%  Fluid-injection-induced aseismic slip and rupture-front migration on a
%  1-D rate-and-state fault.
% -------------------------------------------------------------------------
%  MODEL
%    * Friction : regularized rate-and-state (asinh form) with the aging
%                 state-evolution law.
%    * Elasticity : nonlocal quasi-static stress transfer via a spectral
%                   |k| boundary-integral kernel (center-collocated, FFT).
%    * Pore pressure : 1-D backward-Euler finite-volume advection-diffusion
%                      with leak-off to ambient; Dirichlet ends (P_amb) and
%                      a Gaussian "Robin" injector. Driven by a measured
%                      injection-pressure time series (CSV).
%      PDE:  p^{n+1} - p^n + dt*( V_ADVECT * d^+_upwind p^{n+1}
%                                 - D_CONST * d_xx p^{n+1} ) = 0
%    * Effective stress : sigma' = sigma_n - p couples pressure into friction.
%
%  INPUT
%    InjectionPressureMaster.csv  (column 1 = time [s], column 2 = pressure;
%    units set by CSV_UNITS).  Path/columns configured in the TOGGLES block.
%
%  OUTPUT
%    Live diagnostic plots, summary space-time figures, and a saved result
%    bundle (.mat) written near the end of the script.
%
%  DEPENDENCIES
%    MATLAB (base).  cbrewer2 colormaps are optional and auto-added from a
%    ./cbrewer2 subfolder if present; otherwise the built-in redblue()
%    helper (bottom of file) is used.
%
%  HOW TO RUN
%    Place InjectionPressureMaster.csv beside this file and run the script.
%    Principal knobs are grouped in the "PRESSURE KNOBS", "BASIC TOGGLES",
%    "MATERIAL / LOADING", and "RSF PARAMS" sections below.
%
%  CITATION
%    Shreedharan, Lavier & Marone (in prep.).  [Update with final reference
%    and DOI before release.]
%
%  CHANGELOG (publication cleanup)
%    * Removed four interactive diagnostic figures not used in the paper:
%      "Simple Rupture Tracking", "Front Position Diagnostic",
%      "Rupture fronts on log10|V|", and "Front speed + k/kc at front".
%      The underlying front-tracking computation is retained because the
%      kept "2D fields" figure overlays xL_front / xR_front / xNuc.
%    * Replaced a machine-specific addpath + savepath with a portable,
%      self-locating cbrewer2 path (no permanent change to the user path).
% =========================================================================

clc; clear; close all;

% --- Dependency path: cbrewer2 colormaps (optional; bundle in ./cbrewer2) ---
% Self-locating so the code is portable for the public release. If cbrewer2
% is absent the script falls back to the built-in redblue() helper.
thisdir = fileparts(mfilename('fullpath'));
if ~isempty(thisdir) && exist(fullfile(thisdir,'cbrewer2'),'dir')
    addpath(fullfile(thisdir,'cbrewer2'));
end

%% ===== REGIME PRESETS (reference; transcribed from development notes) =====
%  The injection experiment was explored in three flow regimes. The values
%  below are documented for reproducibility ONLY -- they are NOT applied.
%  The ACTIVE run uses the values assigned in the sections that follow, which
%  are a hand-tuned mix (a "custom" configuration), not any single regime.
%  Verify these against the manuscript before citing them as the regime sets.
%
%    parameter      slow      normal     fast      | ACTIVE (custom)
%    ------------------------------------------------------------------
%    V_ADVECT      -1e-2     -2e-3      -2e-4      | -1e-3   [m/s]
%    D_CONST        1e-6      1e-5       1e-6      |  1e-6   [m^2/s]
%    LAMBDA_LEAK    8e-3      8e-3       5e-3      |  1e-3   [s^-1]
%    INJ_TW         35        35         5         |  5      [s]
%    H_WELL*        10        45         80        |  45     [s^-1]
%    W_INJ_M*       0.040     0.040      0.010     |  0.040  [m]
%    TAU_PW_LP*     1.0       1.0        0.2       |  1.0    [s]
%    ------------------------------------------------------------------
%    (* only active when USE_ROBIN_INJ = true)
% =========================================================================

%% ======= ONLY TWO PRESSURE KNOBS =======
V_ADVECT = -1e-3; % Slow -1e-2;%Fast -2e-4; % Slow  %  NOrmal -2e-3;      % m/s (sign = flow direction; <0 means right->left)
D_CONST  = 1e-6;%Slow %1e-6;%Fast       % m^2/s (sets the diffusion clock); NOrmal 1e-5;

% --- NEW: simple volumetric leak to ambient (sets spatial decay) ---
L_DECAY       = 0.23;       % [m] spatial decay target (bigger = gentler spatial gradients)NOrmal 0.23;
TAU_LEAK      = 2000;       % [s] temporal relaxation (bigger = longer memory)
%LAMBDA_LEAK   = 1/TAU_LEAK; % s^-1
% if you prefer to tie to D_CONST:  
%LAMBDA_LEAK   =  8e-3; %Normal and SLow;      % s^-1; 5e-3 ;%Fast
%LAMBDA_LEAK = D_CONST / L_DECAY^2;%
LAMBDA_LEAK   =  1e-3;
%% ------------ BASIC TOGGLES ------------
USE_CSV_INJECTION = true;
CSV_FILE          = 'InjectionPressureMaster.csv';
CSV_TIME_COL      = 1;
CSV_VALUE_COL     = 2;
CSV_UNITS         = 'ratio';   % 'ratio' (to σn0/2), 'MPa', or 'kPa'

% CSV alignment/gating
CSV_ALIGN_MODE      = 'auto';      % 'auto' or 'manual'
CSV_ALIGN_T_CSV     = 870;         % used if ALIGN_MODE='manual'
CSV_HOLD_ENDPOINTS  = true;
SIM_ALIGN_T_SIM     = 203;         % when to start injection in sim (s)

% Gate holds Pw≈P_amb before INJ_T0, blends to CSV ramp after
GATE_INJECTION = true;
INJ_T0         = SIM_ALIGN_T_SIM;  % s
INJ_TW         = 5; %Slow and Normal, 35.0; %Fast 5            % s, smoothness

% Minimal live plots
LIVE_PROBES      = true;
PLOT_BLOCK_SHEAR = true;

% ---- Plate loading ramp-down (prevents green curve from rising forever) ----
T_LOAD_OFF = 2.0;   % seconds to ramp the drive to zero after t0_load
V0_AFTER   = 0.0;   % post-load drive (0 = hold)

% ---- Post-injection stick policy + gentle seeding near injector ----
NO_STICK_AFTER_INJECTION = false;   % never allow re-stick once injection begins
UNLOCK_SEED              = false;   % seed a bit of slip near injector after INJ_T0
SEED_POST_T              = 0.5;    % start seeding this many seconds after INJ_T0
UNLOCK_SEED_GAIN         = 0.015;  % velocity gain from Coulomb overshoot
VSEED_CAP                = 1e-3;   % m/s cap on seeded velocity
SEED_HALF_WINDOW_M       = 0.10;   % +/- window around injector (meters)
SEED_ONCE_ONLY = true;
SEED_DONE      = false;   % runtime flag
TAU_SEED_FADE  = 3.0;     % s, if you prefer a smooth decay (optional)

PLOT_TIME_MODE  = 'true';   % use true-time rows (no interpolation)
TRUE_ROWS_CAP   = 2000000;  % INCREASED for better event resolution (was 500000)
                            % This allows more temporal detail during fast events
TIME_SMOOTH_WIN = 0;        % (optional) display-only boxcar smoothing

% Runtime, time step caps
end_time = 1200;
DT_MAX   = 0.010;      % Default max timestep (slow phases)
DT_MAX_FAST = 0.0005;  % Max timestep during fast ruptures (0.5ms - FINE resolution)
DT_FLOOR = 1e-8;

% Adaptive timestepping trigger
V_FAST_THRESHOLD = 1e-5;  % m/s - when max(V) exceeds this, use smaller dt (catches all events)

% --- Injector coupling: Gaussian Robin (softens the source) ---
USE_ROBIN_INJ  = false;      % turn on soft injector
H_WELL         = 45;        % s^-1 (30–80 reasonable); Mormal 45; Slow 10; Fast 80
W_INJ_M        = 0.04; %Slow and Normal,0.040; Fast ; 0.01      % m (Gaussian half-width ~ 2–4 cells); Normal 0.04
TAU_PW_LP      = 1;       % s, low-pass Pw (temporal smoothing) 1 SLow and Normal; 0.2 Fast

% Grid
L  = 0.86;
dx_target = 0.00344;
Np = round(L/dx_target);
dxx = L / Np;
Nx = Np + 1;
x_nodes = (0:Np)*dxx;
xc      = ((1:Np)-0.5)*dxx;

% Injector node
x0_inj = 0.723;
[~, i0] = min(abs(x_nodes - x0_inj));

% --- Precompute Gaussian weights (on nodes), normalized to sum=1 ---
w_inj = exp(-((x_nodes - x0_inj)/W_INJ_M).^2);
w_inj = w_inj(:);          % Nx×1 column
w_inj([1,end]) = 0;        % no source at Dirichlet ends
w_inj = w_inj / max(sum(w_inj), eps);


% Taps (for quick comparison)
tap_pos_m = [0.723 0.698 0.520 0.340 0.164];
tap_node  = 1 + round(tap_pos_m / dxx);

%% -------- MATERIAL / LOADING (unchanged essentials) ----
K   = 4e9;
Gn  = 1.7e9*ones(1,Nx);
rho = 1180;
nu  = (3*K-2*Gn)./(2*(3*K+Gn));
mu  = mean(Gn);
E   = 2*Gn.*(1+nu);
Cs  = mean(sqrt(Gn./rho));
ETA_IFACE = 0; %5.e4;                 % Pa·s/m (kept fixed)
eta = mu/(2*Cs);
eta_eff = eta + ETA_IFACE;

sig_n0 = 2.0e6*ones(1,Nx);        % baseline normal stress (Pa)
sigbar_for_plot = 2.0e6;

%% ------------- RSF PARAMS (kept) -------------
upsilon   = -0.003;  B = 0.044; a = B + upsilon;
b         = B*ones(1,Np);
a_arr     = a*ones(1,Np);

% ---- Post-injection healing enhancement ----
% In the lab, inter-event stress recovery is slower and larger after
% injection starts, consistent with fluid-mediated contact strengthening
% increasing the healing parameter b. B_FACTOR_POST_INJ multiplies b
% after injection onset. Set to 1.0 to disable.
% Physical range: 1.0 (no change) to ~3.0 (strong healing enhancement).
% Start with 2.0 and compare inter-event τ_y recovery with Figure 3C.
B_FACTOR_POST_INJ = 1;   % set > 1 to enhance post-injection healing
b_pre  = b;                 % pre-injection b (saved for reference)
b_post = b * B_FACTOR_POST_INJ;   % post-injection b
mu_static = 0.3*ones(1,Np);
L_char    = 2.0e-6*ones(1,Np);    % 2 µm
Vc        = 1e-6;

phi  = zeros(1,Np);
S0c  = zeros(1,Np);
uc   = zeros(1,Np);
Vc_c = 1e-14*ones(1,Np);
v0c  = 6e-6*ones(1,Np);

% Stick/Slip complementarity
ENFORCE_STICK   = false;
TAU_LOCK_MARG   = 1000;
TAU_UNLOCK_MARG = 100;
STUCK = false(1,Np);
NO_RELOCK_AFTER_SLIP = false;
EVER_UNLOCKED = false(1,Np);

% σ' smoothing on centers (gentle)
SIG_SMOOTH_ON    = true;
SIG_SMOOTH_TYPE  = 'helmholtz';
SIG_SMOOTH_LCW   = 6;

% ---- Onset-only stronger σ′ smoothing (extra belt & suspenders) ----
STRONG_SIG_ONSET       = true;   % master toggle
SIG_STRONG_FACTOR      = 3.0;    % >1 ⇒ stronger smoothing (L_SIG × factor)
SIG_ONSET_T_LEAD       = 0.7;    % s before INJ_T0 to start blending in
SIG_ONSET_T_TAIL       = 8.0;    % s after INJ_T0 to fade back out
SIG_ONSET_GATE_WIDTH   = 1.0;    % s, smoothness of on/off gating (tanh width)

% ===== Front tracking controls (for overlay on log10|V| tile) =====
OVERLAY_FRONTS   = true;
OVERLAY_KKC1_ON_V = true;     % optional: overlay k/kc = 1 on log10|V| tile too

V_FRONT_THR   = 1e-6;         % [m/s] threshold defining the "active" patch edge
FRONT_MIN_PTS = 3;            % require at least this many contiguous active cells to accept a front

%% --------- SPECTRAL |k| KERNEL (centers) ---------
k    = (2*pi/(Np*dxx)) * [0:floor(Np/2), -ceil(Np/2)+1:-1];
k_eff = (2/dxx) * abs(sin(0.5*dxx*k));
Kk    = 0.5*mu * k_eff;
EVEN_NP = mod(Np,2) == 0;
Hdrive = 1.7; Kk(1) = mu/Hdrive;
if EVEN_NP, Kk(Np/2+1) = 0; end

% σ′ smoothing kernel (centers)
L_SIG  = SIG_SMOOTH_LCW * dxx;
Hsig   = ones(size(k_eff));
if SIG_SMOOTH_ON
    if strcmpi(SIG_SMOOTH_TYPE,'helmholtz')
        Hsig = 1 ./ (1 + (L_SIG * k_eff).^2);
    else
        Hsig = exp(-(L_SIG * k_eff).^2);
    end
    if EVEN_NP, Hsig(Np/2+1) = 0; end
end
HSIG_row = reshape(Hsig, 1, []);

% Stronger σ′ smoothing kernel (for onset-only blend)
if SIG_SMOOTH_ON
    L_SIG_STRONG = SIG_STRONG_FACTOR * L_SIG;
    Hsig_strong  = ones(size(k_eff));
    if strcmpi(SIG_SMOOTH_TYPE,'helmholtz')
        Hsig_strong = 1 ./ (1 + (L_SIG_STRONG * k_eff).^2);
    else
        Hsig_strong = exp(-(L_SIG_STRONG * k_eff).^2);
    end
    if EVEN_NP, Hsig_strong(Np/2+1) = 0; end
else
    Hsig_strong = ones(size(k_eff));
end
HSIG_STRONG_row = reshape(Hsig_strong, 1, []);


% --- Soft de-alias / taper (use ONE smooth cosine window everywhere) ---
kmax = max(abs(k));
kcut = 0.48*kmax;     % was 0.48*kmax  → a touch earlier cutoff
roll = 0.55;          % was 0.55       → wider, smoother shoulder

taper = ones(size(k));
band  = (abs(k) >= (1-roll)*kcut) & (abs(k) <= kcut);
taper(abs(k) > kcut) = 0;
taper(band) = 0.5*(1 + cos(pi*(abs(k(band)) - (1-roll)*kcut)/(roll*kcut)));

TP_row = reshape(taper,1,[]);        % for storage/plot de-alias (unchanged use)

% --- Use the SAME taper for velocity de-alias instead of a hard mask ---
PM_row = TP_row;                      % <- key change (was a 0/1 hard cutoff)

% choose kpass consistent with the start of the taper shoulder
kpass  = (1 - roll) * kcut;          % unchanged logic
if EVEN_NP, taper(Np/2+1) = 0; end   % also zero Nyquist safely


% Helmholtz regularization of |k| kernel
HELMHOLTZ_REG = true;
L_HELM = 3*dxx;
Kk_use = iff(HELMHOLTZ_REG, Kk ./ (1 + (L_HELM*k_eff).^2), Kk);

%% -------- COUPLING CONTROL (make shear respond fast) --------
COUPLING_MODE  = 'two_way';   % 'two_way' | 'ramp_sigma' | 'freeze_sigma'
SIGCOUP_T0     = INJ_T0;
SIGCOUP_TW     = 300.0;

% Prakash–Clifton memory
USE_PRAKASH_CLIFTON = true;
PC_VEL_FLOOR = 1e-8;
PC_TAU_MIN   = 5e-4;
PC_ONLY_WHEN_FAST = true;
V_FAST   = 3e-4;
PC_TAU_SLOW = 5e-2;
V_WIDTH     = 2e-4;

%% ------------ Pressure model (simple) ------------
P_amb = 1e5;     % Pa

% --- state for low-pass of commanded Pw (must be after P_amb) ---
Pw_eff = P_amb;

% Initial p & σ′
r0_init = 0.0005;                  % small pre-load ratio of σn0 at injector
p       = r0_init*sig_n0(:);
p_row   = p(:)';  
sig_n_nodes = max(1e4, sig_n0 - p_row);
sig_c = 0.5*(sig_n_nodes(1:end-1) + sig_n_nodes(2:end));
sig_c_pc = sig_c;
Lpc = 2*mean(L_char);

% Baseline effective normal stress (centers) for RSF decoupling
sig_c_baseline = 0.5*(sig_n0(1:end-1) + sig_n0(2:end));
sig_rsf_prev = sig_c_baseline;

%% ======== Load & prepare injection CSV (robust) ========
injPwFromCSV = [];
csv_time_shift = 0; csv_t0_detect = NaN;
if USE_CSV_INJECTION
    Dcsv = readmatrix(CSV_FILE);
    if size(Dcsv,2) < max(CSV_TIME_COL, CSV_VALUE_COL)
        error('CSV file has only %d cols; need at least %d.', size(Dcsv,2), max(CSV_TIME_COL, CSV_VALUE_COL));
    end
    csv_t = Dcsv(:, CSV_TIME_COL);
    csv_y = Dcsv(:, CSV_VALUE_COL);
    good  = isfinite(csv_t) & isfinite(csv_y);
    csv_t = csv_t(good);
    csv_y = csv_y(good);
    [csv_t, ord] = sort(csv_t(:)); csv_y = csv_y(ord);

    unitKey = canon_key(CSV_UNITS);
    if strcmp(unitKey,'ratio')
        csv_p = csv_y * sig_n0(i0)/2;   % ratio to σn0/2
    elseif strcmp(unitKey,'mpa')
        csv_p = csv_y * 1e6;
    elseif strcmp(unitKey,'kpa')
        csv_p = csv_y * 1e3;
    else
        error('CSV_UNITS must be ratio/MPa/kPa. Got "%s"', unitKey);
    end

    if strcmpi(canon_key(CSV_ALIGN_MODE),'auto')
        dtc = diff(csv_t); dpc = diff(csv_p);
        dtc(dtc==0) = eps;
        slope = dpc ./ dtc;
        nsm = max(11, 2*floor(0.01*numel(slope))+1);
        ker = ones(nsm,1)/nsm;
        slope_s = conv(slope, ker, 'same');
        s0  = robust_std(slope_s);
        thr = max(5*s0, 1e-9*max(abs(csv_p)));
        idx = find(slope_s > thr, 1, 'first');
        csv_t0_detect = iff(isempty(idx), CSV_ALIGN_T_CSV, csv_t(idx));
    else
        csv_t0_detect = CSV_ALIGN_T_CSV;
    end

    % align CSV ramp start to INJ_T0
    csv_time_shift = -INJ_T0 + csv_t0_detect;

    injPwFromCSV = @(t_sim) local_interp_hold(csv_t, csv_p, t_sim + csv_time_shift, CSV_HOLD_ENDPOINTS);
    fprintf('CSV ramp start ~ %.3f s (CSV). Aligned to %.3f s (sim). Shift = %+g s.\n', ...
        csv_t0_detect, INJ_T0, csv_time_shift);
end

%% ------------- RECORDS -------------
t_rec = []; Vmax_rec = []; dt_rec = [];
Pf_taps = [];  Pinj_node = []; Pinj_cmd = [];
Tau_block = []; Tau_block_norm = [];

% simple live plot of pressures & block shear
if LIVE_PROBES
    figure(1); clf; hold on; grid on;
    xlabel('Time (s)'); set(gca,'FontSize',13);
    yyaxis left
    ylabel('Pressure / \sigma_{n0} (dimensionless)');
    h_inj = plot(NaN,NaN,'b','LineWidth',1.8,'DisplayName','P_{inj}/\sigma_{n0}');
    h_p1  = plot(NaN,NaN,'k--','LineWidth',1.5,'DisplayName','Tap1');
    h_p2  = plot(NaN,NaN,'k:','LineWidth',1.5,'DisplayName','Tap2');
    yyaxis right
    ylabel('Block shear (MPa)');
    h_blk = plot(NaN,NaN,'g','LineWidth',1.8,'DisplayName','Block shear (MPa)');
    legend('Location','northwest');
    yyaxis left
    drawnow;
end

% === 2-D recorder (minimal) ===
SAVE_2D   = true;
REC_EVERY = 1;
X_STRIDE  = 1;
CHUNK_SNAP = 4000;

keep  = 1:X_STRIDE:Np;
nkeep = numel(keep);

T2d     = zeros(CHUNK_SNAP,1);
V2d     = zeros(CHUNK_SNAP,nkeep,'single');   % |V| on centers
P2d     = zeros(CHUNK_SNAP,Nx,'single');      % p on nodes (raw)
Tau2d   = zeros(CHUNK_SNAP,nkeep,'single');   % τ_bal = τ_el − ηV on centers
TauFI2d = zeros(CHUNK_SNAP,nkeep,'single');   % τ_fault_interaction = τ_bal − τ_drive (no spring)
% --- Add 2D buffers for frictional strength and d(tau) ---
TauStr2d = zeros(CHUNK_SNAP, nkeep, 'single');   % τ_strength = (μ_static + b φ) σ'
TauY2d    = zeros(CHUNK_SNAP, nkeep, 'single');   % τ_y = μ(V,θ) σ' (dynamic RSF strength)
dTau2d   = zeros(CHUNK_SNAP, nkeep, 'single');   % time-difference of τ_bal (per saved row)

% --- synthetic strain-gauge standoff continuation ---
% A strain gauge sits a normal distance Y0_GAUGE off the slip plane. The
% elastic field from interface slip decays into the bulk as exp(-|k|*y0),
% so the gauge stress is the converged on-fault elastic traction passed
% through a wavenumber low-pass of width ~y0. We continue the converged
% elastic stress (tau_el_end): on slipping points it equals tau_y by force
% balance, but on LOCKED points it rises interseismically as the medium
% reloads -- the elastic loading signal that tau_y (frictional resistance)
% does not carry. Off-fault it can exceed the local on-fault strength via
% wavenumber mixing, as a real gauge offset from the fault does.
Y0_GAUGE = 0.030;                                 % [m] effective gauge standoff
Gauge2d  = zeros(CHUNK_SNAP, nkeep, 'single');    % tau_gauge = lowpass(tau_el, y0) on centers
n2d     = 0;

%% ------------- Time stepping -------------
FAC_phi   = 0.01;      % RSF dt cap factor
DT_DEBUG  = true;
t0_load   = 190;       % stop loading

phi(:) = log(Vc ./ v0c);
% steady state for Dieterich aging in your log variable
phi = phi + 0.02*randn(size(phi));

%phi = log(L_char ./ Vc)
time=0; nstep=0;

% Time-step statistics for diagnostics
nsteps_vfast = 0;    % steps with dt <= 0.5ms (very fast ruptures)
nsteps_fast = 0;     % steps with 0.5ms < dt <= 1ms (fast ruptures)
nsteps_moderate = 0; % steps with 1ms < dt <= 5ms (moderate events)
nsteps_slow = 0;     % steps with dt > 5ms (slow phases)

% handy index helpers
i2N   = 2:Nx;
i1Nm1 = 1:Nx-1;
i2Nm1 = 2:Nx-1;

% precompute seed window indices
j0_seed    = 1 + round(x0_inj/dxx - 0.5);
half_win   = max(1, round(SEED_HALF_WINDOW_M / dxx));
j1_seed    = max(1, j0_seed-half_win);
j2_seed    = min(Np, j0_seed+half_win);
seed_mask0 = false(1,Np); seed_mask0(j1_seed:j2_seed) = true;
xPe =log10(abs(V_ADVECT) * L / D_CONST)
xDa  = log10(LAMBDA_LEAK * L^2 / D_CONST)

while time <= end_time
    nstep = nstep + 1;

    % --- dt caps from RSF ---
    Vmax   = max(1e-14, max(abs(Vc_c)));
    dt_rsf = FAC_phi * min(L_char) / Vmax;
    
    % Adaptive timestepping based on velocity magnitude
    if Vmax > V_FAST_THRESHOLD
        % During ANY rupture event, use much smaller timestep
        dt_max_local = DT_MAX_FAST;
    else
        % Normal phases
        dt_max_local = DT_MAX;
    end
    
    dt = min([dt_max_local, max(DT_FLOOR, dt_rsf)]);
    
    % Additional safety limits - aggressive for capturing speed variations
    if Vmax > 1e-3
        dt = min(dt, 2e-4);  % 0.2 ms for very fast events
    elseif Vmax > 1e-4
        dt = min(dt, 5e-4);  % 0.5 ms for fast events  
    elseif Vmax > 1e-5
        dt = min(dt, 1e-3);  % 1 ms for moderate events (800s event gets fine resolution)
    elseif Vmax > 1e-6
        dt = min(dt, 2e-3);  % 2 ms for slow nucleation
    end
    
    if time < t0_load && time + dt > t0_load, dt = t0_load - time; end
    
    % Track timestep statistics
    if dt <= 5e-4
        nsteps_vfast = nsteps_vfast + 1;
    elseif dt <= 1e-3
        nsteps_fast = nsteps_fast + 1;
    elseif dt <= 5e-3
        nsteps_moderate = nsteps_moderate + 1;
    else
        nsteps_slow = nsteps_slow + 1;
    end

    % ---- plate drive schedule ----
    if time < t0_load
        v0c_step = v0c;
    elseif time < t0_load + T_LOAD_OFF
        s = 1 - (time - t0_load)/T_LOAD_OFF;
        v0c_step = s * v0c + (1 - s) * V0_AFTER;
    else
        v0c_step = V0_AFTER;
    end
%     if Vmax > 1e-4 && Vmax < 5e-4  % Near yield
%     fprintf('t=%.2f: phi=%.3f, theta=%.4f, V=%.2e, mu_eff=%.4f, tau=%.3f MPa\n', ...
%             time, mean(phi), mean(exp(phi)), Vmax, ...
%             mean(mu_static + b.*phi), mean((mu_static + b.*phi).*sig_rsf_now)*1e-6);
%     pause(0.1);
%     end
    % ==== RSF Stage-1 predictor ====
    delta_n   = S0c - uc;
    tau_el_n  = elastic_tau(delta_n, Kk_use, taper, true);

    exp_term_n = exp(-(mu_static + b.*phi)./a_arr);
    A3_n       = max(1e-30, 2*Vc .* exp_term_n);
    A2_n       = a_arr .* sig_rsf_prev;

    V1_raw = Halley1_vec_RS_row(0, -eta_eff, A2_n, A3_n, tau_el_n/mu, ...
                                mu, max(1e-14,Vc_c), 0, PM_row, EVEN_NP);
    % PREDICTOR: de-alias only (no SVV here)
    V1 = applyPmask_row(V1_raw, PM_row, EVEN_NP);

    % ==== PRESSURE UPDATE (BE, upwind adv., constant D + leak + Robin injector) ====
    dt_sub = dt;
    inv_dx = 1/dxx; inv_dx2 = inv_dx^2;

    p_old = p;
    lower = zeros(Nx,1); main = zeros(Nx,1); upper = zeros(Nx,1); rhs = zeros(Nx,1);

    % coefficients
    % add tiny artificial diffusion to smooth upwind stair-step
    D_art = 0.5 * abs(V_ADVECT) * dxx;
    rD    = (D_CONST + D_art) * dt_sub * inv_dx2;
    rA    = abs(V_ADVECT) * dt_sub * inv_dx;

    adv_pos = (V_ADVECT >= 0);
    for i = 2:Nx-1
        % ---- bidirectional away from injector (node-based) ----
    if i <= i0
        Vloc = -abs(V_ADVECT);   % left side: drift left
    else
        Vloc =  abs(V_ADVECT);   % right side: drift right
    end

    rA = abs(Vloc) * dt_sub * inv_dx;   % local Courant number (magnitude)
    adv_pos = (Vloc >= 0);
        if adv_pos
            lower(i) = -(rA + rD);     % upwind: (p_i - p_{i-1})
            main(i)  = 1 + rA + 2*rD;
            upper(i) = -rD;
        else
            lower(i) = -rD;            % upwind: (p_{i+1} - p_i)
            main(i)  = 1 + rA + 2*rD;
            upper(i) = -(rA + rD);
        end
        rhs(i) = p_old(i);
    end

    % injection pressure Pw at t_is
    t_is = time + dt_sub;

    % ---- Switch b to post-injection value at injection onset ----
    if B_FACTOR_POST_INJ ~= 1.0 && t_is >= INJ_T0 && any(b ~= b_post)
        b = b_post;
        fprintf('  b increased by factor %.2f at t = %.1f s (injection onset)\n', ...
            B_FACTOR_POST_INJ, t_is);
    end

    if isempty(injPwFromCSV)
        T_r0=0; T_r1=500;
        Pw_csv = r0_init*sig_n0(i0) + (0.5*sig_n0(i0)-r0_init*sig_n0(i0)) * ...
                 min(1,(t_is-T_r0)/max(T_r1-T_r0,1e-9));
    else
        Pw_csv = injPwFromCSV(t_is);
    end
    if GATE_INJECTION
        s   = (t_is - INJ_T0)/max(INJ_TW,1e-6);
        gate= 0.5*(1 + tanh(3*s));
        Pw  = P_amb + gate*(Pw_csv - P_amb);
    else
        Pw  = Pw_csv;
    end

    % temporal low-pass of injection command
    alpha_pw = 1 - exp(-dt_sub/max(TAU_PW_LP,1e-6));
    Pw_eff   = (1-alpha_pw)*Pw_eff + alpha_pw*Pw;

    % ---- leak to ambient: add to main/rhs BEFORE solving ----
    if LAMBDA_LEAK > 0
        leak = LAMBDA_LEAK * dt_sub;
        idx  = true(Nx,1); idx([1, Nx]) = false;   % interior nodes (including near injector)
        main(idx) = main(idx) + leak;
        rhs(idx)  = rhs(idx)  + leak * P_amb;
    end

    % Dirichlet at ends only
    main(1)=1;   lower(1)=0;   upper(1)=0;   rhs(1)=P_amb;
    main(Nx)=1;  lower(Nx)=0;  upper(Nx)=0;  rhs(Nx)=P_amb;
    
    % Dirichlet at ends only
    main(1)=1; lower(1)=0; upper(1)=0; rhs(1)=P_amb;
    main(Nx)=1; lower(Nx)=0; upper(Nx)=0; rhs(Nx)=P_amb;

    % Robin/Gaussian injector (soft source distributed on nodes)
    if USE_ROBIN_INJ
        add = dt_sub * H_WELL;
        main = main + add * w_inj;            % Nx×1
        rhs  = rhs  + add * (Pw_eff) * w_inj; % Nx×1
    else
        main(i0)=1; lower(i0)=0; upper(i0)=0; rhs(i0)=Pw_eff;
    end


    % solve
    p = thomas_tridiag(lower, main, upper, rhs);

    % ==== Effective σ′ (nodes->centers) ====
    % nodes -> centers
    p_row       = p(:)'; 
    sig_n_nodes = max(1e4, sig_n0 - p_row);
    sig_c_raw   = 0.5*(sig_n_nodes(1:end-1) + sig_n_nodes(2:end));
    sig_c_raw   = 0.25*[sig_c_raw(1), sig_c_raw(1:end-1)] + 0.5*sig_c_raw + 0.25*[sig_c_raw(2:end), sig_c_raw(end)];
    sig_c_lp    = spectral_filter_row(sig_c_raw, HSIG_row, EVEN_NP);     % base low-pass

    % Onset-only stronger σ′ (hat window around INJ_T0)
    if STRONG_SIG_ONSET && SIG_SMOOTH_ON
        sig_c_lp_strong = spectral_filter_row(sig_c_raw, HSIG_STRONG_row, EVEN_NP);
        t_on  = INJ_T0 - SIG_ONSET_T_LEAD;
        t_off = INJ_T0 + SIG_ONSET_T_TAIL;
        w_on  = 0.5*(1 + tanh((time - t_on )/max(SIG_ONSET_GATE_WIDTH,1e-9)));
        w_off = 0.5*(1 - tanh((time - t_off)/max(SIG_ONSET_GATE_WIDTH,1e-9)));
        w_hat = max(0, min(1, w_on .* w_off));
        sig_c_lp = (1 - w_hat).*sig_c_lp + w_hat.*sig_c_lp_strong;
    end

    % Prakash–Clifton on the (possibly strengthened) low-pass σ′
    sig_c_pc_prev = sig_c_pc;
    if USE_PRAKASH_CLIFTON
        Vpc       = abs(V1);
        w         = 0.5*(1 + tanh((Vpc - V_FAST)/max(V_WIDTH,1e-12)));
        rate_fast = min(Vpc./max(Lpc,1e-12), 1/max(PC_TAU_MIN,1e-9));
        rate_slow = 1/max(PC_TAU_SLOW,1e-9);
        rate      = (1-w).*rate_slow + w.*rate_fast;
        sig_c_pc  = sig_c_lp + (sig_c_pc_prev - sig_c_lp).*exp(-rate*dt);
    else
        sig_c_pc  = sig_c_lp;
    end


    %% RSF-effective σ′ blend
    mode_key = canon_key(COUPLING_MODE);
    t_mid = time + 0.5*dt;
    if strcmp(mode_key,'freeze_sigma')
        alpha_sig = 0.0;
    elseif strcmp(mode_key,'two_way')
        alpha_sig = 1.0;
    else
        s = (t_mid - SIGCOUP_T0) / max(SIGCOUP_TW, 1e-6);
        alpha_sig = 0.5*(1 + tanh(3*s));
    end
    sig_rsf_now = (1 - alpha_sig).*sig_c_baseline + alpha_sig.*sig_c_pc;

   
    % ==== RSF Stage-2 corrector (IMEX-lite) ====
    S0_mid  = S0c + 0.5*dt*v0c_step;
    V_it    = V1;
    A2_corr = a_arr .* sig_rsf_now;
    A3_corr = A3_n;

    IMEX_ITERS = 10; IMEX_RELAX = 0.20; IMEX_TOL = 5e-4;
    for itp = 1:IMEX_ITERS
        u_mid      = uc  + 0.5*dt*V_it;
        tau_el_mid = elastic_tau(S0_mid - u_mid, Kk_use, taper, true);
        V_new_raw  = Halley1_vec_RS_row(0, -eta_eff, A2_corr, A3_corr, ...
                                        tau_el_mid/mu, mu, max(1e-14,V_it), 0, PM_row, EVEN_NP);
        % CORRECTOR: de-alias only mid-iteration (no SVV inside the loop)
        V_new = applyPmask_row(V_new_raw, PM_row, EVEN_NP);

        if max(abs(V_new - V_it)) <= IMEX_TOL*max(1e-14, max(abs(V_it))), V_it = V_new; break; end
        V_it = (1-IMEX_RELAX)*V_it + IMEX_RELAX*V_new;
    end

    % Final single SVV/viscous filter application for this global step
    params = svv_params(time, INJ_T0, Vmax);
    V2 = vel_phys_filter_row(V_it, k, kpass, PM_row, dt, ...
         struct('nu',params.nu,'beta',params.beta,'m',params.m,'ks_frac',params.ks_frac), EVEN_NP);

    % ==== Stick/slip complementarity after load stop ====
    if time >= t0_load && ENFORCE_STICK
        tau_try = tau_el_mid - eta_eff.*V2;     % τ_el − ηV
        mu_hat  = mu_static + b.*phi;           % aged friction coefficient (centers)
        tau_str = mu_hat .* sig_rsf_now;        % strength with state

        want_stick  = abs(tau_try) <= (tau_str - TAU_LOCK_MARG);
        want_unlock = abs(tau_try) >= (tau_str + TAU_UNLOCK_MARG);

        % No re-sticking after injection (strong response)
        if NO_STICK_AFTER_INJECTION && time >= INJ_T0
            want_stick(:) = false;
            STUCK(:)      = false;
        end

        % Gentle unlock seeding near injector to kick-start slip
        if UNLOCK_SEED && time >= (INJ_T0 + SEED_POST_T) && (~SEED_ONCE_ONLY || ~SEED_DONE)
            idx = seed_mask0;
            overshoot = max(0, abs(tau_try(idx)) - (tau_str(idx) + TAU_UNLOCK_MARG));
            vseed     = UNLOCK_SEED_GAIN * overshoot ./ max(eta_eff, 1e-12);
            vseed     = min(vseed, VSEED_CAP);

            if TAU_SEED_FADE > 0
                fade = exp(-(time-(INJ_T0+SEED_POST_T))/TAU_SEED_FADE);
                vseed = fade .* vseed;
            end

            V2(idx)   = sign(tau_try(idx)) .* max(abs(V2(idx)), vseed);

            if SEED_ONCE_ONLY && any(vseed > 0)
                SEED_DONE = true;
            end
        end
    end

    % ==== end-of-step updates ====
    uc   = uc  + 0.5*dt*(V1 + V2);
    S0c  = S0c + dt*v0c_step;
    phi  = exact_age(phi, V2, dt, L_char, Vc,time);
    Vc_c = V2;
    if time >= t0_load && ENFORCE_STICK
        uc(STUCK)  = uc(STUCK);
        phi(STUCK) = exact_age(phi(STUCK), 0*phi(STUCK), dt, L_char(STUCK), Vc, time);
        Vc_c(STUCK)= 0;
    end

    % ---- diagnostics ----
    delta_end  = S0c - uc;
    tau_el_end = elastic_tau(delta_end, Kk_use, taper, true);
    tau_blk    = mean(tau_el_end - eta_eff.*Vc_c);   % balanced traction

    % ---- 2-D recorder write ----
    if SAVE_2D && mod(nstep,REC_EVERY)==0
        if n2d == size(T2d,1)
            add = CHUNK_SNAP;
            T2d   = [T2d;   zeros(add,1)];
            V2d   = [V2d;   zeros(add, numel(keep), 'single')];
            P2d   = [P2d;   zeros(add, Nx,          'single')];
            Tau2d = [Tau2d; zeros(add, numel(keep), 'single')];
            % --- grow new arrays too ---
            TauFI2d  = [TauFI2d;  zeros(add, numel(keep), 'single')];
            TauStr2d = [TauStr2d; zeros(add, numel(keep), 'single')];
            dTau2d   = [dTau2d;   zeros(add, numel(keep), 'single')];
            Gauge2d  = [Gauge2d;  zeros(add, numel(keep), 'single')];
        end
        n2d = n2d + 1;
        T2d(n2d)       = time + dt;                         % stamp row at end of step
        V2d(n2d,:)     = single(abs(Vc_c(keep)));           % |V| (centers)
        P2d(n2d,:)     = single(p(:).');                    % p (nodes, raw)
        tau_bal        = (tau_el_end - eta_eff.*Vc_c);      % τ_bal (centers)
        Tau2d(n2d,:)   = single(tau_bal(keep));

        % --- Fault-interaction stress: remove uniform drive contribution ---
        % tau_bal = tau_fault_interaction + tau_drive
        % where tau_drive = Kk_use(1) * mean(S0c - uc) is the spatially
        % uniform spring loading from the drive. Subtracting it leaves only
        % the spatially heterogeneous fault-fault elastic interaction stress,
        % which is what the strain gauges measure (they are insensitive to
        % the uniform background loading since they measure relative changes).
        tau_drive_now     = Kk_use(1) * mean(S0c - uc);   % scalar Pa
        tau_fi            = tau_bal - tau_drive_now;       % 1×Np centers
        TauFI2d(n2d,:)    = single(tau_fi(keep));

        % --- Frictional strength τ_strength = (μ_static + b φ) σ′ (centers) ---
        mu_hat         = (mu_static + b.*phi);              % size 1×Np
        tau_strength   = mu_hat .* sig_rsf_now;             % centers
        TauStr2d(n2d,:)= single(tau_strength(keep));

        % Dynamic RSF strength using the SAME regularized RSF law as the solver:
        %   tau_y = sign(V) .* [ a .* sig' .* asinh(|V| / A3) ], with A3 = 2*Vc*exp(-(mu0 + b*phi)/a)
        exp_term_now = exp(-(mu_static + b.*phi)./a_arr);
        A3_now       = max(1e-30, 2*Vc .* exp_term_now);
        mu_inst      = a_arr .* asinh(max(abs(Vc_c),1e-20) / A3_now);
        tau_y_dyn    = mu_inst .* sig_rsf_now;  % positive magnitude
        TauY2d(n2d,:)= single( sign(Vc_c(keep)) .* tau_y_dyn(keep) );

        % --- Synthetic strain-gauge field: continue the converged ELASTIC stress ---
        % The gauge senses the bulk elastic shear stress, which on a LOCKED point
        % rises as the medium reloads between events (the interseismic loading
        % signal). tau_el_end is the elastic boundary-integral traction evaluated
        % on the converged end-of-step slip: where the fault slips it equals tau_y
        % by force balance, and on the locked rim ahead of the front it carries the
        % transferred elastic load that tau_y (frictional resistance) does not show.
        % It is already a signed field. The only overshoot is a brief end-of-step
        % transient during fast slip, confined to the co-seismic spikes.
        tau_conv     = tau_el_end;                         % 1×Np converged elastic stress (Pa)
        tau_gauge    = gauge_lowpass(tau_conv, dxx, Y0_GAUGE);  % 1×Np continued to y0
        Gauge2d(n2d,:) = single( tau_gauge(keep) );

        % --- Shear-stress variation Δτ over time (simple backward difference) ---
        if n2d > 1
            dTau2d(n2d,:) = single( Tau2d(n2d,:) - Tau2d(n2d-1,:) );
        else
            dTau2d(n2d,:) = single(0*Tau2d(n2d,:));
        end
    end


    % ---- series recorder ----
    time = time + dt;
    t_rec(end+1,1)    = time;
    Vmax_rec(end+1,1) = max(abs(Vc_c));
    dt_rec(end+1,1)   = dt;

    Pf_taps(end+1,1:numel(tap_node)) = p(tap_node).';
    Pinj_node(end+1,1)  = p(i0);

    % commanded (gated + aligned) injector for plot
    if isempty(injPwFromCSV)
        Pw_csv_plot = Pw_csv;
    else
        Pw_csv_plot = injPwFromCSV(time);
    end
    if GATE_INJECTION
        s_plot = (time - INJ_T0)/max(INJ_TW,1e-6);
        g_plot = 0.5*(1 + tanh(3*s_plot));
        Pinj_cmd(end+1,1) = P_amb + g_plot*(Pw_csv_plot - P_amb);
    else
        Pinj_cmd(end+1,1) = Pw_csv_plot;
    end

    Tau_block(end+1,1)      = tau_blk;
    Tau_block_norm(end+1,1) = tau_blk / sig_n0(i0);

    % quick live plot
    if LIVE_PROBES && (nstep==1 || mod(nstep,25)==0)
        plot_t = t_rec;
        set(h_inj,'XData',plot_t,'YData',Pinj_cmd./sig_n0(i0));
        if numel(tap_node) >= 1
            set(h_p1,'XData',plot_t,'YData',Pf_taps(:,1)./sigbar_for_plot);
        end
        if numel(tap_node) >= 2
            set(h_p2,'XData',plot_t,'YData',Pf_taps(:,2)./sigbar_for_plot);
        end
        ax = ancestor(h_blk,'axes'); yyaxis(ax,'right');
        set(h_blk,'XData',plot_t,'YData',1e-6*Tau_block);
        yyaxis(ax,'left');
        drawnow limitrate nocallbacks
    end

    % carry RSF σ′ to next predictor
    sig_rsf_prev = sig_rsf_now;
end

%% ===== TIMESTEP DIAGNOSTIC =====
fprintf('\n=== TIMESTEP STATISTICS ===\n');
fprintf('Total steps: %d\n', nstep);
fprintf('  Very fast (dt <= 0.5ms):  %d steps (%.1f%%) - HIGHEST RESOLUTION\n', ...
    nsteps_vfast, 100*nsteps_vfast/nstep);
fprintf('  Fast (0.5-1ms):           %d steps (%.1f%%) - HIGH RESOLUTION\n', ...
    nsteps_fast, 100*nsteps_fast/nstep);
fprintf('  Moderate (1-5ms):         %d steps (%.1f%%)\n', ...
    nsteps_moderate, 100*nsteps_moderate/nstep);
fprintf('  Slow (dt > 5ms):          %d steps (%.1f%%) - COARSE RESOLUTION\n', ...
    nsteps_slow, 100*nsteps_slow/nstep);
fprintf('\n=> For comparing event speeds, need enough "Very fast" + "Fast" steps\n');
fprintf('=> Current settings should capture events at 800s with finer resolution\n\n');

%% ----------- SIMPLE 1-D DIAGNOSTIC PLOTS -------------
figure(2); clf;
plot(t_rec, log10(Vmax_rec+1e-20),'k','LineWidth',1.2);
grid on; xlabel('Time [s]'); ylabel('log_{10} V_{max}');

figure(3); clf; hold on; box on
inj_col = find(tap_node == i0, 1);
nTaps   = size(Pf_taps, 2);
if ~isempty(inj_col), remote_idx = setdiff(1:nTaps, inj_col, 'stable'); else, remote_idx = 1:nTaps; end
lbl = {'Injector node'};
clr = lines(1 + numel(remote_idx));
plot(t_rec, Pinj_node./sig_n0(i0), 'LineWidth',1.8, 'Color', clr(1,:), 'DisplayName', lbl{1});
for j = 1:numel(remote_idx)
    col = remote_idx(j);
    plot(t_rec, Pf_taps(:,col)./sigbar_for_plot, 'LineWidth',1.8, 'Color', clr(j+1,:), ...
         'DisplayName', sprintf('Tap %.0f mm', round(1e-3*tap_pos_m(remote_idx(j))*1e3)));
end
xlabel('Time (s)'); ylabel('P / \sigma_{n0}'); grid on; legend('Location','best');

figure(4); clf; hold on; box on
plot(t_rec, Pinj_cmd*1e-6,'b--','LineWidth',1.6,'DisplayName','Commanded Pw (MPa)');
plot(t_rec, Pinj_node*1e-6,'b-','LineWidth',1.8,'DisplayName','Injector node (MPa)');
xlabel('Time (s)'); ylabel('Pressure (MPa)'); grid on; legend('Location','best');

if PLOT_BLOCK_SHEAR
    figure(5); clf; hold on; box on;
    yyaxis left
    plot(t_rec, 1e-6*Tau_block,'k','LineWidth',1.6); ylabel('Block shear (MPa)');
    yyaxis right
    plot(t_rec, Pinj_node*1e-6,'b','LineWidth',1.6); ylabel('Injector Pressure (MPa)');
    xlabel('Time (s)'); title('Block shear (avg \tau_{bal}) vs Injector Pressure');
    grid on
end

% === 2-D SPACE–TIME PLOTS (true time) ===
if SAVE_2D && n2d>0
    t_snap = T2d(1:n2d);
    keep_rows = [true; diff(t_snap) > 0];
    t_snap    = t_snap(keep_rows);

    Vsnap  = double(V2d(keep_rows,:));
    Psnap  = double(P2d(keep_rows,:));
    Tausnap= double(Tau2d(keep_rows,:));

    PLOT_TIME_MODE = 'true';
    TIME_SMOOTH_WIN = 0;
    TRUE_ROWS_CAP   = 500000;

    [V2d_p,  t_plot] = make_time_grid(t_snap, Vsnap,   'true', TIME_SMOOTH_WIN, TRUE_ROWS_CAP);
    [P2d_p,  ~     ] = make_time_grid(t_snap, Psnap,   'true', TIME_SMOOTH_WIN, TRUE_ROWS_CAP);
    [Tau_p,  ~     ] = make_time_grid(t_snap, Tausnap, 'true', TIME_SMOOTH_WIN, TRUE_ROWS_CAP);

    x_cent = (dxx*(1:Np)-0.5*dxx); x_cent = x_cent(keep);
    x_node = (0:dxx:L);
    dxL = mean(diff(x_cent));

    % Note: Front tracking is done in the main section below (lines ~850-1007)
    % No need for redundant tracking here
    
    figure(7); clf; tl = tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
    ax1 = nexttile; imagesc(x_cent, t_plot, log10(V2d_p + 1e-20)); set(ax1,'YDir','normal'); colorbar;
    title('log_{10}|V| (m/s)'); xlabel('x (m)'); ylabel('Time (s)');

    ax2 = nexttile; imagesc(x_node, t_plot, 1e-6*P2d_p); set(ax2,'YDir','normal'); colorbar;
    title('Pressure p (MPa)');   xlabel('x (m)'); ylabel('Time (s)');

    ax3 = nexttile; imagesc(x_cent, t_plot, 1e-6*Tau_p); set(ax3,'YDir','normal'); colorbar;
    title('\tau_{bal} (MPa)');   xlabel('x (m)'); ylabel('Time (s)');
end

%% ============ PUBLICATION-QUALITY FIGURES (cbrewer2) ============

% ---- Colormap: single shared redblue diverging map for ALL panels ----
% All four space-time panels (A-D) use the same red-white-blue colormap
% so the figure has a unified visual language matching the lab figures.
% cbrewer2 RdBu gives a slightly nicer diverging map if available;
% otherwise the built-in redblue helper (defined at end of file) is used.
 addpath('/Users/luc/Documents/ChasInjection/LongRangeInjection/cbrewer2');
if exist('cbrewer2','file')==2
    CT_all = flipud(cbrewer2('RdBu', 256));  % flip: red=high, blue=low
else
    CT_all = redblue(256);   % built-in helper at bottom of file
end
CT = CT_all;   % alias so any remaining diagnostic figures still work


% --- nice defaults for publication ---
set(0,'defaultAxesFontName','Helvetica','defaultTextFontName','Helvetica');
set(0,'defaultAxesFontSize',14,'defaultTextFontSize',14);
set(0,'defaultLineLineWidth',1.6);
set(0,'defaultFigureColor','w');

% --- build "true-time" matrices with your existing helper (already in file) ---
t_snap = T2d(1:n2d);
keep_rows = [true; diff(t_snap) > 0];
t_snap    = t_snap(keep_rows);

Vmat   = double(V2d(keep_rows,:));
Pmat   = double(P2d(keep_rows,:));
Taumat = double(Tau2d(keep_rows,:));
TauFImat = double(TauFI2d(keep_rows,:));   % fault-interaction stress (no spring)
Tstr   = double(TauStr2d(keep_rows,:));
TauY  = double(TauY2d(keep_rows,:));
dTmat  = double(dTau2d(keep_rows,:));
Gaugemat = double(Gauge2d(keep_rows,:));   % τ_gauge (continued τ_y) on centers

% Regrid to uniform-in-time visualization (uses your helper):
[V2d_p,  t_plot] = make_time_grid(t_snap, Vmat,    'true', 0, TRUE_ROWS_CAP);
[P2d_p,  ~     ] = make_time_grid(t_snap, Pmat,    'true', 0, TRUE_ROWS_CAP);
[Tau_p,  ~     ] = make_time_grid(t_snap, Taumat,  'true', 0, TRUE_ROWS_CAP);
[TauFI_p,~     ] = make_time_grid(t_snap, TauFImat,'true', 0, TRUE_ROWS_CAP);
[Tstr_p, ~     ] = make_time_grid(t_snap, Tstr,    'true', 0, TRUE_ROWS_CAP);
[TauY_p, ~     ] = make_time_grid(t_snap, TauY,    'true', 0, TRUE_ROWS_CAP);
[dTau_p, ~     ] = make_time_grid(t_snap, dTmat,   'true', 0, TRUE_ROWS_CAP);
[Gauge_p,~     ] = make_time_grid(t_snap, Gaugemat,'true', 0, TRUE_ROWS_CAP);

% Space axes
x_cent = (dxx*(1:Np)-0.5*dxx); x_cent = x_cent(keep);
x_node = (0:dxx:L);

% ===== synthetic strain-gauge fields (continued τ_y at y0 = Y0_GAUGE) =====
% Gauge_p is the converged on-fault τ_y continued to the gauge standoff and
% regridded to t_plot. Δτ_gauge is referenced to the first row (a gauge reads
% CHANGE from a reference state); the deviation field removes the instantaneous
% spatial mean to expose migration (each row sums to zero).
Gauge_MPa  = 1e-6 * Gauge_p;                       % MPa, Nt×nkeep
DGauge     = Gauge_MPa - Gauge_MPa(1,:);           % Δτ_gauge from t(1) baseline
DGauge_dev = Gauge_MPa - mean(Gauge_MPa, 2);       % deviation from spatial mean
% ===== compute k/kc on centers from saved p =====
% Reconstruct sigma' on nodes then average to centers (no extra smoothing here)
sig_n0_nodes = sig_n0(:).';                                % 1×Nx (uniform in your runs)
sig_eff_nodes = max(1e4, sig_n0_nodes - P2d_p);            % Nt×Nx
sig_eff_cent  = 0.5*(sig_eff_nodes(:,1:end-1) + sig_eff_nodes(:,2:end));  % Nt×Np

% Keep only the recorded center columns
sig_eff_keep = sig_eff_cent(:, keep);                      % Nt×nkeep

% Critical stiffness kc(x,t) = (b-a)*sigma'/Dc
ba_keep  = (b_post(keep) - a_arr(keep));   % use post-injection b for k/kc
                                            % (b may have been increased at INJ_T0)
Dc_keep  = L_char(keep);                                   % 1×nkeep
kc_keep  = (sig_eff_keep .* ba_keep) ./ Dc_keep;           % Nt×nkeep   [Pa/m]

% System/loading stiffness k = mu/Hdrive  [Pa/m]
k_drive = mu / Hdrive;

% Ratio (dimensionless). Use log10 for dynamic range if you want.
kkc = k_drive ./ max(kc_keep, 1e-30);                      % Nt×nkeep
log10_kkc = log10(kkc);

%% ===== THEORETICAL RUPTURE SPEED ESTIMATE =====
fprintf('=== THEORETICAL ESTIMATES ===\n');
fprintf('Shear wave speed Cs = %.1f m/s\n', Cs);
fprintf('For dynamic ruptures, typical speeds: 0.7*Cs to 0.9*Cs = %.0f to %.0f m/s\n', ...
    0.7*Cs, 0.9*Cs);
fprintf('For slow slip events, typical speeds: 1e-3 to 10 m/s\n');

% Check if friction is velocity weakening (necessary for fast ruptures)
ab_mean = mean(a_arr - b);
fprintf('\nFriction properties:\n');
fprintf('  a-b (mean) = %.4f\n', ab_mean);
if ab_mean < 0
    fprintf('  => Velocity WEAKENING (can produce fast ruptures)\n');
else
    fprintf('  => Velocity STRENGTHENING (only slow slip)\n');
end

% Check nucleation size
L_nuc = mu * mean(L_char) / (mean(b - a_arr) * mean(sig_n0));
fprintf('  Nucleation size L* ~ %.3f m\n', L_nuc);
fprintf('  Domain size L = %.3f m\n', L);
if L > 3*L_nuc
    fprintf('  => Domain is large enough for rupture nucleation\n');
else
    fprintf('  => Domain may be too small - ruptures could be limited\n');
end
fprintf('\n');

%% ===== Bilateral rupture-front tracking (feeds the space-time front overlay) =====
fprintf('Starting bilateral front tracking...\n\n');

%% ===== RUPTURE FRONT TRACKING + SPEED DIAGNOSTICS (FIXED) =====
% Inputs (already in workspace):
%   V2d_p   : Nt x nkeep   (|V| on centers, aligned with t_plot)
%   t_plot  : Nt x 1
%   x_cent  : 1 x nkeep    (normalized x/L)
%   kkc     : Nt x nkeep   (k/kc on centers)
%   L       : physical length (m), for m/s speeds

Nt    = numel(t_plot);
xL    = x_cent(:);                % nkeep x 1
nkeep = numel(xL);

% ----------------- USER TUNING -----------------
% These parameters control how rupture fronts are detected and tracked

% 1) Event gating (global) - when to consider an "event" is happening
V_EVENT_ON  = 1e-7;   % [m/s] start tracking when max(|V|) exceeds this (LOWERED for continuous tracking)
V_EVENT_OFF = 1e-8;   % [m/s] stop tracking when max(|V|) drops below this (LOWERED)
                      % (Use hysteresis to avoid flickering on/off)
                      % NOTE: Lower thresholds = track slow nucleation phases too

% 2) Patch definition - what counts as part of the "active" rupture patch
%    Method: adaptive threshold = Vmax / 10^dlog  (i.e., dlog decades below peak)
%    This is set on line ~925: logVedge = logVmax - 1.5
%    
%    IMPORTANT: This parameter controls what gets tracked:
%    - Too loose (2.0-3.0 decades): Tracks nearly entire domain, fronts hit boundaries
%    - Too tight (0.5-1.0 decades): Only tracks very fast regions, misses nucleation
%    - Sweet spot (1.0-1.5 decades): Tracks actively rupturing region without boundaries
%    
%    If fronts are pinned at x/L=0 or x/L=1, make this SMALLER (try 1.0)
%    If fronts aren't detected during events, make this LARGER (try 2.0)

% 3) Patch cleanup + continuity
MIN_PATCH_PTS  = 6;      % minimum contiguous cells to accept as a valid patch
                         % (filters out isolated noise spikes)

% 4) Jump limiter - prevents unphysical discontinuities
V_ALLOW = 2000;          % [m/s] maximum expected front propagation speed (INCREASED for fast ruptures)
                         % Fronts can't jump more than (V_ALLOW * dt) per timestep
                         % Increase this if you expect faster rupture speeds

% 5) Sub-cell interpolation of edges (recommended for smooth tracking)
USE_SUBCELL = true;      % Use linear interpolation to find sub-grid front positions
% ------------------------------------------------

% Outputs
xL_front = nan(Nt,1);
xR_front = nan(Nt,1);
xNuc     = nan(Nt,1);
Vmax_t   = nan(Nt,1);

kkc_L = nan(Nt,1);
kkc_R = nan(Nt,1);
kkc_N = nan(Nt,1);

% State
event_active = false;   % global event on/off
patch_active = false;   % patch locked on/off inside event
jL_prev = nan; jR_prev = nan;

% Debug counters
n_event_off = 0;      % times when event was off
n_no_runs = 0;        % times when no valid runs found
n_boundary_reject = 0; % times when runs were rejected for being at boundaries
n_tracked = 0;        % times when fronts were successfully tracked

dxL = mean(diff(x_cent));   % constant grid spacing in x/L

for it = 1:Nt

    % --- data at this time ---
    Vrow = V2d_p(it,:);
    [Vmax_t(it), jmax] = max(Vrow);
    xNuc(it) = xL(jmax);

    % ----------- 1) EVENT GATING (GLOBAL HYSTERESIS) -----------
    if ~event_active
        if Vmax_t(it) >= V_EVENT_ON
            event_active = true;
            jL_prev = nan; jR_prev = nan;
        else
            n_event_off = n_event_off + 1;
            continue
        end
    else
        if Vmax_t(it) <= V_EVENT_OFF
            event_active = false;
            jL_prev = nan; jR_prev = nan;
            n_event_off = n_event_off + 1;
            continue
        end
    end

    % ----------- 2) PATCH MASK (adaptive threshold in log space) -----------
    logV    = log10(Vrow + 1e-30);
    logVmax = max(logV);

    % CRITICAL: Use a very tight threshold to track only the core rupture
    % We want to track the ACTIVELY SLIPPING patch, not the entire domain
    logVedge = logVmax - 1.0;     % 1.0 decade below peak (was 1.5, then 2.0)
                                   % This is TIGHT - only tracks V > Vmax/10
                                   % If fronts still hit boundaries, try 0.8 or even 0.5
    mask     = (logV >= logVedge);

    V_edge = 10^(logVedge);   % numeric scalar threshold consistent with mask


    % Convert mask -> contiguous runs [j1 j2]
    runs = mask_to_runs(mask);

    % Remove tiny islands
    if ~isempty(runs)
        lens = runs(:,2) - runs(:,1) + 1;
        runs = runs(lens >= MIN_PATCH_PTS, :);
    end
    
    % ===== CRITICAL: EXCLUDE BOUNDARY RUNS =====
    % If a run touches the left (j=1) or right (j=nkeep) boundary,
    % it's probably the entire domain being active, not a localized rupture
    % Remove runs that include the boundaries
    BOUNDARY_BUFFER = 5;  % cells to exclude from edges (increased from 3)
    n_before_filter = size(runs, 1);
    if ~isempty(runs)
        % Remove runs that touch left boundary
        runs = runs(runs(:,1) > BOUNDARY_BUFFER, :);
        % Remove runs that touch right boundary  
        runs = runs(runs(:,2) < (nkeep - BOUNDARY_BUFFER), :);
    end
    
    % Also remove runs that are too wide (likely spurious domain-wide detection)
    MAX_PATCH_WIDTH = 0.7;  % Don't allow patches wider than 70% of domain
    if ~isempty(runs)
        widths = (runs(:,2) - runs(:,1) + 1) / nkeep;
        runs = runs(widths <= MAX_PATCH_WIDTH, :);
    end
    
    if isempty(runs)
        if n_before_filter > 0
            n_boundary_reject = n_boundary_reject + 1;
        else
            n_no_runs = n_no_runs + 1;
        end
        jL_prev = nan; jR_prev = nan;
        continue
    end

    % ----------- 3) SELECT LEFT AND RIGHT FRONTS (bilateral tracking) -----------
    % Instead of selecting one "run", we need to find:
    % - Left edge: leftmost point of active patch (j < jmax)
    % - Right edge: rightmost point of active patch (j > jmax)
    
    if ~isempty(runs)
        % Find the run that contains the peak velocity
        irun_nuc = find(runs(:,1) <= jmax & jmax <= runs(:,2), 1, 'first');
        
        if ~isempty(irun_nuc)
            % The nucleation point is inside this run
            jL = runs(irun_nuc, 1);  % leftmost edge of the nucleating patch
            jR = runs(irun_nuc, 2);  % rightmost edge of the nucleating patch
        else
            % Peak is not in any valid run - look for closest run
            c_run = 0.5 * (runs(:,1) + runs(:,2));
            [~, irun_nuc] = min(abs(c_run - jmax));
            jL = runs(irun_nuc, 1);
            jR = runs(irun_nuc, 2);
        end
    else
        % No valid runs found
        jL_prev = nan; jR_prev = nan;
        continue
    end

    % ----------- 4) FRONT POSITION (sub-cell) -----------
    V_edge = 10^(logVedge);   % convert log-threshold -> linear threshold (m/s)

    if USE_SUBCELL
        xL_now = interp_edge_left (x_cent, Vrow, jL, V_edge);
        xR_now = interp_edge_right(x_cent, Vrow, jR, V_edge);
    else
        xL_now = xL(jL);
        xR_now = xL(jR);
    end

    % ----------- 5) JUMP LIMITER (apply ONCE, safe) -----------
    if it == 1
        dx_cap = inf;   % no limiter on first sample
    else
        dt_loc = t_plot(it) - t_plot(it-1);
        if dt_loc > 0
            dx_allow = (V_ALLOW * dt_loc) / L;   % m/s -> (x/L) per timestep
            dx_cap   = max(5*dxL, dx_allow);
        else
            dx_cap = 5*dxL;
        end
    end

    if it > 1 && isfinite(dx_cap)
        if isfinite(xL_front(it-1)) && abs(xL_now - xL_front(it-1)) > dx_cap
            xL_now = xL_front(it-1);
        end
        if isfinite(xR_front(it-1)) && abs(xR_now - xR_front(it-1)) > dx_cap
            xR_now = xR_front(it-1);
        end
    end

    % ----------- 6) STORE OUTPUTS -----------
    xL_front(it) = xL_now;
    xR_front(it) = xR_now;
    n_tracked = n_tracked + 1;

    % Sanity check: warn if fronts are suspiciously near boundaries
    if xL_now < 0.05 || xR_now > 0.95
        if n_tracked <= 5  % Only warn for first few occurrences
            fprintf('WARNING at t=%.1f s: Front near boundary (xL=%.3f, xR=%.3f)\n', ...
                t_plot(it), xL_now, xR_now);
        end
    end

    kkc_L(it) = kkc(it, jL);
    kkc_R(it) = kkc(it, jR);
    kkc_N(it) = kkc(it, jmax);

    jL_prev = jL; 
    jR_prev = jR;

end

% Print diagnostic summary
fprintf('\n=== TRACKING DIAGNOSTIC SUMMARY ===\n');
fprintf('  Total timesteps: %d\n', Nt);
fprintf('  Event was OFF: %d times (%.1f%%)\n', n_event_off, 100*n_event_off/Nt);
fprintf('  No valid runs (after size filter): %d times (%.1f%%)\n', n_no_runs, 100*n_no_runs/Nt);
fprintf('  Rejected at boundaries: %d times (%.1f%%)\n', n_boundary_reject, 100*n_boundary_reject/Nt);
fprintf('  Successfully tracked: %d times (%.1f%%)\n', n_tracked, 100*n_tracked/Nt);
fprintf('  => If "Rejected at boundaries" is high, threshold is too loose\n');
fprintf('  => If "No valid runs" is high, threshold might be too tight\n\n');


% ----------- Convert to physical coordinates for diagnostics and speed calculation -----------
xL_phys = xL_front * L;
xR_phys = xR_front * L;

% =========================================================================
% ===== REVISED: Space-time panels - SIMPLIFIED 4-panel layout ===========
% CHANGES FROM ORIGINAL (v3 -> v4):
%   1. LAYOUT: reduced from 6 panels (2x3) to 4 panels (2x2).
%   2. COLORMAP: ALL four panels now use the same diverging red-white-blue
%      (redblue) colormap for visual consistency with lab figures.
%      Per-panel clim tuning:
%        A (log|V|):  clim set so white = background creep level,
%                     dark red = fast rupture. Blue half not used.
%        B (pressure): clim [0, p_max] so white/light = zero pressure,
%                      dark red/green = fully pressurised. Blue half unused.
%        C (tau_bal): clim set so white = low stress, dark = high stress.
%        D (dtau/dt): symmetric clim around zero — full diverging range,
%                     red=loading, blue=unloading. Matches lab Fig. 4.
%   3. INJECTION ONSET LINE on all panels.
%   4. k/kc=1 contours on panel B colour-coded by time (cool colormap,
%      separate from the main panel colormap).
%   5. Nucleation front annotation on panel A.
% =========================================================================

% --- Single shared colormap for all panels ---
CT_all   = redblue(256);   % diverging red-white-blue
CT_green = parula(256);    % green scheme for tau_bal panels

% ---- Font sizes for all panels ----
FS       = 16;    % axis tick/label font size
FS_title = 17;    % panel title font size
FS_cb    = 14;    % colorbar label font size
FS_hstar = 13;    % h* bar label font size

% (k/kc contour variables removed — Panel B now shows full k/kc field)

% ===== REVISED Figure: 2x2 space-time layout =====
% Panel A: log|V| with h* bars (top-left)
% Panel B: pore pressure with k/kc=1 contour + pressure front (top-right)
% Panel C: Δτ_y = τ_y - τ_y_ref  (change from pre-injection yield stress) (bottom-left)
% Panel D: dτ_y/dt  (frictional resistance rate) (bottom-right)
figure('Name','2D fields (simplified)','Position',[60 60 1100 860]);
tl = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
title(tl, 'Space-time fields (simplified)');

% ------------------------------------------------------------------
% PANEL A: log10|V|
% clim([-8,-4]): white = background creep (~10^-8 m/s),
%                red   = fast slip (~10^-4 m/s and above)
% h* bars drawn here AFTER ev_hstar_mdl is computed (deferred below).
% ------------------------------------------------------------------
axV = nexttile;
imagesc(x_cent, t_plot, log10(V2d_p + 1e-20));
set(axV,'YDir','normal');
colormap(axV, CT_all);
clim(axV, [-8, -4]);   % Chas: visualise velocity change between events
cb = colorbar(axV); cb.Label.String = 'log_{10}|V| (m/s)';
axis tight;
xlabel('x (m) '); ylabel('Time (s)');
title('(A)  log_{10}|V| (m/s)');
hold(axV,'on');
if OVERLAY_FRONTS
    plot(axV, xL_front, t_plot, 'w-',  'LineWidth', 1.8);
    plot(axV, xR_front, t_plot, 'w--', 'LineWidth', 1.8);
    plot(axV, xNuc,     t_plot, 'w:',  'LineWidth', 1.5);
end
% k/kc=1 in black on Panel A
contour(axV, x_cent, t_plot, kkc, [1 1], 'k', 'LineWidth', 1.8);
yline(axV, INJ_T0, 'w--', 'LineWidth', 1.4);
% h* bars added below after ev_hstar_mdl is computed — search "ADD H* BARS TO PANEL A"
hold(axV,'off');

% ------------------------------------------------------------------
% PANEL B: Pore pressure p (MPa)
% clim([0, p_max_MPa]): white=0 (no pressurization), red=fully pressurized
% No negative pressure in physics — using one-sided colormap reveals the
% pressure front evolution far more clearly than the symmetric clim.
% k/kc=1 contour in BLACK (readable against the light-colored unpressurized zone).
% Pressure front contour: p = P_thresh (just above pre-injection level).
% ------------------------------------------------------------------
axP = nexttile;
p_MPa       = 1e-6 * P2d_p;
p_max_MPa   = max(p_MPa(:));

% Use a one-sided colormap (white→red) for pressure
% Extract the red half of redblue: rows 129:256
CT_pressure = CT_all(129:end, :);   % white → red only

imagesc(x_node, t_plot, p_MPa);
set(axP,'YDir','normal');
colormap(axP, CT_pressure);
clim(axP, [0, p_max_MPa]);   % white=0, dark red=peak pressure
cb = colorbar(axP); cb.Label.String = 'Fluid Pressure (MPa)';
axis tight;
xlabel('x (m)'); ylabel('Time (s)');
title('(B)  Fluid Pressure (MPa)');
hold(axP,'on');

% Pressure front contour: leading edge of injected fluid above ambient.
% p_MPa contains P_amb (%.2f MPa) as a baseline everywhere. The injected
% fluid front is where p rises detectably above ambient. Threshold =
% P_amb + 1%% of peak injection excess — tracks the true leading edge.
P_amb_MPa        = 1e-6 * P_amb;
p_excess_max     = max(p_MPa(:)) - P_amb_MPa;
P_front_thresh_MPa = P_amb_MPa + max(0.01 * p_excess_max, 0.005);
fprintf('  Pressure front contour threshold: %.4f MPa  (P_amb = %.4f MPa)\n', ...
    P_front_thresh_MPa, P_amb_MPa);
contour(axP, x_node, t_plot, p_MPa, [P_front_thresh_MPa P_front_thresh_MPa], ...
    'k-', 'LineWidth', 1.8);   % white = pressure front leading edge

% k/kc=1 contour in black (visible against red pressurized zone)
contour(axP, x_cent, t_plot, kkc, [1 1], 'k-', 'LineWidth', 2.2);
% text(axP, 0.04, 0.92, 'k/k_c = 1', 'Units','normalized', ...
%     'Color','k', 'FontSize', 9, 'FontWeight','bold');
% text(axP, 0.04, 0.83, 'p front', 'Units','normalized', ...
%     'Color','w', 'FontSize', 9, 'FontWeight','bold');
yline(axP, INJ_T0, 'k--', 'LineWidth', 1.4);
hold(axP,'off');

% Diagnostic: check k/kc range over time — if contour is frozen, k_drive
% may be constant while kc has saturated. Print min/max of kkc per time slice.
kkc_max_t = max(kkc, [], 2);   % Nt×1: max k/kc across fault at each time
kkc_min_t = min(kkc, [], 2);
fprintf('  k/kc diagnostic: at t=INJ_T0, max=%.3f min=%.3f\n', ...
    kkc_max_t(round(numel(t_plot)*0.3)), kkc_min_t(round(numel(t_plot)*0.3)));
fprintf('  k/kc diagnostic: at t=end,    max=%.3f min=%.3f\n', ...
    kkc_max_t(end), kkc_min_t(end));
fprintf('  sig_eff range at end: %.4f to %.4f MPa\n', ...
    1e-6*min(sig_eff_keep(end,:)), 1e-6*max(sig_eff_keep(end,:)));

% ------------------------------------------------------------------
% PANEL C': Δτ_gauge deviation from the instantaneous spatial mean
% The continued gauge field is dominated by a large, nearly-uniform loading
% that grows in time; removing the spatial mean at each instant exposes the
% MIGRATION. blue = below the fault-wide average at that moment (relieved /
% slipping zone), red = above average (loaded rim). Each row sums to zero, so
% blue is "less loaded than the rest of the fault now", not negative stress.
% ------------------------------------------------------------------
cCdev = prctile(abs(DGauge_dev(:)), 98);

axC = nexttile;
imagesc(x_cent, t_plot, DGauge_dev);
set(axC,'YDir','normal');
colormap(axC, CT_all);
clim(axC, [-cCdev, cCdev]);   % diverging about 0
cb = colorbar(axC); cb.Label.String = '\Delta\tau_{gauge} - \langle\cdot\rangle_x  (MPa)';
axis tight;
xlabel('x (m)'); ylabel('Time (s)');
title(sprintf('(C'')  \\Delta\\tau_{gauge} deviation from spatial mean   (y_0 = %.0f mm)', Y0_GAUGE*1e3));
hold(axC,'on');
contour(axC, x_cent, t_plot, kkc, [1 1], 'k', 'LineWidth', 1.8);
yline(axC, INJ_T0, 'k--', 'LineWidth', 1.4);
hold(axC,'off');

% ------------------------------------------------------------------
% PANEL D: dτ_gauge/dt — rate of change of the synthetic strain-gauge stress
% (MPa/s), the direct analogue of the laboratory strain-gauge observable
% (compare Figure 4 / 11C of the experiment). Plotted on the SAME color scale
% as the measured panel (±0.002 MPa/s) so the comparison is one-to-one;
% co-seismic steps simply saturate, leaving the interseismic loading visible.
% ------------------------------------------------------------------
DT_RATE = 1.0;
dt_med  = median(diff(t_plot));
n_rate  = max(1, round(DT_RATE / dt_med));
half    = floor(n_rate/2);

Gauge_padded  = [repmat(Gauge_p(1,:),n_rate,1); Gauge_p; repmat(Gauge_p(end,:),n_rate,1)];
dGauge_fixed  = (Gauge_padded(n_rate+1+half:end-n_rate+half,:) - ...
                 Gauge_padded(n_rate+1-half:end-n_rate-half,:)) / DT_RATE;
dGauge_fixed  = dGauge_fixed(1:numel(t_plot),:);
dGauge_MPas   = 1e-6 * dGauge_fixed;
dTaudt_MPas   = dGauge_MPas;   % alias for downstream

clim_dTdt = 0.002;   % [MPa/s] fixed, matches experimental panel
fprintf('  Panel D (dtau_gauge/dt) clim: ±%.4f MPa/s (matches exp.)\n', clim_dTdt);

axD = nexttile;
imagesc(x_cent, t_plot, dGauge_MPas);
set(axD,'YDir','normal','FontSize',FS);
colormap(axD, CT_all);
cb = colorbar(axD); cb.Label.String = 'd\tau_{gauge}/dt  (MPa/s)';
cb.Label.FontSize = FS_cb; cb.FontSize = FS_cb;
axis tight;
clim(axD, [-clim_dTdt, clim_dTdt]);
xlabel('x (m)','FontSize',FS); ylabel('Time (s)','FontSize',FS);
title(sprintf('(D)  d\\tau_{gauge}/dt  at y_0 = %.0f mm   [scale \\pm%.3f MPa/s, matches exp.]', ...
      Y0_GAUGE*1e3, clim_dTdt),'FontSize',FS_title);
hold(axD,'on');
contour(axD, x_cent, t_plot, kkc, [1 1], 'k', 'LineWidth', 2.0);
yline(axD, INJ_T0, 'k--', 'LineWidth', 1.6);
hold(axD,'off');

% ---- Apply consistent, large fonts to ALL four panels (A,B,C,D) ----
% (Previously only Panel D carried the FS settings, so A/B/C rendered small.)
for ax = [axV axP axC axD]
    set(ax, 'FontSize', FS, 'LineWidth', 1.0);
    ax.XLabel.FontSize = FS;
    ax.YLabel.FontSize = FS;
    ax.Title.FontSize  = FS_title;
    ax.Title.FontWeight = 'bold';
end
% Enlarge every colorbar label + ticks in this figure at once
cbs = findall(gcf, 'Type', 'ColorBar');
for c = 1:numel(cbs)
    cbs(c).FontSize = FS_cb;
    cbs(c).Label.FontSize = FS_cb;
end


% ===== 3.2 Time series at tap locations =====
% Map each tap node to nearest center index (for τ, |V|)
% --- pick tap nodes from local vars during the run; fall back to R if available
if exist('tap_node','var') && ~isempty(tap_node)
    tap_nodes_use = tap_node(:);
elseif exist('R','var') && isfield(R,'tap_node') && ~isempty(R.tap_node)
    tap_nodes_use = R.tap_node(:);
else
    error('No tap_node available (neither local tap_node nor R.tap_node).');
end
nTaps = numel(tap_nodes_use);
% Convert node indices to center indices (neighbors), clamped to [1,Np]
cidx = min(max(tap_nodes_use - 1, 1), Np);   % 1×nTaps


% Build time-series matrices directly from the regridded arrays:
%   p at node columns tap_node
% Build time-series at the tap positions
Pf_taps_ts   = P2d_p(:, tap_nodes_use);  % nodes
Tau_taps_ts  = Tau_p(:, cidx);           % centers
TauY_taps_ts  = TauY_p(:, cidx);          % centers (dynamic RSF strength)
dTau_taps_ts = dTau_p(:, cidx);          % centers
V_taps_ts    = V2d_p(:, cidx);           % centers

% ---- normalization for pressure/tap plots (robust) ----
if exist('R','var') && isfield(R,'sig_n0_i0') && ~isempty(R.sig_n0_i0)
    sig_norm_inj = R.sig_n0_i0;                           % preferred (if saved)
elseif exist('sig_n0','var') && exist('i0','var') && ...
       ~isempty(sig_n0) && i0>=1 && i0<=numel(sig_n0)
    sig_norm_inj = sig_n0(i0);                            % from current workspace
elseif exist('sigbar_for_plot','var') && ~isempty(sigbar_for_plot)
    sig_norm_inj = sigbar_for_plot;                       % global baseline you used in sim
elseif exist('R','var') && isfield(R,'sigbar') && ~isempty(R.sigbar)
    sig_norm_inj = R.sigbar;                              % older saves used this name
else
    sig_norm_inj = 1;                                     % fallback: no normalization (Pa)
end

% ---- Build τ_peak at taps ----
% σ' on nodes -> centers, then sample at cidx
% P2d_p is already regridded (Nt × Nx)
sig_eff_nodes_plot = max(1e4, sig_n0 - P2d_p);                          % Nt×Nx
sig_eff_cent_plot  = 0.5*(sig_eff_nodes_plot(:,1:end-1) + ...
                          sig_eff_nodes_plot(:,2:end));                  % Nt×Np
% mu_static is uniform in your code (scalar or 1×Np), so:
mu_s = mu_static(1);   % scalar
TauPeak_taps_ts = mu_s .* sig_eff_cent_plot(:, cidx);                   % Nt×nTaps

figure('Name','Tap time series','Position',[120 80 700 1000]);
tl2 = tiledlayout(3,1,'TileSpacing','compact','Padding','compact');
title(tl2, 'Time series at tap nodes');

% Panel A: p(t) normalized — clipped to post-injection
post_inj_mask = t_plot >= INJ_T0;   % used across all panels
nexttile; hold on; grid on;
for k=1:nTaps
    plot(t_plot(post_inj_mask), Pf_taps_ts(post_inj_mask,k) / sig_norm_inj, ...
        'LineWidth', 1.6);
end
yline(0, 'k:', 'LineWidth', 1.0);
xlim([INJ_T0, max(t_plot)]);
xlabel('Time (s)'); ylabel('p/\sigma_{n0}(i_0)');
title('A)  Tap pressure (normalized)');
legend(cellstr("tap "+(1:nTaps)), 'Location','best');

% Panel B: synthetic strain-gauge shear stress at the sensor positions
% Δτ_gauge = the converged on-fault τ_y continued to the gauge standoff
% (y0 = Y0_GAUGE), referenced to the pre-loading baseline. This is what a
% strain gauge a finite distance off the fault would record.
tap_names    = {'Injector','PT4','PT3','PT2','PT1'};   % matches tap_pos_m order
DGauge_taps  = DGauge(:, cidx);                         % Nt×nTaps, MPa

nexttile; hold on; grid on;
C = lines(nTaps);
for k = 1:nTaps
    plot(t_plot, DGauge_taps(:,k), ...
        '-', 'Color', C(k,:), 'LineWidth', 1.6, ...
        'DisplayName', tap_names{k});
end
xlim([min(t_plot) max(t_plot)]);
xlabel('Time (s)'); ylabel('\Delta\tau_{gauge}  (MPa)');
title(sprintf('B)  Synthetic strain-gauge shear stress   (standoff y_0 = %.0f mm)', Y0_GAUGE*1e3));
legend('Location','best');

% Panel C: log10|V| at taps — clipped to post-injection
nexttile; hold on; grid on;
for k=1:nTaps
    plot(t_plot(post_inj_mask), log10(max(V_taps_ts(post_inj_mask,k), 1e-20)), ...
        'LineWidth', 1.6);
end
yline(0, 'k:', 'LineWidth', 1.0);
xlim([min(t_plot), max(t_plot)]);
xlabel('Time (s)'); ylabel('log_{10}|V| (m/s)');
title('C)  log_{10}|V| at taps');

% ===== 3.3 Peak velocities (per tap) =====
figure('Name','Peak |V|','Position',[140 100 900 420]);
hold on; grid on;
C = lines(nTaps);
for k=1:nTaps
    y = max(V_taps_ts(:,k), 6e-6);
    % simple local peaks without Signal Toolbox
    yy = y(:); tt = t_plot(:);
    if numel(yy) >= 3
        ispk = (yy(2:end-1) > yy(1:end-2)) & (yy(2:end-1) >= yy(3:end));
        tk = tt(1 + find(ispk));
        vk = yy(1 + find(ispk));
        scatter(tk, vk, 22, 'filled', 'MarkerFaceColor', C(k,:), 'MarkerEdgeColor','k', ...
                'DisplayName', sprintf('tap %d', k));
    end
end
set(gca,'YScale','log');
xlabel('Time (s)'); ylabel('Peak |V| (m/s)');
title('Local peaks of |V| at taps'); legend('Location','best');

%% ---------- SAVE RESULT BUNDLE (reproducible + regime-map friendly) ----------
R = struct();

% --- time series (light) ---
R.timeaxis   = t_rec(:);
R.Vmax       = Vmax_rec(:);
R.dt         = dt_rec(:);
R.Pinj_cmd   = Pinj_cmd(:);
R.Pinj_node  = Pinj_node(:);
R.Pf_taps    = Pf_taps;
R.V_taps_ts  = V_taps_ts;   % Nt x nTaps slip velocity at stations (m/s) [for peak-V analysis]
R.t_plot     = t_plot(:);   % time axis for V_taps_ts / 2D fields (s)

% --- geometry / grid ---
R.L       = L;
R.dxx     = dxx;
R.Np      = Np;
R.Nx      = Nx;
R.x_nodes = x_nodes;
R.xc      = xc;

% --- taps / normalization ---
R.sig_n0_i0 = sig_n0(i0);
R.tap_pos_m = tap_pos_m(:);
R.tap_node  = tap_node(:);
R.i0        = i0;
R.x0_inj    = x0_inj;

% --- nondimensional groups for regime maps ---
R.nd.Pe      = abs(V_ADVECT) * L / D_CONST;
R.nd.DaLeak  = LAMBDA_LEAK * L^2 / D_CONST;
R.nd.log10Pe = log10(R.nd.Pe);
R.nd.log10Da = log10(R.nd.DaLeak);

% --- store full parameter set needed to reproduce ---
R.par = struct();

% Hydraulics
R.par.V_ADVECT      = V_ADVECT;
R.par.D_CONST       = D_CONST;
R.par.LAMBDA_LEAK   = LAMBDA_LEAK;
R.par.L_DECAY       = L_DECAY;
R.par.P_amb         = P_amb;

% Injector / CSV
R.par.USE_CSV_INJECTION = USE_CSV_INJECTION;
R.par.CSV_FILE          = CSV_FILE;
R.par.CSV_TIME_COL      = CSV_TIME_COL;
R.par.CSV_VALUE_COL     = CSV_VALUE_COL;
R.par.CSV_UNITS         = CSV_UNITS;

R.par.CSV_ALIGN_MODE     = CSV_ALIGN_MODE;
R.par.CSV_ALIGN_T_CSV    = CSV_ALIGN_T_CSV;
R.par.SIM_ALIGN_T_SIM    = SIM_ALIGN_T_SIM;
R.par.INJ_T0             = INJ_T0;
R.par.INJ_TW             = INJ_TW;
R.par.GATE_INJECTION     = GATE_INJECTION;

R.par.USE_ROBIN_INJ  = USE_ROBIN_INJ;
R.par.H_WELL         = H_WELL;
R.par.W_INJ_M        = W_INJ_M;
R.par.TAU_PW_LP      = TAU_PW_LP;

% Loading schedule
R.par.t0_load    = t0_load;
R.par.v0c        = v0c(1);      % assuming uniform; otherwise store vector
R.par.T_LOAD_OFF = T_LOAD_OFF;
R.par.V0_AFTER   = V0_AFTER;

% RSF parameters
R.par.a        = a;
R.par.B        = B;
R.par.upsilon  = upsilon;
R.par.mu_static= mu_static(1);
R.par.L_char   = L_char(1);
R.par.Vc       = Vc;

% Coupling & smoothing / stick-slip policy (important!)
R.par.COUPLING_MODE   = COUPLING_MODE;
R.par.SIGCOUP_T0      = SIGCOUP_T0;
R.par.SIGCOUP_TW      = SIGCOUP_TW;

R.par.SIG_SMOOTH_ON   = SIG_SMOOTH_ON;
R.par.SIG_SMOOTH_TYPE = SIG_SMOOTH_TYPE;
R.par.SIG_SMOOTH_LCW  = SIG_SMOOTH_LCW;

R.par.STRONG_SIG_ONSET     = STRONG_SIG_ONSET;
R.par.SIG_STRONG_FACTOR    = SIG_STRONG_FACTOR;
R.par.SIG_ONSET_T_LEAD     = SIG_ONSET_T_LEAD;
R.par.SIG_ONSET_T_TAIL     = SIG_ONSET_T_TAIL;
R.par.SIG_ONSET_GATE_WIDTH = SIG_ONSET_GATE_WIDTH;

R.par.ENFORCE_STICK        = ENFORCE_STICK;
R.par.TAU_LOCK_MARG        = TAU_LOCK_MARG;
R.par.TAU_UNLOCK_MARG      = TAU_UNLOCK_MARG;
R.par.NO_STICK_AFTER_INJECTION = NO_STICK_AFTER_INJECTION;
R.par.UNLOCK_SEED          = UNLOCK_SEED;

% Elastic/damping knobs (reproducibility)
R.par.ETA_IFACE     = ETA_IFACE;
R.par.eta_eff       = eta_eff;        % scalar in your code
R.par.HELMHOLTZ_REG = HELMHOLTZ_REG;
R.par.L_HELM        = L_HELM;

% --- optional: store 2D snapshots if available ---
if exist('SAVE_2D','var') && SAVE_2D && exist('n2d','var') && n2d>0
    R.snap = struct();
    R.snap.T2d = T2d(1:n2d);
    R.snap.V2d = V2d(1:n2d,:);
    R.snap.P2d = P2d(1:n2d,:);
    R.snap.Tau2d = Tau2d(1:n2d,:);
    if exist('TauStr2d','var'), R.snap.TauStr2d = TauStr2d(1:n2d,:); end
    if exist('dTau2d','var'),   R.snap.dTau2d   = dTau2d(1:n2d,:);   end
end

% --- quick metrics for regime classification ---
R.metrics = struct();
R.metrics.Vmax_global = max(R.Vmax);
R.metrics.t_end       = R.timeaxis(end);
R.metrics.t_inj       = INJ_T0;

% simple peak count above threshold (tune threshold)
Vthr = 5e-6;  % example
yy = R.Vmax(:);
ispk = (yy(2:end-1) > yy(1:end-2)) & (yy(2:end-1) >= yy(3:end)) & (yy(2:end-1) > Vthr);
R.metrics.nPeaks = nnz(ispk);

% --- unique filename (so runs never overwrite) ---
stamp = datestr(now,'yyyymmdd_HHMMSS');
fname = sprintf('RSF_run_Pe%+.2f_Da%+.2f_%s.mat', R.nd.log10Pe, R.nd.log10Da, stamp);
save(fname,'R','-v7.3');
fprintf('Saved: %s\n', fname);


%% =========================================================================
%% ===== NEW FIGURE: L_pp / h* — pore-pressure front vs nucleation scale ==
%% =========================================================================
% This figure directly tests the hypothesis (Chas Bolton, proposal + V7
% abstract) that:
%   - Fast stick-slip occurs when L_pp << h*  (pressurized zone too small
%     to suppress dynamic runaway; crack tip escapes into k/kc < 1 region)
%   - Slow slip / creep occurs when L_pp >= h* (entire near-injector fault
%     is marginalised; no intact k/kc < 1 territory for runaway)
%
% The ratio increases through the experiment because BOTH length scales
% are changing: L_pp grows as the pressure front advances, AND h* grows
% as sigma' at the injector falls with increasing pore pressure.
% Showing both curves separately (Panel A) makes this dual mechanism
% explicit; the ratio plot (Panel B) is the key result.
%
% LAB DATA POINTS: filled symbols. Values are placeholders — update
%   lab_t_inj, lab_Lpp_m, lab_hstar_m, lab_Vpk_ums, lab_hstar_err_m
%   from your experimental record before publication.
%   - lab_Lpp_m   : leading-edge distance of Pp front from injector (m)
%                   measured as distance from x0_inj to furthest well
%                   where pressure had clearly arrived before each event.
%   - lab_hstar_m : h* computed from Eq. 3 using measured Pp at injector
%                   and dry PMMA RSF params (b-a = 0.0044, Dc = 0.2e-6 m,
%                   G = 1.7 GPa). Adjust if wet values differ.
%   - lab_Vpk_ums : peak slip velocity in um/s from LVDT records.
%   - lab_style   : 1 = fast fault-spanning, 2 = fast partial,
%                   3 = fast confined, 4 = slow, 5 = slow confined
% =========================================================================

fprintf('\n=== Computing L_pp(t) and h*(t) for L_pp/h* figure ===\n');

% ---- 1. L_pp(t): leading-edge of pore-pressure front ----
% Defined as the distance from the injector (x0_inj) to the leftmost
% node where pressure has risen detectably above ambient.
%
% FIX: the previous version used `x_nodes < x0_inj` as a mask, but P2d_p
% is on nodes (size Nt x Nx) while x_nodes is 1 x Nx. The indexing was
% correct in principle but the threshold was too high relative to what the
% model actually produces at distal nodes early in the run, causing L_pp
% to return zero for almost the entire simulation.
%
% New approach:
%   1. Use a VERY low threshold (0.1% of sigma_n0) to catch even the
%      earliest pressure diffusion front.
%   2. Search all nodes strictly to the LEFT of the injector node (indices
%      1 : i0-1), ordered from injector outward (right to left).
%   3. L_pp = distance from injector to the leftmost node above threshold.
%   4. Before injection onset, force L_pp = 0.
%   5. Sub-node interpolation: linearly interpolate between the last node
%      above threshold and the first node below to get a smoother front.
%
% This matches the experimental definition: the arrival of the pressure
% front at a monitoring well is when pressure first rises above its
% pre-injection baseline.

p_thresh_frac = 0.001;                           % 0.1% of sigma_n0 — very sensitive
p_thresh_Pa   = p_thresh_frac * sig_n0(i0);     % Pa above P_amb

% Indices of nodes strictly left of injector (x < x0_inj), ascending x
left_node_idx = find(x_nodes < x0_inj);         % 1 x n_left, ascending order

Nt_lpp   = numel(t_plot);
L_pp_t   = zeros(Nt_lpp, 1);                    % m

for it = 1:Nt_lpp
    % Only compute after injection onset
    if t_plot(it) < INJ_T0
        L_pp_t(it) = 0;
        continue
    end
    p_row    = P2d_p(it, :);                    % 1 x Nx, pressure (Pa)
    dp_row   = p_row - P_amb;                   % excess above ambient

    % Among left nodes, find those above threshold
    dp_left  = dp_row(left_node_idx);           % pressure excess at left nodes
    above    = dp_left > p_thresh_Pa;

    if ~any(above)
        % Front hasn't reached any left node yet — use sub-node extrapolation
        % from the injector node pressure decay toward the nearest left node
        j_near    = left_node_idx(end);         % node immediately left of injector
        dp_inj    = dp_row(i0);
        dp_near   = dp_row(j_near);
        dx_near   = x0_inj - x_nodes(j_near);  % distance (m)
        if dp_inj > p_thresh_Pa && dp_near >= 0
            % Linear interpolation: where does the profile cross p_thresh?
            if dp_inj > dp_near
                frac      = (dp_inj - p_thresh_Pa) / max(dp_inj - dp_near, eps);
                L_pp_t(it) = frac * dx_near;
            else
                L_pp_t(it) = 0;
            end
        else
            L_pp_t(it) = 0;
        end
        continue
    end

    % Leftmost (furthest from injector) node above threshold
    j_front_local = find(above, 1, 'first');     % index into left_node_idx
    j_front_node  = left_node_idx(j_front_local);% actual node index

    % Sub-node interpolation: linear between j_front_node and node to its left
    if j_front_local > 1
        j_left_node = left_node_idx(j_front_local - 1);
        dp_a = dp_left(j_front_local);           % above threshold
        dp_b = dp_left(j_front_local - 1);       % below threshold (or zero)
        dx   = x_nodes(j_front_node) - x_nodes(j_left_node);
        if dp_a > dp_b
            frac = (dp_a - p_thresh_Pa) / max(dp_a - dp_b, eps);
            x_front_interp = x_nodes(j_front_node) - frac * dx;
        else
            x_front_interp = x_nodes(j_front_node);
        end
    else
        x_front_interp = x_nodes(j_front_node);
    end

    L_pp_t(it) = max(0, x0_inj - x_front_interp);
end

% Enforce monotonic growth: the pressure front shouldn't retreat
% (small non-monotonicity can arise from numerical noise in P2d_p)
for it = 2:Nt_lpp
    if L_pp_t(it) < L_pp_t(it-1) && (L_pp_t(it-1) - L_pp_t(it)) < 0.01
        L_pp_t(it) = L_pp_t(it-1);   % only correct small retreats
    end
end

% ---- 2. h*(t): nucleation length at injector ----
% h* = G * Dc / ((b-a) * sigma'_inj(t))
%
% FIX 1: ba_pmma must use abs() — in this code (b-a) is NEGATIVE (velocity
%         weakening), so the raw mean gives a negative value, producing
%         negative h* which then gets mangled by max(...,1e-6).
%
% FIX 2: sigma'_eff at the injector must match what the RSF solver actually
%         used, not the raw nodal pressure. The solver applies spectral
%         smoothing (HSIG) and Prakash-Clifton memory to sigma' before the
%         friction solve. Using P2d_p(:,i0) directly skips those filters and
%         can give a different (usually larger) sigma', making h* too small.
%         Best approximation from saved data: reconstruct sigma' from the
%         saved pressure, apply the same node->center averaging and a mild
%         smoothing, then sample at the injector center index.
%
% FIX 3: Before injection onset, h* should reflect the pre-injection
%         sigma'_0 = sig_n0(i0) (no pore pressure). After injection it
%         decreases as pore pressure rises. Clip to pre-injection baseline
%         for t < INJ_T0 so the right-axis scale is not inflated.

G_pmma  = mu;                           % shear modulus (Pa)
Dc_pmma = mean(L_char);                 % critical slip distance (m)
ba_pmma = abs(mean(b - a_arr));         % FIX 1: (b-a) magnitude, always positive

% FIX 2: reconstruct sigma'_eff at injector center from saved P2d_p
% Step 1: nodes -> centers (simple average)
sig_eff_nodes_ts = max(1e4, sig_n0 - P2d_p);          % Nt x Nx
sig_eff_cent_ts  = 0.5*(sig_eff_nodes_ts(:,1:end-1) + ...
                         sig_eff_nodes_ts(:,2:end));   % Nt x Np

% Step 2: nearest center index to injector
i0_cent = min(max(i0 - 1, 1), Np);                    % center index near injector

% Step 3: mild 5-point boxcar smooth in time (mimics low-pass filtering)
sig_eff_inj_t = movmean(sig_eff_cent_ts(:, i0_cent), 5);  % Nt x 1, Pa

% FIX 3: clip to pre-injection baseline before INJ_T0 to avoid axis inflation
sig_pre = sig_n0(i0) - P_amb;                          % ~2 MPa before injection
pre_mask = t_plot < INJ_T0;
sig_eff_inj_t(pre_mask) = sig_pre;                     % flat before injection

% h* from Eq. 3 (Dieterich 1986)
hstar_t = (G_pmma * Dc_pmma) ./ (ba_pmma .* max(sig_eff_inj_t, 1e3));  % m

% Diagnostic printout
fprintf('  h* range: %.1f to %.1f mm  (pre-inj: %.1f mm)\n', ...
    min(hstar_t)*1e3, max(hstar_t)*1e3, ...
    (G_pmma*Dc_pmma)/(ba_pmma*sig_pre)*1e3);

% ---- 3. Ratio L_pp / h* ----
ratio_t = L_pp_t ./ max(hstar_t, 1e-6);
% Before injection: ratio is zero (L_pp = 0)
ratio_t(pre_mask) = 0;

% ---- 4. Extract per-event values from model ----
% Event detection: find the 4 fluid-induced ruptures visible in log(Vmax).
% From Image 2 (log Vmax plot), the sequence is clear:
%   - 3 shear-induced events at t ≈ 100-160 s  (EXCLUDE: pre-injection)
%   - 1 fast event at t ≈ 200 s               (fluid-induced, Event 1)
%   - 1 fast event at t ≈ 350 s               (fluid-induced, Event 2)
%   - 1 moderate event at t ≈ 600 s           (fluid-induced, Event 3)
%   - 1 slow event at t ≈ 800 s               (fluid-induced, Event 4)
%
% The merger window must be large enough (≥ 50 s) to avoid splitting
% multi-peak bursts into false individual events.
%
% V_SEISMIC: threshold separating fast (seismic) from slow slip.
% Events with Vmax > V_SEISMIC are "fast"; below are "slow".

V_SEISMIC   = 1e-3;   % m/s = 1 mm/s — seismic threshold
V_event_thr = 1e-6;   % m/s — minimum to count as an event at all
MERGE_WIN   = 50;      % s  — merge peaks within this window (was 5 s, too short)

T_EXCLUSION = INJ_TW + 15;
L_PP_MIN    = 2 * dxx;

% Find all local peaks in Vmax_t
is_pk = false(Nt_lpp, 1);
for it = 2:Nt_lpp-1
    if Vmax_t(it) >= V_event_thr && ...
       Vmax_t(it) >= Vmax_t(it-1) && ...
       Vmax_t(it) >  Vmax_t(it+1)
        is_pk(it) = true;
    end
end

% Merge peaks within MERGE_WIN s (keep the largest in each window)
pk_idx = find(is_pk);
if numel(pk_idx) > 1
    merged = true(size(pk_idx));
    for kk = 2:numel(pk_idx)
        if t_plot(pk_idx(kk)) - t_plot(pk_idx(kk-1)) < MERGE_WIN
            if Vmax_t(pk_idx(kk)) >= Vmax_t(pk_idx(kk-1))
                merged(kk-1) = false;
            else
                merged(kk)   = false;
            end
        end
    end
    pk_idx = pk_idx(merged);
end

% Keep only fluid-induced events after exclusion window and with measurable L_pp
pk_idx = pk_idx(t_plot(pk_idx) >= INJ_T0 + T_EXCLUSION);
pk_idx = pk_idx(L_pp_t(pk_idx) > L_PP_MIN);

n_events_mdl = numel(pk_idx);
fprintf('  Model: %d fluid-induced events after filtering\n', n_events_mdl);

ev_t_mdl     = t_plot(pk_idx);
ev_Vpk_mdl   = Vmax_t(pk_idx) * 1e6;   % um/s
ev_Lpp_mdl   = L_pp_t(pk_idx);          % m
ev_t_rel_mdl = ev_t_mdl - INJ_T0;

% ---- h* measured from slip velocity profile immediately before co-seismic rupture ----
%
% Chas's method (confirmed): h* is defined as the spatial extent of the
% pre-seismic slip acceleration zone at the last timestep BEFORE the
% rupture propagates almost instantaneously along the fault (i.e., just
% before the white co-seismic stripe in Panel A).
%
% In the model: find the last timestep where Vmax < V_SEISMIC (i.e., the
% fault is still in the nucleation phase, not yet in dynamic rupture).
% At that timestep, measure how far the slip velocity has accelerated
% above background leftward from the injector. That spatial extent is h*.
%
% This is exactly analogous to Chas's strain gauge method: he identifies
% the timestep when rupture velocity transitions to seismic, and the
% spatial extent of the pre-seismic acceleration at that moment is h*.
%
% ---- h* measured from pre-seismic slip extent (Chas's method) ----
% Method confirmed by Chas: identify the timestep just before the rupture
% propagates almost instantaneously (the white stripe in Panel A), and
% measure the spatial extent of the pre-seismic acceleration zone leftward
% from the injector. That length scale is h*.
%
% KEY FIX: Use the PRE-INJECTION background velocity as the reference,
% not the per-timestep median. After several injection-driven events, the
% inter-event creep velocity has risen well above the quiescent background
% across most of the fault. Using median(V_row_at_nucleation) conflates
% injection-driven creep with the genuine pre-seismic acceleration patch,
% causing h* to be measured as spanning most of the fault.
%
% The correct reference is V_bg_preinj: the spatially-averaged velocity
% just BEFORE injection started (t ≈ INJ_T0 - a few seconds), when the
% fault was in its quiescent, critically-loaded-but-not-injected state.
% Any cell whose velocity at nucleation time exceeds V_BG_FACTOR × V_bg_preinj
% has genuinely accelerated above the quiescent background and is part of
% the nucleating patch.

V_BG_FACTOR = 10;   % cells must be 10× above pre-injection background
                     % Increase if h* still spans whole fault (try 50-100)
                     % Decrease if h* = NaN for all events (try 3-5)

% Compute pre-injection background: median slip velocity just before INJ_T0
[~, it_preinj] = min(abs(t_plot - (INJ_T0 - 5)));   % 5 s before injection
it_preinj = max(1, it_preinj);
V_row_preinj = V2d_p(it_preinj, :);                  % velocity field pre-injection
V_bg_preinj  = max(median(V_row_preinj, 'omitnan'), 1e-14);  % scalar background
V_thr_fixed  = V_BG_FACTOR * V_bg_preinj;            % fixed threshold for all events

fprintf('  Pre-injection background velocity: %.2e m/s\n', V_bg_preinj);
fprintf('  Acceleration threshold (V_BG_FACTOR=%g): %.2e m/s\n\n', ...
    V_BG_FACTOR, V_thr_fixed);

x_inj_norm  = x0_inj;
left_of_inj = x_cent <= x_inj_norm;
x_left_all  = x_cent(left_of_inj);

ev_hstar_mdl = nan(n_events_mdl, 1);

fprintf('  h* from pre-seismic slip extent (Chas method):\n');
fprintf('  %-8s  %-12s  %-10s  %-12s  %-8s\n', ...
    't (s)', 'Vpk (um/s)', 'L_pp (mm)', 'h* (mm)', 'ratio');

for kk = 1:n_events_mdl
    it_pk = pk_idx(kk);

    % Step 1: find last timestep before co-seismic (Vmax < V_SEISMIC)
    it_pre = it_pk - 1;
    while it_pre > 1 && Vmax_t(it_pre) >= V_SEISMIC
        it_pre = it_pre - 1;
    end

    % Step 2: find nucleation onset (last time Vmax was at quiescent level)
    it_onset = it_pre;
    while it_onset > 1 && Vmax_t(it_onset) > V_event_thr
        it_onset = it_onset - 1;
    end

    % Step 3: sample at the timestep just before co-seismic rupture
    % (it_pre) rather than the midpoint — this gives the largest
    % well-defined nucleation zone before dynamic runaway begins
    it_nuc = max(1, it_pre);

    % Step 4: measure extent of cells above FIXED pre-injection threshold
    V_row  = V2d_p(it_nuc, :);
    V_left = V_row(left_of_inj);
    accel  = V_left > V_thr_fixed;

    if ~any(accel)
        % Threshold may be too high — try just before peak with lower bar
        V_row_pk  = V2d_p(max(1, it_pk-1), :);
        V_left_pk = V_row_pk(left_of_inj);
        accel_pk  = V_left_pk > V_thr_fixed;
        if any(accel_pk)
            V_left = V_left_pk;
            accel  = accel_pk;
        else
            fprintf('  %8.1f  %12.2e  %10.1f  %12s  %8s  (reduce V_BG_FACTOR)\n', ...
                ev_t_mdl(kk), ev_Vpk_mdl(kk), ev_Lpp_mdl(kk)*1e3, 'N/A','N/A');
            continue
        end
    end

    % Step 5: leftmost accelerating cell — sub-cell interpolation
    j_left = find(accel, 1, 'first');
    if j_left > 1
        Va = V_left(j_left);    xA = x_left_all(j_left);
        Vb = V_left(j_left-1);  xB = x_left_all(j_left-1);
        if Va > Vb
            frac   = (Va - V_thr_fixed) / (Va - Vb);
            x_edge = xA - min(max(frac,0),1) * (xA - xB);
        else
            x_edge = xA;
        end
    else
        x_edge = x_left_all(j_left);
    end

    ev_hstar_mdl(kk) = max(0, (x_inj_norm - x_edge) * L);   % meters

    ratio_ev = ev_Lpp_mdl(kk) / max(ev_hstar_mdl(kk), 1e-6);
    fprintf('  %8.1f  %12.2e  %10.1f  %12.1f  %8.3f\n', ...
        ev_t_mdl(kk), ev_Vpk_mdl(kk), ev_Lpp_mdl(kk)*1e3, ...
        ev_hstar_mdl(kk)*1e3, ratio_ev);
end

% Per-event ratio and classification (automated — may be overridden below)
ev_ratio_mdl = ev_Lpp_mdl ./ max(ev_hstar_mdl, 1e-6);
ev_ratio_mdl(isnan(ev_hstar_mdl)) = NaN;
ev_fast_mdl  = ev_Vpk_mdl >= (V_SEISMIC * 1e6);

fprintf('\n  Tuning V_BG_FACTOR (currently %g):\n', V_BG_FACTOR);
fprintf('  - h* too large (> L for all events): increase to 50-100\n');
fprintf('  - h* = NaN for all events:           decrease to 3-5\n\n');

% =========================================================================
% ---- MANUAL h* AND L_pp MEASUREMENTS (Lpp_h_Model.csv) ----
% These values were measured directly from the model space-time fields
% by Luc, reading L_pp from Panel B (pressure front position) and h*
% from the pre-seismic slip acceleration zone in Panel A/D, consistent
% with Chas's measurement method from Fig. 5C.
%
% Column order: [L_pp(m), h*(m), L_pp/h*, t_event_start(s)]
% Events are in chronological order.
%
% THESE VALUES OVERRIDE the automated h* measurement above for all
% figure panels (Panel D h* bars, Panel A symbols, Panel B scatter).
% =========================================================================

mdl_manual = [
%  L_pp(m)   h*(m)    ratio     t_abs(s)   <- ABSOLUTE model times
   0.01032,  0.24596, 0.04196,  204.5;   % Event 1: fast (L_pp << h*)
   0.21328,  0.39388, 0.54148,  329.0;   % Event 2: fast (L_pp < h*)
   0.52632,  0.58308, 0.90265,  569.0;   % Event 3: fast->slow (L_pp ~ h*)
   0.71896,  0.68284, 1.05290,  790.0;   % Event 4: slow (L_pp > h*)
];

% Extract columns
mdl_Lpp_man   = mdl_manual(:,1);           % m
mdl_hstar_man = mdl_manual(:,2);           % m
mdl_ratio_man = mdl_manual(:,3);           % dimensionless
mdl_t_abs_man = mdl_manual(:,4);           % s — ABSOLUTE model time
mdl_t_rel_man = mdl_t_abs_man - INJ_T0;   % s — relative to injection onset
                                            % Event 1: ~1.5 s, 2: ~126 s,
                                            % 3: ~366 s, 4: ~587 s

% Get peak velocities at each manual event time by matching to nearest pk_idx
n_man = size(mdl_manual, 1);
mdl_Vpk_man  = nan(n_man, 1);
mdl_fast_man = false(n_man, 1);

if n_man == n_events_mdl
    % Event count matches automated detection — use those peak velocities
    mdl_Vpk_man  = ev_Vpk_mdl(1:n_man);
    mdl_fast_man = ev_fast_mdl(1:n_man);
else
    % Match by nearest absolute time
    for kk = 1:n_man
        [~, idx] = min(abs(ev_t_mdl - mdl_t_abs_man(kk)));
        if ~isempty(idx)
            mdl_Vpk_man(kk)  = ev_Vpk_mdl(idx);
            mdl_fast_man(kk) = ev_fast_mdl(idx);
        end
    end
end

% Assign Vpk fallback for manual events where automated detection found
% no matching peak (e.g. Event 1 at t_rel = 1.5 s was excluded by filter).
% Values estimated from log(Vmax) plot:
%   Event 1 (t≈204 s): ~10^-1 m/s = 1e5 um/s  (fast)
%   Event 2 (t≈329 s): ~10^-2.5 m/s = 3e3 um/s (fast)
%   Event 3 (t≈569 s): ~10^-4 m/s = 1e2 um/s   (slow)
%   Event 4 (t≈790 s): ~10^-5 m/s = 10 um/s    (slow)
% If automated Vpk was successfully matched, keep it; else use fallback.
mdl_Vpk_fallback = [1e5, 3e3, 1e2, 10];   % um/s
for kk = 1:n_man
    if ~isfinite(mdl_Vpk_man(kk)) || mdl_Vpk_man(kk) <= 0
        mdl_Vpk_man(kk)  = mdl_Vpk_fallback(kk);
    end
    mdl_fast_man(kk) = mdl_Vpk_man(kk) >= (V_SEISMIC * 1e6);
end

% Override all automated values with manual measurements
ev_hstar_mdl = mdl_hstar_man;
ev_Lpp_mdl   = mdl_Lpp_man;
ev_ratio_mdl = mdl_ratio_man;
ev_Vpk_mdl   = mdl_Vpk_man;
ev_fast_mdl  = mdl_fast_man;
ev_t_rel_mdl = mdl_t_rel_man;      % relative to injection onset
ev_t_mdl     = mdl_t_abs_man;      % absolute model time
n_events_mdl = n_man;

fprintf('  Manual measurements loaded (%d events, INJ_T0 = %.0f s):\n', n_man, INJ_T0);
fprintf('  %-10s  %-10s  %-10s  %-10s  %-8s\n', 't_abs(s)','t_rel(s)','L_pp(mm)','h*(mm)','ratio');
for kk = 1:n_man
    fprintf('  %10.1f  %10.1f  %10.1f  %10.1f  %8.3f\n', ...
        mdl_t_abs_man(kk), mdl_t_rel_man(kk), ...
        mdl_Lpp_man(kk)*1e3, mdl_hstar_man(kk)*1e3, mdl_ratio_man(kk));
end
fprintf('\n');

% ---- ADD H* BARS TO PANEL A (axV) ----
% h* is measured from the pre-seismic slip velocity field in Panel A,
% so bars are drawn here, anchored at the injector (x/L = x0_inj/L)
% and extending leftward by h*/L at each event time.
% axV was created earlier; hold(axV,'on') reactivates it here.
% White bars = readable against the dark blue/red log|V| background.
% Solid = fast events; dashed = slow events.
t_tick = 8;
valid_kk = find(isfinite(ev_hstar_mdl) & ev_hstar_mdl > 1e-4);
if ~isempty(valid_kk)
    hold(axP, 'on');
    for kk = valid_kk'
        x_right = x0_inj / L;
        x_left  = max(0.01, (x0_inj - ev_hstar_mdl(kk)) / L);
        t_here  = ev_t_mdl(kk);
        ls = '-';
        if ~ev_fast_mdl(kk), ls = '--'; end
        % White halo first (reads on the dark-red pressurized zone), then a
        % black bar on top (reads on the light, low-pressure regions).
        % plot(axP, [x_left x_right], [t_here t_here], ls, 'Color','w', 'LineWidth', 5.0);
        % plot(axP, [x_left  x_left],  [t_here-t_tick t_here+t_tick], '-', 'Color','w', 'LineWidth', 4.5);
        % plot(axP, [x_right x_right], [t_here-t_tick t_here+t_tick], '-', 'Color','w', 'LineWidth', 4.5);
        plot(axP, [x_left x_right], [t_here t_here], ls, 'Color','k', 'LineWidth', 2.4);
        plot(axP, [x_left  x_left],  [t_here-t_tick t_here+t_tick], '-', 'Color','k', 'LineWidth', 1.8);
        plot(axP, [x_right x_right], [t_here-t_tick t_here+t_tick], '-', 'Color','k', 'LineWidth', 1.8);
        x_lbl = max(0.1, 0.5*(x_left + x_right));
        text(axP, x_lbl, t_here + t_tick + 6, ...
            sprintf('h^* \\approx %.0f mm', ev_hstar_mdl(kk)*1e3), ...
            'HorizontalAlignment','center', 'VerticalAlignment','bottom', ...
            'FontSize', FS_hstar, 'FontWeight','bold', 'Color','k');
    end
    hold(axP, 'off');
end

% =========================================================================
% ---- 5. LAB DATA — UPDATE THESE VALUES FROM YOUR EXPERIMENTAL RECORD ----
% =========================================================================
% Each row = one fluid-induced event in the lab experiment (injection series 3)
% Column order: [t_since_inj(s), L_pp(m), L_pp_err(m), h*(m), h*_err(m),
%                Vpk(um/s), Vpk_err_lo(um/s), Vpk_err_hi(um/s), style]
% style: 1=fast fault-spanning, 2=fast partial, 3=fast confined,
%        4=slow fault-spanning, 5=slow confined
%
% PLACEHOLDER VALUES — read from Fig. 8 (Vpk), Fig. 5-6 (L_pp), Eq. 3 (h*)
% ----- UPDATE BEFORE SUBMISSION -----
lab_data = [
%  t_inj   L_pp    dLpp    h*      dh*     Vpk     dVlo    dVhi  style
   25,     0.025,  0.013,  0.100,  0.030,  20000,  5000,   5000,  1;   % Evn 1: fast fault-spanning
   51,     0.025,  0.013,  0.095,  0.030,  2500,   500,    500,   2;   % Evn 2: fast partial
   80,     0.050,  0.013,  0.090,  0.030,  2500,   500,    500,   3;   % Evn 3: fast confined
   163,    0.100,  0.013,  0.140,  0.040,  5000,   1000,   2000,  1;   % Evn 4: fast fault-spanning
   260,    0.200,  0.013,  0.085,  0.025,  3,      1,      2,     5;   % Evn 5: slow confined
   280,    0.250,  0.013,  0.080,  0.025,  2,      1,      1,     5;   % Evn 6: slow confined
];
% ---- END PLACEHOLDER VALUES ----

lab_t_inj   = lab_data(:,1);
lab_Lpp     = lab_data(:,2);
lab_dLpp    = lab_data(:,3);
lab_hstar   = lab_data(:,4);
lab_dhstar  = lab_data(:,5);
lab_Vpk     = lab_data(:,6);
lab_dVlo    = lab_data(:,7);
lab_dVhi    = lab_data(:,8);
lab_style   = lab_data(:,9);

lab_ratio   = lab_Lpp ./ lab_hstar;
% Error propagation for ratio (first-order): d(L/h)/ratio ~ sqrt((dL/L)^2+(dh/h)^2)
lab_dratio  = lab_ratio .* sqrt((lab_dLpp./lab_Lpp).^2 + (lab_dhstar./lab_hstar).^2);

% =========================================================================
% ---- 6. FIGURE: Two panels ----
% =========================================================================

% --- Marker styles for event classification ---
% fast fault-spanning=filled circle, fast partial=filled square,
% fast confined=filled diamond, slow fault-spanning=open circle,
% slow confined=open diamond
mrk_shape = {'o', 's', 'd', 'o', 'd'};   % by style 1-5
mrk_fill  = {[0 0 0],[0 0 0],[0 0 0],[1 1 1],[1 1 1]};   % filled vs open
mrk_edge  = {[0 0 0],[0 0 0],[0 0 0],[0 0 0],[0 0 0]};

% Colormap for time (both lab and model use same scale)
t_inj_all   = [lab_t_inj; ev_t_rel_mdl];
t_color_max = max(t_inj_all) * 1.05;
cmap_time   = cool(256);
get_color   = @(t_s) interp1(linspace(0, t_color_max, 256), cmap_time, ...
                              min(max(t_s, 0), t_color_max), 'linear');

fig_lpp = figure('Name','L_pp over h* figure','Position',[80 80 1100 500]);
tl_lpp  = tiledlayout(1, 2, 'TileSpacing','compact','Padding','compact');

% ------------------------------------------------------------------
% PANEL A: L_pp(t) and h*(t) vs. time — shows dual mechanism
% ------------------------------------------------------------------
axA = nexttile;
hold(axA,'on'); grid(axA,'on'); box(axA,'on');

% Single y-axis for both L_pp and h* (same units: mm).
% x-axis clipped to 50 s before injection onset so the pre-injection
% loading phase doesn't dominate.

t_rel = t_plot - INJ_T0;           % time relative to injection onset
t_clip_lo = -50;                   % s before injection to show
t_clip_hi = max(t_rel) + 10;
clip_mask = t_rel >= t_clip_lo;

% Post-injection mask for sensible axis limits
post_mask = t_rel >= 0 & t_rel <= t_clip_hi;
plot(axA, t_rel(clip_mask), L_pp_t(clip_mask) * 1e3, '-', ...
    'Color',[0.2 0.5 0.9], 'LineWidth', 2.2, 'DisplayName', 'L_{pp} model');
ylabel(axA, 'L_{pp}  and  h^*  (mm)', 'Color','k');
axA.YAxis(1).Color = 'k';

% Note: Event 1 (t_rel = 1.5 s) is included via manual measurements
% even though it occurs immediately at injection onset.

% Set y-axis to show post-injection range of BOTH L_pp and h*
Lpp_max_v   = max(L_pp_t(post_mask)) * 1e3;
hstar_max_v = max(ev_hstar_mdl(isfinite(ev_hstar_mdl))) * 1e3;
lab_max_v   = max([lab_Lpp; lab_hstar]) * 1e3;
ymax_A = max([Lpp_max_v, hstar_max_v, lab_max_v], [], 'omitnan') * 1.25;
if ~isfinite(ymax_A) || ymax_A < 1, ymax_A = 500; end
ylim(axA, [0, ymax_A]);

% Model per-event h* symbols (measured from k/kc extent)
for kk = 1:n_events_mdl
    if ~isfinite(ev_hstar_mdl(kk)), continue; end
    col = get_color(ev_t_rel_mdl(kk));
    if ev_fast_mdl(kk)
        plot(axA, ev_t_rel_mdl(kk), ev_hstar_mdl(kk)*1e3, 'v', ...
            'MarkerFaceColor', col, 'MarkerEdgeColor',[0.85 0.33 0.10], ...
            'MarkerSize', 9, 'LineWidth', 1.2, 'HandleVisibility','off');
    else
        plot(axA, ev_t_rel_mdl(kk), ev_hstar_mdl(kk)*1e3, 'v', ...
            'MarkerFaceColor', 'w', 'MarkerEdgeColor',[0.85 0.33 0.10], ...
            'MarkerSize', 9, 'LineWidth', 1.2, 'HandleVisibility','off');
    end
end

% Lab L_pp data points (circles, same y-axis as model curve)
for kk = 1:size(lab_data,1)
    col = get_color(lab_t_inj(kk));
    errorbar(axA, lab_t_inj(kk), lab_Lpp(kk)*1e3, ...
        lab_dLpp(kk)*1e3, lab_dLpp(kk)*1e3, ...
        mrk_shape{lab_style(kk)}, ...
        'MarkerFaceColor', col, 'MarkerEdgeColor', 'k', ...
        'Color', 'k', 'MarkerSize', 9, 'LineWidth', 1.2, ...
        'HandleVisibility','off');
end

% Lab h* data points (triangles, same y-axis)
for kk = 1:size(lab_data,1)
    col = get_color(lab_t_inj(kk));
    errorbar(axA, lab_t_inj(kk), lab_hstar(kk)*1e3, ...
        lab_dhstar(kk)*1e3, lab_dhstar(kk)*1e3, ...
        '^', ...
        'MarkerFaceColor', col, 'MarkerEdgeColor', [0.85 0.33 0.10], ...
        'Color', [0.85 0.33 0.10], 'MarkerSize', 9, 'LineWidth', 1.2, ...
        'HandleVisibility','off');
end

% Vertical dotted/dashed lines at model event times
for kk = 1:n_events_mdl
    t_ev = ev_t_mdl(kk) - INJ_T0;
    if t_ev < t_clip_lo || t_ev > t_clip_hi, continue; end
    if ev_fast_mdl(kk)
        xline(axA, t_ev, ':', 'Color',[0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility','off');
    else
        xline(axA, t_ev, '--','Color',[0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility','off');
    end
end

% x=0 injection onset line
xline(axA, 0, 'k-', 'LineWidth', 1.2, 'HandleVisibility','off');

xlim(axA, [t_clip_lo, t_clip_hi]);
xlabel(axA, 'Time Since Injection Onset (s)');
title(axA, '(A)  L_{pp}(t)  and  h^*(t)');

% Legend using dummy plots
h1 = plot(axA, NaN, NaN, '-',  'Color',[0.2 0.5 0.9], 'LineWidth',2.2, ...
    'DisplayName','L_{pp} model (continuous)');
h2 = plot(axA, NaN, NaN, 'v',  'MarkerFaceColor',[0.7 0.5 0.2], ...
    'MarkerEdgeColor',[0.85 0.33 0.10], 'MarkerSize',9, ...
    'DisplayName','h* model (k/k_c spatial extent)');
h3 = plot(axA, NaN, NaN, 'o',  'MarkerFaceColor',[0.5 0.5 0.5], ...
    'MarkerEdgeColor','k', 'DisplayName','L_{pp} lab (circles)');
h4 = plot(axA, NaN, NaN, '^',  'MarkerFaceColor',[0.5 0.5 0.5], ...
    'MarkerEdgeColor',[0.85 0.33 0.10], ...
    'DisplayName','h* lab (triangles, from Fig. 5C)');
legend(axA, [h1 h2 h3 h4], 'Location','northwest', 'FontSize',8);

% Regime annotations
text(axA, 0.72, 0.60, {'L_{pp} > h^*', '\rightarrow slow/creep'}, ...
    'Units','normalized','FontSize',8,'Color',[0.5 0.2 0.2],'HorizontalAlignment','center');
text(axA, 0.30, 0.25, {'L_{pp} < h^*', '\rightarrow fast rupture'}, ...
    'Units','normalized','FontSize',8,'Color',[0.1 0.2 0.5],'HorizontalAlignment','center');

hold(axA,'off');

% ------------------------------------------------------------------
% PANEL B: L_pp/h* vs Peak Slip Velocity — the key result
% ------------------------------------------------------------------
axB = nexttile;
hold(axB,'on'); grid(axB,'on'); box(axB,'on');

% Reference line at ratio = 1
yline(axB, 1.0, 'k--', 'LineWidth', 1.8, 'DisplayName', 'L_{pp} / h^* = 1');

% Region shading — drawn AFTER model trajectory so ylims_target is available
% (patches will be updated below once ylims_target is computed)

% Model trajectory — continuous curve coloured by time.
% Apply same exclusion: only show trajectory points after T_EXCLUSION
% so the scatter doesn't show the degenerate early-injection region.
Nt_skip    = max(1, round(Nt_lpp/800));
idx_skip   = 1:Nt_skip:Nt_lpp;
active_idx = idx_skip(L_pp_t(idx_skip) > L_PP_MIN & ...
                      t_plot(idx_skip) >= INJ_T0 + T_EXCLUSION);

if ~isempty(active_idx)
    t_rel_plot = t_plot(active_idx) - INJ_T0;
    ratio_plot = ratio_t(active_idx);
    Vpk_plot   = max(Vmax_t(active_idx) * 1e6, 0.05);   % um/s, guard log=0
    scatter(axB, Vpk_plot, ratio_plot, 18, t_rel_plot, 'filled', ...
        'MarkerFaceAlpha', 0.55, 'DisplayName','Model trajectory');
    colormap(axB, cool(256));
    cb2 = colorbar(axB);
    cb2.Label.String = 'Time Since Injection Onset (s)';
    clim(axB, [0, t_color_max]);
end

% FIX: compute ylims AFTER model trajectory so we capture the actual ratio range
all_ratios = [ev_ratio_mdl(:); lab_ratio(:)];
if ~isempty(active_idx)
    all_ratios = [all_ratios; ratio_t(active_idx)];
end
all_ratios = all_ratios(isfinite(all_ratios) & all_ratios > 0);
ylims_target = [max(0.05, min(all_ratios)*0.7), max(all_ratios)*1.4];
ylim(axB, ylims_target);

% Region shading (drawn after ylims_target is known so patches span correctly)
patch(axB, [1e-1 1e6 1e6 1e-1], [1.0 1.0 ylims_target(2) ylims_target(2)], ...
    [0.95 0.88 0.88], 'EdgeColor','none', 'FaceAlpha',0.45, ...
    'DisplayName','Slow/creep regime');
patch(axB, [1e-1 1e6 1e6 1e-1], [ylims_target(1) ylims_target(1) 1.0 1.0], ...
    [0.88 0.92 0.98], 'EdgeColor','none', 'FaceAlpha',0.45, ...
    'DisplayName','Fast-rupture regime');

% Reference line annotation label
text(axB, 1.2e-1, 1.0 + 0.04*(ylims_target(2)-ylims_target(1)), ...
    'L_{pp} / h^* = 1', 'FontSize', 9, 'Color', [0.3 0.3 0.3]);

% Model event markers (larger, outlined) — only measurable events shown
for kk = 1:n_events_mdl
    if ~isfinite(ev_ratio_mdl(kk)), continue; end
    col = get_color(ev_t_rel_mdl(kk));
    if ev_fast_mdl(kk)
        scatter(axB, ev_Vpk_mdl(kk), ev_ratio_mdl(kk), 120, 'filled', ...
            'Marker','o', 'MarkerFaceColor', col, 'MarkerEdgeColor','k', ...
            'LineWidth',1.5, 'HandleVisibility','off');
    else
        scatter(axB, ev_Vpk_mdl(kk), ev_ratio_mdl(kk), 120, 'filled', ...
            'Marker','d', 'MarkerFaceColor', col, 'MarkerEdgeColor','k', ...
            'LineWidth',1.5, 'HandleVisibility','off');
    end
end

% Lab data points (squares, larger, black edge)
style_labels = {'Fast fault-spanning (lab)', 'Fast partial (lab)', ...
                'Fast confined (lab)', 'Slow fault-spanning (lab)', ...
                'Slow confined (lab)'};
plotted_styles = false(5,1);
for kk = 1:size(lab_data,1)
    col  = get_color(lab_t_inj(kk));
    sty  = lab_style(kk);
    % x error bar (velocity)
    xerr_lo = lab_dVlo(kk);
    xerr_hi = lab_dVhi(kk);
    % y error bar (ratio)
    yerr    = lab_dratio(kk);
    hdl_vis = 'off';
    if ~plotted_styles(sty), hdl_vis = 'on'; plotted_styles(sty) = true; end
    errorbar(axB, lab_Vpk(kk), lab_ratio(kk), yerr, yerr, xerr_lo, xerr_hi, ...
        mrk_shape{sty}, ...
        'MarkerFaceColor', col, 'MarkerEdgeColor','k', ...
        'Color','k', 'MarkerSize',11, 'LineWidth',1.4, ...
        'DisplayName', style_labels{sty}, 'HandleVisibility', hdl_vis);
end

% Axis labels and formatting
set(axB, 'XScale','log');
xlabel(axB, 'Peak Slip Velocity  (\mum/s)');
ylabel(axB, 'L_{pp} / h^*');
title(axB, '(B)  L_{pp}/h^*  vs.  Peak Slip Velocity');
xlim(axB, [1e-1, 3e4]);
ylim(axB, ylims_target);

% Legend: only unique entries
legend(axB, 'Location','northeast', 'FontSize',8);

% Region text labels
text(axB, 0.62, 0.78, 'Slow / creep', 'Units','normalized', ...
    'FontSize', 9, 'Color',[0.6 0.2 0.2], 'HorizontalAlignment','center');
text(axB, 0.62, 0.22, 'Fast rupture', 'Units','normalized', ...
    'FontSize', 9, 'Color',[0.1 0.2 0.5], 'HorizontalAlignment','center');

hold(axB,'off');

fprintf('  L_pp/h* figure complete.\n');
fprintf('  NOTE: Lab data points use PLACEHOLDER values.\n');
fprintf('  Update lab_data matrix before submission.\n\n');

%% ======================= HELPERS =======================
function y = iff(c,a,b), if c, y=a; else, y=b; end, end

function key = canon_key(x)
    if iscell(x), x = x{1}; end
    if isstring(x)
        if isempty(x), x = ""; end
        x = x(1);
        x = char(x);
    elseif ~ischar(x)
        x = char(x);
    end
    x = x(:).';
    key = lower(strtrim(x));
end

function s = robust_std(x)
    x = x(:);
    med = median(x);
    madv = median(abs(x - med));
    s = 1.4826*madv;
    if ~isfinite(s) || s<=0
        s = std(x);
        if ~isfinite(s) || s<=0, s = 1e-12; end
    end
end

function y = spectral_filter_row(y, H_row, EVEN_NP)
    Y = fft(y); Y = Y .* H_row;
    if EVEN_NP, Y(numel(y)/2+1) = 0; end
    y = real(ifft(Y));
end

function y = local_interp_hold(x, yv, xq, hold_ends)
    if nargin<4, hold_ends = true; end
    if isempty(x), y = 0; return; end
    if hold_ends
        if xq <= x(1), y = yv(1); return; end
        if xq >= x(end), y = yv(end); return; end
        y = interp1(x, yv, xq, 'linear');
    else
        y = interp1(x, yv, xq, 'linear', 'extrap');
    end
end

function [V, stats] = Halley1_vec_RS_row(A0,A1,A2,A3,A4,G,Vini,velo,PM_row,EVEN_NP)
    scale    = max(1.0, max(abs(G.*A4)));
    tol      = 1e-9 * scale;
    max_iter = 200;
    step_cap = 0.05;

    V = max(1e-14, Vini);
    it_used = 0; hit_max = false;

    for it = 1:max_iter
        q   = A0.*(velo - V) + G.*A4 + A1.*V - A2.*asinh(V./A3);
        qP  = applyPmask_row(q, PM_row, EVEN_NP);
        if all(abs(qP) < tol), it_used = it; break; end

        F1 = A3.^2 + V.^2;  sF1 = sqrt(F1);
        r  = -A0 + A1 - A2./sF1;            % dq/dV
        s  =  A2.*V ./ (F1.^(3/2));         % d^2q/dV^2
        den = 2.*r.*r - qP.*s;

        use_newton = ~isfinite(den) | abs(den) < 1e-30;
        dV = zeros(size(V));
        iH = ~use_newton;
        dV(iH)  = (2*qP(iH).*r(iH))./den(iH);
        dV(~iH) = - qP(~iH) ./ max(r(~iH), 1e-20);

        dV = sign(dV).*min(abs(dV), step_cap*max(1e-12,abs(V)));

        Vt  = max(1e-14, V - dV);
        qt  = A0.*(velo - Vt) + G.*A4 + A1.*Vt - A2.*asinh(Vt./A3);
        qtP = applyPmask_row(qt, PM_row, EVEN_NP);
        bad = ~isfinite(qtP) | (abs(qtP) > 0.9*abs(qP));
        if any(bad(:))
            alpha = 0.5;
            for bt = 1:8
                Vcand = max(1e-14, V - alpha*dV);
                qt    = A0.*(velo - Vcand) + G.*A4 + A1.*Vcand - A2.*asinh(Vcand./A3);
                qtP   = applyPmask_row(qt, PM_row, EVEN_NP);
                bad   = ~isfinite(qtP) | (abs(qtP) > 0.9*abs(qP));
                if ~any(bad(:)), Vt = Vcand; break; end
                alpha = 0.5*alpha;
            end
        end
        V = Vt; it_used = it;
    end
    if it_used==max_iter, hit_max = true; end

    q   = A0.*(velo - V) + G.*A4 + A1.*V - A2.*asinh(V./A3);
    qP  = applyPmask_row(q, PM_row, EVEN_NP);
    resid  = abs(q);
    residP = abs(qP);

    bad = resid > tol;
    if hit_max && any(bad)
        for k = 1:10
            Fb  = A3(bad).^2 + V(bad).^2;  sFb = sqrt(Fb);
            rb  = -A0 + A1 - A2(bad)./sFb;
            step = - q(bad) ./ max(rb, 1e-20);
            step = sign(step).*min(abs(step), 0.30*max(1e-12,abs(V(bad))));
            Vtry = max(1e-14, V(bad) + step);
            qtry = A0.*(0 - Vtry) + G.*A4(bad) + A1.*Vtry - A2(bad).*asinh(Vtry./A3(bad));
            improved = abs(qtry) < abs(q(bad));
            V(bad) = replace_where(V(bad), Vtry, improved);
            q(bad) = replace_where(q(bad), qtry, improved);
            if all(abs(q(bad)) <= tol), break; end
        end
    end
    if nargout > 1
        stats = struct('iters',it_used,'hit_max',hit_max,...
            'max_resid',max(resid),'max_resid_m',max(residP));
    end
end

function z = replace_where(z, newz, mask), z(mask) = newz(mask); end
function y = applyPmask_row(y, PM_row, EVEN_NP)
    Y = fft(y); Y = Y .* PM_row;
    if EVEN_NP, Y(numel(y)/2+1) = 0; end
    y = real(ifft(Y));
end

function V = vel_phys_filter_row(V, k, kpass, PM_row, dt, opts, EVEN_NP)
    if nargin<6, opts = struct; end
    if ~isfield(opts,'nu'),      opts.nu = 0;    end
    if ~isfield(opts,'beta'),    opts.beta = 96; end
    if ~isfield(opts,'m'),       opts.m = 6;     end
    if ~isfield(opts,'ks_frac'), opts.ks_frac = 0.65; end

    K  = abs(k);
    ks = opts.ks_frac * kpass;
    xi = max((K - ks) ./ max(kpass - ks, eps), 0);  xi = min(xi, 1);

    phi_svv  = exp(-opts.beta .* (xi.^opts.m));
    phi_visc = exp(-max(opts.nu,0) .* (K.^2) * dt);
    phi = phi_svv .* phi_visc;

    Y = fft(V); Y = Y .* PM_row;              % de-alias first
    Y = Y .* reshape(phi, size(Y));           % then damp
    if EVEN_NP, Y(numel(V)/2+1) = 0; end
    V = real(ifft(Y));
end

function x = thomas_tridiag(a,d,c,b)
    n = numel(d);
    for i = 2:n
        w   = a(i) / d(i-1);
        d(i)= d(i) - w * c(i-1);
        b(i)= b(i) - w * b(i-1);
    end
    x      = zeros(n,1);
    x(n)   = b(n) / d(n);
    for i = n-1:-1:1
        x(i) = (b(i) - c(i) * x(i+1)) / d(i);
    end
end

% function phi_out = exact_age(phi_in, V, dt, Lc, Vc)
%     if isscalar(V),  V  = zeros(size(phi_in)) + V;  end
%     if isscalar(Lc), Lc = zeros(size(phi_in)) + Lc; end
%     small   = abs(V).*dt./Lc <= 1e-6;
%     phi_out = phi_in;
%     phi_out(small)  = log( exp(phi_in(small)).*(1 - V(small).*dt./Lc(small)) + Vc*dt./Lc(small) );
%     phi_out(~small) = log( Vc./V(~small) + (exp(phi_in(~small)) - Vc./V(~small)).*exp(-V(~small).*dt./Lc(~small)) );
% end
function phi_out = exact_age(phi_in, V, dt, Lc, Vc,time)
    
 if time >= 110
    if isscalar(V),  V  = zeros(size(phi_in)) + V;  end
    if isscalar(Lc), Lc = zeros(size(phi_in)) + Lc; end
     small   = abs(V).*dt./Lc <= 1e-6;
     phi_out = phi_in;
     phi_out(small)  = log( exp(phi_in(small)).*(1 - V(small).*dt./Lc(small)) + Vc*dt./Lc(small) );
    phi_out(~small) = log( Vc./V(~small) + (exp(phi_in(~small)) - Vc./V(~small)).*exp(-V(~small).*dt./Lc(~small)) );
 else
     % Exact update of aging law in log-state variable phi=log(theta)
    % Uses expm1 for numerical robustness near V*dt/Dc -> 0 and V -> 0.

    if isscalar(V),  V  = zeros(size(phi_in)) + V;  end
    if isscalar(Lc), Lc = zeros(size(phi_in)) + Lc; end

    theta0 = exp(phi_in);
    epsv   = V .* dt ./ Lc;              % signed
    % Regularized "steady state" theta_ss = Dc/V, but use Vc to avoid blow-up:
    % in your formulation you effectively use theta_ss ~ Dc/max(V, Vc) with sign handling.
    Veff = sign(V) .* max(abs(V), Vc);   % keeps Veff away from 0
    theta_ss = Lc ./ Veff;

    % theta1 = theta_ss + (theta0 - theta_ss)*exp(-epsv)
    % rewrite as: theta1 = theta0 + (theta0 - theta_ss)*(exp(-epsv) - 1)
    em1 = expm1(-epsv);                  % = exp(-epsv)-1, accurate for small epsv
    theta1 = theta0 + (theta0 - theta_ss) .* em1;

    % Guard positivity (numerical safety)
    theta1 = max(theta1, 1e-30);
    phi_out = log(theta1);
 end
end

function tau = elastic_tau(delta, Kk, taper, apply_taper)
    if apply_taper, tau = real(ifft( Kk .* (taper .* fft(delta)) ));
    else,           tau = real(ifft( Kk .* fft(delta) ));
    end
end

function g = gauge_lowpass(f, dx, y0)
% GAUGE_LOWPASS  Continue an on-fault traction f(x) to a normal standoff y0.
% The elastic field from interface slip decays into the bulk as exp(-|k|y0)
% (half-space analytic continuation of the antiplane kernel), so the stress a
% gauge reads at standoff y0 is f passed through that wavenumber low-pass.
% An even (mirror) extension is used so the fault ends do not wrap-around.
    f = f(:).';
    n = numel(f);
    if y0 <= 0, g = f; return; end
    fe = [f, fliplr(f)];                         % even/mirror extension (length 2n)
    m  = numel(fe);
    k  = 2*pi*[0:floor(m/2), -ceil(m/2)+1:-1] / (m*dx);  % wavenumbers [rad/m]
    H  = exp(-abs(k) * y0);                       % half-space low-pass
    ge = real(ifft(fft(fe) .* H));
    g  = ge(1:n);                                 % original (non-mirrored) half
end

function [Yplot, tplot] = make_time_grid(t_snap, Y, mode, smooth_win, row_dt)
    if nargin < 3 || isempty(mode),       mode = 'uniform'; end
    if nargin < 4 || isempty(smooth_win), smooth_win = 0;   end
    mode = lower(strtrim(char(mode)));

    if smooth_win > 1
        k = ones(smooth_win,1)/smooth_win;
        Y = conv2(Y, k, 'same');
    end

    switch mode
        case 'per_step'
            Yplot = Y; tplot = t_snap(:);

        case 'true'
            ts = t_snap(:);
            keep = [true; diff(ts) > 0];
            ts = ts(keep);
            Y  = Y(keep,:);
            if numel(ts) < 2, Yplot = Y; tplot = ts; return; end

            rows_cap = 1500;
            if nargin >= 5 && ~isempty(row_dt)
                rows_cap = row_dt;
            end
            t_cent = linspace(ts(1), ts(end), rows_cap).';
            edges = [ts(1); 0.5*(ts(1:end-1)+ts(2:end)); ts(end)];
            bin = discretize(t_cent, edges);
            bin(isnan(bin)) = max(numel(ts)-1,1);
            Yplot = Y(bin, :);
            tplot = t_cent;

        otherwise % 'uniform'
            tu    = linspace(t_snap(1), t_snap(end), size(Y,1));
            Yplot = interp1(t_snap, Y, tu, 'linear', 'extrap');
            tplot = tu(:);
    end
end

function cmap = redblue(n)
if nargin<1, n = 256; end
x  = linspace(0,1,n)'; xi = [0 0.5 1]'; C  = [0 0 1; 1 1 1; 1 0 0];
cmap = interp1(xi, C, x, 'linear');
end

function params = svv_params(time, INJ_T0, Vmax)
    % Centralized schedule for physical viscosity + SVV (one pass per step).
    nu_base = 0.002;
    params.m = 6;
    if Vmax < 5e-6
        params.nu      = 0.001;   % tiny physical viscosity
        params.beta    = 0;       % no SVV when very slow
        params.ks_frac = 0.68;
        return
    end
    if time >= (INJ_T0 - 1) && time <= (INJ_T0 + 12)
        params.nu      = 0.03;
        params.beta    = 200;
        params.ks_frac = 0.75;
    elseif time <= (INJ_T0 + 30)
        params.nu      = 0.010;
        params.beta    = 140;
        params.ks_frac = 0.70;
    else
        params.nu      = nu_base;
        params.beta    = 96;
        params.ks_frac = 0.66;
    end
end
function [xL, xR] = track_fronts_lr(Vmat, x_cent, Vthr, min_pts)
%TRACK_FRONTS_LR Track left/right "active patch" fronts where V >= Vthr.
% Vmat: Nt×Nxcent (same size as V2d_p)
% x_cent: 1×Nxcent
% Outputs xL, xR: Nt×1 (NaN when no active patch)

    if nargin < 4 || isempty(min_pts), min_pts = 1; end
    Nt = size(Vmat,1);
    Nx = size(Vmat,2);

    xL = NaN(Nt,1);
    xR = NaN(Nt,1);

    for it = 1:Nt
        active = (Vmat(it,:) >= Vthr);
        if ~any(active), continue; end

        % find contiguous segments of "active"
        d = diff([false, active, false]);
        iStart = find(d == 1);
        iEnd   = find(d == -1) - 1;

        % choose the widest segment (robust if there are small islands)
        segLen = iEnd - iStart + 1;
        [Lmax, j] = max(segLen);
        if Lmax < min_pts, continue; end

        iL = iStart(j);
        iR = iEnd(j);

        % --- subcell interpolation for left edge ---
        if iL > 1
            v0 = Vmat(it,iL-1); v1 = Vmat(it,iL);
            if v1 ~= v0
                alpha = (Vthr - v0) / (v1 - v0);
                alpha = min(max(alpha,0),1);
                xL(it) = x_cent(iL-1) + alpha*(x_cent(iL) - x_cent(iL-1));
            else
                xL(it) = x_cent(iL);
            end
        else
            xL(it) = x_cent(iL);
        end

        % --- subcell interpolation for right edge ---
        if iR < Nx
            v0 = Vmat(it,iR); v1 = Vmat(it,iR+1);
            if v1 ~= v0
                alpha = (Vthr - v0) / (v1 - v0);
                alpha = min(max(alpha,0),1);
                xR(it) = x_cent(iR) + alpha*(x_cent(iR+1) - x_cent(iR));
            else
                xR(it) = x_cent(iR);
            end
        else
            xR(it) = x_cent(iR);
        end
    end
end


% ---------------- local helper functions ----------------
function v = segment_velocity(t, x)
    Nt = numel(t);
    v  = nan(Nt,1);
    ok = isfinite(x) & isfinite(t);

    if nnz(ok) < 3, return; end

    % Find contiguous runs of ok
    d = diff([false; ok; false]);
    iStart = find(d== 1);
    iEnd   = find(d==-1)-1;

    for k = 1:numel(iStart)
        I = iStart(k):iEnd(k);
        if numel(I) < 3, continue; end

        % Central difference inside the segment (better than forward diff)
        tt = t(I); xx = x(I);
        vseg = nan(size(xx));

        % endpoints: forward/backward
        vseg(1)   = (xx(2)   - xx(1))   / max(tt(2)   - tt(1),   eps);
        vseg(end) = (xx(end) - xx(end-1))/ max(tt(end) - tt(end-1), eps);

        % interior: central
        denom = (tt(3:end) - tt(1:end-2));
        denom(denom==0) = eps;
        vseg(2:end-1) = (xx(3:end) - xx(1:end-2)) ./ denom;

        v(I) = vseg;
    end
end

function vs = segment_smooth(v, win)
    vs = v;
    ok = isfinite(v);
    d = diff([false; ok; false]);
    iStart = find(d== 1);
    iEnd   = find(d==-1)-1;

    for k = 1:numel(iStart)
        I = iStart(k):iEnd(k);
        if numel(I) < max(3,win), continue; end
        vs(I) = movmean(v(I), win, 'Endpoints','shrink');
    end
end


% ---------------- helper functions ----------------

function opts = set_defaults(opts, d)
fn = fieldnames(d);
for k=1:numel(fn)
    f = fn{k};
    if ~isfield(opts,f) || isempty(opts.(f))
        opts.(f) = d.(f);
    end
end
end


function runs = mask_to_runs(mask)
%MASK_TO_RUNS Convert logical row vector to Nx2 array of [start end] indices
    mask = mask(:).';
    if ~any(mask)
        runs = [];
        return
    end
    d = diff([false, mask, false]);
    i1 = find(d == 1);
    i2 = find(d == -1) - 1;
    runs = [i1(:) i2(:)];
end


function ov = overlap_with_prev(runs, jL_prev, jR_prev)
%OVERLAP_WITH_PREV overlap length between each run and previous [jL_prev jR_prev]
    ov = zeros(size(runs,1),1);
    for k = 1:size(runs,1)
        a1 = runs(k,1); a2 = runs(k,2);
        ov(k) = max(0, min(a2, jR_prev) - max(a1, jL_prev) + 1);
    end
end


function xedge = interp_edge_left(x_cent, Vrow, jL, Vthr)
%INTERP_EDGE_LEFT sub-cell estimate of left edge crossing Vthr
% jL is first index inside patch (V >= Vthr), so crossing is between jL-1 and jL
    if jL <= 1
        xedge = x_cent(1);
        return
    end
    x1 = x_cent(jL-1); x2 = x_cent(jL);
    v1 = Vrow(jL-1);   v2 = Vrow(jL);
    if v2 == v1
        xedge = x2;
    else
        f = (Vthr - v1) / (v2 - v1);
        f = min(max(f,0),1);
        xedge = x1 + f*(x2 - x1);
    end
end


function xedge = interp_edge_right(x_cent, Vrow, jR, Vthr)
%INTERP_EDGE_RIGHT sub-cell estimate of right edge crossing Vthr
% jR is last index inside patch, so crossing is between jR and jR+1
    if jR >= numel(x_cent)
        xedge = x_cent(end);
        return
    end
    x1 = x_cent(jR);   x2 = x_cent(jR+1);
    v1 = Vrow(jR);     v2 = Vrow(jR+1);
    if v2 == v1
        xedge = x1;
    else
        f = (Vthr - v1) / (v2 - v1);
        f = min(max(f,0),1);
        xedge = x1 + f*(x2 - x1);
    end
end


function v = front_speed_nan_safe(t, x)
%FRONT_SPEED_NAN_SAFE d(x)/dt computed only within contiguous finite segments.
% Uses central differences in the interior for better accuracy
t = t(:); x = x(:);
n = numel(t);
v = nan(n,1);

good = isfinite(t) & isfinite(x);
idx = find(good);
if numel(idx) < 2, return; end

% Find breaks in contiguous sequences
breaks = [0; find(diff(idx)>1); numel(idx)];
for b = 1:numel(breaks)-1
    ii = idx(breaks(b)+1 : breaks(b+1));
    if numel(ii) < 2, continue; end
    
    tt = t(ii);
    xx = x(ii);
    vv = nan(size(xx));
    
    if numel(ii) == 2
        % Only 2 points: simple forward difference
        dt = tt(2) - tt(1);
        if dt > 0
            vv(2) = (xx(2) - xx(1)) / dt;
        end
    else
        % 3+ points: use central differences for interior
        % Forward difference for first point
        dt = tt(2) - tt(1);
        if dt > 0
            vv(1) = (xx(2) - xx(1)) / dt;
        end
        
        % Central differences for interior points
        for j = 2:numel(ii)-1
            dt_fwd = tt(j+1) - tt(j);
            dt_bwd = tt(j) - tt(j-1);
            if dt_fwd > 0 && dt_bwd > 0
                % Weighted central difference
                w_fwd = dt_bwd / (dt_fwd + dt_bwd);
                w_bwd = dt_fwd / (dt_fwd + dt_bwd);
                vv(j) = w_fwd * (xx(j+1) - xx(j)) / dt_fwd + ...
                        w_bwd * (xx(j) - xx(j-1)) / dt_bwd;
            end
        end
        
        % Backward difference for last point
        dt = tt(end) - tt(end-1);
        if dt > 0
            vv(end) = (xx(end) - xx(end-1)) / dt;
        end
    end
    
    v(ii) = vv;
end
end