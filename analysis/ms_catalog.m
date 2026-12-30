function ms_catalog(R)
% MS_CATALOG  Event catalogue and hydraulic summary of one run (Section 3.3).
% Prints, for every catalogued event: label (D = dry, E = fluid-induced, as in
% Figure 10), onset time, extent, nucleation point, peak slip rate, stress
% drop, overshoot past the pressure front (1% of the initial pore pressure),
% arrest class (front-limited / stress-limited / spanning) and h*/l at onset.
% Then the front arrival time and end-of-run pressure at each monitoring well.
% Usage:  load scout_gauges.mat; ms_catalog(R)
cfg = R.cfg; L = cfg.L; pamb = cfg.pamb; sn0 = cfg.sn_mean;
N = numel(R.x); dx = L/N;
sn = sn0*(1 - cfg.SIGMA_TILT*(R.x/L - 0.5));
HSTAR_TOL = 0.10;   % m: front-limited if the overshoot is at most ~one nucleation length

fprintf('run: t_stop=%.1f s  t_inj=%.1f s  tau_pk=%.3f MPa\n\n', ...
        R.t_stop, R.t_inj, R.tau_pk/1e6);
fprintf('%-4s %-6s %-7s %-13s %-7s %-6s %-9s %-9s %-7s %-6s %s\n', ...
  '#','type','t0(s)','x1-x2 (m)','len(m)','x_nuc','Vpk(m/s)','dtau(kPa)','osh(m)','k/kc','class');

nd = 0; nf = 0;
for e = R.events
    if e.len <= cfg.EV_MINLEN, continue; end
    if e.fluid, nf = nf + 1; tag = sprintf('E%d', nf);
    else,       nd = nd + 1; tag = sprintf('D%d', nd); end
    % pressure front (1% of the initial pore pressure, lab definition) just before onset
    k0 = find(R.t <= e.t0, 1, 'last');
    pr = double(R.p(k0,:));
    ii = find(pr - pamb > 0.01*pamb);
    if isempty(ii), fl = cfg.x0; else, fl = R.x(min(ii)); end
    osh = max(0, fl - e.x1);
    if e.len > 0.98*L
        cls = 'spanning';
    elseif osh <= HSTAR_TOL
        cls = 'front-limited';
    else
        cls = 'stress-limited';
    end
    % h*(x_nuc)/l at onset, l = length of the patch slipping faster than 1e-7 m/s
    [~,jn] = min(abs(R.x - e.x_nuc));
    spn = max(1e4, sn(jn) - pr(jn));
    hs  = cfg.mu*cfg.Dc/((cfg.b-cfg.a)*spn);
    act = R.logV(k0,:) > -7;
    if any(act)
        [~,jm] = max(R.logV(k0,:));
        jl = jm; while jl>1 && act(jl-1), jl=jl-1; end
        jr = jm; while jr<N && act(jr+1), jr=jr+1; end
        ell = (jr-jl+1)*dx;
    else
        ell = dx;
    end
    typ = 'dry'; if e.fluid, typ = 'fluid'; end
    fprintf('%-4s %-6s %-7.1f %5.2f - %5.2f  %-7.2f %-6.2f %-9.3g %-9.1f %-7.3f %-6.2f %s\n', ...
        tag, typ, e.t0, e.x1, e.x2, e.len, e.x_nuc, e.Vpk, e.dtau/1e3, osh, hs/ell, cls);
end

% front arrival and final pressure at each monitoring well
tx = R.tap_x; lab = {'PT4','PT3','PT2','PT1'};
thr = pamb + 0.01*pamb;
fprintf('\nTap hydraulics (arrival = p > pamb + 1%% of initial pore pressure):\n');
for k = 1:4
    [~,j] = min(abs(R.x - tx(k)));
    pc = double(R.p(:,j));
    kk = find(pc > thr, 1, 'first');
    if isempty(kk), arr = 'not reached';
    else, arr = sprintf('%.0f s', R.t(kk) - R.t_inj); end
    fprintf('  %s (%.0f mm): arrival %-12s plateau %.2f MPa\n', ...
        lab{k}, 1000*tx(k), arr, pc(end)/1e6);
end
end
