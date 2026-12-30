% NUCLEATION_VS_FRONT  Nucleation zone versus the pore-pressure front, with
% definitions matched to the laboratory analysis:
%   pressure front  : p - pamb > 1% of the initial pore pressure (lab picks)
%   hypocenter      : first point to reach 10x the loading rate (10*v0),
%                     i.e. the transition from nucleation to coseismic slip
%   nucleation zone : the region creeping (V > V_CREEP) before the main slip,
%                     contiguous with the hypocenter, at that transition.
%                     Its edge carries the stress peak (loading rim in
%                     Fig 10c), the model analogue of the lab stress-peak front.
% For each fluid-induced event it prints the hypocenter, the front, the
% nucleation-zone extent and how far it reaches beyond the front; then, for
% the inter-event creep, how often and how far the creep edge leads the front.
% Needs scout_gauges.mat and/or scout_75pct.mat ... scout_95pct.mat.
clear;
V_CREEP = 1e-8;     % m/s: creeping, as opposed to locked
FILES = {'scout_gauges.mat','scout_75pct.mat','scout_80pct.mat', ...
         'scout_85pct.mat','scout_90pct.mat','scout_95pct.mat'};
LABEL = {'lab-protocol','75%','80%','85%','90%','95%'};
for m = 1:numel(FILES)
    if ~exist(FILES{m},'file'), continue; end
    S = load(FILES{m}); R = S.R; c = R.cfg;
    x = R.x; N = numel(x); dx = c.L/N;
    thr  = 0.01*c.pamb;                 % lab front: 1% of initial pore pressure
    lvs  = log10(10*c.v0);              % seismic transition: 10x loading rate
    lvc  = log10(V_CREEP);
    vmax = max(R.logV, [], 2);
    fprintf('\n===== %s =====\n', LABEL{m});
    fprintf('%-4s %7s %7s %8s %17s %10s\n', 'ev', 't(s)', 'hypo', 'front', 'nucleation zone', 'beyond(cm)');
    nf = 0;
    for e = R.events
        if ~e.fluid || e.len <= c.EV_MINLEN, continue; end
        nf = nf + 1;
        k0 = find(R.t <= e.t0, 1, 'last');
        kb = find(R.t < R.t(k0) & vmax < lvs, 1, 'last');      % last step below 10*v0
        if isempty(kb), ks = k0; else, ks = kb + 1; end         % transition step
        [~, jh] = max(R.logV(ks,:));
        p  = double(R.p(ks,:));
        ip = find(p - c.pamb > thr);
        if isempty(ip), xf = NaN; else, xf = x(min(ip)); end
        act = R.logV(ks,:) > lvc;  act(jh) = true;
        jl = jh; while jl > 1 && act(jl-1), jl = jl - 1; end
        jr = jh; while jr < N && act(jr+1), jr = jr + 1; end
        fprintf('E%-3d %7.1f %7.3f %8.3f %8.3f-%7.3f %8.0f\n', nf, R.t(ks) - R.t_inj, ...
                x(jh), xf, x(jl), x(jr), 100*max(0, xf - x(jl)));
    end
    % inter-event creep edge vs front
    sel = find(R.t > R.t_inj & vmax < lvs & vmax > log10(1e-9));
    off = nan(numel(sel),1); w = gradient(R.t); w = w(sel);
    for q = 1:numel(sel)
        k = sel(q); cz = find(R.logV(k,:) > lvc);
        ip = find(double(R.p(k,:)) - c.pamb > thr);
        if ~isempty(cz) && ~isempty(ip), off(q) = x(min(ip)) - x(min(cz)); end
    end
    ok = ~isnan(off); ah = ok & off > 0.01;
    fprintf('creep edge ahead of the 1%% front for %.0f%% of inter-event time', ...
            100*sum(w(ah))/sum(w(ok)));
    if any(ah), fprintf(' (median %.0f cm, max %.0f cm)', 100*median(off(ah)), 100*max(off(ah))); end
    fprintf('\n');
end
