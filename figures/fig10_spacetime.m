function fig10_spacetime(R, prefix, tmax)
% FIG10_SPACETIME  Figure 10 (laboratory protocol) and Figures S12-S14
% (initial-stress ladder): space-time evolution of one run.
%   (a) log10 slip rate, with the pressure front and the extent of each event
%   (b) pore pressure
%   (c) shear stressing rate dtau/dt (kPa/s, linear scale clipped at
%       +-RATE_CLIM so that inter-event creep and loading are visible; coseismic
%       drops saturate), with the edge of the creeping region (V = 1e-8 m/s, green)
%   (d) stability ratio k/kc = 2 L_inf(x,t)/l(t) (see below), contour k/kc = 1
% The pressure front is where the pore pressure exceeds its initial value by
% 1% (the laboratory definition).
% Usage:  S = load('scout_gauges.mat'); fig10_spacetime(S.R, 'Figure10')
%         fig10_spacetime(R, prefix, tmax)   crops the time axis at tmax (default 750 s)
if nargin < 2, prefix = 'Figure10'; end
if nargin < 3, tmax = 750; end   % default crop; pass inf for the full run
FS = 9; cfg = R.cfg; L = cfg.L; pamb = cfg.pamb; sn0 = cfg.sn_mean;
N = numel(R.x); dx = L/N;

tend = min(R.t(end), tmax);
tg = linspace(R.t(1), tend, 2000).';
Vg = interp1(R.t, R.logV, tg, 'nearest');
Sg = interp1(R.t, R.tau,  tg, 'nearest');
Pg = interp1(R.t, double(R.p), tg, 'nearest');

% pressure front: 1% of the initial pore pressure (laboratory definition)
FR = 0.01; if isfield(R.cfg,'P_FRONT'), FR = R.cfg.P_FRONT; end
[fL1, fR1] = front_edges(Pg, pamb, FR*pamb, R.x);

% ---- stability ratio k/kc = 2 L_inf(x,t) / l(t)
% h* = mu Dc/((b-a) sigma') is the minimum unstable length (linear stability).
% Under the aging law with a/b = 0.79 (> 0.38), a nucleating patch keeps
% growing quasi-statically beyond h* toward the Rubin & Ampuero (2005)
% half-length L_inf = mu Dc b/(pi (b-a)^2 sigma'), i.e. a full length
% 2 L_inf ~ 3 h*. (mu' = mu because the elastic kernel is the antiplane form
% 0.5*mu*|k|.) l(t) is the length of the patch slipping within one order of
% magnitude of the peak slip rate (contiguous with the fastest point), one
% value per time for the whole fault. Using h* instead of 2 L_inf would only
% divide k/kc by ~3 everywhere.
sn = sn0*(1 - cfg.SIGMA_TILT*(R.x/L - 0.5));
SP = max(1e4, repmat(sn, numel(tg), 1) - Pg);              % sigma'(x,t)
HS = cfg.mu*cfg.Dc ./ ((cfg.b-cfg.a)*SP);                  % h*(x,t)
LNUC = 2 * cfg.b/(pi*(cfg.b-cfg.a)) * HS;                  % 2 L_inf(x,t)
ell = zeros(numel(tg),1);
for k = 1:numel(tg)
    [vm,jm] = max(Vg(k,:));
    act = Vg(k,:) > vm - 1;                                 % within 1 decade
    jl = jm; while jl>1 && act(jl-1), jl=jl-1; end
    jr = jm; while jr<N && act(jr+1), jr=jr+1; end
    ell(k) = (jr-jl+1)*dx;
end
KKC = LNUC ./ repmat(ell, 1, N);

% ---- panel (c): shear stressing rate (kPa/s), linear scale clipped at +-RATE_CLIM.
% Between events the creeping zone unloads at a few kPa/s, its edge carries a
% narrow loading rim of tens of kPa/s, and the unpressurized fault loads at
% ~0.3-0.4 kPa/s. The rate is differenced on the native time grid and then
% interpolated (differencing the resampled stress produces striping).
RATE_CLIM = 5;                                   % kPa/s
[~, rn] = gradient(R.tau, R.x, R.t(:));
rate = 1e3 * interp1(R.t, rn, tg, 'linear');     % MPa/s -> kPa/s
pan3 = max(-RATE_CLIM, min(RATE_CLIM, rate));

f = figure('Color','w','Position',[40 40 1000 820]);
ttl = {'(a)  log_{10}|V| (m/s)', '(b)  Pore pressure (MPa)', ...
       '(c)  Shear stressing rate d\tau/dt (kPa/s)', ...
       '(d)  k/k_c = 2L_{\infty}(x,t)/{\itl}(t)'};
for ip = 1:4
    ax = subplot(2,2,ip); hold(ax,'on');
    switch ip
        case 1, imagesc(R.x, tg, Vg); caxis([-9 -1]); colormap(ax, jet);
        case 2, imagesc(R.x, tg, Pg/1e6); caxis([0 1.9]); colormap(ax, whitered());
        case 3
            imagesc(R.x, tg, pan3);
            caxis([-RATE_CLIM RATE_CLIM]); colormap(ax, redblue());
            % edge of the creeping region, to relate loading to creep
            contour(ax, R.x, tg, Vg, [-8 -8], 'LineColor', [0 0.55 0], 'LineWidth', 0.7);
        case 4
            % drawn as an RGB image so that the colours survive any export format
            LK  = max(-1, min(1, log10(KKC)));       % clamp to the colour limits
            cm  = redblue();
            idx = 1 + round((LK + 1)/2 * (size(cm,1) - 1));
            image(R.x, tg, ind2rgb(idx, cm));
            caxis([-1 1]); colormap(ax, redblue());  % colour bar for the RGB image
            contour(ax, R.x, tg, KKC, [1 1], 'k-', 'LineWidth', 0.7);
    end
    set(ax,'YDir','normal','FontSize',FS); axis(ax,[0 L tg(1) tg(end)]);
    cfront = 'k'; if ip==1, cfront = 'w'; end
    if ip ~= 4
        plot(ax, fL1, tg, '-', 'Color', cfront, 'LineWidth', 1.1);
        plot(ax, fR1, tg, '-', 'Color', cfront, 'LineWidth', 1.1);
    end
    plot(ax, [0 L], [R.t_inj R.t_inj], '--', 'Color', cfront, 'LineWidth', 0.8);
    if any(ip == [1 3 4])
        cev = 'w'; if ip==3, cev = 'k'; end
        nf = 0;
        for e = R.events
            if e.len > cfg.EV_MINLEN
                plot(ax, [e.x1 e.x2], [e.t0 e.t0], '-', 'Color', cev, 'LineWidth', 0.9);
                if ip == 1 && e.fluid              % label E1..En in panel (a)
                    nf = nf + 1;
                    if e.x1 < 0.04 && e.x2 > 0.80      % spanning: label inside, left
                        xl = 0.02; ha = 'left'; dy = 14;
                    elseif e.x1 >= 0.04                % partial: left of the bar
                        xl = e.x1 - 0.02; ha = 'right'; dy = 12*(2*mod(nf,2)-1);
                    else                               % touches left end only
                        xl = min(e.x2 + 0.02, 0.78); ha = 'left'; dy = 12*(2*mod(nf,2)-1);
                    end
                    text(ax, xl, e.t0 + dy, sprintf('E%d', nf), 'Color', 'w', ...
                         'FontSize', 7.5, 'FontWeight', 'bold', ...
                         'HorizontalAlignment', ha, 'VerticalAlignment', 'middle');
                end
            end
        end
    end
    xlabel(ax,'x (m)'); ylabel(ax,'Time (s)'); title(ax, ttl{ip}, 'FontSize', FS+1);
    cb = colorbar(ax); set(cb,'FontSize',FS-1);
    if ip==2
        % place the front label where the front passes x ~ 0.3 m
        km = find(fL1 < 0.30, 1, 'first');
        if isempty(km), [~,km] = min(abs(tg - (R.t_inj + 0.55*(tg(end)-R.t_inj)))); end
        xl1 = max(fL1(km), 0.08);
        if isnan(xl1), xl1 = 0.3; end
        text(ax, xl1+0.02, tg(km), 'L_{pp} (1%)', 'FontSize', FS-1, ...
             'HorizontalAlignment','left');
    end
    if ip==3
        ylabel(cb, sprintf('kPa/s  (clipped at \\pm%g)', RATE_CLIM), 'FontSize', FS-1);
    end
    if ip==4
        ylabel(cb, 'log_{10}(k/k_c)   [<0 unstable]', 'FontSize', FS-1);
    end
end
print(f, '-dpng', '-r300', [prefix '.png']);
print(f, '-dpdf', [prefix '.pdf']);
end

function [fL, fR] = front_edges(Pg, pamb, thr, x)
% left and right edges of the region where p - pamb > thr, at each time
Nt = size(Pg,1); fL = nan(Nt,1); fR = nan(Nt,1);
for i = 1:Nt
    ii = find(Pg(i,:) - pamb > thr);
    if ~isempty(ii), fL(i) = x(min(ii)); fR(i) = x(max(ii)); end
end
end
function c = whitered()
% white-to-red colour map
n = 256; c = [ones(n,1), linspace(1,0.05,n).', linspace(1,0.05,n).'];
end
function c = redblue()
% blue-white-red colour map
n = 128; up = [linspace(0,1,n).', linspace(0,1,n).', ones(n,1)];
dn = [ones(n,1), linspace(1,0,n).', linspace(1,0,n).'];
c = [up; dn(2:end,:)];
end
