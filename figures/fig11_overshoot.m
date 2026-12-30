% FIG11_OVERSHOOT  Figure 11: how far each rupture runs past the pressure
% front (m) versus the mean criticality of the unpressurized fault at the
% onset of the event, for the five initial-stress runs (75-95%).
% Criticality = shear stress / (mu_p * effective normal stress), averaged over
% the fault outside the pressure front (1% of the initial pore pressure).
% Symbol shape = run; colour = event time since injection; stars = fault-
% spanning ruptures (their overshoot, the distance from the front to the end of
% the fault, is a lower bound). The grey band marks one nucleation length h*.
% Needs scout_75pct.mat ... scout_95pct.mat; prints the event table of each run.
clear; close all;
runs = [75 80 85 90 95];
mk   = {'^','s','o','d','v'};        % stars are reserved for fault-spanning events
mu_p = 0.3835;                           % peak friction coefficient (calibrated)
TMAX_COLOR = 500;                        % color scale ceiling (s after injection)

f = figure('Color','w','Position',[80 80 700 520]); hold on; grid on;
if exist('parula','file'), cmapf = @parula; else, cmapf = @viridis; end   % Octave has no parula
cmap = cmapf(256);
allpts = [];
xmin = 60;  xmax = 105;                  % fixed criticality axis (%)
% one-nucleation-length band (h* = mu Dc/((b-a) sigma') on the unpressurized fault),
% drawn first so that it stays under the markers
patch([xmin xmax xmax xmin], [0.07 0.07 0.11 0.11], [0.88 0.88 0.88], 'EdgeColor','none');
text(xmin+1, 0.09, 'one nucleation length  h^{*} (7–11 cm)', 'FontSize', 8.5, ...
     'VerticalAlignment','middle');
for m = 1:numel(runs)
    S = load(sprintf('scout_%dpct.mat', runs(m)));  R = S.R;
    cfg = R.cfg;  x = R.x;  L = cfg.L;  pamb = cfg.pamb;
    FR = 0.01; if isfield(cfg,'P_FRONT'), FR = cfg.P_FRONT; end
    sn = cfg.sn_mean*(1 - cfg.SIGMA_TILT*(x/L - 0.5));
    fprintf('\n===== %d%% rung =====\n', runs(m));
    fprintf('%-8s %-7s %-9s %-8s %-8s %s\n','t0-tinj','len(m)','Vpk(m/s)','crit(%)','osh(m)','class');
    for e = R.events
        if e.len < 0.05 || ~e.fluid, continue; end
        k0 = find(R.t <= e.t0, 1, 'last');
        pr = double(R.p(k0,:));
        unp = pr <= pamb + FR*pamb;          % unpressurized fault
        if ~any(unp), continue; end
        cr = 100*mean(1e6*R.tau(k0,unp) ./ (mu_p*(sn(unp) - pr(unp))));
        ip = find(pr - pamb > FR*pamb);     % pressurized cells
        if isempty(ip), fl = cfg.x0; else, fl = x(min(ip)); end
        osh = max(0, fl - e.x1);             % front moves toward x = 0
        spanning = e.len > 0.98*L;
        tev = e.t0 - R.t_inj;
        ci = cmap(max(1, min(256, round(256*tev/TMAX_COLOR))), :);
        if spanning
            cls = 'spanning';
            plot(cr, osh, 'p', 'MarkerSize', 13, 'MarkerEdgeColor','k', ...
                 'MarkerFaceColor', ci, 'LineWidth', 1.0);
        else
            cls = 'arrested';
            plot(cr, osh, mk{m}, 'MarkerSize', 8, 'MarkerEdgeColor','k', ...
                 'MarkerFaceColor', ci, 'LineWidth', 0.8);
        end
        fprintf('%-8.1f %-7.2f %-9.3g %-8.0f %-8.3f %s\n', tev, e.len, e.Vpk, cr, osh, cls);
        allpts(end+1,:) = [cr osh tev]; %#ok<SAGROW>
    end
end
nout = sum(allpts(:,1) < xmin | allpts(:,1) > xmax);
if nout > 0, warning('%d event(s) fall outside the %g-%g%% axis', nout, xmin, xmax); end
ymax = max(0.25, 1.15*max(allpts(:,2)));
plot([80 80], [0 ymax], 'k--');
text(80.5, 0.97*ymax, 'threshold (~78–82%)', 'FontSize', 9, 'VerticalAlignment','top');
xlim([xmin xmax]); ylim([0 ymax]);
xlabel('unpressurized-side mean criticality at event onset (%)');
ylabel('overshoot past pressure front (m)');
title('Front overshoot vs unpressurized-side criticality');
% legend: marker shape = run; colour bar = event time
h = zeros(1,numel(runs)+1); lg = cell(1,numel(runs)+1);   % graphics handles
for m = 1:numel(runs)
    h(m) = plot(nan,nan,mk{m},'MarkerEdgeColor','k','MarkerFaceColor','w');
    lg{m} = sprintf('%d%% rung', runs(m));
end
h(end) = plot(nan,nan,'pk','MarkerSize',12,'MarkerFaceColor','w');
lg{end} = 'fault-spanning (lower bound)';
legend(h, lg, 'Location','northwest', 'FontSize', 8);
colormap(cmap); cb = colorbar; caxis([0 TMAX_COLOR]);
ylabel(cb, 'event time since injection onset (s)');
set(gca,'FontSize',10);
print(f, '-dpng', '-r600', 'Figure11.png');
print(f, '-dpdf', 'Figure11.pdf');
