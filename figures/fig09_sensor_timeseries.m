function fig09_sensor_timeseries(R, prefix, tmax)
% FIG09_SENSOR_TIMESERIES  Figure 9: model time series at the laboratory
% sensor positions.
%   (a) pore pressure at the injector and the four monitoring wells
%   (b) synthetic strain-gauge shear stress (15 mm from the fault) at the
%       laboratory gauge positions
%   (c) cumulative fault slip at the same positions (the model counterpart
%       of the laboratory slip sensors)
% Usage:  S = load('scout_gauges.mat'); fig09_sensor_timeseries(S.R)
%         fig09_sensor_timeseries(R, 'Figure9', 900)   crops the time axis at 900 s
% Also prints the pressure-front arrival time at each monitoring well.
if nargin < 2, prefix = 'Figure9'; end
if nargin < 3, tmax = inf; end
FS = 9; L = R.cfg.L; pamb = R.cfg.pamb;

% data at the native (adaptive) time resolution
tend = min(R.t(end), tmax);
w  = R.t <= tend;
tg = R.t(w);
Pg = double(R.p(w,:));
Vg = R.logV(w,:);
Gg = R.gauges(w,:);

% columns of the 15 mm gauges
ng  = numel(R.gauge_x);
[~, iy15] = min(abs(R.gauge_y - 0.015));
gcols = (iy15-1)*ng + (1:ng);

% cells of the injector and monitoring wells (panel a)
dx = R.x(2) - R.x(1);
tx = [R.cfg.x0, R.tap_x];  lab = {'Inj.','PT4','PT3','PT2','PT1'};
ti = zeros(1,5);
for k = 1:5, [~,ti(k)] = min(abs(R.x - tx(k))); end
ti(1) = round(R.cfg.x0/dx);

% fault cells nearest the gauge positions (panel c)
gi = zeros(1,ng);
for j = 1:ng, [~,gi(j)] = min(abs(R.x - R.gauge_x(j))); end

% cumulative slip (micrometres): integral of V = 10.^logV in time
Dslip = zeros(numel(tg), ng);
for j = 1:ng
    Dslip(:,j) = 1e6*cumtrapz(tg, 10.^Vg(:,gi(j)));
end

ef = R.events([R.events.fluid] & [R.events.len] > R.cfg.EV_MINLEN);

f = figure('Color','w','Position',[60 40 640 940]);
ctap = [0 0 0; 0.84 0.15 0.16; 0.87 0.49 0; 0.17 0.51 0.73; 0.33 0.66 0.41];
if exist('parula','file'), cmapf = @parula; else, cmapf = @viridis; end   % Octave has no parula
cg = cmapf(ng+2);

% ---------- (a) pressure at the wells
subplot(3,1,1); hold on; grid on;
for k = 1:5
    plot(tg, Pg(:,ti(k))/1e6, 'Color', ctap(k,:), 'LineWidth', 1.2, ...
        'DisplayName', sprintf('%s  %.0f mm', lab{k}, 1000*tx(k)));
end
mark_times(R, ef, [0 2.0], FS, true);
ylim([0 2.0]); xlim([0 tend]); ylabel('Pore pressure (MPa)');
legend('Location','northwest','FontSize',FS-2);
title('(a)  Pore pressure at the injector and monitoring wells','FontSize',FS+1);
set(gca,'FontSize',FS);

% ---------- (b) synthetic gauges
subplot(3,1,2); hold on; grid on;
for j = 1:ng
    plot(tg, Gg(:,gcols(j)), 'Color', cg(j,:), 'LineWidth', 1.0, ...
        'DisplayName', sprintf('x = %.0f mm', 1000*R.gauge_x(j)));
end
yl = ylim; mark_times(R, ef, yl, FS, false);
xlim([0 tend]); ylabel('Gauge shear stress (MPa)');
legend('Location','eastoutside','FontSize',FS-2);
title('(b)  Synthetic strain-gauge stress at the laboratory gauge positions','FontSize',FS+1);
set(gca,'FontSize',FS);

% ---------- (c) cumulative slip
subplot(3,1,3); hold on; grid on;
for j = 1:ng
    plot(tg, Dslip(:,j), 'Color', cg(j,:), 'LineWidth', 1.0);
end
yl = ylim; mark_times(R, ef, yl, FS, false);
xlim([0 tend]); xlabel('Time (s)'); ylabel('Cumulative fault slip (\mum)');
title('(c)  Fault slip at the same positions (LVDT analog)','FontSize',FS+1);
set(gca,'FontSize',FS);

print(f, '-dpng', '-r300', [prefix '.png']);
print(f, '-dpdf', [prefix '.pdf']);

% arrival of the pressure front (1% of the initial pore pressure) at each well
FR = 0.01; if isfield(R.cfg,'P_FRONT'), FR = R.cfg.P_FRONT; end
thr = pamb + FR*pamb;
fprintf('\nTap front arrivals (1%% threshold), s after injection:\n');
for k = 2:5
    kk = find(Pg(:,ti(k)) > thr, 1, 'first');
    if isempty(kk), fprintf('  %s: not reached\n', lab{k});
    else, fprintf('  %s (%.0f mm): %.0f s\n', lab{k}, 1000*tx(k), tg(kk)-R.t_inj); end
end
end

function mark_times(R, ef, yl, FS, labels)
% ram stop (dotted), start of injection (dashed) and event times (grey), with labels E1..En
plot([R.t_stop R.t_stop], yl, 'k:',  'HandleVisibility','off');
plot([R.t_inj  R.t_inj ], yl, 'k--', 'HandleVisibility','off');
if labels
    text(R.t_inj, yl(2), ' injection', 'FontSize', FS-1, 'VerticalAlignment','top');
end
for i = 1:numel(ef)
    plot([ef(i).t0 ef(i).t0], yl, '-', 'Color', [0.75 0.75 0.75], ...
         'LineWidth', 0.6, 'HandleVisibility','off');
    if labels
        dy = 0.04 + 0.05*mod(i,2);
        text(ef(i).t0, yl(1)+dy*(yl(2)-yl(1)), sprintf('E%d', i), ...
             'FontSize', FS-2, 'HorizontalAlignment','center');
    end
end
end
