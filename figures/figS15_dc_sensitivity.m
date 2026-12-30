% FIGS15_DC_SENSITIVITY  Figure S15: sensitivity of the 85% run to the
% characteristic slip distance Dc. Reads scout_dc0260.mat ... scout_dc2000.mat
% (scripts/run_paper_simulations.m) and plots, against Dc, the number of
% fluid-induced events, the largest rupture extent and the largest peak slip
% rate (where events occur).
clear; close all;
DC = [260 500 1000 2000];                 % nm, as in the file names
n = zeros(size(DC)); Lmax = n; Vmax = nan(size(DC));
for k = 1:numel(DC)
    S = load(sprintf('scout_dc%04d.mat', DC(k))); R = S.R;
    ev = R.events([R.events.fluid] & [R.events.len] > R.cfg.EV_MINLEN);
    n(k) = numel(ev);
    if n(k) > 0, Lmax(k) = max([ev.len]); Vmax(k) = max([ev.Vpk]); end
    fprintf('Dc = %.2f um: %d events, longest %.2f m, max Vpk %.3g m/s\n', ...
            DC(k)/1e3, n(k), Lmax(k), Vmax(k));
end
dc = DC/1e3;                               % um
f = figure('Color','w','Position',[60 60 1100 380]);
subplot(1,3,1); semilogx(dc, n, 'ko-', 'MarkerSize', 8); grid on;
xlabel('D_c (\mum)'); ylabel('event count'); xlim([0.2 2.2]);
set(gca, 'XTick', [0.26 0.5 1 2]);
subplot(1,3,2); semilogx(dc, Lmax, 'ko-', 'MarkerSize', 8); grid on;
xlabel('D_c (\mum)'); ylabel('max extent (m)'); xlim([0.2 2.2]); ylim([0 0.9]);
set(gca, 'XTick', [0.26 0.5 1 2]);
subplot(1,3,3); ok = ~isnan(Vmax);
loglog(dc(ok), Vmax(ok), 'ko-', 'MarkerSize', 8); grid on;
xlabel('D_c (\mum)'); ylabel('max V_{pk} (m/s)'); xlim([0.2 1.2]);
set(gca, 'XTick', [0.26 0.5 1]);
print(f, '-dpng', '-r600', 'FigureS15.png');
print(f, '-dpdf', 'FigureS15.pdf');
