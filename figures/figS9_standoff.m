function figS9_standoff(R, prefix)
% FIGS9_STANDOFF  Figure S9: synthetic gauge stress at 10, 15, 20 and 30 mm
% from the fault, at (a) x = 626 mm (near the injector) and (b) x = 330 mm.
% Usage:  load scout_gauges.mat; figS9_standoff(R)
if nargin < 2, prefix = 'FigureS9'; end
xs = [0.626 0.330]; ng = numel(R.gauge_x); ny = numel(R.gauge_y);
cols = lines(ny); f = figure('Color','w','Units','inches','Position',[1 1 7 4.8]);
for k = 1:2
    subplot(2,1,k); hold on; box on; grid on;
    [~, j] = min(abs(R.gauge_x - xs(k)));
    for iy = 1:ny
        plot(R.t, R.gauges(:,(iy-1)*ng + j), 'Color', cols(iy,:), 'LineWidth', 0.9, ...
             'DisplayName', sprintf('y = %.0f mm', 1000*R.gauge_y(iy)));
    end
    ylabel('Gauge stress (MPa)'); xlim([0 R.t(end)]);
    yl = ylim; plot([R.t_inj R.t_inj], yl, 'k--', 'HandleVisibility', 'off'); ylim(yl);   % injection
    title(sprintf('(%s)  Gauge at x = %.0f mm', char('a'+k-1), 1000*R.gauge_x(j)));
    if k == 1, legend('Location','northeast'); end
end
xlabel('Time (s)');
print(f, '-dpng', '-r600', [prefix '.png']); print(f, '-dpdf', [prefix '.pdf']);
end
