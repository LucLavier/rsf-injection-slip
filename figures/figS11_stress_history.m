function figS11_stress_history(R, prefix)
% FIGS11_STRESS_HISTORY  Figure S11: fault-averaged shear stress (left) and
% injector pressure (right) through loading, dry events and injection.
% Usage:  load scout_gauges.mat; figS11_stress_history(R)
if nargin < 2, prefix = 'FigureS11'; end
dx = R.x(2) - R.x(1); i0 = round(R.cfg.x0/dx);
f = figure('Color','w','Units','inches','Position',[1 1 7 3.4]);
[ax, h1, h2] = plotyy(R.t, mean(R.tau, 2), R.t, double(R.p(:, i0))/1e6);   % works in MATLAB and Octave
set(h1, 'Color', 'k', 'LineWidth', 1.1); set(h2, 'LineWidth', 1.1);
ylabel(ax(1), 'Avg. shear stress (MPa)'); ylabel(ax(2), 'Injector pressure (MPa)');
set(ax, 'XLim', [0 R.t(end)]); set(ax(2), 'YLim', [0 2]); set(ax(1), 'YColor', 'k');
hold(ax(1), 'on'); yl = get(ax(1), 'YLim');
plot(ax(1), [R.t_inj R.t_inj], yl, 'k:');                                % injection
xlabel(ax(1), 'Time (s)'); grid(ax(1), 'on');
print(f, '-dpng', '-r600', [prefix '.png']); print(f, '-dpdf', [prefix '.pdf']);
end
