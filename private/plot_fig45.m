function plot_fig45(experiment_data, out_dir)
dx = 4.8e-6;
dy = 4.8e-6;
pzt_angle_step = 1e-3;

Z_range = 0.5 : 0.0002 : 2;
theta_range = 0 : 0.001 : 0.200;
group1_y = [5, 7; 5, 3];
group1_x = [7, 5; 3, 5];

group2_y = [5, 6; 5, 4];
group2_x = [7, 5; 3, 5];

l1_y = calc_spacing(experiment_data, group1_y, dx, dy);
l1_x = calc_spacing(experiment_data, group1_x, dx, dy);
ratio1 = l1_y / l1_x;

l2_y = calc_spacing(experiment_data, group2_y, dx, dy);
l2_x = calc_spacing(experiment_data, group2_x, dx, dy);
ratio2 = l2_y / l2_x;

target_ratios = [ratio1, ratio2];
alpha1 = abs(group1_y(1,2) - group1_y(2,2)) * pzt_angle_step;
beta1  = abs(group1_x(1,1) - group1_x(2,1)) * pzt_angle_step;

alpha2 = abs(group2_y(1,2) - group2_y(2,2)) * pzt_angle_step;
beta2  = abs(group2_x(1,1) - group2_x(2,1)) * pzt_angle_step;

alpha = [alpha1, alpha2];
beta  = [beta1,  beta2];

ResidualGrid = zeros(numel(Z_range),numel(theta_range));
for i = 1:numel(Z_range)
    for j = 1:numel(theta_range)
        r1 = compute_ratio(Z_range(i),theta_range(j),alpha(1),beta(1));
        r2 = compute_ratio(Z_range(i),theta_range(j),alpha(2),beta(2));
        ResidualGrid(i,j) = (r1-target_ratios(1))^2 + (r2-target_ratios(2))^2;
    end
end

% Search theta first at each z, as in the cross-scan fit.
[minimum,k] = min(ResidualGrid.',[],'all','linear');
[j,i] = ind2sub([numel(theta_range) numel(Z_range)],k);
best_solution.Z = Z_range(i);
best_solution.Theta_rad = theta_range(j);
[theta0_min_residual,i0] = min(ResidualGrid(:,1));
theta0_best_Z = Z_range(i0);
fprintf('Joint fit: z = %.6f, theta = %.6f deg\n',best_solution.Z,rad2deg(best_solution.Theta_rad));
fprintf('Two ratios, theta = 0: z = %.6f, residual increase = %.9g\n',theta0_best_Z,theta0_min_residual-minimum);

fig4 = figure('Visible','off', ...
    'Name', 'Residual contour map in parameter space', ...
    'Color', 'white');

ax4 = axes('Parent', fig4);

contourf(ax4, ...
    theta_range, ...
    Z_range, ...
    log10(ResidualGrid), ...
    30, ...
    'LineColor', 'none');

xlabel(ax4, '\theta (rad)', ...
    'Interpreter', 'tex');

ylabel(ax4, '{\it z}', ...
    'Interpreter', 'tex');

title(ax4, ...
    'Residual contour map in parameter space', ...
    'FontWeight', 'normal');

colormap(ax4, jet);

cb4 = colorbar(ax4);
ylabel(cb4, 'log_{10}(residual)', ...
    'Interpreter', 'tex');

hold(ax4, 'on');

plot(ax4, ...
    best_solution.Theta_rad, ...
    best_solution.Z, ...
    'w*', ...
    'MarkerSize', 12, ...
    'LineWidth', 1.5);

grid(ax4, 'on');
box(ax4, 'on');

drawnow;
exportgraphics(ax4, fullfile(out_dir,'Fig4.tif'),'Resolution',850,'BackgroundColor','white');
close(fig4);
fig5 = figure('Visible','off', ...
    'Name', 'Residual versus z for fixed theta = 0', ...
    'Color', 'white');

ax5 = axes('Parent', fig5);

curve5 = plot(ax5, ...
    Z_range(:), ...
    ResidualGrid(:,1), ...
    'Color', [0.0000, 0.4470, 0.7410], ...
    'LineWidth', 1.5);

hold(ax5, 'on');

optimum5 = plot(ax5, ...
    theta0_best_Z, ...
    theta0_min_residual, ...
    'ro', ...
    'MarkerSize', 8, ...
    'MarkerFaceColor', 'r');

grid(ax5, 'on');
box(ax5, 'on');

ax5.FontSize = 10;
ax5.LineWidth = 0.8;
ax5.TickDir = 'in';
ax5.TickLabelInterpreter = 'tex';

xlabel(ax5, '{\it z}', ...
    'Interpreter', 'tex', ...
    'FontSize', 11);

ylabel(ax5, 'Residual', ...
    'FontSize', 11);

title(ax5, ...
    'Residual versus {\it z} for fixed \theta = 0', ...
    'Interpreter', 'tex', ...
    'FontSize', 11, ...
    'FontWeight', 'normal');

legend5 = legend(ax5, ...
    [curve5, optimum5], ...
    {'Residual curve', 'Optimum point'}, ...
    'Location', 'northeast');

legend5.FontSize = 9;
legend5.Interpreter = 'tex';
legend5.Box = 'on';

drawnow;

exportgraphics(ax5, fullfile(out_dir, 'Fig5.tif'), ...
    'Resolution', 1000, ...
    'BackgroundColor', 'white');
close(fig5);
end
