function plot_fig6(experiment_data, visible_star_coords, f, out_dir)
image_height  = size(experiment_data.images, 2);
image_width   = size(experiment_data.images, 3);

image_center_x = image_width / 2;
image_center_y = image_height / 2;

stacked_image = max(experiment_data.images, [], 1);
stacked_image = squeeze(stacked_image);

fig6 = figure('Visible','off');
imshow(stacked_image, []);
hold on;

star_x_matlab = experiment_data.star_positions_x + image_center_x;
star_y_matlab = -experiment_data.star_positions_y + image_center_y;

rounded_star_x_matlab = star_x_matlab;
rounded_star_y_matlab = star_y_matlab;

main_plot_idx = 1:25;

plot(rounded_star_x_matlab(main_plot_idx), ...
     rounded_star_y_matlab(main_plot_idx), ...
     'r*', 'MarkerSize', 4, ...
     'DisplayName', 'experimental position');

center_idx = 13;

main_point_offset_x = rounded_star_x_matlab(center_idx) - image_center_x;
main_point_offset_y = rounded_star_y_matlab(center_idx) - image_center_y;
theory_x = visible_star_coords.PixelX;
theory_y = visible_star_coords.PixelY;

image_plane_coords_corrected = [theory_x + main_point_offset_x, ...
                                theory_y + main_point_offset_y];

xlim([0, image_width]);
ylim([0, image_height]);
theory_indices = 1:25;
plot(image_plane_coords_corrected(theory_indices,1), ...
     image_plane_coords_corrected(theory_indices,2), ...
     'bo', 'MarkerSize', 4, 'LineWidth', 1.5, ...
     'DisplayName', 'theoretical position');

legend('Location', 'southeast');
hold off;
ax6  = gca;

fig6.Color = 'white';
drawnow;

exportgraphics(ax6, fullfile(out_dir, 'Fig6.tif'), ...
    'Resolution', 1000, ...
    'BackgroundColor', 'white');

close(fig6);

% Grid point 13 sets the origin and is excluded from the residuals.
idx = setdiff(1:25,center_idx);
d = [star_x_matlab(idx),star_y_matlab(idx)] - image_plane_coords_corrected(idx,:);
rho = vecnorm(d,2,2);
sigma = std(d);
scale = 1e6*atan(4.8e-6/f);
stats = [mean(rho),sqrt(mean(rho.^2)),sigma,sqrt(mean(sigma.^2))];
disp(array2table([stats;stats*scale], 'RowNames',{'pixels','urad'}, ...
    'VariableNames',{'meanDistance','RMS','sigmaX','sigmaY','sigmaEq'}));
fprintf('Grid RMS = %.6f urad (%.3f px at %.3f urad/px)\n',stats(2)*scale,stats(2),scale);
end
