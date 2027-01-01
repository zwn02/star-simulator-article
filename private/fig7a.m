function [img, star_x, star_y, star_id] = fig7a(experiment_data)
selected_img_idx = [2 3 4 5];

star_id  = [30772, 30660, 30691, 30700];
star_mag = [5.06, 6.16, 6.91, 6.50];

selected_images = experiment_data.images(selected_img_idx, :, :);
image_height = size(experiment_data.images, 2);
image_width  = size(experiment_data.images, 3);

image_center_x = image_width / 2;
image_center_y = image_height / 2;

star_x = experiment_data.star_positions_x(selected_img_idx) + image_center_x;
star_y = -experiment_data.star_positions_y(selected_img_idx) + image_center_y;

m_ref = min(star_mag);
rel_intensity = 10.^(-0.4 * (star_mag - m_ref));

output_img = zeros(image_height, image_width);

patch_radius = 18;

for k = 1:numel(selected_img_idx)

    img_k = double(squeeze(selected_images(k, :, :)));

    x0 = round(star_x(k));
    y0 = round(star_y(k));

    x1 = max(1, x0 - patch_radius);
    x2 = min(image_width,  x0 + patch_radius);
    y1 = max(1, y0 - patch_radius);
    y2 = min(image_height, y0 + patch_radius);

    patch = img_k(y1:y2, x1:x2);

    top_row    = patch(1, :);
    bottom_row = patch(end, :);
    left_col   = patch(2:end-1, 1);
    right_col  = patch(2:end-1, end);

    border_pixels = [top_row(:); bottom_row(:); left_col(:); right_col(:)];
    bg = median(border_pixels);

    patch = patch - bg;
    patch(patch < 0) = 0;

    patch_sum = sum(patch(:));
    if patch_sum > 0
        patch = patch / patch_sum;
    end

    patch = rel_intensity(k) * patch;
    output_img(y1:y2, x1:x2) = output_img(y1:y2, x1:x2) + patch;
end

if max(output_img(:)) > 0
    output_img_norm = output_img / max(output_img(:));
else
    output_img_norm = output_img;
end

gamma_display = 0.85;
output_img_display = output_img_norm .^ gamma_display;

img = output_img_display;

end
