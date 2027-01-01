function [img, star_x, star_y, star_id] = fig7b(experiment_data)
selected_img_idx = [2 3 4 5];

star_id  = [60370, 60454, 60463, 60503];
star_mag = [6.70, 6.39, 5.79, 6.88];

selected_images = experiment_data.images(selected_img_idx, :, :);

image_height = size(experiment_data.images, 2);
image_width  = size(experiment_data.images, 3);

image_center_x = image_width / 2;
image_center_y = image_height / 2;

star_x = experiment_data.star_positions_x(selected_img_idx) + image_center_x;
star_y = -experiment_data.star_positions_y(selected_img_idx) + image_center_y;

m_ref = min(star_mag);
rel_intensity = 10.^(-0.4 * (star_mag - m_ref));
rel_intensity = rel_intensity / max(rel_intensity);

display_intensity = 0.30 + 0.70 * rel_intensity.^1.0;

output_img = zeros(image_height, image_width);

patch_radius = 18;

sigma_base = 0.2;
sigma_gain = 0.8;

for k = 1:numel(selected_img_idx)

    img_k = double(squeeze(selected_images(k, :, :)));

    x0 = round(star_x(k));
    y0 = round(star_y(k));

    x1 = max(1, x0 - patch_radius);
    x2 = min(image_width,  x0 + patch_radius);
    y1 = max(1, y0 - patch_radius);
    y2 = min(image_height, y0 + patch_radius);

    patch = img_k(y1:y2, x1:x2);

    bg = median(patch(:));
    patch = patch - bg;
    patch(patch < 0) = 0;

    if max(patch(:)) > 0
        patch = patch / max(patch(:));
    end

    sigma_k = sigma_base + sigma_gain * rel_intensity(k);
    if sigma_k > 0
        patch = imgaussfilt(patch, sigma_k);
        if max(patch(:)) > 0
            patch = patch / max(patch(:));
        end
    end

    patch = display_intensity(k) * patch;

    output_img(y1:y2, x1:x2) = max(output_img(y1:y2, x1:x2), patch);
end

if max(output_img(:)) > 0
    output_img = output_img / max(output_img(:));
end

output_img = output_img .^ 0.85;

img = output_img;

end
