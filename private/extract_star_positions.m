function [x, y] = extract_star_positions(image)
    image_filtered=image;

    median_filtered_img = medfilt2(image_filtered, [5 5]);
    median_filtered_img = uint8(median_filtered_img);

block_size = 500;
binary_image = false(size(median_filtered_img));
thresholded_image = zeros(size(median_filtered_img));
[rows, cols] = size(median_filtered_img);

for i = 1:block_size-20:rows
    for j = 1:block_size:cols
        block = median_filtered_img(i:min(i+block_size-1, rows), j:min(j+block_size-1, cols));
        hist_counts = imhist(block);
        [pks, locs] = findpeaks(hist_counts);
        if length(pks) > 1
            threshold_val = (locs(1) + locs(2)) / 2;
            binary_block = block > threshold_val;
            block_thresholded = double(block) - threshold_val;
            block_thresholded(block_thresholded < 0) = 0;
            thresholded_image(i:min(i+block_size-1, rows), j:min(j+block_size-1, cols)) = block_thresholded;
            binary_image(i:min(i+block_size-1, rows), j:min(j+block_size-1, cols)) = binary_block;
        end
    end
end

    labels = starExtraction(binary_image);
    Centroids_real = Get_centroids(labels, thresholded_image);

    if size(Centroids_real, 1) == 1
        x = Centroids_real(1);
        y = Centroids_real(2);
    else
        x = NaN;
        y = NaN;
    end
end
