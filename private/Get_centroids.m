function Centroids = Get_centroids(labels, image)

    Centroids = [];

    [rows, cols] = size(labels);

    numStars = max(labels(:));

    for k = 1:numStars
        idx = find(labels == k);

        if isempty(idx)
            continue;
        end

        [pixelRows, pixelCols] = ind2sub(size(labels), idx);

        intensities = image(idx);

        totalIntensity = sum(intensities);
        if totalIntensity == 0
            continue;
        end

        weightedCentroidX = sum(pixelCols .* intensities) / totalIntensity;
        weightedCentroidY = sum(pixelRows .* intensities) / totalIntensity;

        centeredX = weightedCentroidX - cols / 2;
        centeredY = -weightedCentroidY + rows / 2;

        Centroids = [Centroids; centeredX, centeredY];
    end
end
