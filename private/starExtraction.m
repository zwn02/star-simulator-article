function labels = starExtraction(img)

    currentLabel = 0;
    labels = zeros(size(img));

    [rows, cols] = size(img);

    for r = 2:rows-1
        for c = 2:cols-1
            if img(r, c) == 1
                neighbors = [labels(r-1, c), ...
                             labels(r, c-1), ...
                             labels(r+1, c), ...
                             labels(r, c+1)];

                positiveNeighbors = neighbors(neighbors > 0);

                if isempty(positiveNeighbors)
                    currentLabel = currentLabel + 1;
                    labels(r, c) = currentLabel;
                else
                    labels(r, c) = min(positiveNeighbors);
                end
            end
        end
    end

    eq = 1:currentLabel;

    for r = 2:rows-1
        for c = 2:cols-1
            if img(r, c) == 1
                neighbors = [labels(r-1, c), ...
                             labels(r, c-1), ...
                             labels(r+1, c), ...
                             labels(r, c+1)];

                positiveNeighbors = neighbors(neighbors > 0);

                if isempty(positiveNeighbors)
                    continue;
                end

                minLabel = min(positiveNeighbors);

                for k = 1:length(positiveNeighbors)
                    eq(positiveNeighbors(k)) = min(eq(positiveNeighbors(k)), minLabel);
                end
            end
        end
    end

    for k = 2:length(eq)
        eq(k) = eq(eq(k));
    end

    for r = 2:rows-1
        for c = 2:cols-1
            if labels(r, c) > 0
                labels(r, c) = eq(labels(r, c));
            end
        end
    end

    labels = relabelComponents(labels);

    numLabels = max(labels(:));
    pixelCounts = zeros(1, numLabels);

    for r = 2:rows-1
        for c = 2:cols-1
            if labels(r, c) > 0
                pixelCounts(labels(r, c)) = pixelCounts(labels(r, c)) + 1;
            end
        end
    end

    for k = 1:numLabels
        if pixelCounts(k) < 6
            labels(labels == k) = 0;
        end
    end

    labels = relabelComponents(labels);

end

function labels = relabelComponents(labels)

    uniqueLabels = unique(labels);
    uniqueLabels(uniqueLabels == 0) = [];

    if isempty(uniqueLabels)
        return;
    end

    newLabels = 1:length(uniqueLabels);

    maxLabel = max(uniqueLabels);
    mapping = zeros(1, maxLabel);
    mapping(uniqueLabels) = newLabels;

    for oldLabel = uniqueLabels'
        labels(labels == oldLabel) = mapping(oldLabel);
    end
end
