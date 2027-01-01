function e = measure(filename)
s = load(filename,'experiment_data');
e = s.experiment_data;
for k = 1:size(e.images,1)
    [x,y] = extract_star_positions(squeeze(e.images(k,:,:)));
    assert(isfinite(x) && isfinite(y),'Expected one star in frame %d.',k);
    e.star_positions_x(k) = x;
    e.star_positions_y(k) = y;
end
end
