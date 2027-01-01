function l_physical = calc_spacing(exp_data, group, dx, dy)
    is_p1 = (exp_data.pzt_x == group(1,1)) & (exp_data.pzt_y == group(1,2));
    idx1 = find(is_p1);

    is_p2 = (exp_data.pzt_x == group(2,1)) & (exp_data.pzt_y == group(2,2));
    idx2 = find(is_p2);

    if isempty(idx1) || isempty(idx2)
        error('未找到指定的PZT控制点数据');
    end

    x1 = mean(exp_data.star_positions_x(idx1)) * dx;
    y1 = mean(exp_data.star_positions_y(idx1)) * dy;
    x2 = mean(exp_data.star_positions_x(idx2)) * dx;
    y2 = mean(exp_data.star_positions_y(idx2)) * dy;

    l_physical = sqrt((x2 - x1)^2 + (y2 - y1)^2);
end
