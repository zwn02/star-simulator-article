function ratio = compute_ratio(Z, theta, alpha, beta)
    numerator_x = 1 - Z^2 + 2*Z^2*cos(alpha)^2 - 2*sin(theta)^2*sin(alpha)^2;
    cos_phi_x = numerator_x / (1 + Z^2);
    if abs(cos_phi_x) > 1
        error('无效的 X 轴参数组合');
    end

    numerator_y = 1 - Z^2 + 2*Z^2*cos(beta)^2 - 2*cos(theta)^2*sin(beta)^2;
    cos_phi_y = numerator_y / (1 + Z^2);
    if abs(cos_phi_y) > 1
        error('无效的 Y 轴参数组合');
    end

    phi_x = acos(cos_phi_x);
    phi_y = acos(cos_phi_y);

    ratio = phi_x / phi_y;
end
