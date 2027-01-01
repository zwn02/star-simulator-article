function [alpha, delta, roll, R] = quaternion_to_angles(q)

    q = q(:);
    q = q / norm(q);

    q0 = q(1);
    q1 = q(2);
    q2 = q(3);
    q3 = q(4);

    R = [1-2*q2^2-2*q3^2,   2*q1*q2-2*q0*q3,   2*q1*q3+2*q0*q2;
         2*q1*q2+2*q0*q3,   1-2*q1^2-2*q3^2,   2*q2*q3-2*q0*q1;
         2*q1*q3-2*q0*q2,   2*q2*q3+2*q0*q1,   1-2*q1^2-2*q2^2];

    R = R';

    z_cam = R(:,3);
    z_cam = z_cam / norm(z_cam);

    x = z_cam(1);
    y = z_cam(2);
    z = z_cam(3);

    delta = asind(z);

    alpha = atan2d(y, x);
    if alpha < 0
        alpha = alpha + 360;
    end

    alpha_rad = deg2rad(alpha);
    delta_rad = deg2rad(delta);

    e_east = [-sin(alpha_rad);
               cos(alpha_rad);
               0];

    e_north = [-cos(alpha_rad)*sin(delta_rad);
               -sin(alpha_rad)*sin(delta_rad);
                cos(delta_rad)];

    x_cam = R(:,1);
    x_cam = x_cam / norm(x_cam);

    roll = atan2d(dot(x_cam, e_north), dot(x_cam, e_east));

    if roll < 0
        roll = roll + 360;
    end
end
