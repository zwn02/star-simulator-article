function cal = calibrate(scan)
xy = [scan.star_positions_x,scan.star_positions_y];
p = double([scan.pzt_x(:),scan.pzt_y(:)]) - 5;
xy = xy - xy(all(p==0,2),:);
for k = 1:2
    keep = p(:,3-k)==0 & p(:,k)~=0;
    t = p(keep,k);
    slopes = xy(keep,:)./t;
    v = (mean(slopes(t>0,:)) + mean(slopes(t<0,:)))/2;
    cal.U(:,k) = v'/norm(v);
end

% Four-point fit at theta = 0.
d = 4.8e-6;
lx = calc_spacing(scan,[7 5;3 5],d,d);
ly = calc_spacing(scan,[5 7;5 3],d,d);
z = 0.6:1e-5:1.4;
a = 4e-3;
ratios = arrayfun(@(v) compute_ratio(v,0,a,a),z);
[~,idx] = min(abs(ratios-ly/lx));
z = z(idx);
cal.Z = z;
phiX = acos((1-z^2+2*z^2*cos(a)^2-2*sin(a)^2)/(1+z^2));
phiY = acos((1-z^2+2*z^2*cos(a)^2)/(1+z^2));
cal.f = mean([lx/tan(phiX),ly/tan(phiY)]);
fprintf('Four-point fit: z = %.6f, f = %.9f m, axis separation = %.6f deg\n', ...
    z,cal.f,acosd(dot(cal.U(:,1),cal.U(:,2))));
fprintf('U = [%.6f %.6f; %.6f %.6f]\n',cal.U.');
end
