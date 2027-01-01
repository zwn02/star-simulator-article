function [tilt,xy] = mirror_settings(stars,ref,cal)
a0 = deg2rad(ref(1));
b0 = deg2rad(ref(2));
a = deg2rad(stars.RA);
b = deg2rad(stars.Dec);
k = sin(b0)*sin(b)+cos(b0)*cos(b).*cos(a-a0);
x = -cos(b).*sin(a-a0)./k;
y = -(cos(b0)*sin(b)-sin(b0)*cos(b).*cos(a-a0))./k;
xy = [x y]*cal.f/4.8e-6;
u = cal.U \ [x y]';
z = cal.Z;
c = ((1+z^2)*cos(u(2,:))-(1-z^2))/(2*z^2);
tilt = 5 + [500*u(1,:);1000*sign(u(2,:)).*acos(sqrt(min(1,max(0,c))))]';
end
