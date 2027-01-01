function ids = attitude(e,ref,f,K_table,db)
xy = [e.star_positions_x(:),e.star_positions_y(:)];
ids = [];
best = Inf;
% Prefer more matches, then the smaller angular tolerance.
for tol = [0.002 0.0005 0.003 0.004]
    [stars,Di,Ds] = triangle_matching_with_info(xy(2:end,:),xy(1,:), ...
        4.8e-6,4.8e-6,f,tol,K_table,db);
    if isempty(stars)
        continue
    end
    if numel(stars)>numel(ids) || (numel(stars)==numel(ids) && tol<best)
        ids = stars(:);
        best = tol;
        q = quest_algorithm_newton_analytic(Di,Ds);
    end
end
assert(~isempty(ids),'No unique match.');
[a,b,roll,R] = quaternion_to_angles(q);
r = [cosd(ref(1))*cosd(ref(2));sind(ref(1))*cosd(ref(2));sind(ref(2))];
err = atan2(norm(cross(r,R(:,3))),dot(r,R(:,3)));
fprintf('IDs %s at %.4f deg\n',mat2str(ids'),best);
fprintf('RA %.6f, Dec %.6f, roll %.6f deg, boresight error %.4f urad\n',a,b,roll,err*1e6);
end
