function run_all
root = fileparts(mfilename('fullpath'));
data = fullfile(root,'data');
out = fullfile(root,'output');
if ~isfolder(out)
    mkdir(out);
end

fprintf('Figs. 3-5\n');
scan = measure(fullfile(data,'calibration_1.mat'));
cal = calibrate(scan);
plot_fig3(scan,cal.U,out);
plot_fig45(scan,out);

fprintf('Fig. 6\n');
s = load(fullfile(data,'scan_2.mat'));
gridCal = calibrate(s.experiment_data);
grid = measure(fullfile(data,'grid_11.mat'));
s = load(fullfile(data,'visible_star_coords.mat'));
targets = s.visible_star_coords;
[tilt,xy] = mirror_settings(targets,[45 45],gridCal);
check_tilts(tilt,grid,1:25);
targets.PixelX = size(grid.images,3)/2 + xy(:,1);
targets.PixelY = size(grid.images,2)/2 - xy(:,2);
plot_fig6(grid,targets,gridCal.f,out);

fprintf('Fig. 7\n');
s = load(fullfile(data,'scan_3.mat'));
starCal = calibrate(s.experiment_data);
catalog = load(fullfile(data,'directions.mat'));
db.max_id = max(catalog.ids);
db.valid = false(db.max_id,1);
db.valid(catalog.ids) = true;
db.vecs = zeros(db.max_id,3);
db.vecs(catalog.ids,:) = catalog.directions;
pairs = load(fullfile(data,'K_table_mag7.mat'));
ref = [96.8 -4.6;185.9 -39.1];
fields = {'visible_star_coords_96.mat','visible_star_coords_185.mat'};
frames = {'final_stars_2.mat','final_stars.mat'};
for j = 1:2
    s = load(fullfile(data,fields{j}));
    stars = s.visible_star_coords;
    tilt = mirror_settings(stars,ref(j,:),starCal);
    e = measure(fullfile(data,frames{j}));
    % Commands follow catalog order. Centroids follow acquisition order.
    check_tilts(tilt,e,2:5);
    ids = attitude(e,ref(j,:),starCal.f,pairs.K_table,db);
    [ok,order] = ismember(stars.ID,ids);
    assert(all(ok),'Incomplete star match.');
    p = [e.star_positions_x(:),e.star_positions_y(:)];
    offset = p(order+1,:) - p(1,:);
    disp(table(stars.ID,tilt,offset,'VariableNames',{'ID','Tilt_mrad','Centroid_px'}));
    images{j} = e;
end
plot_fig7(images{1},images{2},out);
end

function check_tilts(tilt,e,idx)
recorded = [e.pzt_x(:),e.pzt_y(:)];
delta = max(abs(recorded(idx,:)-tilt),[],'all');
fprintf('Maximum command difference %.6g mrad\n',delta);
assert(delta<1e-6,'Check the scan and target files.');
end
