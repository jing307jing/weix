% =========================================================================
% 2D 经纬度视角连续动态扫掠仿真 (展示视角跟随与扫掠历史)
% =========================================================================
clc; clear; close all;

R_beam = 25; N_max = 64; 
mySat.a = 6371 + 550; mySat.e = 0.001; mySat.i = deg2rad(53.0);        
mySat.Omega = 0; mySat.omega = 0; mySat.M0 = 0; mySat.t0 = 1715000000;          

time_array = mySat.t0 : 5 : (mySat.t0 + 300);

fprintf('正在初始化网格池与视图组件...\n');
ephemeris_pos = zeros(3, length(time_array));
for k = 1:length(time_array)
    [pos, ~] = get_sat_ecef(mySat, time_array(k)); ephemeris_pos(:, k) = pos;
end
[global_beam_pool, global_pool_IDs] = build_corridor_beam_pool(ephemeris_pos, R_beam);
[pool_lat, pool_lon, ~] = ecef2lla_custom(global_beam_pool);

% 颜色与状态
num_total = length(global_pool_IDs);
history_mask = false(1, num_total); 
c_gray = [0.85 0.85 0.85]; c_orange = [1.00 0.65 0.20]; c_blue = [0.10 0.40 0.95];
beam_colors = repmat(c_gray, num_total, 1);

figure('Name', '2D 动态连续扫掠', 'Color', 'w', 'Position', [100 100 1000 650]);
hold on; grid on;
h_pool = scatter(pool_lon, pool_lat, 20, beam_colors, 'filled');
h_fov = plot(NaN, NaN, 'r-', 'LineWidth', 2);
h_sat = plot(NaN, NaN, 'r+', 'MarkerSize', 15, 'LineWidth', 2);
xlabel('经度 (°)'); ylabel('纬度 (°)');

theta_x = [linspace(58,58,15), linspace(58,-58,15), linspace(-58,-58,15), linspace(-58,58,15)];
theta_y = [linspace(-28,28,15), linspace(28,28,15), linspace(28,-28,15), linspace(-28,-28,15)];

for k = 1:length(time_array)
    t_curr = time_array(k);
    [curr_pos, curr_vel] = get_sat_ecef(mySat, t_curr);
    
    % 利用第三个输出参数 active_local_idx 进行快速颜色渲染
    [~, ~, active_local_idx] = select_active_beams(curr_pos, curr_vel, global_beam_pool, global_pool_IDs, N_max);
    
    if ~isempty(active_local_idx)
        beam_colors(history_mask, :) = repmat(c_orange, sum(history_mask), 1); 
        beam_colors(active_local_idx, :) = repmat(c_blue, length(active_local_idx), 1);    
        history_mask(active_local_idx) = true; 
        set(h_pool, 'CData', beam_colors); 
    end
    
    Z_b = -curr_pos / norm(curr_pos); Y_b = cross(Z_b, curr_vel); Y_b = Y_b / norm(Y_b); X_b = cross(Y_b, Z_b);
    fov_border = zeros(3, length(theta_x));
    for i = 1:length(theta_x)
        vb = [tan(deg2rad(theta_x(i))); tan(deg2rad(theta_y(i))); 1.0]; vb = vb / norm(vb);
        vE = [X_b, Y_b, Z_b] * vb; 
        b = 2 * dot(curr_pos, vE); c = dot(curr_pos, curr_pos) - 6371^2; Delta = b^2 - 4*c;
        if Delta >= 0, fov_border(:, i) = curr_pos + (-b - sqrt(Delta))/2 * vE; else, fov_border(:, i) = NaN; end
    end
    [fov_lat, fov_lon, ~] = ecef2lla_custom(fov_border);
    set(h_fov, 'XData', [fov_lon, fov_lon(1)], 'YData', [fov_lat, fov_lat(1)]);
    
    [sat_lat, sat_lon, ~] = ecef2lla_custom(curr_pos);
    set(h_sat, 'XData', sat_lon, 'YData', sat_lat);
    axis([sat_lon-15, sat_lon+15, sat_lat-10, sat_lat+10]);
    title(sprintf('2D 扫掠动画 (时间戳: %d)', t_curr));
    drawnow;
end

% ---------------- 内置工具函数 ----------------
function [lat, lon, alt] = ecef2lla_custom(p)
    a=6378.137; f=1/298.257223563; b=a*(1-f); e2=1-(b^2/a^2); ep2=(a^2-b^2)/b^2;
    x=p(1,:); y=p(2,:); z=p(3,:); pr=sqrt(x.^2+y.^2); th=atan2(a*z,b*pr);
    lon_r=atan2(y,x); lat_r=atan2(z+ep2*b*sin(th).^3,pr-e2*a*cos(th).^3);
    lat=rad2deg(lat_r); lon=rad2deg(lon_r); N=a./sqrt(1-e2*sin(lat_r).^2); alt=pr./cos(lat_r)-N;
end