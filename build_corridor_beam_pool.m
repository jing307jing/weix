function [pool_ECEF, pool_IDs] = build_corridor_beam_pool(ephemeris_pos, R_beam)
% build_corridor_beam_pool: 基于全球斐波那契网格，生成覆盖整条卫星轨迹的"波位走廊"
% 输入:
%   ephemeris_pos - 卫星在整个仿真时间窗内的轨迹坐标矩阵 [3 x M]
%   R_beam        - 波位半径 (km)
% 输出:
%   pool_ECEF     - 裁剪后的航线走廊波位池 [3 x N]

    Re = 6371.0; 
    
    % ==========================================================
    % 1. 生成全球极度均匀的球面网格 (Fibonacci Sphere)
    % ==========================================================
    % 计算六边形铺面的有效面积
    area_hex = (3 * sqrt(3) / 2) * R_beam^2;
    area_earth = 4 * pi * Re^2;
    N_global = round(area_earth / area_hex); % 全球所需波位总数 (约 31万)
    % 【新增】：生成全球唯一标识符 (1 到 31万)
    global_IDs = 1 : N_global;

    fprintf('    [网格引擎] 正在内存中构建全球离散格网 (共 %d 个点)...\n', N_global);
    
    i = 0 : (N_global - 1);
    phi = acos(1 - 2 * (i + 0.5) / N_global);
    theta = pi * (1 + sqrt(5)) * i;
    
    global_x = Re * sin(phi) .* cos(theta);
    global_y = Re * sin(phi) .* sin(theta);
    global_z = Re * cos(phi);
    
    global_pool = [global_x; global_y; global_z];
    
    % ==========================================================
    % 2. 航线走廊裁剪 (Trajectory Corridor Cropping)
    % ==========================================================
    fprintf('    [网格引擎] 正在根据星历轨迹裁剪无效区域...\n');
    
    % 设定走廊半宽：确保能覆盖 58度 俯仰角的极限视野
    max_slant_range = 1500; % 覆盖轨迹两侧 1500 km 的地带
    max_range_sq = max_slant_range^2;
    
    % 预分配一个逻辑遮罩，记录哪些点需要保留
    keep_mask = false(1, N_global);
    
    % 为了加速，不需要遍历轨迹上的每一个点，可以跳跃采样(比如每隔20步采样一次轨迹)
    skip_step = max(1, round(size(ephemeris_pos, 2) / 100)); 
    
    for k = 1 : skip_step : size(ephemeris_pos, 2)
        sat_pos = ephemeris_pos(:, k);
        
        % 计算全球所有点到该轨迹采样点的距离平方
        dist_sq = (global_x - sat_pos(1)).^2 + ...
                  (global_y - sat_pos(2)).^2 + ...
                  (global_z - sat_pos(3)).^2;
              
        % 将距离小于阈值的点标记为保留
        keep_mask = keep_mask | (dist_sq < max_range_sq);
    end
    
    % ==========================================================
    % 3. 输出最终的走廊波位池
    % ==========================================================
    pool_ECEF = global_pool(:, keep_mask);
    % 【新增】：输出走廊对应的全局真实 ID
    pool_IDs = global_IDs(keep_mask);
    fprintf('    [网格引擎] 裁剪完成！最终生成航线走廊波位: %d 个。\n', size(pool_ECEF, 2));
end