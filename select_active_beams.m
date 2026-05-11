function [active_ECEF, active_IDs, active_local_idx] = select_active_beams(curr_pos, curr_vel, pool_ECEF, pool_IDs, N_max)
% select_active_beams: 筛选出 FOV 内且离星下点最近的 N 个服务波位
% 输入:
%   curr_pos, curr_vel - 当前卫星 ECEF 位置与速度 [3x1]
%   pool_ECEF, pool_IDs - build_corridor_beam_pool 生成的走廊池与ID
%   N_max - 最大服务波位数量
% 输出:
%   active_ECEF - 激活波位的 ECEF 坐标 [3 x N]
%   active_IDs  - 激活波位的 全球唯一ID [1 x N] (供业务层通信使用)
%   active_local_idx - 激活波位在传入 pool_ECEF 中的局部索引 (供绘图刷新颜色使用)

    Re = 6371.0;
    curr_pos = curr_pos(:); curr_vel = curr_vel(:);

    % 1. 建立本体坐标系
    Z_b = -curr_pos / norm(curr_pos);
    Y_b = cross(Z_b, curr_vel); Y_b = Y_b / norm(Y_b);
    X_b = cross(Y_b, Z_b);

    % 2. 视线几何计算与 FOV 初筛
    V_sight_body = [X_b, Y_b, Z_b]' * (pool_ECEF - curr_pos);
    
    global_front_mask = V_sight_body(3, :) > 0;
    front_idx = find(global_front_mask); % 在 pool 中的局部索引
    
    theta_along = rad2deg(atan2(V_sight_body(1, global_front_mask), V_sight_body(3, global_front_mask)));
    theta_cross = rad2deg(atan2(V_sight_body(2, global_front_mask), V_sight_body(3, global_front_mask)));
    
    fov_mask = abs(theta_along) <= 58 & abs(theta_cross) <= 28;
    cand_local_idx = front_idx(fov_mask);
    
    if isempty(cand_local_idx)
        active_ECEF = []; active_IDs = []; active_local_idx = []; return;
    end
    
    % 3. 精筛：按到当前星下点的距离排序截取 Top-N
    cand_ECEF = pool_ECEF(:, cand_local_idx);
    current_nadir = -Z_b * Re; 
    dist_sq = sum((cand_ECEF - current_nadir).^2, 1);
    
    [~, sort_idx] = sort(dist_sq, 'ascend');
    actual_N = min(N_max, length(sort_idx));
    
    % 4. 提取并输出
    top_n_idx = sort_idx(1:actual_N);
    active_local_idx = cand_local_idx(top_n_idx); % 局部索引
    
    active_ECEF = pool_ECEF(:, active_local_idx); % 坐标
    active_IDs = pool_IDs(active_local_idx);      % 全局绝对 ID
end