% =========================================================================
% 业务级数据交付：严格标准化、67列宽矩阵格式输出
% =========================================================================
clc; clear; close all;

% --- 1. 基础参数设置 ---
Sat_ID = "LEO-SAT-001"; 
R_beam = 25;  
N_max = 64;   % 最大服务波位数量 (决定了最终表3的列数)

mySat.a = 6371 + 550; mySat.e = 0.001; mySat.i = deg2rad(53.0);        
mySat.Omega = 0; mySat.omega = 0; mySat.M0 = 0; mySat.t0 = 1715000000;          

sim_start = mySat.t0;
sim_end   = mySat.t0 + 300; 
report_step_sec = 5;        
time_array = sim_start : report_step_sec : sim_end;
N_steps = length(time_array);

% --- 2. 铺设底层波位走廊 ---
fprintf('>>> [系统初始化] 正在生成全球固定网格走廊...\n');
ephemeris_pos = zeros(3, N_steps);
for k = 1:N_steps
    [pos, ~] = get_sat_ecef(mySat, time_array(k));
    ephemeris_pos(:, k) = pos;
end
[global_beam_pool, global_pool_IDs] = build_corridor_beam_pool(ephemeris_pos, R_beam);

% --- 3. 初始化刚性数据容器 ---
% 表 1: {timestamp, satId, position(x,y,z)} 严格 3 列
T1_Time = zeros(N_steps, 1);
T1_Sat  = string(zeros(N_steps, 1));
T1_Pos  = string(zeros(N_steps, 1));

% 表 2: 严格 6 列 (动态长度)
T2_BeamID = [];
T2_LatLon = string(zeros(0,1));
T2_Rad    = [];
T2_Sat    = string(zeros(0,1));
T2_Start  = [];
T2_Dur    = [];

% 表 3: 宽表矩阵 {起始时间戳, 卫星id, 照射时长, Beam_1 ... Beam_64} 共 67 列
T3_Start  = zeros(N_steps, 1);
T3_Sat    = string(zeros(N_steps, 1));
T3_Dur    = zeros(N_steps, 1);
T3_Beams_Matrix = NaN(N_steps, N_max); % 预分配 N_steps x 64 的矩阵，用 NaN 填充

% 生命周期跟踪器
active_beam_tracker = containers.Map('KeyType', 'double', 'ValueType', 'double');

% --- 4. 周期性推演与状态跟踪 ---
fprintf('>>> [任务调度] 开始生成规范化记录表...\n');

for k = 1:N_steps
    t_curr = time_array(k);
    [curr_pos, curr_vel] = get_sat_ecef(mySat, t_curr);
    
    % --- 满足需求 1：任意时刻卫星位置 ---
    T1_Time(k) = t_curr;
    T1_Sat(k)  = Sat_ID;
    T1_Pos(k)  = "[" + sprintf('%.3f;%.3f;%.3f', curr_pos(1), curr_pos(2), curr_pos(3)) + "]";
    
    [~, active_IDs, ~] = select_active_beams(curr_pos, curr_vel, global_beam_pool, global_pool_IDs, N_max);
    
    % --- 满足需求 3：宽表矩阵灌入 ---
    T3_Start(k) = t_curr;
    T3_Sat(k)   = Sat_ID;
    T3_Dur(k)   = report_step_sec;
    
    num_active = length(active_IDs);
    if num_active > 0
        % 将当前激活的波位ID按顺序填入矩阵的对应行，不足64个的部分保持 NaN
        T3_Beams_Matrix(k, 1:num_active) = active_IDs;
    end
    
    % --- 满足需求 2 (部分)：追踪波位生命周期 ---
    for i = 1:num_active
        b_id = active_IDs(i);
        if ~isKey(active_beam_tracker, b_id)
            active_beam_tracker(b_id) = t_curr; 
        end
    end
    
    all_keys = keys(active_beam_tracker); 
    for i = 1:length(all_keys)
        t_id = all_keys{i};
        if ~ismember(t_id, active_IDs)
            start_time = active_beam_tracker(t_id);
            duration = t_curr - start_time;
            
            pool_idx = find(global_pool_IDs == t_id, 1);
            [lat, lon, ~] = ecef2lla_custom(global_beam_pool(:, pool_idx));
            
            T2_BeamID(end+1, 1) = t_id;
            T2_LatLon(end+1, 1) = "[" + sprintf('%.4f;%.4f', lat, lon) + "]";
            T2_Rad(end+1, 1)    = R_beam;
            T2_Sat(end+1, 1)    = Sat_ID;
            T2_Start(end+1, 1)  = start_time;
            T2_Dur(end+1, 1)    = duration;
            
            remove(active_beam_tracker, t_id);
        end
    end
end

% 仿真结束收尾
all_keys = keys(active_beam_tracker);
for i = 1:length(all_keys)
    t_id = all_keys{i};
    start_time = active_beam_tracker(t_id);
    duration = sim_end - start_time; 
    
    pool_idx = find(global_pool_IDs == t_id, 1);
    [lat, lon, ~] = ecef2lla_custom(global_beam_pool(:, pool_idx));
    
    T2_BeamID(end+1, 1) = t_id;
    T2_LatLon(end+1, 1) = "[" + sprintf('%.4f;%.4f', lat, lon) + "]";
    T2_Rad(end+1, 1)    = R_beam;
    T2_Sat(end+1, 1)    = Sat_ID;
    T2_Start(end+1, 1)  = start_time;
    T2_Dur(end+1, 1)    = duration;
end

% --- 5. 构建宽表 Table 并导出 ---
fprintf('>>> [任务完成] 正在导出高质量 CSV 数据...\n');

% 表 1 导出
Table_Sat_Pos = table(T1_Time, T1_Sat, T1_Pos, ...
    'VariableNames', {'Timestamp', 'Satellite_ID', 'Position_ECEF'});
writetable(Table_Sat_Pos, 'Req1_Sat_Position_Record.csv');

% 表 2 导出
Table_Beam_Service = table(T2_BeamID, T2_LatLon, T2_Rad, T2_Sat, T2_Start, T2_Dur, ...
    'VariableNames', {'Beam_ID', 'Center_Lat_Lon', 'Radius_km', 'Satellite_ID', 'Start_Time', 'Duration_sec'});
writetable(Table_Beam_Service, 'Req2_Beam_Service_Record.csv');

% 表 3 宽表组装：合并基础列与 64列矩阵
base_table3 = table(T3_Start, T3_Sat, T3_Dur, ...
    'VariableNames', {'Start_Timestamp', 'Satellite_ID', 'Duration_sec'});

% 动态生成波位列名: Beam_1, Beam_2 ... Beam_64
beam_col_names = arrayfun(@(x) sprintf('Beam_%d', x), 1:N_max, 'UniformOutput', false);
matrix_table3 = array2table(T3_Beams_Matrix, 'VariableNames', beam_col_names);

% 将 3个基础列 与 64个波位列 水平拼接
Table_Periodic_List = [base_table3, matrix_table3];
writetable(Table_Periodic_List, 'Req3_Periodic_Service_List.csv');

fprintf('    生成完毕！表3现在严格包含 %d 列 (3个属性列 + %d个波位列)。\n', 3+N_max, N_max);

% ---------------- 内置工具函数 ----------------
function [lat, lon, alt] = ecef2lla_custom(p)
    a=6378.137; f=1/298.257223563; b=a*(1-f); e2=1-(b^2/a^2); ep2=(a^2-b^2)/b^2;
    x=p(1,:); y=p(2,:); z=p(3,:); pr=sqrt(x.^2+y.^2); th=atan2(a*z,b*pr);
    lon_r=atan2(y,x); lat_r=atan2(z+ep2*b*sin(th).^3,pr-e2*a*cos(th).^3);
    lat=rad2deg(lat_r); lon=rad2deg(lon_r); N=a./sqrt(1-e2*sin(lat_r).^2); alt=pr./cos(lat_r)-N;
end