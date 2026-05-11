function [pos_ECEF, vel_ECEF] = get_sat_ecef(sat, t_query)
% get_sat_ecef: 计算低轨卫星在指定时间戳的 ECEF 坐标 (基于二体模型)
%
% 输入参数:
%   sat     - 包含卫星初始状态的结构体:
%             sat.a       (半长轴, km)
%             sat.e       (偏心率)
%             sat.i       (轨道倾角, 弧度)
%             sat.Omega   (升交点赤经, 弧度)
%             sat.omega   (近地点幅角, 弧度)
%             sat.M0      (初始平近点角, 弧度)
%             sat.t0      (初始时间戳, 秒)
%   t_query - 需要查询的目标时间戳 (秒)
%
% 输出参数:
%   pos_ECEF - 3x1 列向量，地心地固系下的位置 [X; Y; Z] (km)
%   vel_ECEF - 3x1 列向量，地心地固系下的速度 [Vx; Vy; Vz] (km/s)

    % 1. 定义地球常数
    mu = 398600.4418;       % 地球标准引力常数 (km^3/s^2)
    we = 7.2921150e-5;      % 地球自转角速度 (rad/s)

    % 2. 计算时间差 (秒)
    dt = t_query - sat.t0;

    % 3. 轨道外推 (推算当前的平近点角)
    n = sqrt(mu / sat.a^3); % 平均角速度
    M = sat.M0 + n * dt;    % 目标时刻的平近点角

    % 4. 求解开普勒方程 M = E - e*sin(E) 获取偏近点角 E (牛顿迭代法)
    E = M; 
    for iter = 1:10
        E = E - (E - sat.e * sin(E) - M) / (1 - sat.e * cos(E));
    end

    % 5. 计算卫星在自己轨道平面内的二维坐标 (km) 和速度 (km/s)
    x_orb = sat.a * (cos(E) - sat.e);
    y_orb = sat.a * sqrt(1 - sat.e^2) * sin(E);
    
    r_norm = sqrt(x_orb^2 + y_orb^2);
    vx_orb = -sqrt(mu * sat.a) / r_norm * sin(E);
    vy_orb =  sqrt(mu * sat.a) / r_norm * sqrt(1 - sat.e^2) * cos(E);

    % 6. 坐标旋转：轨道面 -> ECI (地心惯性系)
    % 三次旋转矩阵 R3(-Omega) * R1(-i) * R3(-omega)
    R3_Omega = [cos(sat.Omega) -sin(sat.Omega) 0; sin(sat.Omega) cos(sat.Omega) 0; 0 0 1];
    R1_i     = [1 0 0; 0 cos(sat.i) -sin(sat.i); 0 sin(sat.i) cos(sat.i)];
    R3_omega = [cos(sat.omega) -sin(sat.omega) 0; sin(sat.omega) cos(sat.omega) 0; 0 0 1];
    
    Q_ECI = R3_Omega * R1_i * R3_omega; % 总旋转矩阵
    
    pos_ECI = Q_ECI * [x_orb; y_orb; 0];
    vel_ECI = Q_ECI * [vx_orb; vy_orb; 0];

    % 7. 时空对齐：ECI -> ECEF (地心地固系)
    % 结合地球自转角速度和时间差，计算当前地球转过的角度
    theta_gmst = we * dt; 
    
    R3_earth = [cos(theta_gmst)  sin(theta_gmst) 0; 
               -sin(theta_gmst)  cos(theta_gmst) 0; 
                0               0              1];
                
    pos_ECEF = R3_earth * pos_ECI;
    
    % ECEF 速度需要扣除地球自转带来的牵连速度
    cross_we = [0, -we, 0; we, 0, 0; 0, 0, 0];
    vel_ECEF = R3_earth * vel_ECI - cross_we * pos_ECEF;
end