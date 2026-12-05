function [r_eci, v_eci, v_norm, tht] = element2eci_theta(sma,ecc,inc,OMG,aop,tht,r)
% Kepler轨道根数转ECI坐标,输入为真近点角
% 输入：
% sma:半长轴  [km]   ecc:偏心率  [-]  inc:轨道倾角  [rad]
% OMG:升交点赤经  [rad]   aop:近地点幅角  [rad]   tht:真近点角  [rad]
% r:轨道半径  [km]
% 输出：
% r_eci:ECI位置矢量  [m]  v_eci:ECI速度矢量  [m/s]

% 地球引力常数 (km^3/s^2)
mu = 398600.4418;

if nargin < 7 || isempty(r)
    r = sma * (1 - ecc^2) / (1 + ecc * cos(tht)); % [km]
end

% 3. 在轨道平面坐标系中的位置和速度
r_orb = [r ; 0; 0];

% 计算轨道平面中的速度
p = sma * (1 - ecc^2); % 半通径
h = sqrt(mu * p);      % 角动量
vr = sqrt(mu/p)*ecc*sin(tht);
vu = sqrt(mu/p)*(1+ecc*cos(tht));
v_norm = sqrt(vr^2+vu^2);
v_orb = [vr; vu; 0];


% 5. 旋转矩阵（从轨道平面到ECI）
u = aop+tht;
Rz_OMG = [cos(OMG), -sin(OMG),  0;
          sin(OMG),  cos(OMG),  0;
                 0,         0,  1];
Rx_inc = [1, 0,          0;
          0, cos(inc), -sin(inc);
          0, sin(inc),  cos(inc)];
Rz_aop = [cos(u), -sin(u),  0;
          sin(u),  cos(u),  0;
               0,       0,  1];

R = Rz_OMG * Rx_inc * Rz_aop;

% 6. 转换到ECI坐标系
r_eci = R * r_orb * 1e3; % m
v_eci = R * v_orb * 1e3; % m/s
v_norm = v_norm*1e3;  % m/s

end

function E = solveKeplerEquation(M, ecc)
% 使用牛顿迭代法求解开普勒方程: M = E - ecc*sin(E)
    max_iter = 50;
    tol = 1e-12;
    
    % 初始估计值
    if M < pi
        E0 = M + ecc/2;
    else
        E0 = M - ecc/2;
    end
    
    for i = 1:max_iter
        f = E0 - ecc*sin(E0) - M;
        f_prime = 1 - ecc*cos(E0);
        
        E1 = E0 - f/f_prime;
        
        if abs(E1 - E0) < tol
            E = E1;
            return;
        end
        
        E0 = E1;
    end
    
    % 如果未收敛，使用最终迭代值
    E = E1;
end