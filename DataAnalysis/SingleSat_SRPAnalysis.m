% =========================================================================
% Solar Radiation Pressure Analysis for a Single Satellite
%
% Description:
% This script simulates the effect of the solar radiation pressure (SRP)
% vector on the spacecraft motion over one year. The orbit is integrated
% with the J2-perturbed equations of motion, the SRP acceleration is
% projected onto the VVLH frame, the Earth-shadow interval is excluded, and
% the mean tangential SRP acceleration is accumulated cycle by cycle.
% =========================================================================

clear;
close all;

% Parameter settings
mu = 398603e9;     % (m3/s2)
Re = 6371e3;


%% ------------------------------------------------------------------------
% 1. INITIAL CONDITIONS
% ------------------------------------------------------------------------
alt0 = 7468.76e3;
ecc0 = 0.0036;
OMG0 = deg2rad(129.48);
inc0 = deg2rad(63.41);
aop0 = deg2rad(4);
theta0 = 0;
u0 = theta0+aop0;
T = 2*pi*sqrt(alt0^3/mu);
% Earth-shadow criterion angle
theta_shadow0 = pi - asin(Re/alt0);

% Num_SRP = 2600;
% Num_Rev = 2;
Num_SRP = 100;
Num_Rev = 10;
t_jd0 = JDAY(2011,1,1,0,0,0);
t0 = 0;
Delt_t = Num_Rev*T;
t1 = t0 + Delt_t;
Result_f_SRP_mean = zeros(Num_SRP,1);
Result_t_day      = zeros(Num_SRP,1);
%% ------------------------------------------------------------------------
% 2. ORBIT INTEGRATION
% ------------------------------------------------------------------------
elem0 = [alt0; ecc0; OMG0; inc0; aop0; u0; theta0];
for idx = 1:Num_SRP
    [f_SRP_mean,elem0_new] = MeanSRP_Calculation(t0,t1,t_jd0,elem0);
    Result_f_SRP_mean(idx) = f_SRP_mean;
    Result_t_day(idx)      = t0/86400;
    % Update the parameters
    T = 2*pi*sqrt(elem0_new(1)^3/mu);
    Delt_t = Num_Rev*T;
    t0 = t1;
    t1 = t0 + Delt_t;
    elem0 = elem0_new;
end

%% ------------------------------------------------------------------------
% 3. VISUALIZATION
% ------------------------------------------------------------------------
Result_f_SRP_mean1 = movmean(Result_f_SRP_mean, 20);

figure(1)
plot(Result_t_day,Result_f_SRP_mean1,'.','MarkerSize',6);
hold on; grid on; box on;
xlim([0,365]); ylim([-2.5e-10,2.5e-10]);
xlabel('Time [day]'); ylabel('$\bar{f_{SRP}}$ [N/kg]','Interpreter','latex');
set(gca,'FontSize',14); set(gca,'FontName','Times New Roman');

%% ------------------------------------------------------------------------
% 4. SUBFUNCTIONS
% ------------------------------------------------------------------------
function theta_shadow = ShadowFunc(r_sun,r_eci)

temp1 = r_sun*r_eci';
temp2 = norm(r_sun).*norm(r_eci);
theta_shadow = acos(temp1/temp2);

end

function [f_SRP_mean,elem0_new] = MeanSRP_Calculation(t0,t1,t_jd0,elem0)
% Parameter settings
Re = 6371e3;
P_au = 4.5e-6;
nu = 0.5;
mu_sun = 1.327e20;
mu = 398603e9; 
r_sun = 149597870.7e3; % [m]
AvsM  =  0.011;
beta_SRP = P_au*r_sun^2*AvsM*(1+nu); % Does not include mu_sun, so no extra multiplication in the SRP formula

theta_shadow0 = pi - asin(Re/elem0(1));
T = 2*pi*sqrt(elem0(1)^3/mu);

Num = 500;
tspan = linspace(t0, t1, Num);
Prop_fun1 = @(t,elem) OrbitPropagation_J2(t, elem);
[t, Elem1] = ode45(Prop_fun1, tspan, elem0);
t_day = t/86400;
t_jday = t_day + t_jd0;
t_rev = t/T;
sma = Elem1(:,1);
sma_km = sma/1e3;
ecc = Elem1(:,2);
OMG = Elem1(:,3);
inc = Elem1(:,4);
aop = Elem1(:,5);
u   = mod(Elem1(:,7)+aop,2*pi);
tht = mod(Elem1(:,7),2*pi);
elem0_new = [sma(end); ecc(end); OMG(end); inc(end); aop(end); u(end); tht(end)];

%% ------------------------------------------------------------------------
% Sun vector projection in ECI
% ------------------------------------------------------------------------
r_sun_eci = zeros(Num,3);
[r_sun_eci(:,1),r_sun_eci(:,2),r_sun_eci(:,3)] = SunVectorinECI(t_jday);

%% ------------------------------------------------------------------------
% Spacecraft position vector and Earth-shadow angle
% ------------------------------------------------------------------------
r_eci = zeros(Num,3);
theta_shadow = zeros(Num,1);
for idx = 1:Num
    [r_eci(idx,:), ~, ~,~] = element2eci_theta(sma_km(idx),ecc(idx),inc(idx),OMG(idx),aop(idx),tht(idx));
    % Earth-shadow angle
    theta_shadow(idx) = ShadowFunc(r_sun_eci(idx,:),r_eci(idx,:));
end

%% ------------------------------------------------------------------------
% SRP acceleration computation
% ------------------------------------------------------------------------
Delta_r = r_eci-r_sun_eci;
Delta_r_norm = sqrt(Delta_r(:,1).^2 + Delta_r(:,2).^2 + Delta_r(:,3).^2);
f_SRP = beta_SRP.*Delta_r./Delta_r_norm.^3; % SRP vector in the ECI frame
f_SRP_VVLH = zeros(Num,3);  % SRP vector in the VVLH frame
for idx = 1:Num
    temp_vector = f_SRP(idx,:)';
    result_vector = RotZ(aop(idx)+tht(idx))*RotX(inc(idx))*RotZ(OMG(idx))*temp_vector;
    f_SRP_VVLH(idx,:) = result_vector';
end

% SRP along the anti-velocity direction
f_SRP_T = f_SRP_VVLH(:,2);
% Remove the Earth-shadow intervals
f_SRP_T(theta_shadow>=theta_shadow0) = 0;

%% ------------------------------------------------------------------------
% Accumulated effect
% ------------------------------------------------------------------------
f_SRP_accum = trapz(t,f_SRP_T);
f_SRP_mean  = f_SRP_accum/(t1-t0);

figure(11)
subplot(2,1,1)
plot(t_rev,f_SRP_T); grid on;
xlim([t_rev(1),t_rev(end)]);
xlabel('Time [Cycle]'); ylabel('\itf_{\rmSRP} \rm[N/kg]');
set(gca,'FontSize',14); set(gca,'FontName','Times New Roman');
subplot(2,1,2)
plot(t_rev,rad2deg(theta_shadow)); grid on;
xlim([t_rev(1),t_rev(end)]);
xlabel('Time [Cycle]'); ylabel('\it\theta_{\rmshadow} \rm[deg]');
set(gca,'FontSize',14); set(gca,'FontName','Times New Roman');
end
