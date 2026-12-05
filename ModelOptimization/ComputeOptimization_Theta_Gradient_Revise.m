function [Theta_current,grad,y_j,y_star] = ComputeOptimization_Theta_Gradient_Revise(c_current,elem,track)
% Compute the actual and theoretical decay rates on the large and minor intervals
% 1. Compute the objective function theta = sum((y_j - y_star)^2)
% 2. Compute the gradient [d_theta/d_c1, d_theta/d_c2]
% Inputs: c_current
% elem: minor-interval structure storing Te Ti ne ni sma Lat time_jday
% track: large-interval structure storing F107 Dst sma delt_a time_jday

mu = 398601;        % (km3/s2)  

% Minor-interval parameters i=1~n
elem_Te = elem.Te; % [K]
elem_Ti = elem.Ti; % [K]
elem_ne = elem.ne; % [cm-3]
elem_ni = elem.ni; % [cm-3]
elem_sma = elem.sma; % [km]
elem_MLAT = elem.MLAT; % [deg]
elem_MLT  = elem.MLT; % [h]
elem_time_jday = elem.time_jday; % [jd]
elem_Niqe2vsmi = elem.Niqe2vsmi; % SI units [m-3*kg-1]
elem_rho_n = elem.rho_n; 

% Large-interval parameters j=1~m
track_F107 = abs(track.F107); % [sfu]
track_Dst  = abs(track.Dst);  % [] Dst has been unified to positive values
track_sma  = track.sma;  % [km]
track_delt_a = track.delt_a; % [km]
track_time_jday = track.time_jday; % [jd]
track_ni = track.ni;

m = track.m;

%% Smooth the Dst and F107 series
window_width = 50;
track_Dst = movmean(track_Dst, window_width);
track_F107 = movmean(track_F107, window_width);
track_ni = movmean(track_ni, window_width);

%% Atmospheric drag data
Ap = 40;

%% Compute the objective function Theta
Veq = zeros(m,100);
Partial_Veq_s = zeros(m,100);
Partial_Veq_g = zeros(m,100);
fion = zeros(m,100);
fneu = zeros(m,100);
Partial_fion = zeros(m,100);
elem_delt_a = zeros(m,1);
I1_s = zeros(m,1);
I1_g = zeros(m,1);
for idx = 1:m  % Large-interval loop
    % Equilibrium potential Veq
%     [Veq(:,idx),Partial_Veq_s(:,idx),Partial_Veq_g(:,idx)] = Veq_calc(...
%         elem_Te(:,idx),elem_Ti(:,idx),elem_Lat(:,idx),...
%         track_F107(idx),track_Dst(idx),c_current);
    [Veq(idx,:),Partial_Veq_s(idx,:)] = Veq_calc(...
        elem_Te(idx,:),elem_Ti(idx,:),elem_MLAT(idx,:),elem_MLT(idx,:),...
        track_F107(idx),track_ni(idx),c_current);
    % Ion drag fion
    [fion(idx,:),Partial_fion(idx,:)] = IonAcc_calc(...
        elem_Te(idx,:),elem_ne(idx,:),elem_Niqe2vsmi(idx,:),elem_sma(idx,:),...
        Veq(idx,:));
    % Neutral drag fneu
    fneu(idx,:)  = AerDrag(elem_rho_n(idx,:),elem_sma(idx,:));

    % Integrate to obtain Delta_a
    ft_temp = fion(idx,:) + fneu(idx,:);
    a0_temp = track_sma(idx);
    t_temp = (elem_time_jday(idx,:)-elem_time_jday(idx,1))*86400;
    
    % Integral Int1 of the objective function
    int_temp1 = 2 .* ft_temp .* sqrt(a0_temp.^3 ./ mu);
    elem_delt_a(idx) = trapz(t_temp, int_temp1);
    
    % Integral Int2 of the gradient
    int_temp2_s = Partial_fion(idx,:).*Partial_Veq_s(idx,:);
    int_temp2_g = Partial_fion(idx,:).*Partial_Veq_g(idx,:);
    I1_s(idx) = trapz(t_temp, int_temp2_s);
    I1_g(idx) = trapz(t_temp, int_temp2_g);

%     figure(1)
%     semilogy(t_temp/86400,fion(idx,:)); hold on;
%     semilogy(t_temp/86400,fneu(idx,:));
%     semilogy(t_temp/86400,ft_temp);
end
% Veq(end-2,1)
% Unify the time axis
temp = track_time_jday(2:end);
Delt_t = temp - track_time_jday(1:end-1);
Delt_t(m) = Delt_t(m-1);
elem_dadt = elem_delt_a./Delt_t;
elem_dadt_fill = filloutliers(elem_dadt,'linear','movmedian',20); % MAD-based outlier removal
elem_dadt_fill = smoothdata(elem_dadt_fill,'rlowess',20);       % RLOESS noise removal
track_dadt = abs(track_delt_a)./Delt_t;
track_dadt_fill = filloutliers(track_dadt,'linear','movmedian',30); % MAD-based outlier removal
track_dadt_fill = smoothdata(track_dadt_fill,'rlowess',30);       % RLOESS noise removal

y_j = elem_dadt_fill;
y_star = track_dadt_fill;
Theta_current = 0;
grad_s = 0;
grad_g = 0;
for idx = 1:m % Large-interval loop
    % Accumulate the objective function
    temp1 = (y_j(idx)-y_star(idx));
    Theta_current = Theta_current + temp1^2;
    % Accumulate the gradient
    temp2 = 8/sqrt(mu)*sqrt(track_sma(idx)^3) * temp1 / Delt_t(idx);
    grad_s = grad_s + temp2*I1_s(idx);
    % grad_g = grad_g + temp2*I1_g(idx);
end

% grad = [grad_s,grad_g];
grad = grad_s;

end


%% Subfunctions
function fneu = AerDrag(rho,sma)
% Atmospheric drag computation
% Inputs rhon[kg/m3],sma[km],Veq
mu = 398601;        % (km3/s2)  
vs  = sqrt(mu./sma)*1e3;  %(m/s)
As = 1.4*1.2+2*1.4*2; % Cross-sectional area
% As = 0.8*As;
ms = 640;
C_Dn = 2;
fneu = C_Dn.*0.5.*As./ms.*rho.*vs.^2;
end

function g = G_MLAT_sigmoid(mlat)
% MLAT activation function
    k = 1; lambda = 60;
    g = 1 ./ (1 + exp(-k .* (abs(mlat) - lambda)));
end

function h = H_mlt_gaussian(mlt)
% MLT activation function
    mu = 22;    % Peak location (mean)
    sigma = 2;  % Width (standard deviation)
    dist = abs(mlt - mu);
    dist = min(dist, 24 - dist); % Key step: take the shortest path
    % Apply the Gaussian function
    h = exp(-dist.^2 / (2 * sigma^2));
end

function a = Amplitude_F107NDst_LowSolar(F107,ni,c)
% Amplitude modulation function for the low-solar-activity period
% A0  = c(1);
% c_g = c(2);  % Geomagnetic activity parameter
% c_g = 0;
A1  = c(1);
k_F = c(2);
F0 = c(3);
p_n = c(4);
if A1 == 0
    A0 = 0;
else
    A0 = 15.1387;
end

x_F107 = F107; % F107>0
% a = A0 + ( A1 ./ ((ni).^p_n) ).*1./(1+exp(k_F.*(x_F107-F0)));
a = ( A1 ./ ((ni).^p_n) ).*1./(1+exp(k_F.*(x_F107-F0)));
% a = A0.*((1+c_g.*x_Dst)./(x_F107.^c_s));
end

function a = Amplitude_F107NDst_HighSolar(F107,c)
% Amplitude modulation function for the high-solar-activity period of YG-9
a = c;
end

function [DVeq,Partial_DVeq] = Delta_Veq_calc(MLAT,MLT,F107,ni,c)
% Compute the extreme charging voltage increment from the parameters
H_MLT = H_mlt_gaussian(MLT);
G_MLAT = G_MLAT_sigmoid(MLAT);
A_SunMag = Amplitude_F107NDst_LowSolar(F107,ni,c);
DVeq = A_SunMag.*G_MLAT.*H_MLT;
Partial_DVeq = 1;
end

function [Veq,Partial_Veq_s,Partial_Veq_g] = Veq_calc(Te,Ti,MLAT,MLT,F107,ni,c)
% Compute the equilibrium voltage from the parameters and the solar/geomagnetic activity indices
k  = 1.380649e-23;  % Boltzmann constant(J/K) 
e  = 1.6021766e-19; % Electron charge(C)
k_eV  = k/e;        % (eV/K)
mi = 15.999;
me = 5.48579909e-4; % Electron mass (u)

% Compute the mid- and low-latitude equilibrium voltage
Veq0 = -k_eV.*Te./2.*log(mi.*Te./me./Ti);  % Equilibrium potential
% Compute the extreme charging equilibrium voltage increment in the polar region
[DVeq,Partial_DVeq] = Delta_Veq_calc(MLAT,MLT,F107,ni,c);
Veq = abs(Veq0) + abs(DVeq);
Partial_Veq_s = Partial_DVeq(1,:);
% Partial_Veq_g = Partial_DVeq(2,:);
end

function [fion,Partial_fion] = IonAcc_calc(Te,Ne,Niqevsmi,sma,Veq)
% Inputs:Te[K],Ne[cm],Ni[cm],sma[km],Veq
% Outputs:
% fion - used to compute y_j
% Ion data
e  = 1.6021766e-19; % Electron charge(C)
% mi = 15.999;
% u2kg  = @(m) 1.66053906660e-27.*m;   % Conversion from u to kg
% mi_kg = u2kg(mi);                   % Ion mass (kg)
% Satellite data
mu = 398601;        % (km3/s2)  
% As = 1.4*1.2+2*1.4*2; % Updated to
% As_all = 1.4*1.2*6+2*1.4*2*2;
As_all = 1.4*1.2*2+2*1.4*2;
% As_all = 0.8*As_all;

% p0 = As/As_all;     % Impact parameter, value to be determined
p0 = 0.5e-5;
ms = 640;
vs  = sqrt(mu./sma)*1e3;  %(m/s)

lambda_D = 6.9.*sqrt(Te./Ne);  %(cm)
% C_Di = 4.*(e.*Veq./(mi_kg.*vs.^2)).^2.*log(lambda_D./p0);
% fion = C_Di.*0.5.*As_all/ms.*mi_kg.*(Ni.*1e6).*vs.^2;
fion = 2*As_all/ms.*Niqevsmi./vs.^2.*Veq.^2.*log(lambda_D./p0);
% Used for the gradient: k*N*Veq
Partial_fion = 4*As_all/ms.*Niqevsmi./vs.^2.*Veq.^2.*log(lambda_D./p0);

end

