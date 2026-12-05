function [t_jday_minor,a1,Lat,Lon,Alt] = AnalyticalSolution_J2pertur(Elem0,t0,t1)
% Analytical solution under J2 perturbation
% Inputs: initial orbital elements, start and end times
% sma: semi-major axis  [km]   ecc: eccentricity  [deg] inc: inclination  [deg]
% OMG: right ascension of ascending node  [deg]   aop: argument of perigee  [deg]   M: mean anomaly  [deg]
% Output: sequence of orbital elements over the time span

mu = 398600.4418;

tspan = linspace(0,t1-t0,100)'*86400;
t_jday_minor = linspace(t0,t1,100)';
jd = linspace(t0,t1,100)';
a0 = Elem0(1);
e0 = Elem0(2);
i0 = Elem0(3);
O0 = Elem0(4);
w0 = Elem0(5);
M0 = Elem0(6);

a1 = a0 + tspan.*0;
e1 = e0 + tspan.*0;
i1 = i0 + tspan.*0;
O1 = O0 + tspan.*0;
w1 = w0 + tspan.*0;
M1 = mod(M0 + rad2deg(tspan.*sqrt(mu/a0^3)),360);

Elem1(:,1) = t_jday_minor;
Elem1(:,2) = a1;

len = length(tspan);
Lat = zeros(len,1);
Lon = zeros(len,1);
Alt = zeros(len,1);
for idx = 1:len
    [r_eci, v_eci, ~,~] = element2eci(a0,e0,i0,O0,w0,M1(idx));
    [r_ecef, ~] = eci2ecef_dj(r_eci,v_eci,jd(idx));
    [Lat(idx), Lon(idx), Alt(idx)] = ecef2geod(r_ecef(1), r_ecef(2), r_ecef(3)); 
end
Elem1(:,3) = Lat;
Elem1(:,4) = Lon;
Elem1(:,5) = Alt;

end