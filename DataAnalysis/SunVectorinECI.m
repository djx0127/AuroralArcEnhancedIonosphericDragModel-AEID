function [x_eci_sun,y_eci_sun,z_eci_sun] = SunVectorinECI(jd)
% Sun position vector in the ECI frame
% Input:  jd - Julian day
% Output: coordinates of the sun position vector in ECI [m]

% Parameter values
juliandate0 = 2451545.0;
P_sun = 365.2422;      % [day]
n_sun = 2*pi/P_sun;    % [rad/day]
lambd_sun0 = deg2rad(280.46); % [rad]
lambd_sun = mod(lambd_sun0 + n_sun.*(jd - juliandate0),2*pi);

r_sun = 149597870.7e3; % [m]
eps0  = deg2rad(23.439291);

x_ecl_sun = r_sun.*cos(lambd_sun);
y_ecl_sun = r_sun.*sin(lambd_sun);
z_ecl_sun = 0;

x_eci_sun = r_sun.*cos(lambd_sun);
y_eci_sun = r_sun.*sin(lambd_sun).*cos(eps0);
z_eci_sun = r_sun.*sin(lambd_sun).*sin(eps0);

end

