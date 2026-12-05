function Delem = OrbitPropagation_J2(t, elem)
% Second-kind perturbation equations, f includes J2
% Inputs:
%   t           - current time [s]
%   elem        - orbital elements [a,e,RAAN,i,omega,u,theta]
%   a[m]   - elem(1); e[-]     - elem(2); Omg[rad] - elem(3);
%   i[rad] - elem(4); omg[rad] - elem(5); u[rad]   - elem(6);

    mu = 398603e9;     % (m3/s2)
    Re = 6371;         % (km)
    
    % Notation
    a = elem(1); e = elem(2); Omg = elem(3);
    i = elem(4); omg = elem(5); u = elem(6);
    theta = elem(7);
    % ft = 0; fm = 0; fh = 0;
    
    % Compute related variables
    p = a*(1-e^2);
    v = sqrt(mu*(1+e^2+2*e*cos(theta))/p);
    r = p/(1+e*cos(theta));

    %% Total perturbing force computation
    [ft_J2, fm_J2, fh_J2] = J2PerturbationForce(a, e, i, omg, u);
    ft =    0 + ft_J2 ;
    fm =    0 + fm_J2 ;
    fh =    0 + fh_J2 ;

        %% Full integral equations
    % Initialization
    Delem = zeros(7,1);
    % Dynamical equations [a,e,RAAN,i,omega,u,theta]
    Delem(1) = 2*a^2*v/mu * ft;
    Delem(2) = 1/v*(2*(e+cos(theta)) * ft + r*sin(theta)/a * fm);
    Delem(3) = r*sin(u)/sqrt(mu*sin(i)*p) * fh;
    Delem(4) = r*cos(u)/sqrt(mu*p) * fh;
    Delem(5) = 2*sin(u-omg)/(e*v) * ft - (a*(1+e^2)-r)/(a*e^2*v) * fm -(r*sin(u))/(sqrt(mu*p)*tan(i)) * fh;
    Delem(6) = sqrt(mu*p)/r^2 - r*sin(u)/(sqrt(mu*p)*tan(i)) * fh;
    Delem(7) = sqrt(mu*p)/r^2 - 2*sin(theta)/e/v * ft + (a*(1+e^2)-r)/(a*e^2*v) * fm; 
end