function [ft_J2, fm_J2, fh_J2] = J2PerturbationForce(a, e, i, omg, u)
% Input orbit elements for J2 perturbation acceleration
    mu = 398603e9;  
    p = a*(1-e^2);
    v = sqrt(mu*(1+e^2+2*e*cos(u-omg))/p);
    r = p/(1+e*cos(u-omg));
    gamma = asin(e*sin(u-omg)/sqrt(1+e^2+2*e*cos(u-omg)));
    % gamma = asin(e*sqrt(mu/p)*sin(u-omg)/v);
       
    delta = 66.0632e9;  % delta = 1.5J2Re^2
    fr_J2 = (delta*mu/r^4) * (3*(sin(i))^2*(sin(u))^2-1);
    fu_J2 = - (delta*mu/r^4) * ((sin(i))^2*sin(2*u));
    fh_J2 = - (delta*mu/r^4) * (sin(2*i)*sin(u));
    ft_J2 = sin(gamma)*fr_J2 + cos(gamma)*fu_J2;
    fm_J2 = cos(gamma)*fr_J2 - sin(gamma)*fu_J2;

end