function [Xf,Vf] = eci2ecef_dj(Xi,Vi,JD)
% ECI(J2000) to ECEF (WGS-84)

f = 1/298.257 ;
J2 = 1.08263e-3 ;
miu = 3.986005e14 ;
Re = 6378140 ;
we = 0.7292115e-4 ;

T = (JD - 2451545)/36525 ;
%%%  -----  D   %%%%%%%%%%%%
entd = 2306.2181*T + 0.30188*T^2 + 0.017998*T^3 ;      entd = deg2rad(entd/3600) ;
zd = 2306.2181*T + 1.09468*T^2 + 0.018203*T^3 ;          zd = deg2rad(zd/3600) ;
thetad = 2004.3109*T - 0.42665*T^2 - 0.041833*T^3 ;  thetad = deg2rad(thetad/3600) ;
D = RotZ(-pi/2 - zd)*RotX(thetad)*RotZ(pi/2 - entd) ;
%%%%%%%%%%%

%%%  -----  C   %%%%%%%%%%%%
kesi = (23 + 26/60 + 21.448/3600) - 46.8150/3600*T - 0.00059/3600*T^2 + 0.001813/3600*T^3 ; kesi = deg2rad(kesi) ;

lang =  (134 + 57/60 + 46.733/3600) + (477198 + 52/60 + 02.633/3600)*T + (31.310/3600)*T^2 + (0.064/3600)*T^3 ;  lang  = deg2rad(lang) ;
lang2 = (357 + 31/60 + 39.804/3600) + ( 35999 + 03/60 + 01.224/3600)*T - ( 0.577/3600)*T^2 - (0.012/3600)*T^3 ;  lang2 = deg2rad(lang2) ;
Fang  = ( 93 + 16/60 + 18.877/3600) + (483202 + 01/60 + 03.137/3600)*T - (13.257/3600)*T^2 + (0.011/3600)*T^3 ;  Fang  = deg2rad(Fang) ;
Dsang = (297 + 51/60 + 01.307/3600) + (445267 + 06/60 + 41.328/3600)*T - ( 6.891/3600)*T^2 + (0.019/3600)*T^3 ;  Dsang = deg2rad(Dsang) ;
OMGang= (125 + 02/60 + 40.280/3600) - (  1934 + 08/60 + 10.539/3600)*T + ( 7.455/3600)*T^2 + (0.008/3600)*T^3 ;  OMGang= deg2rad(OMGang) ;

Dkesi = 0 ; Dfa   = 0 ;
IAUdata ;
for m = 1:1:106
    Aang = IAU(m,7)*0.0001/3600 ; Aang = deg2rad(Aang) ;
    Bang = IAU(m,8)*0.0001/3600 ; Bang = deg2rad(Bang) ;
    Cang = IAU(m,9)*0.0001/3600 ; Cang = deg2rad(Cang) ;
    Dang = IAU(m,10)*0.0001/3600; Dang = deg2rad(Dang) ;
    Dfa = Dfa + (Aang + Bang*T)*sin(IAU(m,2)*lang + IAU(m,3)*lang2 + IAU(m,4)*Fang + IAU(m,5)*Dsang + IAU(m,6)*OMGang) ;
    Dkesi = Dkesi + (Cang + Dang*T)*cos(IAU(m,2)*lang + IAU(m,3)*lang2 + IAU(m,4)*Fang + IAU(m,5)*Dsang + IAU(m,6)*OMGang) ;
end
C = RotX(-kesi - Dkesi)*RotZ(-Dfa)*RotX(kesi) ;
%%%%%%%%%%%

%%%  -----  B   %%%%%%%%%%%%
H0 = 280.46061837 + 360.98564736629*(JD - 2451545) + 0.000388*((JD - 2451545)/36525)^2 ;  H0 = deg2rad(H0) ;
DH = atan2(cos(kesi+Dkesi)*sin(Dfa),cos(Dfa)) ;
LAMD = H0 + DH ;
B = RotZ(LAMD) ;
DB = dRotZ(LAMD)*we ;
%%%%%%%%%%%

%%%  -----  A   %%%%%%%%%%%%
MJD = JD - 2400000.5 ;
Ap = 2*pi*(MJD - 55035)/365.25 ;
Cp = 2*pi*(MJD - 55035)/435 ;
xp = 0.0837 + 0.0968*cos(Ap) + 0.0820*sin(Ap) + 0.0210*cos(Cp) + 0.0889*sin(Cp) ;  xp = deg2rad(xp/3600) ;
yp = 0.3438 + 0.0805*cos(Ap) - 0.0879*sin(Ap) + 0.0889*cos(Cp) - 0.0210*sin(Cp) ;  yp = deg2rad(yp/3600) ;
A = RotY(-xp)*RotX(-yp) ;

Xf = A*B*C*D*Xi ;
Vf = A*B*C*D*Vi + A*DB*C*D*Xi ;

end