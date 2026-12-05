function Data_strt = AllDataCollection_ElemCalc_Final(t_jday,a,e,i,O,w,M,Lat,Lon,Alt,Da,ft)
%% Based on the large TLE time intervals, analytically compute and store the orbital elements
%% of the minor intervals between every two large intervals
% Inputs:
% t_jday -- times of the large intervals
% a, e, i, O, w, M, Lat, Lon, Alt, Da, ft -- orbital elements and other parameters of the large intervals
% Output: Data_str 
%       -- contains the large-interval data (sma,Lat,Lon,Alt,t_jday,Delt_a,ft), N*1 groups
%       -- contains the minor-interval data Elem (alt,Lat,Lon,Alt), 100*4*N

N = length(t_jday);
time_seris = zeros(N,100);
a1_seris = zeros(N,100);
lat_seris = zeros(N,100);
lon_seris = zeros(N,100);
alt_seris = zeros(N,100);
for idx = 1:N-1
    % Initial orbital elements of the two large-interval epochs
    Elem0 = [a(idx),e(idx),i(idx),O(idx),w(idx),M(idx)];
    t0 = t_jday(idx);
    t1 = t_jday(idx+1);
    % Analytically compute the orbital elements at each minor-interval point
    [t_jday_minor,a1,Lat_temp,Lon_temp,Alt_temp] = AnalyticalSolution_J2pertur(Elem0,t0,t1);
    time_seris(idx,:) = t_jday_minor';
    a1_seris(idx,:) = a1';
    Lat_seris(idx,:) = Lat_temp';
    Lon_seris(idx,:) = Lon_temp';
    Alt_seris(idx,:) = Alt_temp';
end

time_seris(N,:) = time_seris(N-1,:);
a1_seris(N,:) = a1_seris(N-1,:);
Lat_seris(N,:) = Lat_seris(N-1,:);
Lon_seris(N,:) = Lon_seris(N-1,:);
Alt_seris(N,:) = Alt_seris(N-1,:);

Data_strt = struct();
Data_strt.sma = a;
Data_strt.Lat = Lat;
Data_strt.Lon = Lon;
Data_strt.Alt = Alt;
Data_strt.t_jday = t_jday;
Data_strt.Delt_a = Da;
Data_strt.ft = ft;
% Data_strt.Elem = Elem_seris;
% Minor-interval data
Data_strt.time_seris = time_seris;
Data_strt.a1_seris = a1_seris;
Data_strt.Lat_seris = Lat_seris;
Data_strt.Lon_seris = Lon_seris;
Data_strt.Alt_seris = Alt_seris;



%% temp
% for idx = 1:5
% Lat1 = Data_strt.Elem(:,2,idx);
% Lon1 = Data_strt.Elem(:,3,idx);
% Alt1 = Data_strt.Elem(:,4,idx);
% x1 = (Alt1/1e3+6371).*cosd(Lat1);
% y1 = (Alt1/1e3+6371).*sind(Lat1).*sind(Lon1);
% z1 = (Alt1/1e3+6371).*sind(Lat1).*cosd(Lon1);
% x0 = (Alt/1e3+6371).*cosd(Lat);
% y0 = (Alt/1e3+6371).*sind(Lat).*sind(Lon);
% z0 = (Alt/1e3+6371).*sind(Lat).*cosd(Lon);
% end

end