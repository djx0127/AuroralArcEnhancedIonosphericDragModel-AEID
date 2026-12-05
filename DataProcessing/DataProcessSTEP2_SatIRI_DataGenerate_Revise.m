% Associate IRI data with TLE data from main_TLEDataProcessing
% load: 'RegressionDataRevise2/YG9_RegressionData.mat'
% save: 'Dataset/RegressionDataRevise2/YG9_IRIData.mat'

clear; clc;
close all; 

Data_files = {
    '../Dataset/RegressionDataRevise2/YG9_RegressionData.mat';
    '../Dataset/RegressionDataRevise2/YG16_RegressionData.mat';
    '../Dataset/RegressionDataRevise2/YG17_RegressionData.mat';
    '../Dataset/RegressionDataRevise2/YG20_RegressionData.mat';
    '../Dataset/RegressionDataRevise2/YG25_RegressionData.mat';
    '../Dataset/RegressionDataRevise2/YG31-2_RegressionData.mat';
    '../Dataset/RegressionDataRevise2/YG31-3_RegressionData.mat';
    '../Dataset/RegressionDataRevise2/YG31-4_RegressionData.mat';
};

Data_files_New = {
    '../Dataset/RegressionDataRevise2/YG9_IRIData.mat';
    '../Dataset/RegressionDataRevise2/YG16_IRIData.mat';
    '../Dataset/RegressionDataRevise2/YG17_IRIData.mat';
    '../Dataset/RegressionDataRevise2/YG20_IRIData.mat';
    '../Dataset/RegressionDataRevise2/YG25_IRIData.mat';
    '../Dataset/RegressionDataRevise2/YG31-2_IRIData.mat';
    '../Dataset/RegressionDataRevise2/YG31-3_IRIData.mat';
    '../Dataset/RegressionDataRevise2/YG31-4_IRIData.mat';
};
pool = gcp('nocreate'); % Get current pool, but do not create one
if isempty(pool)
    parpool(8);
end

for Num = 1:length(Data_files)
% Complete the data processing for 9, 16, 17, 20, 25, 31-2, 31-3, 31-4 in sequence.
load(Data_files{Num});
fprintf('Processing document %d\n',Num);
Data_A = IRI_Generate(Data_A);
Data_B = IRI_Generate(Data_B);
Data_C = IRI_Generate(Data_C);

save(Data_files_New{Num},'Data_A','Data_B','Data_C');
clear('Data_A', 'Data_B', 'Data_C');
end
delete(gcp('nocreate'));

function Data = IRI_Generate(Data)
% handle single satellite
t_jday   = datetime(Data.t_jday, 'convertfrom', 'juliandate');
jd_minor = datetime(Data.time_seris, 'convertfrom', 'juliandate');
yr  = year(jd_minor);
dOy = day(jd_minor, 'dayofyear');
Lat = Data.Lat_seris;
Lon = Data.Lon_seris;
Alt = Data.Alt_seris/1e3;

mi = [16; 1; 4; 32; 30; 14] - 0.001;
mi_kg  = 1.66053906660e-27.*mi;
qe  = 1.6021766e-19; 

N = length(t_jday);
Kp   = zeros(N,100);
Ap   = zeros(N,100);
F107 = zeros(N,100);
F107_81 = zeros(N,100);
Ni_O    = zeros(N,100);
Ni_H    = zeros(N,100);
Ni_He   = zeros(N,100);
Ni_O2   = zeros(N,100);
Ni_NO   = zeros(N,100);
Ni_N    = zeros(N,100);
Niqe2vsmi = zeros(N,100);
Ne   = zeros(N,100); 
Ti   = zeros(N,100); 
Te   = zeros(N,100); 
rho_n  = zeros(N,100); 
rho_n1 = zeros(N,100); 

parfor idx = 1:N
    % fprintf('Processing line %d\n',idx);
    time_vec = jd_minor(idx,:);
    lat_vec = Lat(idx,:);
    lon_vec = Lon(idx,:);
    alt_vec = Alt(idx,:);
    alt_neu = 1000*1e3 + zeros(1,100);
    Out = IRI2020(time_vec, lat_vec, lon_vec, alt_vec, 'sat');
    Kp(idx,:) = Out.Kp';
    Ap(idx,:) = Kp_to_Ap(Kp(idx,:));
    F107(idx,:) = Out.F107';
    F107_81(idx,:) = Out.F107_81';
    Ni_O(idx,:)  = Out.O_p';
    Ni_H(idx,:)  = Out.H_p';
    Ni_He(idx,:) = Out.He_p';
    Ni_O2(idx,:) = Out.O2_p';
    Ni_NO(idx,:) = Out.NO_p';
    Ni_N(idx,:)  = Out.N_p';
    Niqe2vsmi(idx,:) = (Ni_O(idx,:)/mi_kg(1) + Ni_H(idx,:)/mi_kg(2) ...
        + Ni_He(idx,:)/mi_kg(3) + Ni_O2(idx,:)/mi_kg(4)+ Ni_NO(idx,:)/mi_kg(5)...
        + Ni_N(idx,:)/mi_kg(6)) * qe^2;
    Ne(idx,:) = Out.dens';
    Ti(idx,:) = Out.Ti';
    Te(idx,:) = Out.Te';

    [~,temp] = atmosnrlmsise00(alt_neu,lat_vec,lon_vec,yr(idx,:),dOy(idx,:),0,F107_81(idx,:),F107(idx,:),Ap(idx,:));
    rho_n(idx,:) = temp(:,6)';
    rho_n1(idx,:) = temp(:,6)'*0.32;

end

Data.Kp = Kp;
Data.Ap = Ap;
Data.F107 = F107;
Data.F107_81 = F107_81;
Data.Ni_O  = Ni_O;
Data.Ni_H  = Ni_H;
Data.Ni_He = Ni_He;
Data.Ni_O2 = Ni_O2;
Data.Ni_NO = Ni_NO;
Data.Ni_N  = Ni_N;
Data.Niqe2vsmi = Niqe2vsmi;
Data.Ne = Ne;
Data.Ti = Ti;
Data.Te = Te;
Data.rho_n  = rho_n;
Data.rho_n1 = rho_n1;

end
