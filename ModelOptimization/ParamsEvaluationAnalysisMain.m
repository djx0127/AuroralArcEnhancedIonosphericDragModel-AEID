% =========================================================================
% Sensitivity Analysis of the AEID Model Parameters
%
% Description:
% This script evaluates the sensitivity of the optimized AEID charging
% parameters. It loads the reconstructed drag data, recomputes the modelled
% decay rate, perturbs each parameter by a fixed relative step, and
% collects the norm of the resulting sensitivity of the decay rate.
% =========================================================================

clear;
close all;

%% Constants
mu = 398601;        % (m3/s2)

% =========================================================================
% Section 1: Data loading and preprocessing
% =========================================================================

%% Area-to-mass ratio normalization parameters
% YG9-25
A1 = 1.4*1.2+2*1.4*2;
m1 = 640;
% YG31
A2 = 1.5*1.3 + 2*3.5*1.5;
m21 = 780; % A satellite of YG31
m22 = 720; % B and C satellites of YG31

% Three area-to-mass ratios and the corresponding normalization factors
SvM_1 = A1/m1;
SvM_21 = A2/m21; c_SvM21 = SvM_1/SvM_21;
SvM_22 = A2/m22; c_SvM22 = SvM_1/SvM_22;

%% TLE data loading - unified management with cell arrays
% Load the Dst data
load('../Dataset/DstData/DstData_2011to2024.mat');
% All data read by MATLAB
TLE_data_files = {
    '../Dataset/RegressionDataRevise2/YG16_TLE-IRIData.mat', 'YG-16';
    '../Dataset/RegressionDataRevise2/YG17_TLE-IRIData.mat', 'YG-17';
    '../Dataset/RegressionDataRevise2/YG20_TLE-IRIData.mat', 'YG-20';  
    '../Dataset/RegressionDataRevise2/YG25_TLE-IRIData.mat', 'YG-25';
};

% Store the processed data of all satellites in a structure array
num_formations = size(TLE_data_files, 1);
num_sats_per_formation = 3;
total_sats = num_formations * num_sats_per_formation;
processed_data = cell(num_formations, 1); % Preallocate a cell array for the processed data
satellite_info = cell(num_formations, 1); % Store the satellite names for plotting
all_TLE_data = cell(num_formations, 3); 
sat_counter = 0; % Satellite counter
for i = 1:num_formations
    filename = TLE_data_files{i,1};
    base_name = TLE_data_files{i,2};
    
    % Load the A, B and C datasets
    load(filename, 'Data_A', 'Data_B', 'Data_C');
    raw_data = Data_A;
    [elem,track] = IRIDataLoading(raw_data,allData);
    c_0 = [0,1,1,1];
    [~,~,y_init,y_star] = ComputeOptimization_Theta_Gradient_Revise(c_0,elem,track);
    processed_data{i} = struct('elem', elem, 'track', track, 'y_star', y_star);
    satellite_info{i} = sprintf('%s-%s', base_name, 'A');
    
    % Prepare data for plotting
    all_TLE_data{i,1} = Data_A;
    all_TLE_data{i,2} = Data_B;
    all_TLE_data{i,3} = Data_C;
    [elem_A,track_A] = IRIDataLoading(all_TLE_data{i,1},allData);
    [elem_B,track_B] = IRIDataLoading(all_TLE_data{i,2},allData);
    [elem_C,track_C] = IRIDataLoading(all_TLE_data{i,3},allData);
    c_0 = [0,1,1,1];
    [~,~,all_TLE_data{i,1}.y_init_A,all_TLE_data{i,1}.y_star_A] ...
        = ComputeOptimization_Theta_Gradient_Revise(c_0,elem_A,track_A);
    [~,~,y_init_B,y_star_B] ...
        = ComputeOptimization_Theta_Gradient_Revise(c_0,elem_B,track_B);
    [~,~,y_init_C,y_star_C] ...
        = ComputeOptimization_Theta_Gradient_Revise(c_0,elem_C,track_C);
    % Combine, sort, and compute the mean and the spread for visualization
    [all_TLE_data{i,1}.time_all, all_TLE_data{i,1}.y_all, all_TLE_data{i,1}.upper_bound, all_TLE_data{i,1}.lower_bound]  ...
        = mergeAndSortTimeSeries(track_A.time_jday, all_TLE_data{i,1}.y_star_A, track_B.time_jday, y_star_B, track_C.time_jday, y_star_C);
    all_TLE_data{i,1}.y_all_0nan = all_TLE_data{i,1}.y_all;
    all_TLE_data{i,1}.y_all_0nan(isnan(all_TLE_data{i,1}.y_all_0nan)) = [];
    % Metrics
    all_TLE_data{i,1}.Dtw_1 = dtw(all_TLE_data{i,1}.y_init_A, all_TLE_data{i,1}.y_all_0nan);
    all_TLE_data{i,1}.RMSE_1 = sqrt(mean((all_TLE_data{i,1}.y_init_A - all_TLE_data{i,1}.y_star_A).^2));
end
fprintf('All %d satellites have been processed.\n\n', total_sats);


% =========================================================================
% Section 2: Parameter sensitivity analysis
% =========================================================================
% optimal_params = [113.1638	0.3188	71.3525	0.1229]; 
optimal_params = [68.9380    0.1855   76.5461    0.0476];

all_TLE_data_ops = cell(num_formations, 3); 
all_TLE_data_neg = cell(num_formations, 3); 
eta_i = zeros(num_formations,4);
for i = 1:num_formations
    elem_A   = processed_data{i}.elem;
    track_A  = processed_data{i}.track;
    [~,~,all_TLE_data{i,1}.y_model_A,~] = ComputeOptimization_Theta_Gradient_Revise(optimal_params,elem_A,track_A);

% Compute the semi-major-axis decay sensitivity
    for jdx = 1:4  
        optimal_params_ops = optimal_params;
        optimal_params_neg = optimal_params;
        vareps = 0.1;
        delta_i = vareps*optimal_params(jdx);
        optimal_params_ops(1) = (1 + vareps)*optimal_params(jdx);
        optimal_params_neg(1) = (1 - vareps)*optimal_params(jdx);
        [~,~,all_TLE_data_ops{i,1}.y_model_A,~] = ComputeOptimization_Theta_Gradient_Revise(optimal_params_ops,elem_A,track_A);
        [~,~,all_TLE_data_neg{i,1}.y_model_A,~] = ComputeOptimization_Theta_Gradient_Revise(optimal_params_neg,elem_A,track_A);
        M_mid = all_TLE_data{i,1}.y_model_A;
        M_ops = all_TLE_data_ops{i,1}.y_model_A;
        M_neg = all_TLE_data_neg{i,1}.y_model_A;
        J_i = (M_ops - M_neg) / (2*vareps);
        eta_i(i,jdx) = norm(J_i);
%         figure(10+i)
%         plot(track_A.time_jday-time_start-time_start, J_i);
%         hold on; grid on; box on;
        
    end
end
disp(vareps);
disp('Parameter sensitivities:');
disp(eta_i');
disp(mean(eta_i,1));

% =========================================================================
% Section 3: Visualization of the sensitivity results
% =========================================================================
param_names1 = {'\itA_{\rm1}','\itF_{\rm0}'};
param_names2 = {'\itk_F','\itp_n'};
figure;
for i = 1:2
    subplot(1,2,1)
    hold on;
    idx = 2*i-1;
    x = i * ones(size(eta_i(:,idx)));
    boxchart(x, eta_i(:,idx));
    subplot(1,2,2)
    hold on;
    idx = 2*i;
    x = i * ones(size(eta_i(:,idx)));
    boxchart(x, eta_i(:,idx));
end
subplot(1,2,1)
set(gca, 'XTick', 1:2, 'XTickLabel', param_names1);
xlabel('Parameters');
ylabel('LS');
grid on; box on;
set(gca,'FontSize',14); set(gca,'FontName','Times New Roman');
subplot(1,2,2)
set(gca, 'XTick', 1:2, 'XTickLabel', param_names2);
xlabel('Parameters');
ylabel('LS');
grid on; box on;
set(gca,'FontSize',14); set(gca,'FontName','Times New Roman');

%% Subfunctions
function [elem,track] = IRIDataLoading(IRIData,allData)
% Read the data in the structure IRIData
% and store them in track and elem for the large and minor intervals, respectively
track_time_jday = IRIData.t_jday;
% Read the Dst
Len_time = length(track_time_jday);
track_time_day = track_time_jday-track_time_jday(1);
time_end = track_time_day(end);
track_Dst = zeros(Len_time,1);
for idx = 1:Len_time
    [yr,mn,dy,hr,~,~] = invjday(track_time_jday(idx));
    track_Dst(idx) = GetDstValue(allData,yr,mn,dy,hr);
end

track_ni = IRIData.Ni_O(:,1)/1e6; % Convert from m-3 to cm-3
track_m = Len_time;

% Minor-interval parameters i=1~n
elem.Te = IRIData.Te;
elem.Ti = IRIData.Ti;
elem.ne = IRIData.Ne/1e6; % Convert from m-3 to cm-3
elem.ni = IRIData.Ni_O/1e6; % Convert from m-3 to cm-3
elem.sma = IRIData.a1_seris;
elem.Lat = IRIData.Lat_seris;
elem.time_jday = IRIData.time_seris; 
elem.rho_n = IRIData.rho_n1;
elem.Niqe2vsmi = IRIData.Niqe2vsmi;
elem.MLAT = IRIData.MLAT;
elem.MLT = IRIData.MLT;

% Large-interval parameters j=1~m
track.F107 = IRIData.F107(:,1);
track.Dst  = track_Dst;
track.Kp = IRIData.Kp(:,1);
track.sma  = IRIData.sma; 
track.delt_a = IRIData.Delt_a;
track.time_jday = track_time_jday;
track.time_day = track_time_day;
track.ni   = track_ni;
track.m    = track_m;
track.ft   = IRIData.ft;

end

function [time_centers, y_mean, upper_bound, lower_bound] = mergeAndSortTimeSeries(time_A, y_A, time_B, y_B, time_C, y_C)
%mergeAndSortTimeSeries - Merge three time series and sort them by time
combined_time = [time_A(:); time_B(:); time_C(:)];
combined_y    = [y_A(:);    y_B(:);    y_C(:)];
[time_all, sort_order] = sort(combined_time);
y_all = combined_y(sort_order);

% Time binning and averaging
bin_width_days = 20;
min_time = floor(min(time_all));
max_time = ceil(max(time_all));
time_bins = min_time : bin_width_days : max_time;
y_mean = nan(length(time_bins) - 1, 1);
upper_bound = nan(length(time_bins) - 1, 1);
lower_bound = nan(length(time_bins) - 1, 1);
time_centers = nan(length(time_bins) - 1, 1);
for k = 1:length(time_bins) - 1
    % Find the indices of the data points falling in the current time bin
    indices_in_bin = (time_all >= time_bins(k)) & (time_all < time_bins(k+1));
    
    % Compute the statistics if the bin contains data points
    if any(indices_in_bin)
        y_in_bin = y_all(indices_in_bin);
        log_y = log10(y_in_bin);
        mu = mean(log_y);
        sigma = std(log_y);
        
        y_mean(k) = 10^mu;
        upper_bound(k) = 10^(mu + sigma);
        lower_bound(k) = 10^(mu - sigma);
        time_centers(k) = (time_bins(k) + time_bins(k+1)) / 2; % Use the bin center as the time point
    end
end

end
