% =========================================================================
% Auroral-Arc Charging Parameter Optimization with Leave-One-Out Cross-Validation
%
% Description:
% This script solves for the four AEID charging parameters with a genetic
% algorithm. One satellite test group is held out (leave-one-out), the
% parameters are optimized on the remaining groups by minimizing the summed
% RMSE of the modelled and observed decay rates, and the optimal parameters
% are then evaluated on the held-out group.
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
    '../Dataset/RegressionDataRevise2/YG9_TLE-IRIData.mat', 'YG-9';
    '../Dataset/RegressionDataRevise2/YG16_TLE-IRIData.mat', 'YG-16';
    '../Dataset/RegressionDataRevise2/YG17_TLE-IRIData.mat', 'YG-17';
    '../Dataset/RegressionDataRevise2/YG20_TLE-IRIData.mat', 'YG-20';  
    '../Dataset/RegressionDataRevise2/YG25_TLE-IRIData.mat', 'YG-25';
    '../Dataset/RegressionDataRevise2/YG31-2_TLE-IRIData.mat', 'YG-31-2';
    '../Dataset/RegressionDataRevise2/YG31-3_TLE-IRIData.mat', 'YG-31-3';
    '../Dataset/RegressionDataRevise2/YG31-4_TLE-IRIData.mat', 'YG-31-4';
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
    processed_data{3*i-2} = struct('elem', elem, 'track', track, 'y_star', y_star);
    satellite_info{3*i-2} = sprintf('%s-%s', base_name, 'A');

    raw_data = Data_B;
    [elem,track] = IRIDataLoading(raw_data,allData);
    c_0 = [0,1,1,1];
    [~,~,y_init,y_star] = ComputeOptimization_Theta_Gradient_Revise(c_0,elem,track);
    processed_data{3*i-1} = struct('elem', elem, 'track', track, 'y_star', y_star);
    satellite_info{3*i-1} = sprintf('%s-%s', base_name, 'B');

    raw_data = Data_C;
    [elem,track] = IRIDataLoading(raw_data,allData);
    c_0 = [0,1,1,1];
    [~,~,y_init,y_star] = ComputeOptimization_Theta_Gradient_Revise(c_0,elem,track);
    processed_data{3*i} = struct('elem', elem, 'track', track, 'y_star', y_star);
    satellite_info{3*i} = sprintf('%s-%s', base_name, 'C');
    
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
    [~,~,all_TLE_data{i,2}.y_init_B,all_TLE_data{i,2}.y_star_B] ...
        = ComputeOptimization_Theta_Gradient_Revise(c_0,elem_B,track_B);
    [~,~,all_TLE_data{i,3}.y_init_C,all_TLE_data{i,3}.y_star_C] ...
        = ComputeOptimization_Theta_Gradient_Revise(c_0,elem_C,track_C);
    % Combine, sort, and compute the mean and the spread for visualization
    [all_TLE_data{i,1}.time_all, all_TLE_data{i,1}.y_all, all_TLE_data{i,1}.upper_bound, all_TLE_data{i,1}.lower_bound]  ...
        = mergeAndSortTimeSeries(track_A.time_jday, all_TLE_data{i,1}.y_star_A, track_B.time_jday, all_TLE_data{i,2}.y_star_B, track_C.time_jday, all_TLE_data{i,3}.y_star_C);
    all_TLE_data{i,1}.y_all_0nan = all_TLE_data{i,1}.y_all;
    all_TLE_data{i,1}.y_all_0nan(isnan(all_TLE_data{i,1}.y_all_0nan)) = [];
    % Metrics
    all_TLE_data{i,1}.Dtw_1 = dtw(all_TLE_data{i,1}.y_init_A, all_TLE_data{i,1}.y_all_0nan);
    all_TLE_data{i,1}.RMSE_1 = sqrt(mean((all_TLE_data{i,1}.y_init_A - all_TLE_data{i,1}.y_star_A).^2));
end
fprintf('All %d satellites have been processed.\n\n', total_sats);

%% =========================================================================
% Section 2: Train/test split with the LOO method
% =========================================================================
test_idx = 4;  % text_idx in [4,15]  (YG16, 17,20,25--A, B, C)
fprintf('The current test group is group %d: %s\n', test_idx, satellite_info{test_idx});
all_idx   = 1:3*num_formations;
train_idx = setdiff(all_idx, test_idx);
train_data = processed_data(train_idx);
test_data  = processed_data{test_idx,1};
fprintf('The training set contains %d formation groups and the test set contains %d formation groups.\n', numel(train_data), numel(test_data));

%% =========================================================================
% Section 3: Parameter optimization on the training set
% ==========================================================================
% Boundary conditions
lb = [  1, 0.01,  50, 0.001];   % Lower bounds
rb = [400,    1, 200,   0.5];  % Upper bounds
opts = optimoptions('ga', ...
    'Display', 'iter', ...          % Display the result of each iteration
    'MaxGenerations', 100, ...      % Increase the number of generations for better results
    'PopulationSize', 200, ...      % Increase the population size
    'UseParallel', true);           % Parallel computing is available with the Parallel Computing Toolbox
num_vars = 4; % Number of parameters to optimize
[optimal_params, fval] = ga(@(p) combinedObjectiveFunction(p, train_data), num_vars, [], [], [], [], lb, rb, [], opts);

disp('The optimal training-set parameters are:');
disp(optimal_params);
disp('The minimum objective function value on the training set is:');
disp(fval);
delete(gcp('nocreate'));

%% =========================================================================
% Section 4: Presentation and analysis of the results on the test set
% ==========================================================================
elem_A   = test_data.elem;
track_A  = test_data.track;
formation_idx = ceil(test_idx / 3);
satellite_idx = mod(test_idx - 1, 3) + 1;
temp_strc = all_TLE_data{formation_idx,satellite_idx};

[~,~,temp_strc.y_model_A,~] = ComputeOptimization_Theta_Gradient_Revise(optimal_params,elem_A,track_A);
% Record the current parameters
Dadt_model = temp_strc.y_model_A;
Dadt_theor = temp_strc.y_init_A;
Dadt_TLE   = temp_strc.y_star_A;
% DTW evaluation metric
temp_strc.Dtw_A = dtw(Dadt_model, temp_strc.y_all_0nan);
% Root-mean-square error evaluation metric
temp_strc.RMSE_A = sqrt(mean((Dadt_model-Dadt_TLE).^2));

% Key parameters for plotting
time_start = temp_strc.t_jday(1);
time_stop = temp_strc.t_jday(end);
time_dadt = track_A.time_jday-time_start;
plot_color = [0, 0.4470, 0.7410]; % MATLAB default blue
fill_color = plot_color;

% Visualization of the solar and geomagnetic activity parameters
figure(1)
subplot(2,1,1)
plot(track_A.time_jday-time_start,track_A.F107,'b.','LineWidth',1); hold on; grid on; box on;
xlim([0,time_stop-time_start]);
xlabel('Time'); ylabel('F107');
set(gca,'FontSize',14); set(gca,'FontName','Times New Roman');
subplot(2,1,2)
plot(track_A.time_jday-time_start,track_A.Dst,'b.','LineWidth',1); hold on; grid on; box on;
xlim([0,time_stop-time_start]);
xlabel('Time'); ylabel('Dst');
set(gca,'FontSize',14); set(gca,'FontName','Times New Roman');

figure(2)
semilogy(track_A.time_jday-time_start,track_A.ni,'b.','LineWidth',1);
hold on; grid on; box on;
xlim([0,time_stop-time_start]);
xlabel('Time'); ylabel('ni');
set(gca,'FontSize',14); set(gca,'FontName','Times New Roman');

% Visualization: orbital decay rate
figure(3)
set(gcf, 'Position', [100, 100, 630, 450]);
% Decay rate comparison
subplot(2,1,1)
h_act = semilogy(time_dadt,Dadt_theor,'k.','MarkerSize',6);
hold on; grid on; box on;
h_opt = semilogy(time_dadt,Dadt_model,'b.','MarkerSize',6);
% h_temp = semilogy(time_dadt,all_TLE_data{i,1}.y_star_A,'r.','MarkerSize',6);
fill_x = [temp_strc.time_all; flipud(temp_strc.time_all)];
fill_y = [temp_strc.upper_bound; flipud(temp_strc.lower_bound)];
nan_indices = isnan(fill_x) | isnan(fill_y); % Remove NaN values to avoid errors in the fill function
fill_x(nan_indices) = [];
fill_y(nan_indices) = [];
h_fill = fill(fill_x - time_start, fill_y, fill_color);
set(h_fill, 'FaceAlpha', 0.2, 'EdgeColor', 'none'); % Set the transparency and remove the edge
h_TLE = semilogy(temp_strc.time_all-time_start,temp_strc.y_all,'-', 'Color', plot_color, 'LineWidth', 2.0);
xlim([0,time_stop-time_start]);
xlabel('Time [day]'); ylabel('da/dt [m/day]');
legend([h_TLE,h_act,h_opt],{'Actual Data','Theoretical Data','Data of AEID Model'},...
    'NumColumns',3,'Location', 'northoutside');
set(gca,'FontSize',14); set(gca,'FontName','Times New Roman');


% Residual plot and ion density
res_model = log10(Dadt_TLE)-log10(Dadt_model);
res_orign = log10(Dadt_TLE)-log10(Dadt_theor);
subplot(2,1,2)
yyaxis left
h_reso = plot(time_dadt,res_orign,'k-','LineWidth',1.5);
hold on; grid on; box on;
h_resm = plot(time_dadt,res_model,'b-','LineWidth',1.5);
xlim([0,time_stop-time_start]);  
xlabel('Time [day]'); ylabel('RE (log_{10})');
set(gca,'FontSize',14); set(gca,'FontName','Times New Roman');
% Density comparison
yyaxis right
plot(time_dadt,track_A.ni,'LineWidth',1);
hold on; grid on; box on;
%     semilogy(time_dadt,ni_smooth,'-','LineWidth',1);
xlim([0,time_stop-time_start]); 
ylabel('Ni [cm^{-3}]');
legend([h_reso,h_resm],{'RE of Theoretical Model','RE of AEID Model'},...
    'NumColumns',2,'Location', 'northoutside');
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

function total_error = combinedObjectiveFunction(c_params, Data_All)
    total_error = 0;
    for i = 1:length(Data_All)
        elem   = Data_All{i}.elem;
        track  = Data_All{i}.track;
        y_star = Data_All{i}.y_star;
        % Generate the model prediction
        [~,~,y_model,~] ...
            = ComputeOptimization_Theta_Gradient_Revise(c_params,elem,track);
        % Use RMSE as the loss
        temp_error = sqrt(mean((y_model-y_star).^2));
        total_error = total_error + temp_error;
    end
end
