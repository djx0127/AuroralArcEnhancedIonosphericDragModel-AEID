% =========================================================================
% Correlation Between Satellite Drag and F10.7 for the YG Constellation
%
% Description:
% This script loads the reconstructed drag datasets of the YG satellites,
% normalizes the tangential drag acceleration by the area-to-mass ratio,
% merges the data of the constellation, and compares the long-term drag
% level with the F10.7 solar radio flux. A binned mean of the drag is
% computed in log space together with its one-sigma band.
% =========================================================================

clear;
close all;

%% ------------------------------------------------------------------------
% 1. AREA-TO-MASS RATIO
% ------------------------------------------------------------------------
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

%% ------------------------------------------------------------------------
% 2. TLE DATA LOADING - UNIFIED MANAGEMENT WITH CELL ARRAYS
% ------------------------------------------------------------------------
% All data read by MATLAB
TLE_data_files = {
    '../Dataset/RegressionDataRevise2/YG9_IRIData.mat', 'YG-9';
    '../Dataset/RegressionDataRevise2/YG16_IRIData.mat', 'YG-16';
    '../Dataset/RegressionDataRevise2/YG17_IRIData.mat', 'YG-17';
    '../Dataset/RegressionDataRevise2/YG20_IRIData.mat', 'YG-20';
    '../Dataset/RegressionDataRevise2/YG25_IRIData.mat', 'YG-25';
    '../Dataset/RegressionDataRevise2/YG31-2_IRIData.mat', 'YG-31-2';
    '../Dataset/RegressionDataRevise2/YG31-3_IRIData.mat', 'YG-31-3';
    '../Dataset/RegressionDataRevise2/YG31-4_IRIData.mat', 'YG-31-4';
};

% Split the data read by MATLAB into the A/B/C satellites of each formation
% Preallocate cell arrays to store all data
all_TLE_data = cell(length(TLE_data_files), 3); % Each row is a file, each column is A/B/C data
legend_labels = cell(length(TLE_data_files), 3);
% Initialize the merged time and force structures
time_str = struct();
ft_str = struct();

for i = 1:length(TLE_data_files)
    filename = TLE_data_files{i,1};
    satellite_name = TLE_data_files{i,2};
    
    % Load the A, B and C datasets
    load(filename, 'Data_A');
    load(filename, 'Data_B');
    load(filename, 'Data_C');
    
    all_TLE_data{i,1} = Data_A;
    all_TLE_data{i,2} = Data_B;
    all_TLE_data{i,3} = Data_C;
    
    
    % 1. Obtain the raw ft data
    ft_A_raw = all_TLE_data{i,1}.ft;
    ft_B_raw = all_TLE_data{i,2}.ft;
    ft_C_raw = all_TLE_data{i,3}.ft;
    
    % 2. Normalization
    if contains(satellite_name, 'YG-31')
        ft_A_norm = ft_A_raw * c_SvM21;
        ft_B_norm = ft_B_raw * c_SvM22;
        ft_C_norm = ft_C_raw * c_SvM22;
        fprintf('The ft data of %s have been normalized.\n', satellite_name);
    else
        ft_A_norm = ft_A_raw;
        ft_B_norm = ft_B_raw;
        ft_C_norm = ft_C_raw;
        fprintf('The ft data of %s are kept unchanged (reference baseline).\n', satellite_name);
    end
    
    % Merge the times and forces of the A/B/C satellites into one structure
    time_str.(['timeA' num2str(i)]) = all_TLE_data{i,1}.t_jday;
    time_str.(['timeB' num2str(i)]) = all_TLE_data{i,2}.t_jday;
    time_str.(['timeC' num2str(i)]) = all_TLE_data{i,3}.t_jday;
    % Merge the normalized force data (ft)
    ft_str.(['ftA' num2str(i)]) = ft_A_norm;
    ft_str.(['ftB' num2str(i)]) = ft_B_norm;
    ft_str.(['ftC' num2str(i)]) = ft_C_norm;
    all_TLE_data{i,1}.ft_norm = ft_A_norm;
    all_TLE_data{i,2}.ft_norm = ft_B_norm;
    all_TLE_data{i,3}.ft_norm = ft_C_norm;
end

%% ------------------------------------------------------------------------
% 3. SEMI-MAJOR AXIS AND DRAG OF ALL SATELLITES
% ------------------------------------------------------------------------
tjd_start = min([all_TLE_data{1,1}.t_jday(1),  all_TLE_data{1,2}.t_jday(1),  all_TLE_data{1,3}.t_jday(1)]);% Time origin
tjd_stop  = max([all_TLE_data{8,1}.t_jday(end),all_TLE_data{8,2}.t_jday(end),all_TLE_data{8,3}.t_jday(end)]);
figure
subplot(3,1,1)
hold on; grid on; box on;
colors = lines(size(all_TLE_data, 1)); % Assign a different color to each file
lg = zeros(1,size(all_TLE_data, 1));
for i = 1:size(all_TLE_data, 1)  % Loop over each file
    for j = 1:3  % Loop over the A, B and C datasets
        data_struct = all_TLE_data{i,j};
        % Plot the semi-major axis
        lg(i) = plot(data_struct.t_jday-tjd_start, data_struct.sma,'.', 'MarkerSize', 8, 'Color', colors(i,:));
    end
end
% legend(lg,{'YG-9', 'YG-16', 'YG-17','YG-20','YG-25','YG-31-2','YG-31-3','YG-31-4'});
xlabel('Time [day]'); ylabel('\ita \rm[km]');
xlim([0,tjd_stop-tjd_start]);
set(gca,'FontSize',14); set(gca,'FontName','Times New Roman');

subplot(3,1,2)
colors = lines(size(all_TLE_data, 1)); % Assign a different color to each file
lg = zeros(1,size(all_TLE_data, 1));
for i = 1:size(all_TLE_data, 1)  % Loop over each file
    for j = 1:3  % Loop over the A, B and C datasets
        data_struct = all_TLE_data{i,j};
        % Plot the tangential force
        lg(i) = semilogy(data_struct.t_jday-tjd_start, data_struct.ft_norm,'.', 'MarkerSize', 8, 'Color', colors(i,:));
        hold on; grid on; box on;
    end
end
% legend(lg,{'YG-9', 'YG-16', 'YG-17','YG-20','YG-25','YG-31-2','YG-31-3','YG-31-4'});
xlabel('Time [day]'); ylabel('\itf_t \rm[N/kg]');
xlim([0,tjd_stop-tjd_start]);
set(gca,'FontSize',14); set(gca,'FontName','Times New Roman');

subplot(3,1,3)
colors = lines(size(all_TLE_data, 1)); % Assign a different color to each file
lg = zeros(1,size(all_TLE_data, 1));
for i = 1:size(all_TLE_data, 1)  % Loop over each file
    for j = 1:3  % Loop over the A, B and C datasets
        data_struct = all_TLE_data{i,j};
        % Plot the tangential force
        F107_track = data_struct.F107(:,1);
        lg(i) = plot(data_struct.t_jday-tjd_start, F107_track,'.', 'MarkerSize', 8, 'Color', colors(i,:));
        hold on; grid on; box on;
    end
end
legend(lg,{'YG-9', 'YG-16', 'YG-17','YG-20','YG-25','YG-31-2','YG-31-3','YG-31-4'});
xlabel('Time [day]'); ylabel('F107 [sfu]');
xlim([0,tjd_stop-tjd_start]);
set(gca,'FontSize',14); set(gca,'FontName','Times New Roman');

%% ------------------------------------------------------------------------
% 4. ION AND ELECTRON DENSITY OF ALL SATELLITES
% ------------------------------------------------------------------------
figure(2)
subplot(2,1,1)
hold on; grid on; box on;
colors = lines(size(all_TLE_data, 1)); % Assign a different color to each file
lg = zeros(1,size(all_TLE_data, 1));
for i = 1:size(all_TLE_data, 1)  % Loop over each file
    for j = 1:3  % Loop over the A, B and C datasets
        data_struct = all_TLE_data{i,j};
        Ni_track = data_struct.Ni_O(:,1);
        % Plot the semi-major axis
        lg(i) = semilogy(data_struct.t_jday-tjd_start, Ni_track,'.', 'MarkerSize', 8, 'Color', colors(i,:));
    end
end
% legend(lg,{'YG-9', 'YG-16', 'YG-17','YG-20','YG-25','YG-31-2','YG-31-3','YG-31-4'});
xlabel('Time [day]'); ylabel('\itN_i \rm[m^{-3}]');
xlim([0,tjd_stop-tjd_start]);
set(gca,'FontSize',14); set(gca,'FontName','Times New Roman');

subplot(2,1,2)
hold on; grid on; box on;
colors = lines(size(all_TLE_data, 1)); % Assign a different color to each file
lg = zeros(1,size(all_TLE_data, 1));
for i = 1:size(all_TLE_data, 1)  % Loop over each file
    for j = 1:3  % Loop over the A, B and C datasets
        data_struct = all_TLE_data{i,j};
        Ne_track = data_struct.Ne(:,1);
        % Plot the semi-major axis
        lg(i) = semilogy(data_struct.t_jday-tjd_start, Ne_track,'.', 'MarkerSize', 8, 'Color', colors(i,:));
    end
end
legend(lg,{'YG-9', 'YG-16', 'YG-17','YG-20','YG-25','YG-31-2','YG-31-3','YG-31-4'});
xlabel('Time [day]'); ylabel('\itN_e \rm[m^{-3}]');
xlim([0,tjd_stop-tjd_start]);
set(gca,'FontSize',14); set(gca,'FontName','Times New Roman');

%% ------------------------------------------------------------------------
% 5. BINNED DRAG STATISTICS AND F10.7 COMPARISON
% ------------------------------------------------------------------------
% --- 1. Data merging ---
% Extract and merge all times and normalized ft data from the structures
all_times_jd = [];
all_ft_values = [];
% Get all field names of the ft_str structure
ft_fields = fieldnames(ft_str);
for k = 1:length(ft_fields)
    % Get the current ft field name and the corresponding time field name
    current_ft_field = ft_fields{k};
    current_time_field = strrep(current_ft_field, 'ft', 'time');

    % Extract the data and append it to the main arrays
    all_times_jd = [all_times_jd; time_str.(current_time_field)];
    all_ft_values = [all_ft_values; ft_str.(current_ft_field)];
end
% Remove any possible NaN or Inf values
valid_indices = isfinite(all_times_jd) & isfinite(all_ft_values) & (all_ft_values >= 1e-12);
all_times_jd = all_times_jd(valid_indices);
all_ft_values = all_ft_values(valid_indices);
% --- 2. Time binning and statistics ---
% Width of the time bins (unit: day). Adjust this value to change the smoothing level.
bin_width_days = 50; 
time_bins = floor(min(all_times_jd)) : bin_width_days : ceil(max(all_times_jd));
% Preallocate arrays to store the statistics
mean_ft = nan(length(time_bins) - 1, 1);
upper_bound = nan(length(time_bins) - 1, 1);
lower_bound = nan(length(time_bins) - 1, 1);
std_ft = nan(length(time_bins) - 1, 1);
time_centers = nan(length(time_bins) - 1, 1);
fprintf('\nComputing the time-series statistics...\n');
for k = 1:length(time_bins) - 1
    % Find the indices of the data points falling in the current time bin
    indices_in_bin = (all_times_jd >= time_bins(k)) & (all_times_jd < time_bins(k+1));
    
    % Compute the statistics if the bin contains data points
    if any(indices_in_bin)
        ft_in_bin = all_ft_values(indices_in_bin);
        log_ft = log10(ft_in_bin);
        mu = mean(log_ft);
        sigma = std(log_ft);
        
        mean_ft(k) = 10^mu;
        upper_bound(k) = 10^(mu + sigma);
        lower_bound(k) = 10^(mu - sigma);
        time_centers(k) = (time_bins(k) + time_bins(k+1)) / 2; % Use the bin center as the time point
    end
end

% Merge the F10.7 data of all satellites
all_times_F107 = [];
all_F107_values = [];
all_dadt_app = [];
all_dadt_act = [];


for i = 1:size(all_TLE_data,1)
    for j = 1:3

        data_struct = all_TLE_data{i,j};

        t_jd = data_struct.t_jday;
        F107_track = data_struct.F107(:,1);
%         dadt_app_track = data_struct.dadt_app;
%         dadt_act_track = data_struct.dadt_act;

        all_times_F107  = [all_times_F107; t_jd];
        all_F107_values = [all_F107_values; F107_track];
%         all_dadt_app = [all_dadt_app;dadt_app_track];
%         all_dadt_act = [all_dadt_act;dadt_act_track];
    end
end

% Plotting
figure(3)
yyaxis left
hold on; grid on; box on;
plot_color = [0, 0.4470, 0.7410];
fill_color = plot_color;
fill_alpha = 0.3;
fill_x = [time_centers; flipud(time_centers)];
fill_y = [upper_bound; flipud(lower_bound)];
nan_indices = isnan(fill_x) | isnan(fill_y);
fill_x(nan_indices) = [];
fill_y(nan_indices) = [];
h_fill = fill(fill_x - tjd_start, fill_y, fill_color);
set(h_fill, 'FaceAlpha', fill_alpha, 'EdgeColor', 'none'); % Set the transparency and remove the edge
h_mean = plot(time_centers - tjd_start, mean_ft, '-', 'Color', plot_color, 'LineWidth', 2.0);
set(gca, 'YScale', 'log');
xlabel('Time [day]'); ylabel('\itf_t \rm[N/kg]');
xlim([0, tjd_stop - tjd_start]); % Use the same X-axis range as the previous figures
set(gca, 'FontSize', 14, 'FontName', 'Times New Roman');

yyaxis right
h_F107 = plot(all_times_F107 - tjd_start, all_F107_values, '.', 'MarkerSize', 6);
legend([h_mean, h_fill, h_F107], {'Mean Value of \itf_t', 'Standard Deviation Range', 'F107'}, 'Location', 'northwest','NumColumns',3);
xlabel('Time [day]'); ylabel('F107 [sfu]');
xlim([0,tjd_stop-tjd_start]);
set(gca,'FontSize',14); set(gca,'FontName','Times New Roman');
