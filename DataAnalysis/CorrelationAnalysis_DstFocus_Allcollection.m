% =========================================================================
% Correlation Between Satellite Drag and Dst for the YG Constellation
%
% Description:
% This script loads the reconstructed drag datasets of the YG satellites,
% normalizes the tangential drag acceleration by the area-to-mass ratio,
% merges all satellites into a single chronological series, and compares
% the 6-hour mean drag with the Dst index. The drag series is resampled on
% 12-hour nodes, smoothed, and one-sigma statistics are retained.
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
% 2. DATA LOADING
% ------------------------------------------------------------------------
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

% Load the Dst data
load('../Dataset/DstData/DstData_2011to2024.mat');
tjd_start = min([all_TLE_data{1,1}.t_jday(1),  all_TLE_data{1,2}.t_jday(1),  all_TLE_data{1,3}.t_jday(1)]);% Time origin
tjd_stop  = max([all_TLE_data{8,1}.t_jday(end),all_TLE_data{8,2}.t_jday(end),all_TLE_data{8,3}.t_jday(end)]);


%% ------------------------------------------------------------------------
% 3. AVERAGE Dst OF THE PREVIOUS 6 HOURS AT EACH NODE
% ------------------------------------------------------------------------
% Reorder the times and forces of the three satellites chronologically into a single array
[time_rank, ft_rank] = TimeNForce_Reranking(time_str, ft_str);
time_flag_start = time_rank(1);
time_flag_stop  = time_rank(end);
time_mask = ( (time_rank)>time_flag_start ) ...
    & ( (time_rank)<time_flag_stop );
time_new = time_rank(time_mask);
ft_new   = abs(ft_rank(time_mask));
% Start date and the corresponding Julian day
[year0,mon0,day0,~,~,~] = invjday ( time_flag_start );
[year1,mon1,day1,~,~,~] = invjday ( time_flag_stop );
time_start = JDAY(year0,mon0,day0,0,0,0);
time_stop = JDAY(year1,mon1,day1,0,0,0);
time_interval = 12/24;
time_nodes = (time_start:time_interval:time_stop)';
% Initialize the arrays
len_new = length(time_nodes);
Dst_6h_avg = zeros(len_new,1); % 6-hour mean Dst
ft_6h_avg = zeros(len_new, 1);
ft_6h_std = zeros(len_new, 1); % Standard deviation used for the error bars
time_display = time_nodes - time_rank(1);

for idx = 1:len_new
    time_current = time_nodes(idx);
    window_start = time_current-time_interval;
    window_stop  = time_current;
%     [yr0,mn0,dy0,hr0,~,~] = invjday ( window_start );
%     [yr1,mn1,dy1,hr1,~,~] = invjday ( window_stop );
    window_mask = (time_new>=window_start) & (time_new<window_stop);
    % Take the mean of all ft points within the 6 h before this epoch; set NaN if there is no point
    ft_in_window = ft_new(window_mask);
    if ~isempty(ft_in_window)
        ft_6h_avg(idx) = mean(ft_in_window);
        ft_6h_std(idx) = std(ft_in_window);
        if ft_6h_avg(idx)>1e-6
            ft_6h_avg(idx) = NaN;
            ft_6h_std(idx) = NaN;
        end
    else
        ft_6h_avg(idx) = NaN;
        ft_6h_std(idx) = NaN;
    end
    % Take the mean Dst of the 6 h before this epoch
    Dst_6h_avg(idx) = GetEachDstData(allData,time_current,24,12);
end

ft_sm = smoothdata(ft_6h_avg,'rlowess',20); 
Dst_sm = smoothdata(Dst_6h_avg,'rlowess',20);
%% ------------------------------------------------------------------------
% 4. VISUALIZATION
% ------------------------------------------------------------------------
figure
% Left vertical axis: tangential acceleration (ft)
yyaxis left
h_ft = semilogy(time_display, ft_6h_avg,'-','LineWidth',1); hold on; grid on;
% semilogy(time_display, ft_sm,'r-','LineWidth',1);
% xlim([time_display(1),time_display(end)])
xlim([0,tjd_stop-tjd_start]); ylim([1e-10,1e-6]);
ylabel('\itf_t \rm[N/kg]', 'FontSize', 14);
set(gca,'FontSize', 14, 'FontName', 'Times New Roman');

% Right vertical axis: Dst index
yyaxis right
% Plot the Dst data
h_Dst = plot(time_display, -Dst_6h_avg, 'k-', 'LineWidth', 1); hold on; grid on;
% plot(time_display, -Dst_sm, 'g-', 'LineWidth', 1);
ylabel('-Dst [nT]', 'FontSize', 14);
ylim([-50,250]);
legend([h_ft, h_Dst], {'\itf_t', 'Dst index'}, 'Location', 'northwest','NumColumns',3);
set(gca, 'YColor', 'black', 'FontSize', 14, 'FontName', 'Times New Roman');
hold on; grid on;
% Figure appearance
xlabel('Real Time', 'FontSize', 14, 'FontWeight', 'bold');

%% ------------------------------------------------------------------------
% 5. SUBFUNCTIONS
% ------------------------------------------------------------------------
function Dst = GetEachDstData(allData,time_day,start_Dt,stop_Dt)
% Obtain the mean Dst of the corresponding time series; Dt is the number of hours before the current epoch
len_time = length(time_day);
Dst = zeros(len_time,1);
Dt = start_Dt-stop_Dt;
time_nodes = linspace(time_day-start_Dt/24,time_day-(stop_Dt-1)/24,Dt);
len_hour = length(time_nodes);
temp = zeros(1,len_hour);
% Convert the time to year, month, day
for idx = 1:len_time
    for jdx = 1:len_hour
        [yr,mn,dy,hr,~,~] = invjday ( time_nodes(jdx) );
        temp(jdx) = GetDstValue(allData,yr,mn,dy,hr);
    end
    Dst(idx) = mean(temp);
end
end
