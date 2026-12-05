function [time_rank, ft_rank] = TimeNForce_Reranking(time_str, ft_str)
% Input the structures storing the time series and the force series
% Output the merged time series and force series, with the elements of the two structures reordered chronologically

% Get all field names of the structures
time_fields = fieldnames(time_str);
ft_fields = fieldnames(ft_str);

% Check whether the input structures match
if length(time_fields) ~= length(ft_fields)
    error('The number of fields in the time structure and the force structure does not match');
end

% Initialize the merged arrays
all_times = [];
all_forces = [];
field_indices = []; % Records which field each data point comes from

% Merge all time points and the corresponding force values
for i = 1:length(time_fields)
    % Get the time series and force series of the current field
    current_times = time_str.(time_fields{i});
    current_forces = ft_str.(ft_fields{i});
    
    % Check whether the lengths are consistent
    if length(current_times) ~= length(current_forces)
        error(['Length mismatch between the time series and the force series: ' time_fields{i}]);
    end
    
    % Append to the merged arrays
    all_times = [all_times; current_times];
    all_forces = [all_forces; current_forces];
    field_indices = [field_indices, repmat(i, 1, length(current_times))];
end

% Sort by time
[sorted_times, sort_idx] = sort(all_times);
sorted_forces = all_forces(sort_idx);

time_rank = sorted_times;
ft_rank = sorted_forces;
end