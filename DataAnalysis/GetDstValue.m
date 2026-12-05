function output = GetDstValue(allData,year,month,day,varargin)
% GETDSTVALUE Retrieve the corresponding data from the structure by the input time
% Inputs:
%   allData - Structure array containing the fields year, month, data, average
%   year    - Year
%   month   - Month
%   day     - Day
%   varargin - Optional argument: hour (1-24)
% Outputs:
%   output  - Daily mean (without the hour input) or hourly value (with the hour input)

% Argument validation
if nargin < 4
    error('Year, month and day are required inputs');
end

% Find the structure entry matching the year and month
idx = find([allData.year] == year & [allData.month] == month, 1);

if isempty(idx)
    warning('No data found for %d-%d', year, month);
    output = NaN;
    return;
end

% Extract the data of the target month
targetData = allData(idx);

% Validate the date
maxDays = size(targetData.data, 1);
if day < 1 || day > maxDays
    warning('Day %d is out of range (1-%d)', day, maxDays);
    output = NaN;
    return;
end

% Handle the optional hour input
if ~isempty(varargin)
    hour = varargin{1};
    % Validate the hour
    if hour < 1
        hour = 1;
    end
    % Return the hourly value
    output = targetData.data(day, hour);
else
    % Return the daily mean
    output = targetData.average(day);
end

end