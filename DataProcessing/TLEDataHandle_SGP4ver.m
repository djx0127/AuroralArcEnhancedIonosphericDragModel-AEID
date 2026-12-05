function [time,julian_time, sma, ecc, inc, raan, argp, M, r] = TLEDataHandle_SGP4ver(filename, start_date, end_date)
%==========================================================================
% Description:
%   This function reads a Two-Line Element (TLE) file and extracts the
%   corresponding orbital elements within a specified time range.
%   It parses the TLE format, converts epochs to datetime, computes the
%   semi-major axis (recovered by SGP4), and outputs the filtered orbital data.
%
% Inputs:
%   filename    - Path to the TLE file
%   start_date  - Start date (datetime object)
%   end_date    - End date (datetime object)
%
% Outputs:
%   time         - Time array (datetime)
%   julian_time  - Julian date
%   sma          - Semi-major axis [km]
%   ecc          - Eccentricity [-]
%   inc          - Inclination [deg]
%   raan         - Right Ascension of Ascending Node [deg]
%   argp         - Argument of Perigee [deg]
%   M            - Mean anomaly [deg]
%   r            - Orbital radius [km]
%==========================================================================
%
% Note for Revision:
%   mean semimajor axis is recovered by SGP4 propogation
%       a1   = (xke/xno)^(2/3)
%       del1 = 1.5*CK2*x3thm1/(a1^2*betao*betao2)
%       ao   = a1*(1 - del1*(1/3 + del1*(1 + 134/81*del1)))
%       delo = 1.5*CK2*x3thm1/(ao^2*betao*betao2)
%       a0'' = ao/(1 - delo)

%% -------------------- File Reading --------------------
% Read TLE file content and split into lines
data = fileread(filename);
lines = strsplit(data, '\n');

%% -------------------- Constants --------------------
mu = 398600.4418; % Earth's gravitational parameter [km^3/s^2]

%% -------------------- Initialization --------------------
time = [];
sma = [];
ecc = [];
inc = [];
raan = [];
argp = [];
M = [];

%% -------------------- TLE Parsing Loop --------------------
% Process TLE in pairs (Line 1 and Line 2)
for i = 1:length(lines)-1
    line1 = lines{i};
    line2 = lines{i+1};

    % Validate TLE format identifiers
    if ~strncmp(line1, '1 ', 2) || ~strncmp(line2, '2 ', 2)
        continue; % Skip invalid entries
    end

    %% -------- Epoch Extraction --------
    if length(line1) >= 32
        epoch_str = line1(19:32);

        % Parse epoch format: YYDDD.DDDDDDDD
        year_str = epoch_str(1:2);
        day_str = epoch_str(3:end);

        % Convert to full year
        year = str2double(year_str);
        day_of_year = str2double(day_str);

        % Handle the year (assuming years after 2000)
        if year < 57 % 57 corresponds to year 2057
            year = year + 2000;
        else
            year = year + 1900;
        end

        % Convert day of year to a datetime object
        base_date = datetime(year, 1, 0); % January 0 is equivalent to December 31 of the previous year
        time_val = base_date + days(day_of_year);

        % Extract all orbital elements from the second line
        if length(line2) >= 63
            % Extract inclination (characters 9-16)
            inc_str = line2(9:16);
            inclination = str2double(inc_str);

            % Extract right ascension of ascending node (characters 18-25)
            raan_str = line2(18:25);
            right_ascension = str2double(raan_str);

            % Extract eccentricity (characters 27-33, note the leading decimal point)
            ecc_str = line2(27:33);
            eccentricity = str2double(['0.' ecc_str]);

            % Extract argument of perigee (characters 35-42)
            argp_str = line2(35:42);
            argument_of_perigee = str2double(argp_str);

            % Extract mean anomaly (characters 44-51)
            M_str = line2(44:51);
            mean_anomaly = str2double(M_str);

            % Extract mean motion (characters 53-63)
            mean_motion_str = line2(53:63);
            mean_motion = str2double(mean_motion_str);

            % Skip abnormal lines to avoid SGP4 initialization errors
            if isnan(mean_motion) || mean_motion <= 0 || isnan(eccentricity)
                continue;
            end

            % ---------------- SGP4 initialization to recover mean elements ----------------
            % Assemble the inputs required by sgp4.m (angles in rad, mean motion in rad/min)
            satdata.xmo     = mean_anomaly * pi/180;
            satdata.xnodeo  = right_ascension * pi/180;
            satdata.omegao  = argument_of_perigee * pi/180;
            satdata.xincl   = inclination * pi/180;
            satdata.eo      = eccentricity;
            satdata.xno     = mean_motion * 2*pi/1440;

            % B* (mantissa in columns 54-59, exponent in columns 60-61); used only for
            % SGP4 initialization, the epoch mean elements are unaffected, but sgp4_mean reads this field
            if length(line1) >= 61
                bstar_m = str2double(line1(54:59));
                bstar_e = str2double(line1(60:61));
                if isnan(bstar_m), bstar_m = 0; end
                if isnan(bstar_e), bstar_e = 0; end
                satdata.bstar = bstar_m * 1e-5 * 10^bstar_e;
            else
                satdata.bstar = 0;
            end

            % Circular-orbit protection: the SGP4 drag term contains 1/e, so e=0 makes the
            % epoch mean elements NaN; this replacement affects only internal computation and the output ecc still uses the original TLE value
            if satdata.eo == 0
                satdata.eo = 1e-8;
            end

            % SGP4 mean elements in tsince=0
            [~, ~, meanel] = sgp4_mean(0, satdata);

            %% -------- Store Data --------
            time = [time; time_val];
            sma  = [sma;  meanel.a_km];
            ecc  = [ecc;  eccentricity];
            inc  = [inc;  inclination];
            raan = [raan; right_ascension];
            argp = [argp; argument_of_perigee];
            M    = [M;    mean_anomaly];
        end
    end
end

%% -------------------- Time Sorting and dedupulicating --------------------
% For the same epoch cluster, keep the last entry (most recently published) in the file
mjd0 = datenum(time) - 678942;
[~, isort] = sortrows([mjd0, (1:numel(mjd0))']);
time = time(isort);
sma = sma(isort); ecc = ecc(isort); inc = inc(isort);
raan = raan(isort); argp = argp(isort); M = M(isort);
mjd_all = mjd0(isort);
keep = [diff(mjd_all) > 1e-6; true];
time = time(keep);
sma = sma(keep); ecc = ecc(keep); inc = inc(keep);
raan = raan(keep); argp = argp(keep); M = M(keep);

%% -------------------- Time Filtering --------------------
% Select data within the specified time window
time_mask = (time >= start_date) & (time <= end_date);
time = time(time_mask);
sma = sma(time_mask);
ecc = ecc(time_mask);
inc = inc(time_mask);
raan = raan(time_mask);
argp = argp(time_mask);
M = M(time_mask);

%% -------------------- Time Conversion --------------------
% Convert datetime to Julian date
julian_time = juliandate(time);

%% -------------------- Radius Computation --------------------
% Compute orbital radius (approximate from orbital elements)
r = sma.*(1-ecc.^2)./(1+ecc.*cosd(argp));

end
