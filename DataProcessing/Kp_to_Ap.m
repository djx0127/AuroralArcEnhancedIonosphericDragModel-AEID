function ap = Kp_to_Ap(kp_numeric)
% Kp_to_Ap_interp Converts numeric Kp to Ap using interpolation.
%   This provides a robust and general way to handle lookup tables.
% Define the static lookup table breakpoints (x-axis) and values (y-axis)
persistent kp_breakpoints ap_values;
if isempty(kp_breakpoints)
    % The Kp values corresponding to each Ap step (0, 1/3, 2/3, 1, ...)
    kp_breakpoints = (0:27) / 3; 
    
    % The corresponding Ap values
    ap_values = [0, 2, 3, 4, 5, 6, 7, 9, 12, 15, 18, 22, 27, 32, ...
                 39, 48, 56, 67, 80, 94, 111, 132, 154, 179, 207, ...
                 236, 300, 400];
end
% --- Core Conversion Logic (Vectorized) ---
% Use 'nearest' interpolation for step-wise lookup.
% 'extrap' ensures values outside the range get mapped to the nearest end.
ap = interp1(kp_breakpoints, ap_values, kp_numeric, 'nearest', 'extrap');
end