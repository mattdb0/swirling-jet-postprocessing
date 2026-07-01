% =========================================================================
% Script: main_morphology_analysis.m
% 
% Purpose:
%   Automated MATLAB pipeline for the steady-state morphological analysis 
%   of a solid swirling jet. This script ingests native interface point 
%   cloud data directly from the Basilisk solver, extracts the continuous 
%   outer geometric envelope using a percentile filter, and calculates 
%   the primary Breakup Length (Lb) and the effective Spray Half-Angle.
%
% Inputs:
%   - Raw spatial point cloud data (.dat) containing the exact 
%     liquid-gas interface coordinates natively tracked by Basilisk.
%
% Outputs:
%   - Console Report: Primary Breakup Length (Lb) [mm].
%   - Console Report: Calculated Spray Half-Angle [degrees].
%   - Figure 3.4: Solid Swirling Jet Morphology & Breakup Plot, featuring
%     the interface scatter, computed envelope, and linear regression.
%
% Dependencies:
%   - Statistics and Machine Learning Toolbox (for prctile)
% =========================================================================

clc; clear; close all;

%% 1. PHYSICAL PARAMETERS AND DIRECTORY SETUP
file_name = './data/sample/sample_interface_0008.dat';

% Spatial and nominal analysis parameters
num_bins         = 800;       
x_start_ang      = 0.0005;    
safety_delta     = 0.0005;    
deriv_threshold  = 0.5;       
nom_semi_angle_deg = 30;      
percentile_R     = 98;        

fprintf('Initializing morphological analysis on file: %s\n', file_name);
fprintf('------------------------------------------------------------\n');

%% 2. DATA INGESTION AND ERROR HANDLING
if ~isfile(file_name)
    error('ERROR: The file %s was not found in the current directory.', file_name);
end

try
    data = readmatrix(file_name);
    if isempty(data)
        error('The file is empty.');
    end
catch ME
    error('ERROR during file reading: %s', ME.message);
end

X = data(:, 1); 
Y = data(:, 2); 
Z = data(:, 3);

% Dynamic downsampling for visualization performance
skip_pts = max(1, floor(length(X) / 200000)); 

%% 3. CYLINDRICAL COORDINATE TRANSFORMATION
R = sqrt(Y.^2 + Z.^2);

%% 4. OUTER ENVELOPE EXTRACTION AND FILTERING
x_min = min(X);
x_max = max(X);
x_edges = linspace(x_min, x_max, num_bins + 1);
x_centers = x_edges(1:end-1) + diff(x_edges)/2;

bin_idx = discretize(X, x_edges);
valid_idx = ~isnan(bin_idx);

% Extract the outer geometric boundary using a robust percentile filter
R_max_raw = accumarray(bin_idx(valid_idx), R(valid_idx), [num_bins 1], @(v) prctile(v, percentile_R), NaN);
window_size = max(3, floor(num_bins / 100)); 
R_max = smoothdata(R_max_raw, 'movmean', window_size, 'omitnan');

%% 5. ADVANCED BREAKUP LENGTH (Lb) IDENTIFICATION
count_bins = accumarray(bin_idx(valid_idx), 1, [num_bins 1]);
min_pts_core = 15; 

% Enforce physical continuity criteria
R_max_raw(count_bins < min_pts_core) = NaN;
R_max = smoothdata(R_max_raw, 'movmean', window_size, 'omitnan');

semi_angle_rad = nom_semi_angle_deg * (pi / 180);
expected_slope = tan(semi_angle_rad); 
dynamic_deriv_thresh = expected_slope * 2.5; 

% Kinematic discontinuity detection
dR_dx = gradient(R_max, x_centers');
search_zone = (x_centers' > 0.002); 

idx_break = find( (isnan(R_max) | abs(dR_dx) > dynamic_deriv_thresh) & search_zone, 1, 'first');

if ~isempty(idx_break)
    Lb = x_centers(idx_break);
    fprintf('Primary Breakup (Lb) identified at: %.4f mm\n', Lb * 1000);
else
    warning('The jet remains continuous up to the analyzed domain limit.');
    Lb = x_max;
end

%% 6. SPRAY HALF-ANGLE CALCULATION
initial_buffer = 0.0015; 
final_buffer   = 0.001;  

x_start_ang = initial_buffer;
x_end_ang   = Lb - final_buffer;

% Fallback condition for extremely short intact lengths
if x_end_ang <= x_start_ang + 0.0005
    x_start_ang = Lb * 0.4;
    x_end_ang   = Lb * 0.8;
end

idx_fit = (x_centers' >= x_start_ang) & (x_centers' <= x_end_ang) & ~isnan(R_max);
x_fit = x_centers(idx_fit)';
R_fit = R_max(idx_fit);

if length(x_fit) > 5
    p = polyfit(x_fit, R_fit, 1);
    m_calc = p(1);
    q_calc = p(2);
    
    spray_half_angle_deg = atan(m_calc) * 180 / pi;
    fprintf('Calculated Spray Half-Angle: %.2f degrees\n', spray_half_angle_deg);
else
    warning('Insufficient points in the stabilized region for linear regression.');
    spray_half_angle_deg = NaN;
end

%% 7. PROFESSIONAL PLOTS (OPTIMIZED FOR LATEX)
% Categorical Color Palette
color_vof  = [0.30, 0.75, 0.93];  % Light Blue (Interface)
color_rmax = [0.00, 0.45, 0.74];  % Dark Blue (Outer Envelope)
color_fit  = [0.93, 0.69, 0.13];  % Ocher Yellow (Stabilized Region)
color_line = [0.85, 0.33, 0.10];  % Red/Orange (Linear Fit)
color_lb   = [0.49, 0.18, 0.56];  % Purple (Breakup Line)

% -------------------------------------------------------------------------
% FIGURE 3.4: Solid Swirling Jet Morphology & Breakup
% -------------------------------------------------------------------------
fig34 = figure('Name', 'Figure 3.4: Jet Morphology', 'Color', 'w', 'Position', [100 200 1000 500]);

% A. Original Point Cloud Scatterplot (Reduced Alpha)
scatter(X(1:skip_pts:end) * 1000, R(1:skip_pts:end) * 1000, 3, ...
    'MarkerFaceColor', color_vof, 'MarkerEdgeColor', 'none', ...
    'MarkerFaceAlpha', 0.20, 'DisplayName', '\textbf{Native Interface Data}');
hold on; grid on;

% B. Envelope Line R_max(x)
plot(x_centers * 1000, R_max * 1000, '-', 'Color', color_rmax, ...
    'LineWidth', 2.0, 'DisplayName', '\textbf{$\mathbf{R_{max}(x)}$}');

% C. Highlight Regression Interval
plot(x_fit * 1000, R_fit * 1000, '-', 'Color', color_fit, 'LineWidth', 3.5, ...
    'DisplayName', '\textbf{Stabilized Region}');

% D. Extended Interpolating Line
x_line = linspace(0, Lb, 100) * 1000;
R_line = (m_calc * (x_line/1000) + q_calc) * 1000;
label_fit = sprintf('\\textbf{Linear Fit ($\\mathbf{\\theta_{calc}/2 = %.1f^\\circ \\ | \\ \\theta_{nom}/2 = %.1f^\\circ}$)}', spray_half_angle_deg, nom_semi_angle_deg);
plot(x_line, R_line, '--', 'Color', color_line, 'LineWidth', 2.0, 'DisplayName', label_fit);

% E. Vertical Line at Breakup Point (Lb)
label_lb = sprintf('\\textbf{Primary Breakup, $\mathbf{L_b = %.2f \\ }$mm}', Lb * 1000);
plot([Lb Lb]*1000, [0 max(R_max*1000)*1.2], '-.', 'Color', color_lb, 'LineWidth', 2.0, ...
    'DisplayName', label_lb);

% Axes Limits (X fixed at 10 mm for consistency across time-steps)
xlim([0, 10]); 
ylim([0, max(R_max * 1000) * 1.15]);

% Bold Labels Formatted for LaTeX
xlabel('\textbf{Axial Position, $\mathbf{x}$ [mm]}', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('\textbf{Radial Position, $\mathbf{r}$ [mm]}', 'Interpreter', 'latex', 'FontSize', 14);

% LaTeX Formatted Legend
legend('Interpreter', 'latex', 'Location', 'southeast', 'Box', 'off', 'FontSize', 12);

% Plot Aesthetics
box on;
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'TickDir', 'out', ...
    'LineWidth', 1.2, 'XMinorTick', 'on', 'GridAlpha', 0.15, 'MinorGridAlpha', 0.05);

fprintf('Analysis completed. LaTeX-optimized plot generated successfully.\n');
