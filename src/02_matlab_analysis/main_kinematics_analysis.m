% =========================================================================
% Script: main_kinematics_analysis.m
% 
% Purpose:
%   Automated MATLAB data analysis pipeline for multiphase swirling jet 
%   simulations. This script ingests voxelized CSV data to validate mass 
%   conservation, compute angular/axial momentum fluxes (Swirl Numbers), 
%   and extract self-similar radial kinematic profiles.
%
% Inputs:
%   - Processed .csv files from the Python extraction pipeline.
%
% Outputs:
%   - Console Report: Dimensionless numbers (Re, We, Oh).
%   - Console Report: Stationarity mass flow checks.
%   - Figure 3.1: Mass Stationarity Plot.
%   - Figure 3.2: Local Swirl Number spatial evolution.
%   - Figure 3.3: Global Swirl Number spatial evolution.
%   - Figure 3.4: Dimensionless Radial Velocity Profiles.
%
% Dependencies:
%   - Statistics and Machine Learning Toolbox (Optional, for histcounts)
% =========================================================================

clear; clc; close all;

% Suppress table reading warnings for clean console output
warning('off', 'MATLAB:table:ModifiedAndSavedVarnames');

%% 1. PHYSICAL PARAMETERS AND DIRECTORY SETUP
folder_path = './data/sample/'; 
file_list = dir(fullfile(folder_path, '*.csv')); 
num_files = length(file_list);

if num_files == 0
    error('No CSV files found in the specified directory.');
end

% Thermophysical properties of the binary system (Water/Air at 20°C)
rho_l = 1000;                % Liquid Density (Water) [kg/m^3]
rho_g = 1.2;                 % Gas Density (Air) [kg/m^3]
mu_l  = 1e-3;                % Dynamic Viscosity (Water) [Pa*s]
sigma = 0.072;               % Surface Tension (Water-Air) [N/m]

% Geometry and Injection Setup
D_0 = 0.00119;               % Nominal Reference Diameter [m]
R_0 = D_0 / 2;               % Discharge Orifice Radius [m]
A_inlet = pi * R_0^2;        % Orifice Area [m^2]
m_dot_target = 30;           % Expected Plateau Mass Flow Rate [g/s]

%% 2. CALCULATE DIMENSIONLESS NUMBERS (Global Injection Parameters)
v_0 = (m_dot_target / 1000) / (rho_l * A_inlet); 
Re_nom = (rho_l * v_0 * R_0) / mu_l;
We_nom = (rho_l * (v_0^2) * R_0) / sigma;
Oh_nom = mu_l / sqrt(rho_l * sigma * R_0);

fprintf('====================================================================\n');
fprintf('           JET FLUID DYNAMIC IDENTITY CARD (z = 0)                  \n');
fprintf('====================================================================\n');
fprintf(' Nominal Velocity (v_0)   : %6.2f m/s\n', v_0);
fprintf(' Reynolds Number (Re)     : %6.0f     (Eq. 1.1)\n', Re_nom);
fprintf(' Weber Number (We)        : %6.0f     (Eq. 1.2)\n', We_nom);
fprintf(' Ohnesorge Number (Oh)    : %9.5f (Eq. 1.3)\n', Oh_nom);
fprintf('====================================================================\n\n');

%% 3. TASK 1: STATIONARITY CHECK (Eulerian Loop Over All Files)
fprintf('--- START TASK 1: Stationarity Check (Section z = 1 mm) ---\n');
z_target_m_dot = 0.001; 
m_dot_history = zeros(num_files, 1);

for t = 1:num_files
    filename = fullfile(folder_path, file_list(t).name);
    opts = detectImportOptions(filename);
    data = readtable(filename, opts);
    
    try
        if ismember('Points_0', data.Properties.VariableNames)
            X = data.Points_0; Y = data.Points_1; Z = data.Points_2;
            Ux = data.u_0; Uy = data.u_1; Uz = data.u_2;
        else
            X = data.x; Y = data.y; Z = data.z;
            Ux = data.u_x; Uy = data.u_y; Uz = data.u_z;
        end
        F = data.f; Vol = data.Volume;
    catch
        error('Column extraction error in file %s.', file_list(t).name);
    end
    
    H_cell = Vol.^(1/3);
    idx_slice = (Z - H_cell/2) < z_target_m_dot & (Z + H_cell/2) >= z_target_m_dot;
    
    f_s = F(idx_slice);
    uz_s = Uz(idx_slice); 
    A_s = Vol(idx_slice).^(2/3); 
    
    m_dot_history(t) = sum(f_s .* rho_l .* uz_s .* A_s) * 1000;
    fprintf('Timestep %02d | Calculated Mass Flow Rate: %5.2f g/s\n', t, m_dot_history(t));
end

%% 4. TASK 2: SWIRL AND MASS FLOW EVOLUTION (Single Timestep)
% =========================================================================
t_target = 1; % <-- SELECTED QUASI-STEADY TIMESTEP
% =========================================================================
fprintf('\n>>> Forced reload of data for Timestep %02d <<<\n', t_target);

filename = fullfile(folder_path, file_list(t_target).name);
opts = detectImportOptions(filename);
data = readtable(filename, opts);

if ismember('Points_0', data.Properties.VariableNames)
    X = data.Points_0; Y = data.Points_1; Z = data.Points_2;
    Ux = data.u_0; Uy = data.u_1; Uz = data.u_2;
else
    X = data.x; Y = data.y; Z = data.z;
    Ux = data.u_x; Uy = data.u_y; Uz = data.u_z;
end
F = data.f; Vol = data.Volume;
H_cell = Vol.^(1/3);

fprintf('\n--- START TASK 2: Momentum Fluxes, Swirl, and Flow Rates Analysis ---\n');
z_swirl_stations = 0 : 0.00025 : 0.0035; 
S_z_local = zeros(length(z_swirl_stations), 1);
S_z_global = zeros(length(z_swirl_stations), 1);
m_ax_z = zeros(length(z_swirl_stations), 1);   
m_rad_z = zeros(length(z_swirl_stations), 1);  
Gz_zero = 0; 

for iz = 1:length(z_swirl_stations)
    z_curr = z_swirl_stations(iz);
    
    idx_slice = (Z - H_cell/2) < z_curr & (Z + H_cell/2) >= z_curr;
    
    x_s = X(idx_slice); y_s = Y(idx_slice);
    ux_s = Ux(idx_slice); uy_s = Uy(idx_slice); uz_s = Uz(idx_slice);
    f_s = F(idx_slice); A_s = Vol(idx_slice).^(2/3);
    
    r_s = sqrt(x_s.^2 + y_s.^2);
    
    u_theta_s = zeros(size(r_s));
    u_rad_s = zeros(size(r_s));
    valid_r = r_s > 1e-9;
    
    u_theta_s(valid_r) = (uy_s(valid_r).*x_s(valid_r) - ux_s(valid_r).*y_s(valid_r)) ./ r_s(valid_r);
    u_rad_s(valid_r)   = (x_s(valid_r).*ux_s(valid_r) + y_s(valid_r).*uy_s(valid_r)) ./ r_s(valid_r);
    
    m_ax_z(iz)  = sum(f_s .* rho_l .* uz_s .* A_s) * 1000;
    m_rad_z(iz) = sum(f_s .* rho_l .* u_rad_s .* A_s) * 1000;
    
    total_area = sum(f_s .* A_s);
    
    if total_area > 0
        angular_momentum_flux = sum(f_s .* rho_l .* uz_s .* u_theta_s .* r_s .* A_s) / total_area;
        axial_momentum_flux   = sum(f_s .* rho_l .* (uz_s.^2) .* A_s) / total_area;
        
        if iz == 1
            Gz_zero = axial_momentum_flux;
        end
        
        S_z_local(iz)  = abs(angular_momentum_flux / (R_0 * axial_momentum_flux)); 
        S_z_global(iz) = abs(angular_momentum_flux / (R_0 * Gz_zero)); 
    else
        S_z_local(iz) = NaN; S_z_global(iz) = NaN;
    end
end
fprintf('Fluxes and flow rates calculated. Variables successfully stored.\n');

%% 5. TASK 3: STRUCTURED RADIAL PROFILE EXTRACTION
fprintf('\n--- START TASK 3: Generation of Self-Similar Radial Profiles ---\n');
z_rad_stations = [0.001, 0.002, 0.003]; 
color_map = lines(length(z_rad_stations));
num_bins = 50; 
r_edges = linspace(0, 0.0015, num_bins+1);
r_centers = r_edges(1:end-1) + diff(r_edges)/2;

Uz_profiles = NaN(num_bins, length(z_rad_stations));
Utheta_profiles = NaN(num_bins, length(z_rad_stations));
U_z_mean_local = zeros(length(z_rad_stations), 1); 

for iz = 1:length(z_rad_stations)
    z_curr = z_rad_stations(iz);
    
    idx_slice = (Z - H_cell/2) < z_curr & (Z + H_cell/2) >= z_curr;
    
    x_s = X(idx_slice); y_s = Y(idx_slice);
    ux_s = Ux(idx_slice); uy_s = Uy(idx_slice); uz_s = Uz(idx_slice);
    f_s = F(idx_slice); A_s = Vol(idx_slice).^(2/3);
    
    r_s = sqrt(x_s.^2 + y_s.^2);
    u_theta_s = zeros(size(r_s));
    valid_r = r_s > 1e-9;
    u_theta_s(valid_r) = (uy_s(valid_r).*x_s(valid_r) - ux_s(valid_r).*y_s(valid_r)) ./ r_s(valid_r);
    
    [~, ~, bin_idx] = histcounts(r_s, r_edges);
    in_range = bin_idx > 0;
    bin_idx = bin_idx(in_range);
    
    liquid_weight = f_s(in_range) .* A_s(in_range);
    
    sum_Uz_W = accumarray(bin_idx, uz_s(in_range) .* liquid_weight, [num_bins 1]);
    sum_Utheta_W = accumarray(bin_idx, abs(u_theta_s(in_range)) .* liquid_weight, [num_bins 1]); 
    sum_W = accumarray(bin_idx, liquid_weight, [num_bins 1]);
    
    valid_bins = sum_W > 1e-12; 
    
    total_W = sum(sum_W);
    if total_W > 0
        cum_W = cumsum(sum_W);
        valid_bins = valid_bins & (cum_W <= 0.95 * total_W);
    end
    
    Uz_profiles(valid_bins, iz) = sum_Uz_W(valid_bins) ./ sum_W(valid_bins);
    Utheta_profiles(valid_bins, iz) = sum_Utheta_W(valid_bins) ./ sum_W(valid_bins);
    
    if sum(sum_W) > 0
        U_z_mean_local(iz) = sum(sum_Uz_W) / sum(sum_W);
    else
        U_z_mean_local(iz) = 1; 
    end
end
fprintf('Radial kinematic profiles ready for visualization.\n');

%% ========================================================================
%% 6. PROFESSIONAL PLOTS (OPTIMIZED FOR LATEX)
%% ========================================================================
x_dimensionless = (z_swirl_stations / R_0);
valid_S = ~isnan(S_z_local);

% -------------------------------------------------------------------------
% FIGURE 3.1: Mass Stationarity Check
% -------------------------------------------------------------------------
figure('Name', 'Figure 3.1: Mass Flow', 'Color', 'w', 'Position', [100 200 600 450]);
plot(1:num_files, m_dot_history, '-ko', 'MarkerFaceColor', [0.8 0.8 0.8], 'MarkerSize', 6, 'LineWidth', 1.5);
hold on; grid on;
label_text = sprintf('$\\mathbf{\\dot{m}_{target} = %.0f}$ \\textbf{g/s}', m_dot_target);
yline(m_dot_target, 'r--', label_text, 'LineWidth', 2.0, 'Interpreter', 'latex', ...
    'LabelHorizontalAlignment', 'left', 'FontSize', 12);
xlabel('\textbf{Timestep [-]}', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('\textbf{Mass Flow Rate, $\mathbf{\dot{m}}$ [$\mathbf{g/s}$]}', 'Interpreter', 'latex', 'FontSize', 14);
ylim([0, max(m_dot_target*1.2, max(m_dot_history)*1.1)]);
xlim([1, num_files]); 
xticks(1:num_files);
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'TickDir', 'out', 'LineWidth', 1.2);

% -------------------------------------------------------------------------
% FIGURE 3.2: Local Swirl Number S_local(x)
% -------------------------------------------------------------------------
figure('Name', 'Figure 3.2: Local Swirl Number', 'Color', 'w', 'Position', [150 250 600 450]);
plot(x_dimensionless(valid_S), S_z_local(valid_S), '-b', 'LineWidth', 2.0);
hold on; grid on;
xlabel('\textbf{Dimensionless Axial Distance, $\mathbf{x/R_0}$ [-]}', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('\textbf{Local Swirl Number, $\mathbf{S_{local}}$ [-]}', 'Interpreter', 'latex', 'FontSize', 14);
xlim([0, max(x_dimensionless(valid_S))]);
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'TickDir', 'out', 'LineWidth', 1.2, 'XMinorTick', 'on');

% -------------------------------------------------------------------------
% FIGURE 3.3: Global Swirl Number S_global(x)
% -------------------------------------------------------------------------
figure('Name', 'Figure 3.3: Global Swirl Number', 'Color', 'w', 'Position', [200 300 600 450]);
plot(x_dimensionless(valid_S), S_z_global(valid_S), '-r', 'LineWidth', 2.0);
hold on; grid on;
xlabel('\textbf{Dimensionless Axial Distance, $\mathbf{x/R_0}$ [-]}', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('\textbf{Global Swirl Number, $\mathbf{S_{global}}$ [-]}', 'Interpreter', 'latex', 'FontSize', 14);
xlim([0, max(x_dimensionless(valid_S))]);
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'TickDir', 'out', 'LineWidth', 1.2, 'XMinorTick', 'on');

% -------------------------------------------------------------------------
% FIGURE 3.4: Dimensionless Radial Profiles (Side-by-Side)
% -------------------------------------------------------------------------
figure('Name', 'Figure 3.4: Dimensionless Radial Profiles', 'Color', 'w', 'Position', [250 350 1000 450]);
t1 = tiledlayout(1, 2, 'TileSpacing', 'normal', 'Padding', 'compact');
legend_entries = cell(length(z_rad_stations), 1);

% -- TILE A: Normalized Axial Velocity --
nexttile;
hold on; grid on;
for iz = 1:length(z_rad_stations)
    valid_idx = ~isnan(Uz_profiles(:, iz));
    r_plot = r_centers(valid_idx) / R_0;
    Uz_plot = Uz_profiles(valid_idx, iz) / U_z_mean_local(iz);
    
    plot(r_plot, Uz_plot, 'Color', color_map(iz,:), 'LineWidth', 2.0);
    legend_entries{iz} = sprintf('\\textbf{$\\mathbf{x = %.1f}$ mm}', z_rad_stations(iz)*1000);
end
xlabel('\textbf{Dimensionless Radial Coordinate, $\mathbf{r/R_0}$ [-]}', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('\textbf{Normalized Axial Velocity, $\mathbf{u_x / U_{m,x}}$ [-]}', 'Interpreter', 'latex', 'FontSize', 14);

lgd = legend(legend_entries, 'Interpreter', 'latex', 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 12);
lgd.Layout.Tile = 'north';
xlim([0 2.6]); xticks(0:0.5:2.5);
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'TickDir', 'out', 'LineWidth', 1.2, 'XMinorTick', 'on');

% -- TILE B: Normalized Tangential Velocity --
nexttile;
hold on; grid on;
for iz = 1:length(z_rad_stations)
    valid_idx = ~isnan(Utheta_profiles(:, iz));
    r_plot = r_centers(valid_idx) / R_0;
    Utheta_plot = Utheta_profiles(valid_idx, iz) / U_z_mean_local(iz);
    
    plot(r_plot, Utheta_plot, 'Color', color_map(iz,:), 'LineWidth', 2.0);
end
xlabel('\textbf{Dimensionless Radial Coordinate, $\mathbf{r/R_0}$ [-]}', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('\textbf{Normalized Tangential Velocity, $\mathbf{|u_{\theta}| / U_{m,x}}$ [-]}', 'Interpreter', 'latex', 'FontSize', 14);
xlim([0 2.6]); xticks(0:0.5:2.5);
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'TickDir', 'out', 'LineWidth', 1.2, 'XMinorTick', 'on');
