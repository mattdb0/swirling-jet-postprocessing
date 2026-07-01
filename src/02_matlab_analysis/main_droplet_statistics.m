% =========================================================================
% Script: main_droplet_statistics.m
% 
% Purpose:
%   Automated MATLAB pipeline for the topological and morphological analysis 
%   of the atomized spray. This script ingests unstructured VOF data, performs 
%   a custom 3D voxelization, identifies isolated fluid structures using 
%   26-connectivity clustering, and filters transient ligaments from stable 
%   droplets via the 3D inertia tensor (Aspect Ratio). It then computes the 
%   Sauter Mean Diameter (SMD) and volumetric statistics.
%
% Inputs:
%   - Processed .csv files containing [X, Y, Z, f] fields extracted from 
%     the downstream steady-state sampling region.
%
% Outputs:
%   - Console Report: Statistical summary of the droplet vs. ligament 
%     populations (counts, volume fractions, D10, D32).
%   - Figure 3.5: Probability Density Function of the equivalent spherical 
%     diameters for the stable droplet population.
%   - Figure 3.6: Side-by-side comparative histograms contrasting the count
%     fraction and mass fraction based on the Aspect Ratio.
%
% Dependencies:
%   - Image Processing Toolbox (for bwconncomp, labelmatrix)
%   - Image Processing Toolbox (for regionprops3)
% =========================================================================

clear; clc; close all;

%% 1. DIRECTORY SETUP AND PHYSICAL PARAMETERS
% Using relative paths to ensure repository portability
folder = './data/sample/';
target_files = {'sample_kinematics_0008.csv'}; 

% --- Geometric and Numerical Parameters ---
Z_breakup     = 3.5;      % [mm] Breakup length threshold (sample zone Z > 3.5 mm)
f_thresh_topo = 0.5;      % VOF threshold for interface tracking
voxel_res     = 700;      % 3D Grid resolution (Voxels per longest dimension)
min_voxels    = 2;        % Spatial noise filter (reject sub-grid artifacts)
AR_threshold  = 1.6;      % Sphericity tolerance limit (Aspect Ratio)

% Global aggregation buffers
V_global  = []; 
AR_global = [];

fprintf('Initiating aggregate topological analysis for %d timesteps.\n', length(target_files));
fprintf('Sampling Zone: Z > %.2f mm\n\n', Z_breakup);

%% 2. TEMPORAL LOOP AND VECTORIZED 3D CLUSTERING
for k = 1:length(target_files)
    file_path = fullfile(folder, target_files{k});
    if ~isfile(file_path)
        warning('File %s not found. Proceeding to the next timestep.', target_files{k});
        continue;
    end
    
    % Data Ingestion
    data = readmatrix(file_path);
    if isempty(data), continue; end
    
    % Convert to millimeters for numerical stability during voxelization
    X_raw = data(:,1) * 1000; Y_raw = data(:,2) * 1000; Z_raw = data(:,3) * 1000;
    fvals = data(:,4);
    
    Xmin = min(X_raw); Ymin = min(Y_raw); Zmin = min(Z_raw);
    Xmax = max(X_raw); Ymax = max(Y_raw); Zmax = max(Z_raw);
    
    dx = max([Xmax-Xmin, Ymax-Ymin, Zmax-Zmin]) / voxel_res;
    voxel_vol = dx^3; % [mm^3]
    
    idx_X = round((X_raw - Xmin)/dx) + 1;
    idx_Y = round((Y_raw - Ymin)/dx) + 1;
    idx_Z = round((Z_raw - Zmin)/dx) + 1;
    grid_sz = [max(idx_X), max(idx_Y), max(idx_Z)];
    
    % Voxelization (Mapping unstructured data to Cartesian grid)
    grid_f_mean = accumarray([idx_X, idx_Y, idx_Z], fvals, grid_sz, @mean, 0);
    grid_f_max  = accumarray([idx_X, idx_Y, idx_Z], fvals, grid_sz, @max, 0);
    
    % 3D Connected Components Clustering (26-connectivity)
    CC = bwconncomp(grid_f_max >= f_thresh_topo, 26); 
    L = labelmatrix(CC);
    idx_fluid = find(L > 0);
    L_fluid = L(idx_fluid);
    
    % Volume Integration and Z-Centroid Calculation
    V_array = accumarray(L_fluid, grid_f_mean(idx_fluid)) * voxel_vol;
    [~, ~, sub_Z] = ind2sub(grid_sz, idx_fluid);
    Z_coords = (sub_Z - 1) * dx + Zmin;
    Z_centroid = accumarray(L_fluid, Z_coords) ./ accumarray(L_fluid, 1);
    voxel_counts = accumarray(L_fluid, 1);
    
    % Morphological Extraction via 3D Inertia Tensor
    stats = regionprops3(CC, 'PrincipalAxisLength');
    axes_len = stats.PrincipalAxisLength;
    AR_frame = axes_len(:, 1) ./ max(axes_len(:, 3), 1e-6); % L_major / L_minor
    
    % Identify and isolate the primary continuous liquid core
    [~, core_idx] = max(V_array);
    
    % Spatial masking and validation filter
    valid_mask = (1:CC.NumObjects)' ~= core_idx & ...
                 (voxel_counts >= min_voxels) & ...
                 (Z_centroid > Z_breakup);
             
    % Append valid structures to global aggregation buffers
    V_global  = [V_global; V_array(valid_mask)];
    AR_global = [AR_global; AR_frame(valid_mask)];
    
    fprintf('Timestep %d processed: %d isolated structures identified.\n', k, sum(valid_mask));
end

if isempty(V_global)
    error('No structures identified. Verify spatial domains and VOF thresholds.');
end

%% 3. PHYSICAL CLASSIFICATION AND DIAMETER CALCULATION
% Convert volumes to Equivalent Spherical Diameters [microns]
D_eq_global = (6 * V_global / pi).^(1/3) * 1000; 

% Morphological Classification
is_droplet  = (AR_global <= AR_threshold);
is_ligament = (AR_global > AR_threshold);

% Droplet Population Isolation
AR_drops = AR_global(is_droplet);
D_drops  = D_eq_global(is_droplet);
V_drops  = V_global(is_droplet);

% Ligament Population Isolation
AR_ligs = AR_global(is_ligament);
V_ligs  = V_global(is_ligament);

% Mean Diameters evaluated EXCLUSIVELY on stable droplets
D10_drops = sum(D_drops) / length(D_drops);
D32_drops = sum(D_drops.^3) / sum(D_drops.^2);

%% 4. STATISTICAL REPORT (CONSOLE OUTPUT)
fprintf('\n========================================================\n');
fprintf('         SPRAY MORPHOLOGY STATISTICAL SUMMARY\n');
fprintf('========================================================\n');
fprintf(' Total Structures Evaluated     : %d\n', length(D_eq_global));
fprintf(' -------------------------------------------------------\n');
fprintf(' SPHERICAL DROPLETS (AR <= %.1f)\n', AR_threshold);
fprintf(' - Count Detected               : %d (%.1f%%)\n', length(D_drops), 100*length(D_drops)/length(D_eq_global));
fprintf(' - Arithmetic Mean (D10)        : %.2f micron\n', D10_drops);
fprintf(' - Sauter Mean Diameter (D32)   : %.2f micron\n', D32_drops);
fprintf(' - Total Volumetric Fraction    : %.1f%%\n', 100*sum(V_drops)/sum(V_global));
fprintf(' -------------------------------------------------------\n');
fprintf(' TRANSIENT LIGAMENTS (AR > %.1f)\n', AR_threshold);
fprintf(' - Count Detected               : %d (%.1f%%)\n', length(AR_ligs), 100*length(AR_ligs)/length(D_eq_global));
fprintf(' - Total Volumetric Fraction    : %.1f%%\n', 100*sum(V_ligs)/sum(V_global));
fprintf('========================================================\n\n');

%% 5. PROFESSIONAL PLOTS (OPTIMIZED FOR LATEX)
% Categorical Color Palette
color_drop = [0.15, 0.45, 0.70];  % Blue (Droplets)
color_lig  = [0.85, 0.40, 0.10];  % Orange (Ligaments)
color_D10  = [0.15, 0.68, 0.38];  % Green
color_D32  = [0.85, 0.20, 0.25];  % Red

% -------------------------------------------------------------------------
% FIGURE 3.5: Equivalent Diameter Distribution (Stable Droplets Only)
% -------------------------------------------------------------------------
fig35 = figure('Name', 'Figure 3.5: Stable Droplets Diameter Distribution', 'Color', 'w', 'Position', [100 200 800 500]);

% Background probability computation, scaled for percentage visualization
[prob_counts, prob_edges] = histcounts(D_drops, 'Normalization', 'probability');
h = histogram('BinEdges', prob_edges, 'BinCounts', prob_counts * 100, ...
    'FaceColor', color_drop, 'EdgeColor', 'none', 'FaceAlpha', 0.85);
hold on; grid on;

L1 = xline(D10_drops, '--', 'Color', color_D10, 'LineWidth', 2.5);
L2 = xline(D32_drops, '--', 'Color', color_D32, 'LineWidth', 2.5);

xlabel('\textbf{Equivalent Diameter, $\mathbf{D_{eq}}$ [$\mathbf{\mu}$m]}', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('\textbf{Percentage of Droplets [\%]}', 'Interpreter', 'latex', 'FontSize', 14);

legend_str_D10 = sprintf('\\textbf{$\\mathbf{D_{10} = %.1f \\ \\mu}$m}', D10_drops);
legend_str_D32 = sprintf('\\textbf{$\\mathbf{D_{32} = %.1f \\ \\mu}$m}', D32_drops);
legend([h, L1, L2], {'\textbf{Spherical Droplets}', legend_str_D10, legend_str_D32}, ...
    'Interpreter', 'latex', 'Location', 'northeast', 'Box', 'off', 'FontSize', 12);

set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'TickDir', 'out', 'LineWidth', 1.2, 'XMinorTick', 'on');

% -------------------------------------------------------------------------
% FIGURE 3.6: Aspect Ratio Morphological Distribution (Side-by-Side)
% -------------------------------------------------------------------------
fig36 = figure('Name', 'Figure 3.6: Aspect Ratio Distribution', 'Color', 'w', 'Position', [150 250 1000 450]);
t = tiledlayout(1, 2, 'TileSpacing', 'normal', 'Padding', 'compact');

% Binning configuration
num_bins_ar = 60;
ar_max_plot = max(min(max(AR_global), 10), 5); % Dynamic X-axis limit
edges_ar = linspace(1, ar_max_plot, num_bins_ar + 1);

% Robust index discretization for droplets and ligaments
idx_drop = discretize(AR_drops, edges_ar);
valid_d  = ~isnan(idx_drop);
count_drop_binned = accumarray(idx_drop(valid_d), 1, [num_bins_ar 1], @sum, 0);
vol_drop_binned   = accumarray(idx_drop(valid_d), V_drops(valid_d), [num_bins_ar 1], @sum, 0);

idx_lig = discretize(AR_ligs, edges_ar);
valid_l = ~isnan(idx_lig);
count_lig_binned = accumarray(idx_lig(valid_l), 1, [num_bins_ar 1], @sum, 0);
vol_lig_binned   = accumarray(idx_lig(valid_l), V_ligs(valid_l), [num_bins_ar 1], @sum, 0);

% -- TILE A: Number-Based AR Distribution --
nexttile;
histogram('BinEdges', edges_ar, 'BinCounts', (count_drop_binned / length(AR_global)) * 100, ...
    'FaceColor', color_drop, 'EdgeColor', 'none', 'FaceAlpha', 0.85, 'DisplayName', '\textbf{Droplets}');
hold on; grid on;
histogram('BinEdges', edges_ar, 'BinCounts', (count_lig_binned / length(AR_global)) * 100, ...
    'FaceColor', color_lig, 'EdgeColor', 'none', 'FaceAlpha', 0.85, 'DisplayName', '\textbf{Ligaments}');
xline(AR_threshold, '--k', 'LineWidth', 2.0, 'DisplayName', '\textbf{AR threshold}');

xlim([1, ar_max_plot]); 
xlabel('\textbf{Aspect Ratio, $\mathbf{AR}$ [-]}', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('\textbf{Percentage of Structures [\%]}', 'Interpreter', 'latex', 'FontSize', 14);
legend('Interpreter', 'latex', 'Location', 'northeast', 'Box', 'off', 'FontSize', 12);
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'TickDir', 'out', 'LineWidth', 1.2);

% -- TILE B: Volume-Based AR Distribution --
nexttile;
histogram('BinEdges', edges_ar, 'BinCounts', (vol_drop_binned / sum(V_global)) * 100, ...
    'FaceColor', color_drop, 'EdgeColor', 'none', 'FaceAlpha', 0.85, 'DisplayName', '\textbf{Droplets Mass}');
hold on; grid on;
histogram('BinEdges', edges_ar, 'BinCounts', (vol_lig_binned / sum(V_global)) * 100, ...
    'FaceColor', color_lig, 'EdgeColor', 'none', 'FaceAlpha', 0.85, 'DisplayName', '\textbf{Ligaments Mass}');
xline(AR_threshold, '--k', 'LineWidth', 2.0, 'DisplayName', '\textbf{AR threshold}');

xlim([1, ar_max_plot]); 
xlabel('\textbf{Aspect Ratio, $\mathbf{AR}$ [-]}', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('\textbf{Percentage of Total Volume [\%]}', 'Interpreter', 'latex', 'FontSize', 14);
legend('Interpreter', 'latex', 'Location', 'northeast', 'Box', 'off', 'FontSize', 12);
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'TickDir', 'out', 'LineWidth', 1.2);
