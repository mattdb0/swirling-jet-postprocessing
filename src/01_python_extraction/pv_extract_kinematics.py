"""
Automated ParaView data extraction pipeline for multiphase swirling jet simulations.

This script batch-processes Basilisk HyperTreeGrid (.htg) files, isolates the 
liquid-gas interface using a Volume of Fluid (VOF) threshold, extracts relevant 
kinematic/thermodynamic variables, and exports the data as lightweight CSV files 
for downstream MATLAB analysis.
"""

import os
import glob
import argparse
from paraview.simple import *

def process_simulation_data(input_folder, output_folder, z_max_cut):
    """
    Processes HTG files to extract interfacial fluid structures.
    
    Args:
        input_folder (str): Directory containing the raw .htg files.
        output_folder (str): Directory where the processed .csv files will be saved.
        z_max_cut (float): Maximum axial coordinate (Z) to retain (in meters).
    """
    os.makedirs(output_folder, exist_ok=True)
    files = sorted(glob.glob(os.path.join(input_folder, "*.htg")))
    
    if not files:
        print(f"Warning: No .htg files found in '{input_folder}'.")
        return

    print(f"Found {len(files)} HTG files.")
    print(f"Starting data extraction (f, p, u, Volume) up to Z = {z_max_cut} m...")

    for t, file_path in enumerate(files):
        file_name = os.path.basename(file_path)
        print(f"[{t+1}/{len(files)}] Processing: {file_name}")
        
        try:
            # 1. Load file
            reader = OpenDataFile(file_path)
            
            # 2. Convert from HTG to Unstructured Grid
            convert = HyperTreeGridToUnstructuredGrid(Input=reader)
            
            # 3. Spatial Clip: Remove downstream domain beyond z_max_cut
            clip = Clip(Input=convert)
            clip.ClipType = 'Plane'
            clip.ClipType.Origin = [0.0, 0.0, z_max_cut]
            clip.ClipType.Normal = [0.0, 0.0, 1.0]  # Normal points toward positive Z
            clip.Invert = 1  # Retain the portion where Z < z_max_cut
            
            # 4. Threshold Filter: Isolate liquid phase, discard pure air
            thresh = Threshold(Input=clip)
            thresh.Scalars = ['CELLS', 'f'] 
            thresh.LowerThreshold = 1e-6
            thresh.UpperThreshold = 1.0
            
            # 5. Cell Size Filter: Compute volumetric weights for integration
            size = CellSize(Input=thresh)
            size.ComputeArea = 0
            size.ComputeLength = 0
            size.ComputeVolume = 1
            
            # 6. Cell Centers Extraction: Map cell data to point coordinates
            centers = CellCenters(Input=size)
            centers.VertexCells = 1
            
            # 7. Pass Arrays: Retain strictly required variables for efficiency
            pass_arrays = PassArrays(Input=centers)
            pass_arrays.PointDataArrays = ['f', 'p', 'u', 'Volume'] 
            
            # 8. Export to CSV
            out_csv = os.path.join(output_folder, f"data_3D_{t:06d}.csv")
            SaveData(out_csv, proxy=pass_arrays, Precision=6, UseScientificNotation=1)
            
            # 9. Memory Cleanup (Crucial to prevent ParaView memory leaks)
            Delete(pass_arrays)
            Delete(centers)
            Delete(size)
            Delete(thresh)
            Delete(clip)
            Delete(convert)
            Delete(reader)
            
        except Exception as e:
            print(f"ERROR processing {file_name}: {e}")

    print("\nPROCESS COMPLETED! Extracted datasets are ready in the output directory.")


if __name__ == "__main__":
    # Command-line interface replaces hardcoded absolute paths
    parser = argparse.ArgumentParser(description="ParaView batch extraction for swirling jet CFD data.")
    
    parser.add_argument("--input", type=str, default="../data/raw", 
                        help="Path to the directory containing raw .htg files.")
    parser.add_argument("--output", type=str, default="../data/processed", 
                        help="Path to the directory to save extracted .csv files.")
    parser.add_argument("--zcut", type=float, default=0.006, 
                        help="Maximum Z coordinate to retain (in meters).")
    
    args = parser.parse_args()
    
    process_simulation_data(input_folder=args.input, 
                            output_folder=args.output, 
                            z_max_cut=args.zcut)