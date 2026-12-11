#!/usr/bin/env python
# coding: utf-8

"""
campaign_processing.py

Campaign-specific processing functions for CAMRa radar data

This module provides processing functions for different CAMRa campaigns:

* **WOEST** (WesCon - Observing the Evolving Structures of Turbulence)

  * IOP (Intensive Observation Period)
  * SOP (Standard Operating Period)
  * Other (Other operations)

* **KASBEX** (Ka- and S-band Experiment)

* **PICASSO** (Parameterizing ice clouds using airborne observations and triple-frequency Doppler radar data)

* **CCREST-M** (Characterising CiRrus and icE cloud acrosS the specTrum - Microwave)

  * Standard RHI processing at specific azimuths
  * VPT (Vertically Pointing) processing
  * VPT time series processing

* **DYMECS** (Dynamical and microphysical evolution of convective storms)

  * RHI and PPI processing

Author: Chris Walden, UK Research & Innovation / National Centre for Atmospheric Science

Last modified: 22-02-2026

Version: 1.3.0
"""

from typing import List, Dict, Tuple, Optional, Any
import datetime
import os
import glob
import shutil
import tempfile
import yaml
import numpy as np
import netCDF4 as nc4

# Import CAMRa utilities
import camra_utils

# ==============================================================================
# WOEST-SPECIFIC PROCESSING FUNCTIONS
# ==============================================================================

def process_camra_woest_iop_step1(
    datestr: str,
    inpath: str,
    outpath: str,
    yaml_project_file: str,
    yaml_instrument_file: str,
    data_version: str = "1.0.1",
    tracking_tag: str = "AMOF_20220922221548",
    campaign: str = "woest",
    single_sweep: bool = True  # Default to single sweep for IOP
) -> None:
    """
    Process CAMRa WOEST IOP (Intensive Observation Period) data.
    
    IOP processing handles regional storm tracking files organized by region.
    Files are typically located in subdirectories like region_01, region_02, etc.
    
    Args:
        datestr: Date string in YYYYMMDD format
        inpath: Input directory containing CAMRa files
        outpath: Output directory for processed files
        yaml_project_file: Path to project YAML file
        yaml_instrument_file: Path to instrument YAML file
        data_version: Data version string
        tracking_tag: AMOF tracking tag for WOEST CAMRa data
        campaign: Campaign name
        single_sweep: If True, process each file separately (recommended for IOP)
    """
    print(f"Processing CAMRa WOEST IOP day: {datestr}")
    
    # Create output directory
    outdir = os.path.join(outpath, datestr)
    if not os.path.exists(outdir):
        os.makedirs(outdir)
    
    # IOP files are organized in region directories
    ioppath = os.path.join(inpath, 'iop')
    
    if not os.path.exists(ioppath):
        print(f"IOP directory does not exist: {ioppath}")
        return
    
    # Find regional directories
    regions = [os.path.basename(elem) for elem in glob.glob(os.path.join(ioppath, 'region_*'))]
    print(f"Found regions: {regions}")
    
    if not regions:
        print("No regional directories found for IOP processing")
        return
    
    # Process each region
    result = {}
    for region in regions:
        # Look for RHI files in this region
        pattern = os.path.join(ioppath, region, '*rhi*.nc')
        found_files = glob.glob(pattern)
        
        if found_files:
            region_key = region.split('_')[1]  # Extract region number
            result[region_key] = found_files
            print(f"Region {region_key}: Found {len(found_files)} RHI files")
    
    # Process files for each region
    for region_key, iop_files in result.items():
        print(f"Processing region {region_key} with {len(iop_files)} files")
        
        if single_sweep:
            # Process each file individually (recommended for IOP)
            for file_path in iop_files:
                try:
                    print(f"Processing IOP file: {os.path.basename(file_path)}")
                    radar_ds_path = camra_utils.multi_camra2cfrad(
                        [file_path],  # Single file in list
                        outdir,
                        scan_name='RHI',
                        data_version=data_version,
                        tracking_tag=tracking_tag,
                        campaign=campaign,
                        yaml_project_file=yaml_project_file,
                        yaml_instrument_file=yaml_instrument_file
                    )
                    
                    # Add region-specific comment to the file
                    if radar_ds_path and os.path.exists(radar_ds_path):
                        with nc4.Dataset(radar_ds_path, 'r+') as ds:
                            ds.comment = f"WOEST IOP tracking storm region {region_key}"
                        print(f"Added region comment to {os.path.basename(radar_ds_path)}")
                        
                except Exception as e:
                    print(f"Error processing IOP file {file_path}: {e}")
        else:
            # Process all files in region concatenated
            try:
                radar_ds_path = camra_utils.multi_camra2cfrad(
                    iop_files,
                    outdir,
                    scan_name='SRHI',  # Sequential RHI
                    data_version=data_version,
                    tracking_tag=tracking_tag,
                    campaign=campaign,
                    yaml_project_file=yaml_project_file,
                    yaml_instrument_file=yaml_instrument_file
                )
                
                # Add region-specific comment
                if radar_ds_path and os.path.exists(radar_ds_path):
                    with nc4.Dataset(radar_ds_path, 'r+') as ds:
                        ds.comment = f"WOEST IOP tracking storm region {region_key}"
                    print(f"Added region comment to concatenated file")
                    
            except Exception as e:
                print(f"Error processing concatenated IOP files for region {region_key}: {e}")

def process_camra_woest_sop_step1(
    datestr: str,
    inpath: str,
    outpath: str,
    yaml_project_file: str,
    yaml_instrument_file: str,
    data_version: str = "1.0.1",
    tracking_tag: str = "AMOF_20220922221548",
    campaign: str = "woest",
    single_sweep: bool = False
) -> None:
    """
    Process CAMRa WOEST SOP (Standard Operating Period) data.
    
    SOP processing handles special observation files, typically with
    more intensive scanning strategies.
    
    Args:
        datestr: Date string in YYYYMMDD format
        inpath: Input directory containing CAMRa files
        outpath: Output directory for processed files
        yaml_project_file: Path to project YAML file
        yaml_instrument_file: Path to instrument YAML file
        data_version: Data version string
        tracking_tag: AMOF tracking tag for WOEST CAMRa data
        campaign: Campaign name
        single_sweep: If True, process each file separately
    """
    print(f"Processing CAMRa WOEST SOP day: {datestr}")
    
    # Create output directory
    outdir = os.path.join(outpath, datestr)
    if not os.path.exists(outdir):
        os.makedirs(outdir)
    
    # WOEST groups the SOP scans into one subdirectory per volume -- a 'ppi'
    # directory and a series of 'rhi_between_<t1>_and_<t2>' directories --
    # and each of those becomes a single multi-sweep CfRadial file.  Walk
    # them one at a time; merging a whole day in one go needs far more
    # memory than the volumes do and is not what the product looks like.
    volume_dirs = sorted(d for d in glob.glob(os.path.join(inpath, '*'))
                         if os.path.isdir(d) and glob.glob(os.path.join(d, '*.nc')))
    if volume_dirs:
        print(f"Found {len(volume_dirs)} SOP volume directories")
        for volume_dir in volume_dirs:
            volume_files = find_camra_files(volume_dir, datestr)
            for scan_type in ('rhi', 'ppi', 'man', 'fix'):
                if scan_type not in volume_files:
                    continue
                try:
                    process_camra_scan_type(
                        volume_files[scan_type],
                        scan_type,
                        outdir,
                        yaml_project_file,
                        yaml_instrument_file,
                        data_version,
                        tracking_tag,
                        campaign,
                        single_sweep,
                        comment_suffix="SOP"
                    )
                except Exception as e:
                    print(f"Error processing CAMRa SOP {scan_type.upper()} "
                          f"in {os.path.basename(volume_dir)}: {e}")
        return

    # SOP files may be in a specific subdirectory
    sop_paths = [
        os.path.join(inpath, 'sop'),  # Dedicated SOP directory
        inpath  # Or in main directory with SOP naming
    ]

    files_by_scan = {}
    
    # Search for SOP files in potential locations
    for search_path in sop_paths:
        if os.path.exists(search_path):
            print(f"Searching for SOP files in: {search_path}")
            
            # Look for files with SOP indicators or enhanced scan patterns
            sop_files = find_camra_files(search_path, datestr, file_filter='sop')
            
            # Merge results
            for scan_type, files in sop_files.items():
                if scan_type not in files_by_scan:
                    files_by_scan[scan_type] = []
                files_by_scan[scan_type].extend(files)
    
    if not files_by_scan:
        print(f"No CAMRa SOP files found for {datestr}")
        return
    
    # Process each scan type with SOP-specific handling
    scan_types = ['rhi', 'ppi', 'man', 'fix']
    
    for scan_type in scan_types:
        if scan_type in files_by_scan:
            try:
                process_camra_scan_type(
                    files_by_scan[scan_type],
                    scan_type,
                    outdir,
                    yaml_project_file,
                    yaml_instrument_file,
                    data_version,
                    tracking_tag,
                    campaign,
                    single_sweep,
                    comment_suffix="SOP"  # Add SOP identifier
                )
            except Exception as e:
                print(f"Error processing CAMRa SOP {scan_type.upper()}: {e}")

def process_camra_woest_other_step1(
    datestr: str,
    inpath: str,
    outpath: str,
    yaml_project_file: str,
    yaml_instrument_file: str,
    data_version: str = "1.0.1",
    tracking_tag: str = "AMOF_20220922221548",
    campaign: str = "woest",
    single_sweep: bool = True  # one sweep per file, as the product has
) -> None:
    """
    Process CAMRa WOEST Other (regular operations) data.
    
    Other processing handles routine operational scanning data
    that doesn't fall into IOP or SOP categories.
    
    Args:
        datestr: Date string in YYYYMMDD format
        inpath: Input directory containing CAMRa files
        outpath: Output directory for processed files
        yaml_project_file: Path to project YAML file
        yaml_instrument_file: Path to instrument YAML file
        data_version: Data version string
        tracking_tag: AMOF tracking tag for WOEST CAMRa data
        campaign: Campaign name
        single_sweep: If True, process each file separately
    """
    print(f"Processing CAMRa WOEST Other day: {datestr}")
    
    # Create output directory
    outdir = os.path.join(outpath, datestr)
    if not os.path.exists(outdir):
        os.makedirs(outdir)
    
    # WOEST keeps the non-IOP, non-SOP scans in an 'other_sop' directory,
    # the way SOP scans live in 'sop'.  Look there first.  The path-based
    # exclude_filters cannot be used on it: 'other_sop' contains 'sop', so
    # the filter would reject every file in the directory.
    otherpath = os.path.join(inpath, 'other_sop')
    if os.path.exists(otherpath):
        print(f"Searching for Other files in: {otherpath}")
        files_by_scan = find_camra_files(otherpath, datestr)
    else:
        files_by_scan = find_camra_files(inpath, datestr,
                                         exclude_filters=['iop', 'sop'])

    if not files_by_scan:
        print(f"No CAMRa Other files found for {datestr}")
        return
    
    # Process each scan type with standard handling
    scan_types = ['rhi', 'ppi', 'man', 'fix']
    
    for scan_type in scan_types:
        if scan_type in files_by_scan:
            try:
                process_camra_scan_type(
                    files_by_scan[scan_type],
                    scan_type,
                    outdir,
                    yaml_project_file,
                    yaml_instrument_file,
                    data_version,
                    tracking_tag,
                    campaign,
                    single_sweep
                )
            except Exception as e:
                print(f"Error processing CAMRa Other {scan_type.upper()}: {e}")

def process_camra_woest_day_step1(
    datestr: str,
    inpath: str,
    outpath: str,
    yaml_project_file: str,
    yaml_instrument_file: str,
    data_version: str = "1.0.1",
    tracking_tag: str = "AMOF_20220922221548",
    campaign: str = "woest",
    single_sweep: bool = False,
    woest_mode: str = "auto"
) -> None:
    """
    Process CAMRa WOEST campaign data with automatic mode detection.
    
    Args:
        datestr: Date string in YYYYMMDD format
        inpath: Input directory containing CAMRa files
        outpath: Output directory for processed files
        yaml_project_file: Path to project YAML file
        yaml_instrument_file: Path to instrument YAML file
        data_version: Data version string
        tracking_tag: AMOF tracking tag for WOEST CAMRa data
        campaign: Campaign name
        single_sweep: If True, process each file separately
        woest_mode: Processing mode ('auto', 'iop', 'sop', 'other')
    """
    print(f"Processing CAMRa WOEST day: {datestr} (mode: {woest_mode})")
    
    if woest_mode == "auto":
        # Auto-detect processing mode based on directory structure
        iop_path = os.path.join(inpath, 'iop')
        sop_path = os.path.join(inpath, 'sop')
        
        if os.path.exists(iop_path) and glob.glob(os.path.join(iop_path, 'region_*')):
            print("Auto-detected IOP mode")
            process_camra_woest_iop_step1(
                datestr, inpath, outpath, yaml_project_file, yaml_instrument_file,
                data_version, tracking_tag, campaign, single_sweep
            )
        elif os.path.exists(sop_path) or any('sop' in f.lower() for f in glob.glob(os.path.join(inpath, '*.nc'))):
            print("Auto-detected SOP mode")
            process_camra_woest_sop_step1(
                datestr, inpath, outpath, yaml_project_file, yaml_instrument_file,
                data_version, tracking_tag, campaign, single_sweep
            )
        else:
            print("Auto-detected Other mode")
            process_camra_woest_other_step1(
                datestr, inpath, outpath, yaml_project_file, yaml_instrument_file,
                data_version, tracking_tag, campaign, single_sweep
            )
    elif woest_mode == "iop":
        process_camra_woest_iop_step1(
            datestr, inpath, outpath, yaml_project_file, yaml_instrument_file,
            data_version, tracking_tag, campaign, single_sweep
        )
    elif woest_mode == "sop":
        process_camra_woest_sop_step1(
            datestr, inpath, outpath, yaml_project_file, yaml_instrument_file,
            data_version, tracking_tag, campaign, single_sweep
        )
    elif woest_mode == "other":
        process_camra_woest_other_step1(
            datestr, inpath, outpath, yaml_project_file, yaml_instrument_file,
            data_version, tracking_tag, campaign, single_sweep
        )
    else:
        raise ValueError(f"Unknown WOEST mode: {woest_mode}. Use 'auto', 'iop', 'sop', or 'other'")

# ==============================================================================
# KASBEX PROCESSING FUNCTIONS
# ==============================================================================

def process_camra_kasbex_day_step1(
    datestr: str,
    inpath: str,
    outpath: str,
    yaml_project_file: str,
    yaml_instrument_file: str,
    data_version: str = "1.0.1",
    tracking_tag: str = "AMOF_20250508133639",
    campaign: str = "kasbex",
    single_sweep: bool = False,
    noise_file: str = None
) -> None:
    """
    Process CAMRa KASBEX campaign data for a single day - Step 1.
    
    Args:
        datestr: Date string in YYYYMMDD format
        inpath: Input directory containing CAMRa files
        outpath: Output directory for processed files
        yaml_project_file: Path to project YAML file
        yaml_instrument_file: Path to instrument YAML file
        data_version: Data version string
        tracking_tag: AMOF tracking tag for KASBEX CAMRa data
        campaign: Campaign name
        single_sweep: If True, process each file separately
    """
    print(f"Processing CAMRa KASBEX day: {datestr}")
    print(f"Data version: {data_version}")
    print(f"Tracking tag: {tracking_tag}")
    print(f"Single sweep mode: {single_sweep}")
    
    # Debug noise file parameter
    if noise_file:
        print(f"Noise file parameter received: {noise_file}")
        print(f"Noise file exists: {os.path.exists(noise_file)}")
    else:
        print("No noise file parameter received")
    
    # Create output directory
    outdir = os.path.join(outpath, datestr)
    if not os.path.exists(outdir):
        os.makedirs(outdir)
    
    # Check if inpath already includes the date (i.e., when using --latest)
    path_parts = inpath.rstrip('/').split('/')
    if datestr in path_parts or 'latest' in path_parts:
        search_path = inpath
        print(f"Using direct path for file search: {search_path}")
    else:
        search_path = os.path.join(inpath, datestr)
        print(f"Using traditional date-based path: {search_path}")
    
    # Find CAMRa files for this date
    files_by_scan = find_camra_files(search_path, datestr)
    
    if not files_by_scan:
        print(f"No CAMRa files found for KASBEX {datestr}")
        return
    
    # Process each scan type
    scan_types = ['rhi', 'ppi', 'man', 'fix']
    
    for scan_type in scan_types:
        if scan_type in files_by_scan:
            try:
                print(f"Processing {scan_type.upper()} with noise_file: {noise_file}")
                process_camra_scan_type(
                    files_by_scan[scan_type],
                    scan_type,
                    outdir,
                    yaml_project_file,
                    yaml_instrument_file,
                    data_version,
                    tracking_tag,
                    campaign,
                    single_sweep,
                    noise_file=noise_file
                )
            except Exception as e:
                print(f"Error processing CAMRa {scan_type.upper()}: {e}")

# ==============================================================================
# MAN SCAN PHASE DETECTION (PICASSO)
# ==============================================================================

# Mapping from internal phase labels to CF-Radial 1.4 sweep_mode strings
_MAN_PHASE_TO_SWEEP_MODE: Dict[str, str] = {
    'upward_rhi':      'manual_rhi',
    'downward_rhi':    'manual_rhi',
    'dwell':           'pointing',
    'vertical_pointing': 'vertical_pointing',
    'turning':         'manual_ppi',
    'tracking':        'manual_rhi',
    'other':           'manual_rhi',
}


def detect_man_sweep_phases(
    azimuth: np.ndarray,
    elevation: np.ndarray,
    time: np.ndarray,
    elev_rate_threshold: float = 0.005,
    az_stable_threshold: float = 0.08,
    dwell_elevation: float = 88.0,
    min_phase_rays: int = 10,
) -> List[Dict[str, Any]]:
    """
    Detect sweep phases in a MAN (manual aircraft-tracking) scan.

    Each MAN file contains a single contiguous aircraft track that passes through
    several distinct operational phases:

      - upward_rhi   : elevation increasing, azimuth relatively constant
      - downward_rhi : elevation decreasing, azimuth relatively constant
      - dwell        : near-vertical pointing (el ≥ 88°), minimal movement
      - vertical_pointing : near-zenith dwell (mean el > 89.5°)
      - turning      : azimuth changing significantly (aircraft turn manoeuvre)
      - other        : ambiguous; always merged into an adjacent phase

    Detection uses angular rates computed from consecutive ray timestamps.
    Manual-tracking RHIs have highly variable rates (very slow when the aircraft
    is distant, accelerating as it approaches), so the elevation-rate threshold
    is set low (0.005 deg/s ≈ 0.3 deg/min) to catch the full tracking sequence.

    After initial classification, "other" segments are merged into neighbours,
    very short phases are absorbed, consecutive same-direction RHI segments at
    similar azimuths are joined, and non-monotonic RHI phases are split at
    elevation-reversal points.

    Args:
        azimuth:             Array of azimuth angles (degrees).
        elevation:           Array of elevation angles (degrees).
        time:                Array of time values (seconds since epoch or similar).
        elev_rate_threshold: Minimum elevation rate to count as motion (deg/s).
        az_stable_threshold: Azimuth rate above which the antenna is "turning" (deg/s).
        dwell_elevation:     Minimum elevation for a near-vertical dwell (degrees).
        min_phase_rays:      Minimum rays required to sustain a phase.

    Returns:
        List of phase dicts, each with keys:
            phase               str  – one of the phase labels above
            start_idx           int  – first ray index (inclusive)
            end_idx             int  – last ray index (inclusive)
            n_rays              int
            mean_az             float
            mean_el             float
            std_el              float  (may be absent after merging)
            transition_ray_indices  List[int]  – rays flagged as antenna transitions
    """
    n_rays = len(elevation)

    if n_rays < 2:
        return [{
            'phase': 'tracking',
            'start_idx': 0,
            'end_idx': n_rays - 1,
            'n_rays': n_rays,
            'mean_az': float(np.mean(azimuth)),
            'mean_el': float(np.mean(elevation)),
            'transition_ray_indices': [],
        }]

    # Angular rates (deg/s)
    dt = np.diff(time)
    dt = np.where(dt > 0, dt, 1.0)
    d_elv = np.diff(elevation) / dt
    d_az  = np.diff(azimuth)  / dt
    # Wrap azimuth differences to ±180
    d_az = np.where(d_az > 180, d_az - 360, d_az)
    d_az = np.where(d_az < -180, d_az + 360, d_az)

    # Pad to match ray count
    d_elv_p = np.concatenate([d_elv, [0.0]])
    d_az_p  = np.concatenate([d_az,  [0.0]])

    # Per-ray classification (priority: turning > upward > downward > dwell > other)
    is_turning  = (np.abs(d_az_p) > az_stable_threshold) & (elevation < dwell_elevation - 5.0)
    is_upward   = (d_elv_p > elev_rate_threshold)  & (np.abs(d_az_p) < az_stable_threshold)
    is_downward = (d_elv_p < -elev_rate_threshold) & (np.abs(d_az_p) < az_stable_threshold)
    is_dwell_c  = (np.abs(d_elv_p) < 0.5) & (elevation >= dwell_elevation - 2.0)

    phase_labels = np.full(n_rays, 'other', dtype='U20')
    phase_labels[is_dwell_c]  = 'dwell'
    phase_labels[is_downward] = 'downward_rhi'
    phase_labels[is_upward]   = 'upward_rhi'
    phase_labels[is_turning]  = 'turning'

    # Build initial phase list from contiguous runs of the same label
    phase_changes  = np.where(phase_labels[1:] != phase_labels[:-1])[0] + 1
    phase_boundaries = np.concatenate([[0], phase_changes, [n_rays]])

    phases: List[Dict[str, Any]] = []
    for i in range(len(phase_boundaries) - 1):
        s = phase_boundaries[i]
        e = phase_boundaries[i + 1] - 1
        ptype = phase_labels[s]
        pelev = elevation[s:e+1]
        mean_el = float(np.mean(pelev))
        std_el  = float(np.std(pelev))
        min_el  = float(np.min(pelev))
        max_el  = float(np.max(pelev))

        # Refine dwell classification
        if ptype == 'dwell':
            if std_el > 1.0 or min_el < 85.0 or (max_el - min_el) > 3.0:
                ptype = 'other'
            elif mean_el > 89.5:
                ptype = 'vertical_pointing'

        phases.append({
            'phase': ptype,
            'start_idx': int(s),
            'end_idx':   int(e),
            'n_rays':    int(e - s + 1),
            'mean_az':   float(np.mean(azimuth[s:e+1])),
            'mean_el':   mean_el,
            'std_el':    std_el,
            'transition_ray_indices': [],
        })

    # ---- Pass 1: merge "other" and short "turning" into adjacent phases -------
    merged: List[Dict[str, Any]] = []
    i = 0
    while i < len(phases):
        cur = phases[i]

        if cur['phase'] == 'other':
            other_rays = (list(range(cur['start_idx'], cur['end_idx'] + 1))
                          if cur['n_rays'] >= 30 else [])
            done = False
            if merged:
                prev = merged[-1]
                if prev['phase'] not in ('dwell', 'vertical_pointing'):
                    merged[-1]['end_idx'] = cur['end_idx']
                    merged[-1]['n_rays'] += cur['n_rays']
                    merged[-1]['transition_ray_indices'].extend(other_rays)
                    done = True
                elif abs(cur['mean_el'] - prev['mean_el']) <= 0.2:
                    merged[-1]['end_idx'] = cur['end_idx']
                    merged[-1]['n_rays'] += cur['n_rays']
                    merged[-1]['transition_ray_indices'].extend(other_rays)
                    done = True
            if not done and i < len(phases) - 1:
                phases[i + 1]['start_idx'] = cur['start_idx']
                phases[i + 1]['n_rays'] += cur['n_rays']
                phases[i + 1]['transition_ray_indices'].extend(other_rays)
                done = True
            if not done:
                cur['phase'] = merged[-1]['phase'] if merged else 'turning'
                cur['transition_ray_indices'] = other_rays
                merged.append(cur)
            i += 1
            continue

        if cur['phase'] == 'turning' and cur['n_rays'] < min_phase_rays * 2:
            turn_rays = (list(range(cur['start_idx'], cur['end_idx'] + 1))
                         if cur['n_rays'] >= 30 else [])
            done = False
            if merged and merged[-1]['phase'] not in ('dwell', 'vertical_pointing'):
                merged[-1]['end_idx'] = cur['end_idx']
                merged[-1]['n_rays'] += cur['n_rays']
                merged[-1]['transition_ray_indices'].extend(turn_rays)
                done = True
            if not done and i < len(phases) - 1:
                nxt = phases[i + 1]
                if nxt['phase'] not in ('dwell', 'vertical_pointing'):
                    nxt['start_idx'] = cur['start_idx']
                    nxt['n_rays'] += cur['n_rays']
                    nxt['transition_ray_indices'].extend(turn_rays)
                    done = True
            if not done:
                cur['transition_ray_indices'] = turn_rays
                merged.append(cur)
            i += 1
            continue

        if cur['n_rays'] < min_phase_rays and len(phases) > 1:
            if merged:
                prev = merged[-1]
                if prev['phase'] in ('dwell', 'vertical_pointing'):
                    if abs(cur['mean_el'] - prev['mean_el']) <= 0.2:
                        merged[-1]['end_idx'] = cur['end_idx']
                        merged[-1]['n_rays'] += cur['n_rays']
                        merged[-1]['transition_ray_indices'].extend(
                            cur.get('transition_ray_indices', []))
                    else:
                        merged.append(cur)
                else:
                    merged[-1]['end_idx'] = cur['end_idx']
                    merged[-1]['n_rays'] += cur['n_rays']
                    merged[-1]['transition_ray_indices'].extend(
                        cur.get('transition_ray_indices', []))
            else:
                merged.append(cur)
            i += 1
            continue

        merged.append(cur)
        i += 1

    if not merged:
        merged = [{
            'phase': 'tracking',
            'start_idx': 0,
            'end_idx': n_rays - 1,
            'n_rays': n_rays,
            'mean_az': float(np.mean(azimuth)),
            'mean_el': float(np.mean(elevation)),
            'transition_ray_indices': [],
        }]

    # ---- Pass 2: merge consecutive RHI / dwell segments ----------------------
    final: List[Dict[str, Any]] = []
    skip: set = set()
    i = 0
    while i < len(merged):
        if i in skip:
            i += 1
            continue
        cur = merged[i]

        if cur['phase'] in ('upward_rhi', 'downward_rhi'):
            tgt = cur['phase']
            ms  = cur['start_idx']
            me  = cur['end_idx']
            mn  = cur['n_rays']
            tr  = list(cur.get('transition_ray_indices', []))

            # Extend backward if a small other/turning precedes this RHI
            if i > 0 and (i - 1) not in skip:
                prev = merged[i - 1]
                if prev['phase'] in ('other', 'turning') and prev['n_rays'] < min_phase_rays * 2:
                    cond = (tgt == 'upward_rhi'   and prev['mean_el'] <= cur['mean_el']) or \
                           (tgt == 'downward_rhi' and prev['mean_el'] >= cur['mean_el'])
                    if cond:
                        ms = prev['start_idx']
                        mn = me - ms + 1
                        skip.add(i - 1)
                        tr.extend(prev.get('transition_ray_indices', []))

            j = i + 1
            while j < len(merged):
                nxt = merged[j]
                if nxt['phase'] == tgt:
                    az_diff = abs(nxt['mean_az'] - float(np.mean(azimuth[ms:me+1])))
                    if az_diff > 180:
                        az_diff = 360 - az_diff
                    if az_diff <= 3.0:
                        gap = nxt['start_idx'] - me - 1
                        if gap < min_phase_rays * 5:
                            me = nxt['end_idx']
                            mn = me - ms + 1
                            skip.add(j)
                            tr.extend(nxt.get('transition_ray_indices', []))
                            j += 1
                            continue
                    break
                elif nxt['phase'] in ('other', 'turning'):
                    if j + 1 < len(merged) and merged[j + 1]['phase'] == tgt:
                        fol = merged[j + 1]
                        az_diff = abs(fol['mean_az'] - float(np.mean(azimuth[ms:me+1])))
                        if az_diff > 180:
                            az_diff = 360 - az_diff
                        if az_diff <= 3.0 and nxt['n_rays'] < min_phase_rays * 5:
                            me = nxt['end_idx']
                            mn = me - ms + 1
                            skip.add(j)
                            tr.extend(nxt.get('transition_ray_indices', []))
                            j += 1
                            continue
                    elif nxt['n_rays'] < min_phase_rays:
                        me = nxt['end_idx']
                        mn = me - ms + 1
                        skip.add(j)
                        tr.extend(nxt.get('transition_ray_indices', []))
                        j += 1
                        continue
                    break
                else:
                    break

            final.append({
                'phase': tgt,
                'start_idx': ms, 'end_idx': me, 'n_rays': mn,
                'mean_az': float(np.mean(azimuth[ms:me+1])),
                'mean_el': float(np.mean(elevation[ms:me+1])),
                'transition_ray_indices': tr,
            })
            i += 1

        elif cur['phase'] in ('dwell', 'vertical_pointing'):
            tgt = cur['phase']
            ms  = cur['start_idx']
            me  = cur['end_idx']
            mn  = cur['n_rays']
            tr  = list(cur.get('transition_ray_indices', []))

            j = i + 1
            while j < len(merged):
                nxt = merged[j]
                if nxt['phase'] in ('dwell', 'vertical_pointing'):
                    if abs(nxt['mean_el'] - cur['mean_el']) <= 3.0:
                        gap = nxt['start_idx'] - me - 1
                        if gap < min_phase_rays:
                            me = nxt['end_idx']
                            mn = me - ms + 1
                            skip.add(j)
                            tr.extend(nxt.get('transition_ray_indices', []))
                            j += 1
                            continue
                    break
                elif nxt['n_rays'] < min_phase_rays and nxt['phase'] in ('other', 'turning'):
                    if abs(nxt['mean_el'] - cur['mean_el']) <= 3.0:
                        me = nxt['end_idx']
                        mn = me - ms + 1
                        skip.add(j)
                        tr.extend(nxt.get('transition_ray_indices', []))
                        j += 1
                        continue
                    break
                else:
                    break

            merged_elev = elevation[ms:me+1]
            mean_me = float(np.mean(merged_elev))
            final_ptype = 'vertical_pointing' if mean_me > 89.5 else 'dwell'

            final.append({
                'phase': final_ptype,
                'start_idx': ms, 'end_idx': me, 'n_rays': mn,
                'mean_az': float(np.mean(azimuth[ms:me+1])),
                'mean_el': mean_me,
                'transition_ray_indices': tr,
            })
            i += 1

        else:
            cur.setdefault('transition_ray_indices', [])
            final.append(cur)
            i += 1

    # ---- Pass 3: re-validate dwells after merging ----------------------------
    for phase in final:
        s = phase['start_idx']
        e = phase['end_idx']
        phase['mean_az'] = float(np.mean(azimuth[s:e+1]))
        phase['mean_el'] = float(np.mean(elevation[s:e+1]))

        if phase['phase'] in ('dwell', 'vertical_pointing'):
            pelev = elevation[s:e+1]
            std_el = float(np.std(pelev))
            min_el = float(np.min(pelev))
            max_el = float(np.max(pelev))
            if std_el > 1.0 or min_el < 85.0 or (max_el - min_el) > 3.0:
                phase['phase'] = 'turning'
                phase.setdefault('transition_ray_indices', [])
                phase['transition_ray_indices'].extend(range(s, e + 1))
            elif phase['mean_el'] > 89.5:
                phase['phase'] = 'vertical_pointing'
            elif phase['mean_el'] <= 89.5:
                phase['phase'] = 'dwell'

    # ---- Pass 4: ensure complete ray coverage --------------------------------
    covered = set()
    for phase in final:
        covered.update(range(phase['start_idx'], phase['end_idx'] + 1))
    missing = set(range(n_rays)) - covered
    if missing:
        print(f"WARNING: {len(missing)} rays unassigned after MAN phase detection - filling gaps")
        final = _fill_phase_gaps(final, n_rays)

    # ---- Pass 5: safety merge of any remaining "other" -----------------------
    i = 0
    while i < len(final):
        if final[i]['phase'] == 'other':
            orphan_rays = list(range(final[i]['start_idx'], final[i]['end_idx'] + 1))
            if i > 0:
                final[i - 1]['end_idx'] = final[i]['end_idx']
                final[i - 1]['n_rays'] = final[i - 1]['end_idx'] - final[i - 1]['start_idx'] + 1
                final[i - 1].setdefault('transition_ray_indices', [])
                final[i - 1]['transition_ray_indices'].extend(orphan_rays)
                final.pop(i)
                continue
            elif i < len(final) - 1:
                final[i + 1]['start_idx'] = final[i]['start_idx']
                final[i + 1]['n_rays'] = final[i + 1]['end_idx'] - final[i + 1]['start_idx'] + 1
                final[i + 1].setdefault('transition_ray_indices', [])
                final[i + 1]['transition_ray_indices'].extend(orphan_rays)
                final.pop(i)
                continue
            else:
                final[i]['phase'] = 'turning'
                final[i].setdefault('transition_ray_indices', [])
                final[i]['transition_ray_indices'].extend(orphan_rays)
        i += 1

    # ---- Pass 6: split non-monotonic RHI phases ------------------------------
    monotonic: List[Dict[str, Any]] = []
    for phase in final:
        if phase['phase'] in ('upward_rhi', 'downward_rhi'):
            monotonic.extend(_split_non_monotonic_rhi(phase, elevation, azimuth, time))
        else:
            monotonic.append(phase)

    return monotonic


def _split_non_monotonic_rhi(
    phase: Dict[str, Any],
    elevation: np.ndarray,
    azimuth: np.ndarray,
    time: np.ndarray,
) -> List[Dict[str, Any]]:
    """
    Split an RHI phase at points where the elevation direction reverses.

    Args:
        phase:     Phase dict with start_idx, end_idx, and 'phase' key.
        elevation: Full elevation array for all rays.
        azimuth:   Full azimuth array for all rays.
        time:      Full time array for all rays.

    Returns:
        List of phase dicts, each with monotonic elevation.
    """
    s = phase['start_idx']
    e = phase['end_idx']
    expected = phase['phase']
    phase_elev = elevation[s:e+1]

    # Check monotonicity
    if expected == 'upward_rhi':
        monotonic = np.all(np.diff(phase_elev) >= -0.1)
    else:
        monotonic = np.all(np.diff(phase_elev) <= 0.1)
    if monotonic:
        return [phase]

    # Detect direction reversals via smoothed differences
    ediff = np.diff(phase_elev)
    if len(ediff) >= 5:
        kernel = np.ones(5) / 5
        ediff_s = np.convolve(ediff, kernel, mode='same')
    else:
        ediff_s = ediff

    direction = np.zeros(len(ediff_s), dtype=int)
    direction[ediff_s > 0.05]  =  1
    direction[ediff_s < -0.05] = -1
    for k in range(1, len(direction)):
        if direction[k] == 0 and direction[k - 1] != 0:
            direction[k] = direction[k - 1]
    for k in range(len(direction) - 2, -1, -1):
        if direction[k] == 0 and direction[k + 1] != 0:
            direction[k] = direction[k + 1]

    changes = np.where(direction[1:] != direction[:-1])[0] + 1
    if len(changes) == 0:
        return [phase]

    bounds = [s] + [s + idx for idx in changes] + [e + 1]
    splits: List[Dict[str, Any]] = []
    for k in range(len(bounds) - 1):
        ss = bounds[k]
        se = bounds[k + 1] - 1
        sn = se - ss + 1
        seg_elev = elevation[ss:se+1]
        trend = seg_elev[-1] - seg_elev[0]
        if trend > 0.2:
            sptype = 'upward_rhi'
        elif trend < -0.2:
            sptype = 'downward_rhi'
        else:
            sptype = expected

        trans = []
        if k > 0:
            trans.extend(range(ss, min(ss + 3, se + 1)))
        if k < len(bounds) - 2:
            trans.extend(range(max(se - 2, ss), se + 1))

        splits.append({
            'phase': sptype,
            'start_idx': int(ss), 'end_idx': int(se), 'n_rays': int(sn),
            'mean_az': float(np.mean(azimuth[ss:se+1])),
            'mean_el': float(np.mean(elevation[ss:se+1])),
            'transition_ray_indices': trans,
        })

    return splits if splits else [phase]


def _fill_phase_gaps(phases: List[Dict[str, Any]], n_rays: int) -> List[Dict[str, Any]]:
    """
    Ensure phases cover every ray index by extending phases to fill gaps.

    Gaps adjacent to dwells are assigned to the non-dwell neighbour where
    possible.

    Args:
        phases: List of phase dicts sorted by start_idx.
        n_rays: Total number of rays in the scan.

    Returns:
        Modified phases list with no uncovered rays.
    """
    if not phases:
        return phases

    phases = sorted(phases, key=lambda p: p['start_idx'])

    if phases[0]['start_idx'] > 0:
        phases[0]['n_rays'] += phases[0]['start_idx']
        phases[0]['start_idx'] = 0

    for k in range(len(phases) - 1):
        gap = phases[k + 1]['start_idx'] - phases[k]['end_idx'] - 1
        if gap > 0:
            if phases[k]['phase'] in ('dwell', 'vertical_pointing'):
                phases[k + 1]['start_idx'] = phases[k]['end_idx'] + 1
                phases[k + 1]['n_rays'] += gap
            else:
                phases[k]['end_idx'] = phases[k + 1]['start_idx'] - 1
                phases[k]['n_rays'] += gap

    if phases[-1]['end_idx'] < n_rays - 1:
        gap = n_rays - 1 - phases[-1]['end_idx']
        phases[-1]['end_idx'] = n_rays - 1
        phases[-1]['n_rays'] += gap

    return phases


def _compute_man_antenna_transition_flag(
    azimuth: np.ndarray,
    elevation: np.ndarray,
    time_data: np.ndarray,
    phases: List[Dict[str, Any]],
    transition_threshold: float = 3.0,
) -> np.ndarray:
    """
    Compute CF-Radial ``antenna_transition`` flags for a MAN scan.

    Flags are 1 where the antenna is slewing rapidly between phases
    (|d_elv/dt| > threshold or |d_az/dt| > threshold) or where rays
    belonged to a merged "other" phase.

    Args:
        azimuth:              Ray azimuth angles (degrees).
        elevation:            Ray elevation angles (degrees).
        time_data:            Ray times (any consistent units; only diffs used).
        phases:               Phase list from detect_man_sweep_phases().
        transition_threshold: Angular-rate threshold (deg/s).

    Returns:
        1-D int8 array of length n_rays (0 = stable, 1 = transition).
    """
    n_rays = len(azimuth)
    flags = np.zeros(n_rays, dtype=np.int8)
    if n_rays < 2:
        return flags

    dt = np.diff(time_data)
    dt = np.where(dt > 0, dt, 1.0)
    d_elv = np.diff(elevation) / dt
    d_az  = np.diff(azimuth)  / dt
    d_az  = np.where(d_az > 180, d_az - 360, d_az)
    d_az  = np.where(d_az < -180, d_az + 360, d_az)

    high_rate = (np.abs(d_elv) > transition_threshold) | (np.abs(d_az) > transition_threshold)
    for k in range(n_rays - 1):
        if high_rate[k]:
            flags[k] = 1

    # Mark rays that came from merged "other" phases
    for phase in phases:
        for ray_idx in phase.get('transition_ray_indices', []):
            if 0 <= ray_idx < n_rays:
                flags[ray_idx] = 1

    return flags


def _apply_man_phases_to_cfradial(filepath: str, phases: List[Dict[str, Any]]) -> None:
    """
    Rewrite a CF-Radial file so its sweep structure reflects the detected MAN phases.

    The ``sweep`` dimension (and all sweep-indexed variables) is expanded from the
    original single sweep to one sweep per detected phase.  A standard
    ``antenna_transition`` variable is added if not already present.

    The original file is replaced atomically (write to a temp file then rename).

    Args:
        filepath: Path to the CF-Radial netCDF4 file to rewrite.
        phases:   Phase list from detect_man_sweep_phases().
    """
    n_phases = len(phases)
    tmp_path = filepath + '.tmp_phases'

    try:
        with nc4.Dataset(filepath, 'r') as src:
            file_format = src.file_format

            # Read azimuth/elevation/time for antenna_transition computation
            az  = src.variables['azimuth'][:]
            el  = src.variables['elevation'][:]
            t   = src.variables['time'][:]
            n_rays = len(t)

            ant_trans = _compute_man_antenna_transition_flag(az, el, t, phases)

            with nc4.Dataset(tmp_path, 'w', format=file_format) as dst:
                # Global attributes
                ga = {k: src.getncattr(k) for k in src.ncattrs()}
                ga['phase_sequence'] = ', '.join(p['phase'] for p in phases)
                dst.setncatts(ga)

                # Dimensions (replace 'sweep' size; keep unlimited dims unlimited)
                for dim_name, dim in src.dimensions.items():
                    if dim_name == 'sweep':
                        dst.createDimension(dim_name, n_phases)
                    elif dim.isunlimited():
                        dst.createDimension(dim_name, None)
                    else:
                        dst.createDimension(dim_name, len(dim))

                # Variables
                for vname, sv in src.variables.items():
                    fv = sv._FillValue if '_FillValue' in sv.ncattrs() else False
                    dv = dst.createVariable(vname, sv.dtype, sv.dimensions,
                                            fill_value=fv)
                    attrs = {k: sv.getncattr(k) for k in sv.ncattrs()
                             if k != '_FillValue'}
                    dv.setncatts(attrs)

                    if 'sweep' not in sv.dimensions:
                        # Not sweep-indexed: copy verbatim
                        dv[:] = sv[:]
                        continue

                    # Sweep-indexed: replace or copy
                    if vname == 'sweep_number':
                        dv[:] = np.arange(n_phases, dtype=np.int32)
                    elif vname == 'sweep_mode':
                        modes = [_MAN_PHASE_TO_SWEEP_MODE.get(p['phase'], 'manual_rhi')
                                 for p in phases]
                        if sv.dtype == np.dtype('S1') and len(sv.dimensions) == 2:
                            # char array: dims ('sweep', 'string_length_*')
                            str_len = sv.shape[1]
                            arr = np.zeros((n_phases, str_len), dtype='S1')
                            for idx, mode in enumerate(modes):
                                enc = mode.encode('ascii')
                                for j in range(min(len(enc), str_len)):
                                    arr[idx, j] = bytes([enc[j]])
                            dv[:] = arr
                        else:
                            dv[:] = np.array(modes, dtype=sv.dtype)
                    elif vname == 'sweep_start_ray_index':
                        dv[:] = np.array([p['start_idx'] for p in phases],
                                         dtype=np.int32)
                    elif vname == 'sweep_end_ray_index':
                        dv[:] = np.array([p['end_idx'] for p in phases],
                                         dtype=np.int32)
                    elif vname == 'fixed_angle':
                        dv[:] = np.array([p['mean_el'] for p in phases],
                                         dtype=np.float32)
                    elif vname == 'target_scan_rate':
                        dv[:] = np.ones(n_phases, dtype=np.float32)
                    else:
                        # Other sweep-indexed variable: tile first value
                        src_data = sv[:]
                        if hasattr(src_data, '__len__') and len(src_data) > 0:
                            dv[0] = src_data[0]

                # Add antenna_transition if absent from source
                if 'antenna_transition' not in src.variables:
                    atv = dst.createVariable('antenna_transition', 'i1', ('time',))
                    atv.long_name = 'antenna_is_in_transition_status'
                    atv.units = '1'
                    atv.comments = ('Flag indicating antenna is repositioning between '
                                    'sweeps (1=transition, 0=stable)')
                    atv.flag_values = np.array([0, 1], dtype=np.int8)
                    atv.flag_meanings = 'not_in_transition in_transition'
                    atv[:] = ant_trans

        shutil.move(tmp_path, filepath)
        print(f"  Phase split applied: {n_phases} phases written to {os.path.basename(filepath)}")

    except Exception:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        raise


# ==============================================================================
# PICASSO PROCESSING FUNCTIONS
# ==============================================================================

def process_camra_picasso_day_step1(
    datestr: str,
    inpath: str,
    outpath: str,
    yaml_project_file: str,
    yaml_instrument_file: str,
    data_version: str = "1.0.0",
    tracking_tag: str = "CFARR_0002",
    campaign: str = "picasso",
    single_sweep: bool = False,
    noise_file: str = None,
    split_man_phases: bool = True,
) -> None:
    """
    Process CAMRa PICASSO campaign data for a single day - Step 1.

    RHI, PPI and FIX scan types are processed via the standard
    :func:`process_camra_scan_type` helper.  MAN (manual aircraft-tracking)
    files are handled individually: each file is first converted to CF-Radial
    and then, when ``split_man_phases`` is True, the resulting file is rewritten
    with a sweep structure that reflects the distinct operational phases
    detected within the track (upward RHI, dwell/vertical-pointing, downward
    RHI, turning, etc.).

    Args:
        datestr:          Date string in YYYYMMDD format.
        inpath:           Input directory containing CAMRa files.
        outpath:          Output directory for processed files.
        yaml_project_file: Path to project YAML file.
        yaml_instrument_file: Path to instrument metadata YAML file.
        data_version:     Data version string.
        tracking_tag:     AMOF/CFARR tracking tag for PICASSO CAMRa data.
        campaign:         Campaign name string.
        single_sweep:     If True, FIX scans produce one file per input file.
                          PPI and RHI are always written as single-sweep files
                          regardless of this setting.
        noise_file:       Optional path to noise CSV file for noise subtraction.
        split_man_phases: If True, split each MAN file into its constituent scan
                          phases after CF-Radial conversion (default: True).
    """
    print(f"Processing CAMRa PICASSO day: {datestr}")
    print(f"Data version: {data_version}")
    print(f"Tracking tag: {tracking_tag}")
    print(f"Single sweep mode: {single_sweep}")
    print(f"MAN phase splitting: {split_man_phases}")

    if noise_file:
        print(f"Noise file parameter received: {noise_file}")
        print(f"Noise file exists: {os.path.exists(noise_file)}")
    else:
        print("No noise file parameter received")

    # Create output directory
    outdir = os.path.join(outpath, datestr)
    if not os.path.exists(outdir):
        os.makedirs(outdir)

    # Check if inpath already includes the date (i.e., when using --latest)
    path_parts = inpath.rstrip('/').split('/')
    if datestr in path_parts or 'latest' in path_parts:
        search_path = inpath
        print(f"Using direct path for file search: {search_path}")
    else:
        search_path = os.path.join(inpath, datestr)
        print(f"Using traditional date-based path: {search_path}")

    # Find CAMRa files for this date
    files_by_scan = find_camra_files(search_path, datestr)

    if not files_by_scan:
        print(f"No CAMRa files found for PICASSO {datestr}")
        return

    # Process each scan type
    scan_types = ['rhi', 'ppi', 'man', 'fix']

    for scan_type in scan_types:
        if scan_type not in files_by_scan:
            continue

        if scan_type == 'man' and split_man_phases:
            # MAN scans: convert each file individually, then apply phase splitting
            print(f"Processing {len(files_by_scan['man'])} MAN files with phase splitting")
            for man_file in files_by_scan['man']:
                print(f"  Converting MAN file: {os.path.basename(man_file)}")
                try:
                    cfradial_path = camra_utils.multi_camra2cfrad(
                        [man_file],
                        outdir,
                        scan_name='MAN',
                        tracking_tag=tracking_tag,
                        campaign=campaign,
                        data_version=data_version,
                        yaml_project_file=yaml_project_file,
                        yaml_instrument_file=yaml_instrument_file,
                        noise_file=noise_file,
                    )
                    if not cfradial_path or not os.path.exists(cfradial_path):
                        print(f"  Warning: no output file produced for {os.path.basename(man_file)}")
                        continue

                    # Read azimuth/elevation/time from the CF-Radial and detect phases
                    with nc4.Dataset(cfradial_path, 'r') as ds:
                        az  = ds.variables['azimuth'][:]
                        el  = ds.variables['elevation'][:]
                        t   = ds.variables['time'][:]

                    phases = detect_man_sweep_phases(az, el, t)
                    print(f"  Detected {len(phases)} phases: "
                          f"{[p['phase'] for p in phases]}")

                    if len(phases) > 1:
                        _apply_man_phases_to_cfradial(cfradial_path, phases)
                    else:
                        print(f"  Single phase ({phases[0]['phase']}) - no split needed")

                except Exception as exc:
                    print(f"  Error processing MAN file {man_file}: {exc}")
                    import traceback
                    traceback.print_exc()
        else:
            try:
                # PPI and RHI are always written as single-sweep files in PICASSO
                effective_single_sweep = True if scan_type in ('rhi', 'ppi') else single_sweep
                print(f"Processing {scan_type.upper()} with noise_file: {noise_file}")
                process_camra_scan_type(
                    files_by_scan[scan_type],
                    scan_type,
                    outdir,
                    yaml_project_file,
                    yaml_instrument_file,
                    data_version,
                    tracking_tag,
                    campaign,
                    effective_single_sweep,
                    noise_file=noise_file,
                )
            except Exception as exc:
                print(f"Error processing CAMRa {scan_type.upper()}: {exc}")

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================

def find_camra_files(
    search_path: str, 
    datestr: str, 
    file_filter: Optional[str] = None,
    exclude_filters: Optional[List[str]] = None
) -> Dict[str, List[str]]:
    """
    Find CAMRa files for the given date and path with optional filtering.
    
    Args:
        search_path: Directory to search for files
        datestr: Date string in YYYYMMDD format
        file_filter: Include only files containing this string
        exclude_filters: Exclude files containing any of these strings
        
    Returns:
        Dictionary mapping scan types to lists of files
    """
    if not os.path.exists(search_path):
        print(f"Search path does not exist: {search_path}")
        return {}
    
    # Search patterns for different scan types
    scan_patterns = {
        'rhi': [f'*{datestr}*rhi*.nc', f'*{datestr}*RHI*.nc'],
        'ppi': [f'*{datestr}*ppi*.nc', f'*{datestr}*PPI*.nc'],
        'man': [f'*{datestr}*man*.nc', f'*{datestr}*MAN*.nc', f'*{datestr}*manual*.nc'],
        'fix': [f'*{datestr}*fix*.nc', f'*{datestr}*FIX*.nc']
    }
    
    files_by_scan = {}
    
    for scan_type, patterns in scan_patterns.items():
        files = []
        for pattern in patterns:
            files.extend(glob.glob(os.path.join(search_path, pattern)))
        
        # Apply filters
        if file_filter:
            files = [f for f in files if file_filter.lower() in f.lower()]
        
        if exclude_filters:
            for exclude_filter in exclude_filters:
                files = [f for f in files if exclude_filter.lower() not in f.lower()]
        
        if files:
            files.sort()
            files_by_scan[scan_type] = files
            print(f"Found {len(files)} {scan_type.upper()} files")
        else:
            print(f"No {scan_type.upper()} files found")
    
    return files_by_scan


# CCREST-M PROCESSING FUNCTIONS
# ===============================

def process_camra_ccrest_day_step1(
    datestr: str,
    inpath: str,
    outpath: str,
    yaml_project_file: str,
    yaml_instrument_file: str,
    data_version: str = "1.0.0",
    tracking_tag: str = "AMOF_20230201132601",
    campaign: str = "ccrest-m"
) -> None:
    """
    Process CAMRa CCREST-M campaign data for a single day - Step 1.
    
    Processes RHI scans at two different azimuth angles for the CCREST-M campaign:
    - RHI-CCREST1: 270° azimuth (range 260-280°)
    - RHI-CCREST2: 246° azimuth (range 236-256°)
    
    Args:
        datestr: Date string in YYYYMMDD format
        inpath: Input directory path containing raw CAMRa files
        outpath: Output directory path for processed files
        yaml_project_file: Path to YAML project configuration file
        yaml_instrument_file: Path to YAML instrument configuration file
        data_version: Data version string (default: "1.0.0")
        tracking_tag: AMOF tracking tag (default: CCREST-M tag)
        campaign: Campaign name (default: "ccrest-m")
    """
    print(f"Processing CAMRa CCREST-M day: {datestr}")
    
    # Define the start and end times for the day
    start_date = datetime.datetime.strptime(datestr, '%Y%m%d')
    end_date = start_date + datetime.timedelta(days=1)
    
    # Find RHI files at 270° azimuth (CCREST1)
    rhi_files_270 = camra_utils.find_camra_rhi_files(
        start_date.strftime('%Y-%m-%d %H:%M:%S'),
        end_date.strftime('%Y-%m-%d %H:%M:%S'),
        260, 280, inpath
    )
    
    # Find RHI files at 246° azimuth (CCREST2)
    rhi_files_246 = camra_utils.find_camra_rhi_files(
        start_date.strftime('%Y-%m-%d %H:%M:%S'),
        end_date.strftime('%Y-%m-%d %H:%M:%S'),
        236, 256, inpath
    )
    
    print(f"RHI files at 270°: {len(rhi_files_270)}")
    print(f"RHI files at 246°: {len(rhi_files_246)}")
    
    # Process RHI-CCREST1 (270° azimuth)
    if len(rhi_files_270) > 0:
        print("Processing RHI-CCREST1 (270° azimuth)")
        RadarDS_RHI1 = camra_utils.multi_camra2cfrad(
            rhi_files_270,
            outpath,
            scan_name='RHI-CCREST1',
            data_version=data_version,
            tracking_tag=tracking_tag,
            campaign=campaign
        )
    else:
        print("No RHI files found for CCREST1 (270° azimuth)")
    
    # Process RHI-CCREST2 (246° azimuth)
    if len(rhi_files_246) > 0:
        print("Processing RHI-CCREST2 (246° azimuth)")
        RadarDS_RHI2 = camra_utils.multi_camra2cfrad(
            rhi_files_246,
            outpath,
            scan_name='RHI-CCREST2',
            data_version=data_version,
            tracking_tag=tracking_tag,
            campaign=campaign
        )
    else:
        print("No RHI files found for CCREST2 (246° azimuth)")
    
    print(f"Completed CCREST-M processing for {datestr}")


def process_camra_ccrest_vpt_day_step1(
    datestr: str,
    inpath: str,
    outpath: str,
    yaml_project_file: str,
    yaml_instrument_file: str,
    data_version: str = "1.0.0",
    tracking_tag: str = "AMOF_20230201132601",
    campaign: str = "ccrest-m"
) -> None:
    """
    Process CAMRa CCREST-M VPT (Vertically Pointing) data for a single day.
    
    Args:
        datestr: Date string in YYYYMMDD format
        inpath: Input directory path containing raw CAMRa VPT files
        outpath: Output directory path for processed files
        yaml_project_file: Path to YAML project configuration file
        yaml_instrument_file: Path to YAML instrument configuration file
        data_version: Data version string (default: "1.0.0")
        tracking_tag: AMOF tracking tag (default: CCREST-M tag)
        campaign: Campaign name (default: "ccrest-m")
    """
    print(f"Processing CAMRa CCREST-M VPT day: {datestr}")
    
    # Define the start and end times for the day
    start_date = datetime.datetime.strptime(datestr, '%Y%m%d')
    end_date = start_date + datetime.timedelta(days=1)
    
    # Find VPT files for the day
    try:
        vpt_files = camra_utils.find_camra_vpt_files(
            start_date.strftime('%Y-%m-%d %H:%M:%S'),
            end_date.strftime('%Y-%m-%d %H:%M:%S'),
            inpath
        )
        print(f"Found {len(vpt_files)} VPT files")
        
        if len(vpt_files) > 0:
            RadarDS_VPT = camra_utils.multi_camra2cfrad(
                vpt_files,
                outpath,
                scan_name='fix',
                data_version=data_version,
                tracking_tag=tracking_tag,
                campaign=campaign
            )
            print(f"Successfully processed VPT data for {datestr}")
        else:
            print(f"No VPT files found for {datestr}")
            
    except Exception as e:
        print(f"VPT processing error for {datestr}: {e}")


def process_camra_ccrest_vpt_day_ts(
    datestr: str,
    ts_indir: str,
    mom_indir: str,
    outdir: str,
    yaml_project_file: str,
    yaml_instrument_file: str,
    data_version: str = "1.0.0",
    tracking_tag: str = "AMOF_20230201132601"
) -> None:
    """
    Process CAMRa CCREST-M VPT time series data for a single day.
    
    This function processes VPT time series data through the following pipeline:
    1. Convert L0a to L0b
    2. Convert L0b to L1
    3. Convert L1 time series to moments
    
    Args:
        datestr: Date string in YYYYMMDD format
        ts_indir: Input directory path for time series L0a files
        mom_indir: Input directory path for moment files
        outdir: Output directory path for processed files
        yaml_project_file: Path to YAML project configuration file
        yaml_instrument_file: Path to YAML instrument configuration file
        data_version: Data version string (default: "1.0.0")
        tracking_tag: AMOF tracking tag (default: CCREST-M tag)
    """
    print(f"Processing CAMRa CCREST-M VPT time series day: {datestr}")
    
    # Define the start and end times for the day
    start_date = datetime.datetime.strptime(datestr, '%Y%m%d')
    end_date = start_date + datetime.timedelta(days=1)
    
    # Set up output paths
    l0bpath = os.path.join(outdir, 'ts', 'L0b', datestr)
    l1path = os.path.join(outdir, 'ts', 'L1', datestr)
    mom_l1a_path = os.path.join(mom_indir, datestr)
    mom_l1b_path = os.path.join(outdir, 'L1b', datestr)
    
    # Step 1: Convert L0a to L0b
    try:
        vpt_ts_files_l0a = camra_utils.find_camra_vpt_ts_files(
            start_date.strftime('%Y-%m-%d %H:%M:%S'),
            end_date.strftime('%Y-%m-%d %H:%M:%S'),
            ts_indir,
            level='l0a'
        )
        print(f"Found {len(vpt_ts_files_l0a)} L0a files")
        
        if len(vpt_ts_files_l0a) > 0:
            for f in vpt_ts_files_l0a:
                camra_utils.convert_camra_ts_l0a2l0b(
                    f, l0bpath,
                    tracking_tag=tracking_tag,
                    data_version=data_version
                )
            print("Completed L0a to L0b conversion")
    except Exception as e:
        print(f"VPT L0a to L0b conversion error: {e}")
    
    # Step 2: Convert L0b to L1
    try:
        vpt_ts_files_l0b = camra_utils.find_camra_vpt_ts_files(
            start_date.strftime('%Y-%m-%d %H:%M:%S'),
            end_date.strftime('%Y-%m-%d %H:%M:%S'),
            l0bpath,
            level='l0b'
        )
        print(f"Found {len(vpt_ts_files_l0b)} L0b files")
        
        if len(vpt_ts_files_l0b) > 0:
            for f in vpt_ts_files_l0b:
                print(f"Converting: {f}")
                camra_utils.convert_camra_ts_l0b2l1(
                    f, l1path,
                    tracking_tag=tracking_tag,
                    data_version=data_version
                )
            print("Completed L0b to L1 conversion")
    except Exception as e:
        print(f"VPT L0b to L1 conversion error: {e}")
    
    # Step 3: Convert L1 time series to moments
    try:
        camra_utils.convert_camra_tsl1tomoments(l1path, mom_l1a_path, mom_l1b_path)
        print("Completed L1 to moments conversion")
    except Exception as e:
        print(f"VPT L1 to moments conversion error: {e}")


# ==============================================================================
# DYMECS PROCESSING FUNCTIONS
# ==============================================================================

def process_camra_dymecs_day_step1(
    datestr: str,
    inpath: str,
    outpath: str,
    yaml_project_file: str,
    yaml_instrument_file: str,
    data_version: str = "1.0.0",
    tracking_tag: str = "CRF_85",
    campaign: str = "dymecs",
    single_sweep: bool = True
) -> None:
    """
    Process CAMRa DYMECS campaign data for a single day - Step 1.
    
    DYMECS (Dynamical and microphysical evolution of convective storms)
    processing handles RHI and PPI scans.
    
    Args:
        datestr: Date string in YYYYMMDD format
        inpath: Input directory containing CAMRa files
        outpath: Output directory for processed files
        yaml_project_file: Path to project YAML file
        yaml_instrument_file: Path to instrument YAML file
        data_version: Data version string (default: "1.0.0")
        tracking_tag: AMOF tracking tag (default: "CRF_85")
        campaign: Campaign name (default: "dymecs")
        single_sweep: If True, process each file separately (default: True)
    """
    print(f"Processing CAMRa DYMECS day: {datestr}")
    
    # Create output directory
    outdir = os.path.join(outpath, datestr)
    if not os.path.exists(outdir):
        os.makedirs(outdir)
    
    # Find CAMRa files for this date
    files_by_scan = find_camra_files(inpath, datestr)
    
    if not files_by_scan:
        print(f"No CAMRa files found for DYMECS {datestr}")
        return
    
    # Process RHI and PPI scan types
    scan_types = ['rhi', 'ppi']
    
    for scan_type in scan_types:
        if scan_type in files_by_scan:
            try:
                process_camra_scan_type(
                    files_by_scan[scan_type],
                    scan_type,
                    outdir,
                    yaml_project_file,
                    yaml_instrument_file,
                    data_version,
                    tracking_tag,
                    campaign,
                    single_sweep
                )
            except Exception as e:
                print(f"Error processing CAMRa DYMECS {scan_type.upper()}: {e}")


# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================

def process_camra_scan_type(
    files: List[str],
    scan_type: str,
    outdir: str,
    yaml_project_file: str,
    yaml_instrument_file: str,
    data_version: str,
    tracking_tag: str,
    campaign: str,
    single_sweep: bool,
    comment_suffix: Optional[str] = None,
    noise_file: Optional[str] = None
) -> None:
    """
    Process CAMRa files for a specific scan type.
    """
    if not files:
        print(f"No {scan_type.upper()} files to process")
        return
    
    print(f"Processing {len(files)} {scan_type.upper()} files")
    
    # Debug noise file parameter
    if noise_file:
        print(f"Scan processing received noise_file: {noise_file}")
    else:
        print("Scan processing: no noise file specified")
    
    if single_sweep:
        # Process each file individually
        for file_path in files:
            print(f"Processing single file: {os.path.basename(file_path)}")
            
            try:
                print(f"Calling multi_camra2cfrad with noise_file: {noise_file}")
                radar_ds_path = camra_utils.multi_camra2cfrad(
                    [file_path],
                    outdir,
                    scan_name=scan_type.upper(),
                    tracking_tag=tracking_tag,
                    campaign=campaign,
                    data_version=data_version,
                    yaml_project_file=yaml_project_file,
                    yaml_instrument_file=yaml_instrument_file,
                    noise_file=noise_file
                )
                
                # Add comment suffix if provided
                if comment_suffix and radar_ds_path and os.path.exists(radar_ds_path):
                    with nc4.Dataset(radar_ds_path, 'r+') as ds:
                        original_comment = getattr(ds, 'comment', '')
                        ds.comment = f"{original_comment} {comment_suffix}".strip()
                
                print(f"Successfully processed single {scan_type.upper()} file: {os.path.basename(file_path)}")
            except Exception as e:
                print(f"Error processing single {scan_type.upper()} file {file_path}: {e}")
                import traceback
                traceback.print_exc()
    else:
        # Process multiple files concatenated
        print(f"Processing {len(files)} {scan_type.upper()} files concatenated")
        
        try:
            radar_ds_path = camra_utils.multi_camra2cfrad(
                files,
                outdir,
                scan_name=scan_type.upper(),
                tracking_tag=tracking_tag,
                campaign=campaign,
                data_version=data_version,
                yaml_project_file=yaml_project_file,
                yaml_instrument_file=yaml_instrument_file,
                noise_file=noise_file  # Pass noise file to processing
            )
            
            # Add comment suffix if provided
            if comment_suffix and radar_ds_path and os.path.exists(radar_ds_path):
                with nc4.Dataset(radar_ds_path, 'r+') as ds:
                    original_comment = getattr(ds, 'comment', '')
                    ds.comment = f"{original_comment} {comment_suffix}".strip()
            
            print(f"Successfully processed {len(files)} {scan_type.upper()} files concatenated")
        except Exception as e:
            print(f"Error processing concatenated {scan_type.upper()} files: {e}")

# ==============================================================================
# UNIFIED CAMPAIGN PROCESSING FUNCTIONS
# ==============================================================================

def get_campaign_info(campaign: str) -> Dict[str, Any]:
    """
    Get campaign-specific configuration parameters for CAMRa radar.
    
    Args:
        campaign: Campaign name
        
    Returns:
        Dictionary of campaign-specific parameters
    """
    campaign_configs = {
        'woest': {
            'tracking_tag': 'AMOF_20220922221548',
            'data_version': '1.0.1',
            'modes': ['auto', 'iop', 'sop', 'other']
        },
        'kasbex': {
            'tracking_tag': 'AMOF_20250508133639',
            'data_version': '1.0.1'
        },
        'picasso': {
            'tracking_tag': 'CFARR_0002',
            'data_version': '1.0.0'
        }
    }
    
    return campaign_configs.get(campaign, {
        'tracking_tag': f'AMOF_{campaign.upper()}',
        'data_version': '1.0.1'
    })

def load_yaml_config(yaml_project_file: str, yaml_instrument_file: str) -> Dict[str, Any]:
    """
    Load configuration from YAML files for CAMRa radar.
    
    Args:
        yaml_project_file: Path to project YAML file
        yaml_instrument_file: Path to instrument YAML file
        
    Returns:
        Dictionary of configuration parameters
    """
    config = {
        'data_version': '1.0.1',
        'location': 'cao'
    }
    
    # Load project YAML
    try:
        with open(yaml_project_file, 'r') as f:
            project_data = yaml.safe_load(f)
        
        print(f"Loading configuration from: {yaml_project_file}")
        
        # Navigate through YAML structure for CAMRa radar.
        #
        # The file is a list of {tracking_tag: {...}} documents, so the
        # instrument list sits one level down.  This used to test
        # "'ncas_instruments' in project_data" against the list itself,
        # which is never true, so the block never ran and the function
        # always returned the defaults set above.  Nothing calls it at
        # present, which is why that went unnoticed.
        _bodies = []
        for _entry in (project_data if isinstance(project_data, list)
                       else [project_data]):
            if isinstance(_entry, dict):
                _bodies.extend(v for v in _entry.values()
                               if isinstance(v, dict))

        _instruments = []
        for _body in _bodies:
            # facility_instruments is the current spelling; ncas_instruments
            # is accepted so an older YAML still works.
            _instruments = (_body.get('facility_instruments')
                            or _body.get('ncas_instruments') or _instruments)

        if _instruments:
            for instrument in _instruments:
                if 'radar-camra-1' in instrument:
                    radar_config = instrument['radar-camra-1']
                    
                    # Extract processing software version
                    if 'processing_software' in radar_config and 'version' in radar_config['processing_software']:
                        config['data_version'] = radar_config['processing_software']['version']
                    
                    # Extract location
                    if 'platform' in radar_config and 'location' in radar_config['platform']:
                        config['location'] = radar_config['platform']['location'].lower()
                    
                    break
        
    except Exception as e:
        print(f"Warning: Could not load project YAML config: {e}")
        print(f"Using default data_version: {config['data_version']}")
    
    return config

def process_campaign_day(
    campaign: str,
    datestr: str,
    inpath: str,
    outpath: str,
    yaml_project_file: str,
    yaml_instrument_file: str,
    data_version: str = None,
    single_sweep: bool = False,
    noise_file: str = None,  # Add noise file parameter
    **kwargs
) -> None:
    """
    Process a single day of campaign data for CAMRa radar.
    
    Args:
        campaign: Campaign name ('woest', 'kasbex', 'picasso')
        datestr: Date string in YYYYMMDD format
        inpath: Input directory path
        outpath: Output directory path
        yaml_project_file: Path to project YAML file
        yaml_instrument_file: Path to instrument YAML file
        data_version: Data version string (if None, uses campaign default)
        single_sweep: If True, create separate files for each sweep
        noise_file: Path to noise CSV file (optional)
        **kwargs: Additional campaign-specific arguments (e.g., woest_mode)
    """
    campaign_lower = campaign.lower()
    
    # Get campaign-specific configuration
    campaign_info = get_campaign_info(campaign_lower)
    
    # Set default data version if not provided
    if data_version is None:
        data_version = campaign_info.get('data_version', '1.0.1')
    
    # Define available processors
    processors = {
        'woest': process_camra_woest_day_step1,
        'kasbex': process_camra_kasbex_day_step1,
        'picasso': process_camra_picasso_day_step1
    }
    
    if campaign_lower not in processors:
        available_campaigns = list(processors.keys())
        raise ValueError(f"Unknown campaign '{campaign}' for CAMRa radar. Available: {available_campaigns}")
    
    # Set up processing arguments
    processing_args = {
        'datestr': datestr,
        'inpath': inpath,
        'outpath': outpath,
        'yaml_project_file': yaml_project_file,
        'yaml_instrument_file': yaml_instrument_file,
        'data_version': data_version,
        'single_sweep': single_sweep,
        'tracking_tag': campaign_info.get('tracking_tag', f'AMOF_{campaign.upper()}'),
        'campaign': campaign_lower,
        'noise_file': noise_file,  # Pass noise file to processing functions
        **kwargs
    }
    
    print(f"Processing {campaign.upper()} campaign data for CAMRa radar - {datestr}")
    print(f"Configuration:")
    print(f"  Data version: {data_version}")
    print(f"  Single sweep: {single_sweep}")
    print(f"  Tracking tag: {processing_args['tracking_tag']}")
    
    # Add campaign-specific parameter info
    if campaign_lower == 'woest' and 'woest_mode' in kwargs:
        print(f"  WOEST mode: {kwargs['woest_mode']}")
    
    # Call the appropriate processor
    processor = processors[campaign_lower]
    processor(**processing_args)
    
    print(f"Completed {campaign.upper()} processing for CAMRa radar - {datestr}")