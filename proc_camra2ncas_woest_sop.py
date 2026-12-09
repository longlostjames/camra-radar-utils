#!/usr/bin/env python

import getopt, sys, os

import datetime

import netCDF4 as nc4

import pyart
import numpy as np
import numpy.ma as ma
import shutil
import glob
import gzip

import matplotlib.pyplot as plt
import matplotlib.dates as mdates
import matplotlib.gridspec as gridspec
import cmocean
import getpass, socket

import pandas as pd

import cftime

version = 0.1

sys.path.append('/home/users/cjwalden/git/camra-radar-utils')

import campaign_processing

from pathlib import Path
homepath = Path.home()


try:
    opts, args = getopt.getopt(sys.argv[1:], "d:i:o:v:",
                               ["date=","inpath=","outpath=","version="])
except getopt.GetoptError as err:
        # print help information and exit:
        print(err) # will print something like "option -a not recognized
        sys.exit(2)

data_date = datetime.datetime.now()
datestr = data_date.strftime('%Y%m%d')
tracking_tag = 'AMOF_20220922221548';

campaign = 'woest';

data_version = "1.0.2"
inpath = None
outpath = None

# Get the directory where this script is located
script_dir = os.path.dirname(os.path.abspath(__file__))
yaml_project_file = os.path.join(script_dir, 'campaigns', f'{campaign}_project.yml')
yaml_instrument_file = os.path.join(homepath,'amof_instruments','amof_instruments.yml')

print(yaml_project_file);

for o, a in opts:
    if o == "-d":
        datestr = a;
    elif o == "-i":
        inpath = a;
    elif o == "-o":
        outpath = a;
    elif o == "-v":
        data_version = a;
    else:
        assert False, "unhandled option"


camrapath = '/gws/pw/j07/ncas_obs_vol2/cao/raw_data/ncas-radar-camra-1';
ncas_radar_vol1_path = '/gws/nopw/j04/ncas_radar_vol1';
amof_proc_path = '/gws/pw/j07/ncas_obs_vol2/cao/processing/ncas-radar-camra-1'
if inpath is None:
    inpath = os.path.join(camrapath,'data','campaign','20230602_woest','raw',datestr,'sop');

#outpath = os.path.join(ncas_radar_vol1_path,'cjw','projects',campaign,'camra','L1b',datestr);
# v1.0.2 onwards goes to its own tree so it cannot be confused with,
# or overwrite, the published v1.0.0/v1.0.1 products.
if outpath is None:
    l1dir = 'L1' if data_version in ('1.0.0','1.0.1') else f'L1_v{data_version}'
    outpath = os.path.join(amof_proc_path,campaign,l1dir,'sop');


# exist_ok, not a prior isdir check: the array runs a task per day and they
# share <period> directories, so two tasks can pass the check together and
# the loser dies with FileExistsError on a directory that is now fine.
os.makedirs(outpath, exist_ok=True);

campaign_processing.process_camra_woest_sop_step1(datestr,inpath,outpath,yaml_project_file,yaml_instrument_file,data_version=data_version);


