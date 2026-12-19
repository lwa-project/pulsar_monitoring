#!/usr/bin/env python3

"""
Script to help manage the LWA pulsar monitoring database.
"""

import os
import sys
import time
import ephem
import numpy
import shutil
import argparse
from datetime import datetime, timezone

from runPulsarMonitoring import _LAST_OBSERVED_FILENAME, load_catalog, load_last_observed, save_last_observed


def main(args):
    # Load in the target list
    bdys = load_catalog()
        
    # Load in the most recent backup of the last observed MJDs, if it exists
    old_last_mjds = load_last_observed(_LAST_OBSERVED_FILENAME+'.1')
    
    # Find the entry to reset
    idx = None
    for i,bdy in enumerate(bdys):
        if bdy.name == args.name:
            idx = i
            break
    if idx is None:
        raise RuntimeError("Cannot find pulsar '%s' in the database" % args.name)
            
    # Prompt
    old_mjd = bdys[idx].last_mjd
    if args.mjd is not None:
        new_mjd = str(args.mjd)
    elif args.name in old_last_mjds and old_last_mjds[args.name] < bdys[idx].last_mjd:
        new_mjd = str(old_last_mjds[args.name])
    else:
        new_mjd = input('new MJD for last run date for %s? ' % (args.name))
    new_mjd = int(new_mjd, 10)
    
    yn = input('change last run date for %s from %i to %i? ' % (args.name, old_mjd, new_mjd))
    if yn.lower() in ('y', 'yea', 'yes'):
        # Update
        bdys[idx].last_mjd = new_mjd
        
        # Backup the last observed MJDs and write out the new version
        save_last_observed(bdys)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Reset the MJD last observed for a pulsar from the LWA pulsar monitoring observations')
    parser.add_argument('name', type=str, 
                        help='pulsar name')
    parser.add_argument('-m', '--mjd', type=int, 
                        help='MJD to reset the last run date to')
    args = parser.parse_args()
    main(args)
