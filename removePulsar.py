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

from runPulsarMonitoring import load_catalog, save_catalog


def main(args):
    # Load in the target list
    bdys = load_catalog()
        
    # Find the entry to remove
    idx = None
    for i,bdy in enumerate(bdys):
        if bdy.name == args.name:
            idx = i
            break
    if idx is None:
        raise RuntimeError("Cannot find pulsar '%s' in the database" % args.name)
        
    # Prompt
    if args.force:
        yn = 'y'
    else:
        yn = input('remove %s (entry #%i)? ' % (args.name, idx))
    if yn.lower() in ('y', 'yea', 'yes'):
        ## Remove
        del bdys[idx]
       
        ## Backup the catalog and write out the new version
        save_catalog(bdys)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Remove a pulsar from the LWA pulsar monitoring observations')
    parser.add_argument('name', type=str, 
                        help='pulsar name')
    parser.add_argument('-f', '--force', action='store_true', 
                        help='do not prompt for confirmation')
    args = parser.parse_args()
    main(args)
