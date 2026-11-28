#!/bin/bash
# Part of the public analysis code for district-level respiratory tuberculosis mortality in Korea, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
# Issue wrapper delegates both issue and global admission to the common scheduler.
export HW_HO="60" HW_RSLOT_CAP=1
exec bash "$(dirname "$0")/rslot.sh" "$@"
