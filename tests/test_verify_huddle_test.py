import numpy as np
import pytest, shutil, os, obspy
import gemlog
from gemlog.huddle_test import verify_huddle_test

def setup_module():
    try:
        shutil.rmtree('tmp') # exception if the directory doesn't exist
    except:
        pass
    os.makedirs('tmp')
    os.chdir('tmp')
    
def teardown_module():
    os.chdir('..')
    shutil.rmtree('tmp') 


def test_verify_huddle_test():
    verify_huddle_test('../data/test_data/huddle_test')
    # this test has disagreeing stop times because a battery died. add a check for that.
    # report is made in data folder. need to add an option to make the report in any folder.

def test_verify_huddle_test_aspen():
    verify_huddle_test('../data/test_data/huddle_test_aspen')
    # this test data uses 5-digit serial numbers and the Aspen metadata format (V/mA/RH
    # instead of A2/A3/FIFO/overruns/stack). report is made in data folder.


def test_gps_cycle_from_raw_config_line(tmp_path):
    from gemlog.huddle_test import _gps_cycle_seconds
    # an Aspen log in the project folder itself, with a 30-minute GPS cycle in its C line
    (tmp_path / '20261102_000000..10024..log').write_text('#AspenLog0.5\nS,10024\n#Firmware0.8.5-31\n'
                                                          'C,128,128,128,128,2500,1,30,20,0,0,1\n')
    assert _gps_cycle_seconds(str(tmp_path), '10024') == 1800
    assert _gps_cycle_seconds(str(tmp_path), '10025') is None # no raw files for this logger: caller assumes 15 min
