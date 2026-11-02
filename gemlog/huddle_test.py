#/usr/bin/env python
import pandas as pd
import numpy as np
import scipy.signal
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
import os, re, glob, getopt, sys, shutil
import obspy, gemlog
import time
import datetime
from gemlog.gemlog_aux import check_lags
from gemlog.gemlog_aux import _interpolate_stream
from gemlog.aspen_log import find_aspen_logs
from io import StringIO 
import pdb
from fpdf import FPDF
from matplotlib.backends.backend_pdf import PdfPages

fifo_soft_limit = 5
fifo_hard_limit = 50

# Define battery voltage range
batt_min = 1.7
batt_max = 15
batt_diff_warning = 0.5

# Define temperature range
temp_min = -20
temp_max = 60
temp_diff_warning = 5
group_temp_diff_max = 1.5

# Define A2 and A3 range
A_min = 0
A_max = 3.1

def _metadata_status(status, message, status_list, serial_num, dataframe = None, col_name = None):
    # ordered input before named input
    """
    Writes the metadata status to a status dataframe and save=s message to appropriate list.
    metadata_status(status, message, status_list, column_header, serial_num, dataframe = None)
    status : string - status of metadata (error, warning, note)
    message : string - resulting message that prints to console
    status_list : list - contains printed status messages
    col_name : string - name of metadata test
    serial_num : int - serial number of logger
    dataframe : pandas dataframe - Change from none if saving into individual test dataframe
    
    Returns
    -------
    status_list: updated status list with status message
    dataframe: and one word status to dataframe if specified

    """
    if dataframe is not None and col_name is not None:
        dataframe.loc[serial_num, col_name] = status.upper()
    status_list.append(message)
    print(message)
    return(dataframe, status_list)

def _min_starttime(SN_list, path):
    t1 = []
    t2 = []
    for SN in SN_list:
        stream = obspy.read(path +'/mseed/*..' + SN + '..HDF.mseed')
        trace = stream[0]
        t1.append(trace.starttime)
        t2.append(trace.endtime)
    # find maximum start time index
    # find minimum end time index
    # return max starttime and min endtime

def _gps_cycle_seconds(path, SN):
    """GPS cycle length (s) from the config (C) line of SN's raw files: Aspen log files in path itself (where
    extract_aspen_logs reads them by default), or Gem/older Aspen raw files in path/raw (gemconvert's default input).
    None if no raw files for SN are found there."""
    for rawpath in [path, os.path.join(path, 'raw')]:
        candidates = find_aspen_logs(rawpath, SN) + sorted(glob.glob(os.path.join(rawpath, 'FILE[0-9][0-9][0-9][0-9].???')))
        for fn in candidates:
            try:
                if not fn.endswith('.log') and gemlog.core._read_SN(fn) != SN:
                    continue
                if gemlog.core._read_format_version(fn).startswith('Aspen'):
                    config = gemlog.core._read_config_aspen(fn)
                else:
                    config = gemlog.core._read_config_gem(fn)
                return 60 * int(config['gps_cycle'])
            except Exception: # unreadable or corrupt file: try the next one
                continue
    return None

def unique(list1):
    unique, index = np.unique(list1, return_index=True)
    return sorted(unique)

cell_width = 16
cell_height = 10
class PDF(FPDF):
    def footer(self):
        # Position at 1.5 cm from bottom
        self.set_y(-15)
        self.set_font('helvetica', 'I', 8)
        self.set_text_color(128)
        self.cell(0, cell_height, 'Page ' + str(self.page_no()), 0, 0, 'R')

    def heading(self, heading_name):
        # Arial 12
        self.ln()
        self.set_font('helvetica', 'B', size = 10)
        self.cell(0,cell_height, heading_name, border=0, ln=0, align= 'L')
        self.ln()
        self.set_font('helvetica', size=8)
        
    def import_df(self, dataframe, SN_list, cell_width = cell_width, cell_height = cell_height, font_size = 6, sn_width = 8):
        self.set_font('helvetica', size=font_size)
        for i in range(0,len(dataframe)):
           self.cell(sn_width,cell_height, '%s' % SN_list[i])
           for j in range(0,len(dataframe.columns)): 
               if type(dataframe.iloc[i,j]) is not str:
                   self.cell(cell_width,cell_height, '%s' % np.round(dataframe.iloc[i,j],3), 1, 0, 'C')
               else:
                   self.cell(cell_width,cell_height, '%s' % dataframe.iloc[i,j], 1, 0, 'C')
           self.ln()
           
    def import_list(self, list_name):
        self.set_font('helvetica', size=8)
        for i, value in enumerate(list_name):
            self.cell(cell_width,4, '%s' % list_name[i], ln=1)
            
    def table_col(self, dataframe, cell_width = cell_width, cell_height = cell_height, font_size = 8, sn_width = 8):
        self.set_font('helvetica', size = font_size)
        status_header = []
        for index, col in enumerate(dataframe.columns):
           col_header = [[],[]]
           col_header = col.split() 
           status_header.append(col_header)
        #reduce excessive word sizes
        for word in status_header:
            if word[0] == "Temperature":
                word[0] = "Temp"
            if word[1] == "overruns":
                word[1] = "overrun"
                
        space = ''
        for i, header in enumerate(status_header):
            if len(status_header[i]) == 3:
                status_header[i].insert(0,space)
            elif len(status_header[i]) == 2:
                status_header[i].insert(0,space)
                status_header[i].insert(1,space)
            elif len(status_header[i]) == 1:
                status_header[i].insert(0,space)
                status_header[i].insert(1,space)
                status_header[i].insert(2,space)
            else:
                pass
            
        for j in range(0,4):
            if j == 2:
                self.cell(sn_width,cell_height, 'SN') # Create SN column heading
            else:
                self.cell(sn_width,cell_height, ' ') #Other lines are blank in SN column heading
            for i, header in enumerate(status_header):
                self.cell(cell_width, cell_height/2, '%s' % status_header[i][j]) # cell width, height
            self.ln() 
            
def verify_huddle_test(path, SN_list = [], SN_to_exclude = [], individual_only = False, run_crosscorrelation_checks = False, generate_report = True):
    """Perform a battery of tests on converted data from a huddle test to ensure that no loggers are
    obviously malfunctioning. 

    verify_huddle_test assumes that the loggers start recording data simultaneously, stop recording 
    data simultaneously, and are all located in the same place (barbs within about 30 cm). 
    
    Checks performed on each logger individually include the following:
    --Reported temperature, battery power, and A2/A3 are reasonable. Unreasonable values could 
    indicate hardware problems.
    --Other metadata show no evidence of memory overruns or other computational problems.
    --GPS information is collected frequently and shows a consistent location.
    --Waveforms do not appear to be clipped or otherwise problematic.

    Checks performed by comparing loggers to each other for consistency include the following:
    --All loggers record approximately the same temperature time series.
    --GPS data show all loggers being in approximately the same place.
    --During high signal/noise ratio periods, time lags among sensors are mostly zero. If this is 
    not true, it means that sample timing is being calculated badly, so array analyses could be
    inaccurate.

    Parameters
    ----------
    path : str
        Path to project folder, which contains subfolders mseed, metadata, and gps
    SN_list : list
        List of serial numbers that should be processed
    SN_to_exclude : list
        List of serial numbers that should NOT be processed

    Returns
    -------
    dict with following elements:
    --errors: list of problems that must be fixed
    --warnings: list of potential problems
    --stats: data frame showing quantitative results for all tests
    --results: data frame showing qualitative results for all tests
    """
    #%%
    if False: ## set default input values in development; set to True if running the code line-by-line
        if os.getlogin() == 'jake':
            path = '/home/jake/Work/gemlog_python/demo_QC'
        else:
            print('unknown user, need to define path')
        SN_list = []
        SN_to_exclude = []
        individual_only = False
        run_crosscorrelation_checks = False
        generate_report = True
        
    ## Create folder for figures
    figure_path = os.path.join(path, "figures")
    file_exists = os.path.exists(figure_path)
    if file_exists == False:    
        os.mkdir(figure_path)
    else:
        pass
    
    
    ## Create blank error, warning, and notes lists to save console messages
    errors = []
    warnings = []
    notes = []
    
    ## Huddle test performance requirements:
    #   >=3 loggers must have barbs facing each other and all within 15 cm, 
    #   in a turbulence-suppressed semi-enclosed space, sitting on a shared hard
    #   surface on top of padding, with good GPS signal, in a site that is not 
    #   next to a continuous noise source (duty cycle < 80%). Loggers should all
    #   start and stop acquisition within 1 minute of each other, and run for at
    #   least one week.

    metadata_path = path + '/metadata'
    gps_path = path + '/gps'
    mseed_path = path + '/mseed'
    for test_path in [metadata_path, gps_path, mseed_path]:
        try:
            fn = os.listdir(test_path)
        except:
            raise(Exception(test_path + ' not found'))

    ## identify the list of serial numbers to test, including user input to include/exclude
    if len(SN_list) == 0:
        # gps filenames are '<SN>gps_<n>.txt'; SN length varies (3 digits for Gem, 5 for Aspen)
        SN_list = unique([re.match(r'(.+)gps_\d+\.txt$', os.path.basename(filename)).group(1)
                          for filename in glob.glob(path + '/gps/*')])
    SN_list = [SN for SN in SN_list if SN not in SN_to_exclude]
    print('Identified serial numbers ' + str(SN_list))
   
    pstats_df = pd.DataFrame(index = SN_list) #create dataframe for parameter statistics
    errors_df = pd.DataFrame(index = SN_list) #create dataframe for errors by category
    group_df = pd.DataFrame(index = SN_list) #create dataframe for group gps test
    
    gps_dict = {} 
    metadata_dict = {}
    interval_dict = {}
    #### Individual Metadata: 
    ### Initialize plots
    plt.close('all') #close any previous figures  
    
    ## Create a PDF output of plots
    # maybe delete?
    plot_dir = 'plots'
    
    ##Create battery and temperature time series graphs for all SN
    voltage_fig = plt.figure(0, figsize = (6.5,5))
    voltage_ax = voltage_fig.subplots()
    voltage_ax.set_title("Voltage")
    voltage_ax.set_ylabel("voltage (V)")
    voltage_ax.set_ylim([0, 16])
    voltage_ax.set_xlabel("month-date hour")

    temp_fig = plt.figure(9, figsize = (6.5,5))
    temp_ax = temp_fig.subplots()
    temp_ax.set_title("Temperature")
    temp_ax.set_ylabel("temperature (C)")
    temp_ax.set_ylim([0, 40])
    temp_ax.set_xlabel("month-date hour")
    
    ##Create A2 and A3 time series graphs for all SN
    A2_A3_fig = plt.figure(1, figsize = (6.5,5))
    A2_A3_ax = A2_A3_fig.subplots(2)
    A2_A3_ax[0].set_title("A2")
    A2_A3_ax[0].set_ylabel("Voltage (V)")
    A2_A3_ax[0].set_xlabel("month-date hour")
    A2_A3_ax[1].set_title("A3")
    A2_A3_ax[1].set_ylabel("Voltage (V)")
    A2_A3_ax[1].set_xlabel("month-date hour")
    A2_A3_fig.tight_layout(h_pad = 3.0)
    
    #Create GPS runtime histogram plots for all SN 
    # will not plot for single SN
    # get list of axis even if there is only one in SN_list
    gps_fig = plt.figure(2, figsize = (6.5,5),)
    gps_ax = gps_fig.subplots(len(SN_list), squeeze = False)[:,0] # necessary to make subplots work for single-logger test
    gps_ax[0].set_title("GPS Runtime")

    # Create wiggle figures
    wave_fig = plt.figure()
    wave_ax = wave_fig.subplots()
    wave_ax.set_ylim([-1,len(SN_list)])  
    wave_ax.set_yticks(np.arange(len(SN_list)))
    wave_ax.set_yticklabels(SN_list)
    wave_fig.suptitle('Normalized Detrended Waveforms')
    # find minimum start time for each stream

    ## Create humidity time series graph (Aspen-format loggers only)
    rh_fig = plt.figure(6, figsize = (6.5,5))
    rh_ax = rh_fig.subplots()
    rh_ax.set_title("Relative Humidity")
    rh_ax.set_ylabel("RH (%)")

    ## Create current time series graph (Aspen-format loggers only)
    current_fig = plt.figure(7, figsize = (6.5,5))
    current_ax = current_fig.subplots()
    current_ax.set_title("Current")
    current_ax.set_ylabel("Current (mA)")
    current_ax.set_ylim(top = 50)

    ## Create power time series graph (Aspen-format loggers only)
    power_fig = plt.figure(8, figsize = (6.5,5))
    power_ax = power_fig.subplots()
    power_ax.set_title("Power")
    power_ax.set_ylabel("Power (mW)")
    power_ax.set_ylim(top = 200)
    power_ax.axhline(25, color="red", linestyle = ":", linewidth = 1)
    power_ax.axhline(35, color="red", linestyle = ":", linewidth = 1)

    any_gem_format = False # tracks whether any SN has the old (non-Aspen) A2/A3 metadata

    ## Individual Metadata tests:
    for SN_index, SN in enumerate(SN_list):
        print('\nChecking metadata for ' + SN)
        metadata = pd.read_csv(path +'/metadata/' + SN + 'metadata_000.txt', sep = ',')
        metadata_dict[SN] = metadata
        is_aspen = {'V', 'mA', 'RH'}.issubset(metadata.columns) # Aspen boards report V/mA/RH instead of A2/A3/FIFO/overruns/stack
        if len(metadata) < 86400: 
            formatter = mdates.DateFormatter('%H:%M')
            xlabel = np.round(metadata.t.iloc[1])
            xlabel = datetime.datetime.fromtimestamp(xlabel, datetime.timezone.utc).strftime('%Y-%m-%d')
        else:
            formatter = mdates.DateFormatter('%m-%d')
            xlabel = "Month-Date"
        
        interval_dict[SN] = np.nanmean(np.diff(metadata.t)) # calculate interval between metadata sampling. use nanmean in case of possible missing times.
        
        
        # Save a few statistics from battery metadata
        pstats_df.loc[SN, "Battery min"] = min(metadata.batt)
        pstats_df.loc[SN,"Battery max"] = max(metadata.batt)
       
        # Battery voltage minimum tests
        if pstats_df.loc[SN, "Battery min"] < batt_min:
            err_message = f"{SN} BATTERY ERROR: lowest battery level ({min(metadata.batt):.2f}V) is below limit ({batt_min})."
            _metadata_status("error", err_message, errors, SN, dataframe=errors_df, col_name = "Battery min")
        elif pstats_df.loc[SN, "Battery min"] < (batt_min + batt_diff_warning):
            warn_message = f"{SN} BATTERY WARNING: lowest battery level ({min(metadata.batt):.2f}V) is within {batt_diff_warning}V of limit ({batt_min})."
            _metadata_status("warning", warn_message, warnings, SN, dataframe=errors_df, col_name = "Battery min")
        else:
            errors_df.loc[SN, "Battery min"] = "OKAY"
            
        # Battery voltage maximum tests    
        if pstats_df.loc[SN, "Battery max"] > batt_max:
            err_message = f"{SN} BATTERY ERROR: highest battery level ({max(metadata.batt):.2f} V) is above maximum threshold ({batt_max})."
            _metadata_status("error", err_message, errors, SN, dataframe=errors_df, col_name="Battery max")
        elif pstats_df.loc[SN, "Battery max"] > (batt_max - batt_diff_warning):
            warn_message = f"{SN} BATTERY WARNING: highest battery level ({max(metadata.batt):.2f} V) is within {batt_diff_warning}V of limit ({batt_max})."
            _metadata_status("warning", warn_message, warnings, SN, dataframe=errors_df, col_name="Battery max")
        else:
            errors_df.loc[SN, "Battery max"] = "OKAY"  
            
        #slope of voltage decay
        
        ##%%%%%##
        ## Temperature must be within reasonable range
        
        # Save a few statistics from temperature metadata, excluding known sensor-glitch sentinel values
        temp_valid = metadata.temp[(metadata.temp != -45) & (metadata.temp != 130)]
        pstats_df.loc[SN, "Temperature min"] = min(temp_valid)
        pstats_df.loc[SN, "Temperature max"] = max(temp_valid)
        pstats_df.loc[SN, "Temperature average"] = np.mean(temp_valid)
     
        # Temperature minimum check
        if pstats_df.loc[SN,"Temperature min"] < temp_min: #degrees Celsius
            err_message = f"{SN} TEMPERATURE ERROR: temperature {np.abs(np.round(min(temp_valid)+20,decimals=2))} degrees below minimum threshold ({temp_min} C)."
            _metadata_status("error", err_message, errors, SN, dataframe=errors_df, col_name = "Temperature min")
        elif pstats_df.loc[SN,"Temperature min"] < (temp_min + temp_diff_warning): 
            warn_message = f"{SN} TEMPERATURE WARNING: temperature within {temp_diff_warning} degrees of minimum threshold ({temp_min} C)"
            _metadata_status("warning", warn_message, warnings, SN, dataframe=errors_df, col_name = "Temperature min")
        else:
            errors_df.loc[SN, "Temperature min"] = "OKAY" 
        # Temperature maximum check
        if pstats_df.loc[SN, "Temperature max"] > temp_max: #degrees Celsius
            err_message = f"{SN} TEMPERATURE ERROR: temperature {np.round(max(temp_valid)-60,decimals=2)} degrees above threshold ({temp_max} C)."
            _metadata_status("error", err_message, errors, SN, dataframe=errors_df, col_name = "Temperature max")
        elif pstats_df.loc[SN, "Temperature max"] > (temp_max - temp_diff_warning): #modify as needed, just a backbone structure for now.
            warn_message = f"{SN} TEMPERATURE WARNING: temperature within {temp_diff_warning} degrees of maximum threshold ({temp_max})."
            _metadata_status("warning", warn_message, warnings, SN, dataframe=errors_df, col_name = "Temperature max")
        else:
            errors_df.loc[SN,"Temperature max"] = "OKAY" 
            
        ##%%%%%##    
        ###Create plots for battery voltage and temperature
        dec_factor = 10 # decimation factor
        
        ##format data for plotting
        #decimate to speed up plotting time
        time_unix = round(metadata.t,0)
        time_unix_non_nans = np.where(~np.isnan(time_unix))[0]
        metadata_ind = time_unix_non_nans[::dec_factor]
        time_unix_dec = time_unix[metadata_ind]
        time_datestamp_dec = [datetime.datetime.fromtimestamp(int(t), datetime.timezone.utc) for t in time_unix_dec]
        temp_dec = metadata.temp[metadata_ind]
        
        #Plot voltage (V, Aspen current-sensor voltage reading; excludes non-positive readings)
        if is_aspen:
            V_valid_mask = ~np.isnan(time_unix) & (metadata.V > 0)
            V_ind = np.where(V_valid_mask)[0][::dec_factor]
            V_time_dec = [datetime.datetime.fromtimestamp(int(time_unix[i]), datetime.timezone.utc) for i in V_ind]
            voltage_ax.plot(V_time_dec, metadata.V[V_ind], label=int(SN))
            voltage_ax.legend()
        voltage_ax.xaxis.set_major_formatter(formatter)
        voltage_ax.set_xlabel(xlabel)
        voltage_ax.axhline(batt_min, color="red", linestyle = ":", linewidth = 1)
        voltage_ax.axhline(batt_max, color="red", linestyle=":", linewidth = 1)

    
        #Plot temperature
        temp_ax.plot(time_datestamp_dec, temp_dec)
        temp_ax.legend(SN_list)
        temp_ax.xaxis.set_major_formatter(formatter)
        temp_ax.set_xlabel(xlabel)
                  
        ##%%%%%##         
        #### A2 and A3 must be within a specified range, and dV/dt = 0 should be true <1% of record
        #### (not applicable to Aspen boards, which have no A2/A3 pins)
        if not is_aspen:
            any_gem_format = True
            ## A2
            # Calculate the proportion where A2 is zero
            A2_zerodiff_proportion = (np.sum(np.diff(metadata.A2) == 0) / (len(metadata.A2) -1 )) 
            pstats_df.loc[SN, "A2 flat"] = A2_zerodiff_proportion 
            # True/False test to see whether all data is within range
            within_A2_range = (all(metadata.A2 >= A_min) & all(metadata.A2 <= A_max))
            
            #Check that A2 dV/dt == 0 less than 99% of time. >99% indicates a likely short circuit.
            if pstats_df.loc[SN, "A2 flat"] > 0.99: 
                err_message = f"{SN} A2 ERROR: {np.round(A2_zerodiff_proportion*100,decimals=1)}% of A2 dV/dt is exactly 0. More than 99% indicates a likely short circuit."
                _metadata_status("error", err_message, errors, SN, dataframe=errors_df, col_name = "A2 flat")
            elif pstats_df.loc[SN,"A2 flat"] > 0.95: #95% placeholder; uncertain interpretation
                warn_message = f"{SN} A2 WARNING: {np.round(A2_zerodiff_proportion*100,decimals=1)}% of A2 dV/dt is exactly 0. More than 99% indicates a likely short circuit."
                _metadata_status("warning", warn_message, warnings, SN, dataframe=errors_df, col_name = "A2 flat")
            else:
                errors_df.loc[SN, "A2 flat"] = "OKAY" 
                
           #Check A2 is within range
            if not within_A2_range:
                err_message = f"{SN} A2 ERROR: A2 outside of range"
                _metadata_status("error", err_message, errors, SN, dataframe=errors_df, col_name= "A2 range")
            else:
                #pstats_df.loc[SN,"A2 range"] = 1 #within range(true)
                errors_df.loc[SN,"A2 range"] = "OKAY" 
            ##%%%%%## 
            ## A3
            # Calculate the proportion where A3 is zero
            A3_nonzero = (np.sum(np.diff(metadata.A3) == 0) / (len(metadata.A3) -1 ))
            pstats_df.loc[SN,"A3 flat"] = A3_nonzero
            #True/False test to see whether all data is within range
            within_A3_range = (all(metadata.A3 >= A_min) & all(metadata.A3 <= A_max))
            
            #Check that A3 dV/dt == 0 less than 99% of time
            if pstats_df.loc[SN,"A3 flat"] > 0.99: 
                err_message = f"{SN} A3 ERROR: {np.round(A3_nonzero*100,decimals=1)}% of A3 dV/dt is exactly 0. More than 99% indicates a likely short circuit."
                _metadata_status("error", err_message, errors, SN, dataframe=errors_df, col_name = "A3 flat")
            elif pstats_df.loc[SN,"A3 flat"] > 0.95: #placeholder of 95%
                warn_message = f"{SN} A3 WARNING: {np.round(A3_nonzero*100,decimals=1)}% of A3 dV/dt is exactly 0. More than 99% indicates a likely short circuit."
                _metadata_status("warning", warn_message, warnings, SN, dataframe=errors_df, col_name = "A3 flat")
            else:
                errors_df.loc[SN,"A3 flat"] = "OKAY"
                
           #Check A3 is within range     
            if not within_A3_range:
                err_message = f"{SN} A3 ERROR: A3 outside of range."
                _metadata_status("error", err_message, errors, SN, dataframe=errors_df, col_name = "A3 range")
            else:
                errors_df.loc[SN, "A3 range"] = "OKAY" 
                
            ##%%%%%## 
            ##format data to plot A2 and A3 metadata
            A2_dec = metadata.A2[metadata_ind]
            A3_dec = metadata.A3[metadata_ind]
            
            #Plot A2 data
            A2_A3_ax[0].plot(time_datestamp_dec, A2_dec)  
            A2_A3_ax[0].legend(SN_list)
            A2_A3_ax[0].xaxis.set_major_formatter(formatter)
            A2_A3_ax[0].set_xlabel(xlabel)
            #Plot A3 data
            A2_A3_ax[1].plot(time_datestamp_dec, A3_dec)
            A2_A3_ax[1].legend(SN_list)
            A2_A3_ax[1].xaxis.set_major_formatter(formatter)
            A2_A3_ax[1].set_xlabel(xlabel)
        
        
        ##%%%%%##
        #### maxFifoUsed should be less than soft limit 99% of the time, and should never exceed hard limit
        #### (not applicable to Aspen boards, which do not report FIFO/overrun/stack metadata)
        if not is_aspen:
            fifo_exceeds_soft_limit = np.sum(metadata.maxFifoUsed > fifo_soft_limit)/len(metadata.maxFifoUsed)
            pstats_df.loc[SN,"fifo over limit"] = fifo_exceeds_soft_limit
            if fifo_exceeds_soft_limit > 0.01:
                notes_message = f"{SN} max fifo info: fifo use exceeds soft limit {np.round(100*fifo_exceeds_soft_limit, 1)}% of time"
                _metadata_status("note", notes_message, notes, SN, dataframe = errors_df, col_name = "Unusual FIFO use")
            else:
                errors_df.loc[SN, "Unusual FIFO use"] = "OKAY"
                
            if any(metadata.maxFifoUsed > fifo_hard_limit):  
                notes_message = f"{SN} max fifo note: max fifo use is {max(metadata.maxFifoUsed)}; exceeds limit of {fifo_hard_limit} on {np.sum(metadata.maxFifoUsed > fifo_hard_limit)} samples"
                _metadata_status("note", notes_message, notes, SN, dataframe = errors_df, col_name = "Excessive FIFO use")
            else:
                errors_df.loc[SN, "Excessive FIFO use"] = "OKAY"
                
            ##%%%%%##             
            #### maxOverruns should always be zero 
            pstats_df.loc[SN, "Max overruns"] = max(metadata.maxOverruns)
            if any(metadata.maxOverruns) !=0:
                warn_message = f"{SN} OVERRUNS WARNING: number of overruns ({max(metadata.maxOverruns)}) is not zero."
                _metadata_status("warning", warn_message, warnings, SN, dataframe = errors_df, col_name = "Max overruns")
            else:
                errors_df.loc[SN, "Max overruns"] = "OKAY"
                
            ##%%%%%##             
            #### unusedStack1 and unusedStackIdle should always be above some threshold 
            if any(metadata.unusedStack1 <= 30) or any(metadata.unusedStackIdle <= 30):
                warn_message = f"UNUSED STACK WARNING: One value of unused stack exceeds maximum by {np.round(max(metadata.unusedStack1)-30,decimals=2)}."
                _metadata_status("warning", warn_message, warnings, SN, dataframe = errors_df, col_name = "Unused stack")
            else:
                errors_df.loc[SN, "Unused stack"] = "OKAY"

        ##%%%%%##
        #### Aspen-only metadata: V (current-sensor voltage), mW (power), RH (humidity)
        if is_aspen:
            V_valid = metadata.V[metadata.V > 0]
            mA_abs = metadata.mA.abs() # mA can be reported as negative; magnitude is what matters, so use absolute value rather than excluding negatives
            if len(V_valid) > 0:
                pstats_df.loc[SN, "V min"] = min(V_valid)
                pstats_df.loc[SN, "V max"] = max(V_valid)
                pstats_df.loc[SN, "V average"] = np.mean(V_valid)
            mW_series = mA_abs[metadata.V > 0] * V_valid # power requires a valid (positive) voltage reading
            mW_valid = mW_series[mW_series <= 300] # exclude power spikes above 300 mW from stats/checks
            if len(mW_valid) > 0:
                mW_min_val = min(mW_valid)
                mW_max_val = max(mW_valid)
                pstats_df.loc[SN, "mW min"] = mW_min_val
                pstats_df.loc[SN, "mW max"] = mW_max_val
                pstats_df.loc[SN, "mW average"] = np.mean(mW_valid)

                if 20 <= mW_min_val <= 35:
                    errors_df.loc[SN, "mW min"] = "OKAY"
                else:
                    err_message = f"{SN} POWER ERROR: minimum power ({mW_min_val:.1f} mW) is outside the expected range (20-35 mW)."
                    _metadata_status("error", err_message, errors, SN, dataframe=errors_df, col_name = "mW min")

                if 125 <= mW_max_val <= 200:
                    errors_df.loc[SN, "mW max"] = "OKAY"
                else:
                    err_message = f"{SN} POWER ERROR: maximum power ({mW_max_val:.1f} mW) is outside the expected range (125-200 mW)."
                    _metadata_status("error", err_message, errors, SN, dataframe=errors_df, col_name = "mW max")
            RH_valid = metadata.RH[metadata.RH != 0] # 0 is a sensor-glitch sentinel value, not a real reading
            if len(RH_valid) > 0:
                pstats_df.loc[SN, "RH min"] = min(RH_valid)
                pstats_df.loc[SN, "RH max"] = max(RH_valid)
                pstats_df.loc[SN, "RH average"] = np.mean(RH_valid)

            #### most mA readings should be strictly positive; a majority-negative sign indicates a wiring/polarity problem
            if (metadata.mA > 0).sum() > len(metadata.mA) / 2:
                errors_df.loc[SN, "mA polarity"] = "OKAY"
            else:
                err_message = f"{SN} MA POLARITY ERROR: most mA readings are not strictly positive; check current-sensor wiring polarity."
                _metadata_status("error", err_message, errors, SN, dataframe=errors_df, col_name = "mA polarity")

            # Plot humidity (reuses the same decimated timestamps as the battery/temperature plot)
            RH_dec = metadata.RH[metadata_ind]
            rh_ax.plot(time_datestamp_dec, RH_dec, label = int(SN))
            rh_ax.legend()
            rh_ax.xaxis.set_major_formatter(formatter)
            rh_ax.set_xlabel(xlabel)

            # Plot current (mA, absolute value; all readings kept, since mA sign is not meaningful)
            current_ind = np.where(~np.isnan(time_unix))[0][::dec_factor]
            current_time_dec = [datetime.datetime.fromtimestamp(int(time_unix[i]), datetime.timezone.utc) for i in current_ind]
            current_ax.plot(current_time_dec, metadata.mA[current_ind].abs(), label = int(SN))
            current_ax.legend()
            current_ax.xaxis.set_major_formatter(formatter)
            current_ax.set_xlabel(xlabel)

            # Plot power (mA*V in mW, using absolute mA), excluding non-positive V readings
            power_mask = ~np.isnan(time_unix) & (metadata.V > 0)
            power_ind = np.where(power_mask)[0][::dec_factor]
            if len(power_ind) > 0:
                power_time_dec = [datetime.datetime.fromtimestamp(int(time_unix[i]), datetime.timezone.utc) for i in power_ind]
                power_ax.plot(power_time_dec, metadata.mA[power_ind].abs() * metadata.V[power_ind], label = int(SN))
                power_ax.legend()
                power_ax.xaxis.set_major_formatter(formatter)
                power_ax.set_xlabel(xlabel)

        ##%%%%%##             
        #### find time differences among samples with gps off that are > 180 sec
        # subtract interval from gps_interval_lengths
        gps_interval_lengths = np.diff(metadata.t[metadata.gpsOnFlag == 0])[10:] # skip the first ten seconds and first GPS cycle, which is very long by design
        gps_interval_lengths = gps_interval_lengths[gps_interval_lengths > 11] ## old firmwares sampled metadata every 10 sec, which can result in 10-second apparent GPS periods
        pstats_df.loc[SN, "Mean GPS run time"] = np.mean(gps_interval_lengths)
        if any(gps_interval_lengths > 180): 
            warn_message = f"{SN} GPS WARNING: GPS runtime is {max(gps_interval_lengths):.1f} sec; limit is 180."
            _metadata_status("warning", warn_message, warnings, SN, dataframe = errors_df, col_name = "GPS run time")
        else:
            errors_df.loc[SN, 'GPS run time'] = 'OKAY'
            
        ## individual GPS:
            #plot GPS histogram for runtime
            #change plotting options 
        gps_on = metadata.gpsOnFlag
        time_cycle = _gps_cycle_seconds(path, SN) # seconds in cycle
        if time_cycle is None:
            time_cycle = 900 # 15 minutes, the usual default, if the raw files (and their config) aren't found
            print(f'{SN}: no raw files found in {path} or {path}/raw, so the GPS on-time ratio assumes 15-minute GPS cycles')
        gps_proportion = np.sum(gps_on)/len(gps_on) * time_cycle # time proportion that GPS is on
        if gps_proportion > 180:
            gps_proportion = 180
        pstats_df.loc[SN, "GPS on-time ratio"] = gps_proportion
        #IDEAS - change to stacked bar chart with different colors for serial numbers
        # how to select colors automatically?
        time_filt = gps_interval_lengths[gps_interval_lengths > 11] - interval_dict[SN]
        time_filt[time_filt > 180] = 180
        binsize = np.arange(10,180,5)
        bins = gps_ax[SN_index].hist(time_filt, bins=binsize)
        y_scale = np.round((max(bins[0])/2) + 1)
        gps_ax[SN_index].errorbar(gps_proportion, y_scale, yerr= y_scale, ecolor = 'r')
        gps_ax[SN_index].set_ylabel('#' + SN_list[SN_index])
        gps_ax[SN_index].axes.xaxis.set_ticklabels([])
        gps_ax[SN_index].xaxis.set_major_locator(plt.MultipleLocator(20))
        gps_ax[SN_index].xaxis.set_minor_locator(plt.MultipleLocator(10))
        if SN == SN_list[-1]:    
            gps_ax[SN_index].set_xlabel('seconds')
            gps_ax[SN_index].set_xticks(ticks = np.arange(0, 10) * 20) ## 2022-06-14 JFA; seems to work
            gps_ax[SN_index].axes.xaxis.set_ticklabels([0,20,40,60,80,100,120,140,160,'>180']) ## replaced with set_xticks because this creates a warning
            gps_ax[SN_index].annotate('GPS on-time ratio', (gps_proportion, 10), xytext = (gps_proportion + 10 , 15), color = 'r',
                                  arrowprops = dict(arrowstyle = '->', connectionstyle = "angle, angleA = 90, angleB = 0, rad = 10", color = 'r'))
        
           
        gps = pd.read_csv(path +'/gps/' + SN + 'gps_000.txt', sep = ',')
        gps.t = gps.t.apply(obspy.UTCDateTime)
        gps_dict[SN] = gps
        lat_deg_to_meters = 40e6 / 360 # conversion factor from degrees latitude to meters
        lon_deg_to_meters = 40e6 / 360 * np.cos(np.median(gps.lat) * np.pi/180) # smaller at the poles
        
        ############################################
        #### lat and lon should vary by less than 100 m for each logger (could change)
        #### the maximum difference between GPS fix times should never exceed 20 minutes
        ############################################

        ## Individual SN waveform data:
        # Define parameters
        stream = obspy.read(path +'/mseed/*..' + SN + '..HDF.mseed')
        stream = _interpolate_stream(stream, gap_limit_sec=0.1)
        stream.merge()
        # Check for clipping - if it is flatlined
        # filter then normalize right before plotting
        trace = stream.split()[0] # make sure the result is not a masked array
        #trace.detrend()
        sps = trace.stats.sampling_rate
        npts = trace.stats.npts # save shortcut to number of points from stats inside trace
        wave_start = trace.stats.starttime
        wave_end = trace.stats.endtime
        
        d = 1/sps # seconds per sample (space between each sample in time)
        max_seconds = npts / sps # calcalate total number of seconds (maximum time value)
        t = np.arange(0, max_seconds, d) # create evenly spaced time values from 0 until the maximum to match to data
        if SN_index == 0:
            trim_seconds = 60 * 10 #*100
            trim_start = wave_start + trim_seconds
            trim_end = wave_end - trim_seconds 
            
        trace.trim(trim_start, trim_end)
        trace.detrend('linear')
        trace.normalize()
        tr_offset = trace.data/2 + SN_index # normalized scales to [-1, 1]; divide by 2 to prevent overlap
        wave_ax.plot(trace.times("matplotlib"), tr_offset, color='black', linewidth = 0.5)
        wave_ax.xaxis_date()
        wave_fig.autofmt_xdate()

        # #### trim the stream to exclude the first and last 5 minutes
        # #### dp/dt = 0 should occur for <1% of record (e.g. clipping, flatlining)
        # #### SKIP FOR NOW: noise spectrum must exceed spec/2
        # #### SKIP FOR NOW: 20% quantile spectra should be close to self-noise spec
        # #### SKIP FOR NOW: noise spectra of sensors must agree within 3 dB everywhere and within 1 dB for 90% of frequencies

    A2_A3_fig_path = None
    if any_gem_format: # A2/A3 only exist for non-Aspen boards
        A2_A3_fig_path = f"{path}/figures/A2_A3.png"
        A2_A3_fig.savefig(A2_A3_fig_path, dpi = 300)
    gps_fig_path = f"{path}/figures/gps_runtime.png"
    gps_fig.tight_layout()
    gps_fig.savefig(gps_fig_path, dpi=300)#, bbox_inches = 'tight', pad_inches = 0.1)
    voltage_fig_path = f"{path}/figures/voltage.png"
    voltage_fig.savefig(voltage_fig_path, dpi=300)
    temp_fig_path = f"{path}/figures/temperature.png"
    temp_fig.savefig(temp_fig_path, dpi=300)
    wave_path = f"{path}/figures/waveforms.png"
    wave_fig.savefig(wave_path, dpi=300)
    rh_fig_path = f"{path}/figures/humidity.png"
    rh_fig.tight_layout()
    rh_fig.savefig(rh_fig_path, dpi=300)
    current_fig_path = f"{path}/figures/current.png"
    current_fig.tight_layout()
    current_fig.savefig(current_fig_path, dpi=300)
    power_fig_path = f"{path}/figures/power.png"
    power_fig.tight_layout()
    power_fig.savefig(power_fig_path, dpi=300)
    #Do not omit rows and columns when displaying in console
    pd.set_option('display.max_rows', None)
    pd.set_option('display.max_columns', None)
    pd.set_option('display.width', None)
    pd.set_option('display.max_colwidth', None)
    print('Results')
    print(errors_df)
    print('Stats:')
    print(pstats_df)
    
    
    print("\nSerial number tests complete.") 
#%%    
# ============================================================================= 
    ## Group metadata tests:    
    ## If we're at this point, we have data from multiple loggers and are clear 
    # to run group tests.
    # =============================================================================
    ## Before running the group tests, ensure that we actually have data more than one logger!
    ## If not, add a warning, and return without conducting group tests.
    group_err = []
    group_warn = []
    group_notes = []
    
    print("\n\nRunning group GPS tests")
    if (len(SN_list) == 1) or individual_only:
        warn_message = 'Test only includes one logger; cannot run comparison tests'
        _metadata_status("warning", warn_message, group_warn, SN)
        #return {'errors':errors, 'warnings':warnings, 'notes':notes}
        
    #### all loggers' first and last times should agree within 20 minutes
    max_mins = 20
    max_secs = max_mins * 60
    # Record all start and stop times in group test dataframe
    for SN_index, SN in enumerate(SN_list):
        metadata = metadata_dict[SN]
        start_time = min(metadata.t)
        stop_time = max(metadata.t)
        group_df.loc[SN, "start time"] = start_time
        group_df.loc[SN, "end time"] = stop_time
    
    # Find the median and create a range within the max time distance for start and stop times
    
    gps_start_min = np.min(group_df.iloc[:,0]) # find the median of start times
    gps_stop_max = np.max(group_df.iloc[:,1]) # find the median of stop times
    upper_start = gps_start_min + max_secs # create an upper bound for start times
    lower_stop = gps_stop_max - max_secs # create a lower bound for stop times
    
    # Check all SN start and stop times to ensure they are within range
    for SN_index, SN in enumerate(SN_list):
        if not group_df.iloc[SN_index,0] <= upper_start: # create bound for lower start times
            err_message = (f"{SN} GROUP GPS ERROR: The start time is {(group_df.iloc[SN_index,0]-upper_start)/60:.1f} minutes after the acceptable start time range.")
            _metadata_status("error", err_message, group_err,SN)
        if not lower_stop <= group_df.iloc[SN_index,1]:
            err_message = (f"{SN} GROUP GPS ERROR: The stop time is {(lower_stop - group_df.iloc[SN_index,1])/60:.1f} minutes before the acceptable end time range.")
            _metadata_status("error", err_message, group_err, SN)
    if len(group_err) == 0:
        note = "The start and stop times for all loggers agree."
        _metadata_status("note", note, group_notes, SN)

    #### at every given time, temperature must agree within 2C for all loggers
    # interval of 061 and 065 is 10 seconds
    check_interval = 60 #seconds (time between checks)
    all_interval= interval_dict.values()
    df_width = check_interval / max(1, round(min(all_interval))) # use largest interval to calculate size; round because Aspen intervals average slightly less than 1 sec
   
    
    # Determine start and stop times (Unix time)
    mod = gps_start_min % df_width # modulus remainder to round start time to even minute
    temp_start = gps_start_min - mod # start time on an even minute
    mod = gps_stop_max % df_width
    temp_end = gps_stop_max - mod - check_interval*10 # stop time on an even minute, ten minutes before end
    
    # Create dataframe to house temperatures to check
    column_index = np.arange(0,int((temp_end-temp_start)/df_width),1) # theoretically, the number of values between start and end

    # group_temp_df has the unexpected structure of SN as row and time as column
    group_temp_df = pd.DataFrame(index = SN_list, columns = column_index ) # create dataframe to house temperatures at each minute for each SN
    times_checked = np.zeros((1,max(column_index)))
    
    for SN_index, SN in enumerate(SN_list):
        metadata = metadata_dict[SN]
        temp_interval = check_interval / max(1, round(interval_dict[SN]))
        argstart_list = [] # reset closest start list
        argend_list = [] # reset closest end list
        times = metadata.t # call all the time metadata
        for time in times: # for each time value in time metadata
            argstart_list.append(np.abs(temp_start - time)) # create a list of time values minus start time (find closest to start)
            argend_list.append(np.abs(temp_end - time)) # create list of time values minus end time (find closest index to end)
        
        start_index = np.argmin(argstart_list) # find index for closest minute time for start
        #format to not include nans from metadata
        stop_index = np.argmin(argend_list) # find index for last time value
        # too high

        times_to_check_index = np.arange(start_index, stop_index, temp_interval) # create evenly spaced array of even minutes
        times_checked = np.arange(temp_start, temp_end, temp_interval) # must create index based on mutally agreed start time
        
        for df_index, index in enumerate(times_to_check_index):
            #TROUBLESHOOT: 061 and 065 saving into dataframe as nan after index 29
            group_temp_df.iloc[SN_index,df_index] = metadata.temp[index] # save minute temperature reading into dataframe
    error = False
    for column in column_index: # column represents temperature data for each time that will be checked 
        # might be operating dataframe functions on entire set, not by columns...
        temp_median = np.round(group_temp_df[column].median(),2)
        temp_range = np.round(group_temp_df[column].max() - group_temp_df[column].min(),2)

        # Find offending serial numbers outside of temperature range
        x = group_temp_df.index[np.abs(group_temp_df[column] - temp_median) > group_temp_diff_max].tolist()
        if len(x) > 0:
            error = True
            ts = int(times_checked[column])
            time_lookup = datetime.datetime.fromtimestamp(ts, datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S')
            err_message = (f"SN {x} recorded temperatures greater than {group_temp_diff_max} on either side of the temperature median {temp_median:.1f} on {time_lookup}. Total temperature range = {temp_range:.1f} (alpha)")
            _metadata_status("error", err_message, group_err, SN)
    if error == False:
        print(f"Temperatures ok: recorded temperatures are within {group_temp_diff_max} degrees Celsius of median")  

     
            
    #### all loggers' average lat and lon should agree within 1 m

    ## group waveform data data:
    #### length of converted data should match among all loggers
    #### a "coherent window" has all cross-correlation coefficients > 0.9, passes consistency criterion, and has amplitude above noise spec. 90% of coherent windows should have only nonzero lags, and none should have persistently nonzero lags (define).
    if run_crosscorrelation_checks:
        DB = gemlog.make_db(path + '/mseed', '*', 'tmp_db.csv')
        DB = DB.loc[DB.station.isin(SN_list),:]
        [t, lag, xc_coef, consistency] = check_lags(DB, winlength=100)
        coherent_windows = (consistency == 0) & (np.median(xc_coef, 0) > 0.8)
        zero_lags = lag[:,coherent_windows]==0
        num_coherent_windows = np.sum(coherent_windows)
        if (np.sum(np.all(zero_lags, 0)) / num_coherent_windows) < 0.8:
            err_message = 'Time lags are excessively nonzero for coherent time windows'
            # metadata_status() not used because this block does not use SN
            print(err_message)
            group_err.append(err_message)
        else:
            note = 'Time lags for coherent time windows are mostly/all zero'
            group_notes.append(note)
            print(note)
        
        ## add a figure showing time lags plotted over time
        time_lags_fig = plt.figure(3)
        for i in range(len(lag)):
            plt.plot(np.array(t)-t[0], lag[i])
        plt.legend() ## not sure how to do this
        plt.title('Time lags from cross-correlation')
        plt.ylabel('Time lag (samples)')
        time_lags_fig_path = f"{path}/figures/time_lags.png"
        time_lags_fig.savefig(time_lags_fig_path, dpi = 300)

    #%%

    # ============================================================================
    # Information on tests including thresholds to be printed in the report
    # ============================================================================
    info = []
    trouble = []

    ## Battery test information and troubleshooting ##
    info.append(f"""BATTERY TEST INFO: This test ensures the voltage of each logger is within {batt_min} to {batt_max} Volts at each recorded instance. loggers within this specified range, but within a range {batt_diff_warning} Volts from the threshold will result in a warning message. See battery voltage figure for details.""")
    trouble.append("""BATTERY TROUBLESHOOTING: If you received a battery error or warning, either the battery voltage is outside the specified range and the logger managed to record anyway (possibly because the battery died during the test), or the battery voltage sensor is malfunctioning. If the actual battery voltage does not match what was recorded, there may be a bad connection involving the battery voltage sensor (R8 and R9) or pin A1.""")
                   
    ## Temperature test information and troubleshooting ##
    info.append(f"""TEMPERATURE TEST INFO: This test ensures the logger is recording ambient air temperatures within an reasonable range. This range is set at {temp_min} to {temp_max} Celsius or {(temp_min * 9/5) + 32} to {(temp_max * 9/5) + 32} Fahrenheit. Temperatures outside this range are considered unlikely for a lab test and could cause malfunctioning or damage.""")
    trouble.append(f"""TEMPERATURE TROUBLESHOOTING: If you received a temperature warning, you are approaching within {temp_diff_warning} C the limit of the temperature range operation for the logger ({temp_min} to {temp_max} C). If this value does not reflect an accurate ambient air temperature, the TMP36 sensor on the board (U4) may be damaged, or there may be a bad connection involving the sensor or pin A0.""")
                   
    ## A2 and A3 test information and troubleshooting (Gem-only; Aspen boards have no A2/A3 pins) ##
    info.append(f"""A2 AND A3 TEST INFO (GEM-ONLY): These tests ensures that the A2 and A3 "auxiliary" inputs on the circuit board are functioning properly. The first test ensures that the metadata has not flatlined for more than 99% of the recorded time (which would indicate a short circuit). The second test ensures it is within a range of {A_min} - {A_max} V.""")
    trouble.append(f"""A2 AND A3 TROUBLESHOOTING: If you consistently see A2 or A3 flatlined, it may mean that those pins have a short circuit.""")
    ## FIFO (Gem-only; Aspen boards do not report FIFO/overrun/stack metadata)
    info.append(f"""FIFO TEST INFO (GEM-ONLY): The FIFO (first-in first-out) is a 75-sample buffer for storing samples while waiting for them to write to the memory card. Use of the FIFO should generally be low. FIFO use should not exceed {fifo_soft_limit} more than 1% of the time, and should never exceed {fifo_hard_limit}.""")
    trouble.append(f"""FIFO TROUBLESHOOTING: FIFO-related problems are unusual and generally do not disqualify a Gem from service in the absence of observed malfunctioning. Consistent FIFO problems could be due to communication problems with the memory card. In this case, try a different card (SanDisk brand strongly preferred). If that doesn't fix it, the problem may be due to poor connections between the microcontroller and card, or problems with the microcontroller. This is all speculative because the problem is not known to have occurred and has not been studied.""") 

    ## Max Overruns (Gem-only)
    info.append(f"""OVERRUNS INFO (GEM-ONLY): An overrun is when the FIFO buffer fills and samples are lost. This is uncommon, and recurring overrun issues are particularly uncommon. Any overruns are cause for concern (not alarm) and justify investigating and re-testing a Gem to see whether they persist.""")     
    trouble.append(f"""OVERRUNS TROUBLESHOOTING: Overrun problems are a more serious symptom of the same problems that cause FIFO issues. Consistent overrun problems could be due to communication problems with the memory card. In this case, try a different card (SanDisk brand strongly preferred). If that doesn't fix it, the problem may be due to poor connections between the microcontroller and card, or problems with the microcontroller. This is all speculative because overruns are uncommon and have not been studied in any detail.""")

    ## GPS Runtime
    info.append(f"""'GPS RUNTIME' and 'GPS ON-TIME RATIO' INFO: These tests ensure that the GPS runs for a reasonable length of time over the course of the test. The first GPS cycle is long (9-15 minutes) due to the need to listen to a complete almanac transmission from the satellites. Subsequent cycles are just long enough to record 20 GPS fixes; given the 10-30 seconds typically needed to find a fix, the GPS should run for about 30-50 seconds per cycle. The 'GPS run time' stat is the average duration of GPS cycles after the first one, and the similar 'GPS ON-TIME RATIO' stat averages the run time of the GPS over the entire recording period in units of seconds per GPS cycle (gps_cycle in the raw files' config line, or 15 minutes if the raw files aren't in the project folder or its raw subfolder).""")
    trouble.append(f"""GPS TROUBLESHOOTING: Ensure that the test site has good GPS signal (many sites that are secure and convenient for testing have very poor views of the sky). A GPS with a fix blinks red briefly once every 15 seconds, and the logger connected to it should be blinking blue 3x/second if it's getting all the information from the GPS. If GPS signal is strong but a logger is running for long periods of time, a communication issue between GPS and microcontroller is the most likely explanation. Check that all GPS terminal screws are tight and that the GPS does not somehow have a short circuit to another component. There may be a poor connection along the three GPS communication pins.""")

    ## mA polarity (Aspen-only; Gem boards do not report a current-sensor mA reading)
    info.append("""MA POLARITY TEST INFO (ASPEN-ONLY): This test ensures that most of the current-sensor mA readings are strictly positive. A majority-negative sign suggests the current sensor is wired with reversed polarity.""")
    trouble.append("""MA POLARITY TROUBLESHOOTING: If most mA readings are negative, check the wiring/orientation of the current sensor on the Aspen board.""")

    ## mW (power) test (Aspen-only)
    info.append("""POWER (MW) TEST INFO (ASPEN-ONLY): This test checks that power (mA * V, excluding spikes above 300 mW) stays within expected bounds: the minimum power should be 20-35 mW, and the maximum power should be 125-200 mW.""")
    trouble.append("""POWER (MW) TROUBLESHOOTING: A minimum or maximum power outside the expected range may indicate the logger is drawing abnormal current (e.g. due to a hardware fault) or that the voltage/current sensor readings are unreliable.""")

    ## RH (humidity) test (Aspen-only; Gem boards have no humidity sensor)
    info.append("""RELATIVE HUMIDITY TEST INFO (ASPEN-ONLY): This reports the minimum, maximum, and average relative humidity recorded by the Aspen board's humidity sensor, excluding 0% readings (a known sensor-glitch sentinel value). There is currently no pass/fail threshold; it is informational.""")
    trouble.append("""RELATIVE HUMIDITY TROUBLESHOOTING: Humidity values outside a plausible range for the test environment may indicate a malfunctioning humidity sensor.""")
                 
    #%%
   
    # ============================================================================= 
    # Create a PDF output of plots with the date of report, errors warning and
    # notes list, and metadata summary dataframes
    # Create seperate package to reduce gemlog dependencies for detailed report
    # =============================================================================

    if generate_report:
        report_path = os.path.join(path, "reports")
        if not os.path.exists(report_path):
            os.mkdir(report_path)
        else:
            pass
        ## Set up report pages and headings    
        report_date = datetime.datetime.today()
        report_date = report_date.strftime("%Y-%m-%d")
        filename = str("Huddle_test_output_" + report_date)
        pdf = PDF()
        landscape = True
        if landscape:
            pdf.add_page(orientation = 'L')
            p_width = 275
            # 25% larger images in landscape mode
            img_height = 200
            img_width = 275
        else:
            pdf.add_page(orientation = 'P')
            p_width = 175
            img_height = 120
            img_width = 176
        pdf.set_font('helvetica', 'B', size=12)
        pdf.cell(0,10, "Huddle Test Results", border=0, ln=1, align= 'C')
        pdf.cell(0,10, f"Date: {report_date}",border=0, ln=1, align= 'C')
    
        ## Individual test results
        # Insert error and warning list
        pdf.heading("Errors and Warnings")
        pdf.import_list(errors)
        pdf.import_list(warnings)
        pdf.ln()
        
        # Insert notes list       
        pdf.cell(0,5,"Notes", align = 'L', ln=1)
        pdf.import_list(notes)
        
        # Insert sensor status for each test from errors_df
        pdf.heading('Logger Sensor Status Summary')
        pdf.table_col(errors_df)
        pdf.import_df(errors_df, SN_list)
    
        # Insert statistics from pstats_df (own page, so the heading and table stay together)
        pdf.add_page(orientation = 'L' if landscape else 'P')
        pdf.heading("Logger Sensor Metadata Details") # section heading
        pdf.table_col(pstats_df, cell_width = 16, cell_height = 8, font_size = 7, sn_width = 12) # column headings, sized to fill the landscape page width
        pdf.import_df(pstats_df, SN_list, cell_width = 16, cell_height = 8, font_size = 7, sn_width = 12) # table values   
        
        ## Add figures into report, in order: V, mA, power, GPS, temp, RH, A2/A3, waveforms
        pdf.ln()
        pdf.image(voltage_fig_path, w = img_width , h = img_height) 
        pdf.image(current_fig_path, w = img_width, h = img_height)
        pdf.ln()
        pdf.image(power_fig_path, w = img_width, h = img_height)
        pdf.image(gps_fig_path, w = img_width, h = img_height)
        pdf.ln()
        pdf.image(temp_fig_path, w = img_width, h = img_height)
        pdf.image(rh_fig_path, w = img_width, h = img_height)
        pdf.ln()
        if A2_A3_fig_path is not None:
            pdf.image(A2_A3_fig_path, w = img_width, h = img_height)
        pdf.image(wave_path, w = img_width, h = img_height)
        pdf.ln()
        ## Group test results
        pdf.heading("Group Test Results")
        pdf.import_list(group_err)    
        pdf.import_list(group_warn)
        pdf.import_list(group_notes)
        
        ## add the time lags if they were actually calculated
        if run_crosscorrelation_checks:
            pdf.ln()
            pdf.image(time_lags_fig_path, w = img_width, h = img_height)
            pdf.ln()    
        ## Test info and troubleshooting    
        pdf.heading('Test Info')
        for i, note in enumerate(info):
            pdf.multi_cell(p_width, 5, '%s' %info[i])
            pdf.ln()
        pdf.heading('Test Troubleshooting')
        for i, note in enumerate(trouble):
            pdf.multi_cell(p_width, 5, '%s' %trouble[i])
            pdf.ln()
        ## Close and name file    
        pdf.output(f"{report_path}/{filename}.pdf")
        print("A pdf report has been generated")

##############################################
## separate command to check sample timing and clock drift (may eventually be merged into verify_huddle_test)
def check_timing(fn):
    L = gemlog.core._read_single(fn, version = 'AspenCSV0.01', require_gps = False)
    L['gps'] = L['gps'].reset_index()
    
    ## plot drift in PPS pulses
    plt.subplot(2,1,1)
    plt.plot(L['gps'].msPPS, L['gps'].t - 1/1024 * L['gps'].msPPS - L['gps'].t[0], 'k.')
    plt.xlim([L['data'][0,0], L['data'][-1,0]])

    ## plot sample intervals
    plt.subplot(2,1,2)
    plt.plot(L['data'][1:,0], np.diff(L['data'][:,0]), 'k.')
    plt.xlim([L['data'][0,0], L['data'][-1,0]])

## 75-ms delays every 900 s
## irregularly spaced 10-15 ms delays every couple s
        
##############################################
def print_call():
    print('gemconvert -i <inputdir> -s <serialnumbers> -x <exclude_serialnumbers>')
    print('-i --inputdir: default ./raw/')
    print('-s --serialnumbers: separate by commas (no spaces); default all')
    print('-x --exclude_serialnumbers: separate by commas (no spaces); default none')
    print('-h --help: print this message')
    print('gemlog version: ' + gemlog.__version__)

def main(argv = None):
    if argv is None:
        argv = sys.argv[1:]
    inputdir = '.'
    SN_list = ''
    exclude = []
    outputdir = None
    gemlog._debug = True
    try:
        opts, args = getopt.getopt(argv,"hdti:s:x:o:f:l:p:",["inputdir=","serialnumber="])
    except getopt.GetoptError:
        print_call()
        sys.exit(2)
    for opt, arg in opts:
        if opt in ('-h', '--help'):
            print_call()
            sys.exit()
        elif opt in ("-d", "--debug"):
            gemlog._debug = True
        elif opt in ("-i", "--inputdir"):
            inputdir = arg
        elif opt in ("-s", "--serialnumbers"):
            arg = arg.split(',')
            SN_list = arg
        elif opt in ("-x", "--exclude_serialnumbers"):
            arg = arg.split(',')
            exclude = arg
  
    verify_huddle_test(inputdir, SN_list, exclude)


## this goes last: executable terminal command
if __name__ == '__main__':
    main(sys.argv[1:])
