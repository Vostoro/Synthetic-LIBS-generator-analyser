import numpy as np
import requests
import pandas as pd
from io import StringIO

class Scraper():

    def __init__(self, element: str="H") -> None:
        self.element = element

    def _get_nist_data_(self):
        url = "https://physics.nist.gov/cgi-bin/ASD/lines1.pl"

        params = {
            "spectra" : self.element,
            "output_type": 0,  # 0 - spectral lines; 1 - energy level; 2 - references
            "limits_type": 0, # what quantity is limited; 0 - wavelength (unit set by unit - see lower); 1 - lower energy (always cm-1); 2 - upper energy (=.=); 3 energy diff (=.=)
            "low_w": "",
            "upp_w": "", # no limit
            "unit": 1,  # 1 - nm; 0 - angstrom; 2 - mcm,
            "en_unit" : "1", # 1 - eV; 0 - cm-1 energy units
            "de": 0,    # 0 - no preference 1 - prefer transitions with known energy diff; 2 - enforce Ritz-consistent transitions
            "format": 3,  # 3 - machine-readable
            "line_out": 1, # 1 - show only with transition probabilities; 0 - show all lines
            "page_size": 15,
            "remove_js": "on",
            "g_out": "on", # on - shows stat weights; empty - not show
            "enrg_out": "on",  # on - shows energy levels; empty - not show
            "allowed_out" : "1", # Transition type 1 - allowed
            "show_obs_wl" : "1", # 1 - show abs. wavelength; 0 - not show
            "show_av" : "2", #  2 - vac < 200 nm, 200 < air < 2000 nm, 2000 nm < vac; 3 - all wavelength ranges for vacuum; 1 - vac < 1000 nm, wavenumbeer > 1000 nm ;
            "A_out" : "0", # 0 - Aki; 1 - gA
        }

        # https://physics.nist.gov/cgi-bin/ASD/lines1.pl?spectra=D&output_type=0&limits_type=0&low_w=&upp_w=&unit=1&en_unit=1&de=0&format=3&line_out=1&page_size=15&remove_js=on&g_out=on&enrg_out=on&allowed_out=1&show_obs_wl=1&show_av=2&A_out=0
        response = requests.get(url, params=params)
        response.raise_for_status()
        # Read the text table
        tables = pd.read_csv(
            StringIO(response.text),
            sep="\s+",
            engine="python",
        )
        return tables

    def _extract_main_values_(self, table: pd.DataFrame) -> pd.DataFrame:
        flag = True
        str_table = table.select_dtypes(str)  # Take the data that is given as a str by NIST
        for index, str_series in str_table.T.iterrows(): # go through string columns
            if flag:
                flag = False
            
            cut_series = str_series
            a = 5
            for i in cut_series.index: # Iterate over column
                removing_first_element = True
                while removing_first_element: # Iterate over the string
                    if type(cut_series[i]) != str:
                        break
                    if len(cut_series[i]) > 0: # Check that length of string is not zero
                        if cut_series[i][0] == '(' or cut_series[i][0] == '[' or \
                            cut_series[i][0] == "'" or cut_series[i][0] == '"': # If first element is a parenthesis or quotation - remove first and last
                            cut_series[i] = cut_series[i][1:-1]
                        elif cut_series[i][0] not in ["0","1","2","3","4","5","6","7","8","9"]: # If the element is a string and not a number
                            cut_series[i] = "0.00001" # Set the string to a number that will certainly will be filtered out later
                            removing_first_element = False
                        else: 
                            removing_first_element = False #If first element indicates this is not a number - stop iterating over string
                    else:
                        removing_first_element = False # If length of string is zero - stop iterating
            
            if index in ['obs_wl_vac(nm)','Aki(s^-1)', 'Ek(eV)', 'Ei(eV)','g_k', 'g_i']: # Choose only string values that are useful
                table[index] = cut_series # change the value of the table itself
        #index_main_level = table['Ei(eV)'].searchsorted(.0, side='left') # Find the first instance of zero energy level
        return_table = table[['obs_wl_vac(nm)','Aki(s^-1)', 'Ek(eV)', 'Ei(eV)','g_k', 'g_i']] # return the numpy array of data
        return return_table

    def _get_mass_data_(self) -> int:
        value = 0
        if self.element == "H":
            value = 1
        elif self.element == "D":
            value = 2
        elif self.element == "T":
            value = 3
        elif self.element == "C":
            value = 12
        else:
            value = 60
        return value

    def get_data(self) -> tuple[pd.DataFrame, int]:
        dirty_data = self._get_nist_data_()
        data = (self._extract_main_values_(dirty_data))
        mass = self._get_mass_data_()
        return (data, mass)

