import NISTscrape

import random

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.special import voigt_profile
from scipy import ndimage

'''
voigt_profile(x, sigma, gamma, out=None) = <ufunc 'voigt_profile'>

The Voigt profile is a convolution of a 1-D Normal distribution with standard deviation sigma and 
a 1-D Cauchy distribution with half-width at half-maximum gamma.
'''

k_b = 1.38065*(10**-23)
c = 2.99793*(10**8)
h = 6.62607*(10**-34)
e = 1.60218*(10**-19)





class Calculator():
    def __init__(self, lowest_lamda: float, highest_lamda: float, step: int) -> None:
        self.amounts = np.empty(1)
        self.lamda = np.linspace(lowest_lamda, highest_lamda, step)
    
    def calculateSpectrum(self, T: float, p:float, elements: list) -> np.ndarray:
        nuclei = elements
        spectrum = np.zeros_like(self.lamda)
        self.amounts = np.zeros_like(elements)
        cur_elem_index = 0
        for nucleus in nuclei: # iterating over all present elements
            
            # For now THE PRESSURE USED IS DIVIDED EQUALLY BETWEEN ALL ELEMENTS !!!!!
            N0 = p/(k_b*T*len(nuclei))
            self.amounts[cur_elem_index] = N0
            try:
                nucleusScraper = NISTscrape.Scraper(nucleus)
                (nuclei_data, M) = nucleusScraper.get_data() # Get the NIST data
            except ValueError:
                print(f'Element {nucleus} returned bad data')
                continue

            # Find the stat weight of the lowest energy level
            foundLowerLevel = False 
            g0 = 1
            for index in nuclei_data.index:
                Energy = np.float64(nuclei_data['Ei(eV)'][index])
                if Energy == .0:
                    g0 = np.float64(nuclei_data['g_i'][index])
        
                    foundLowerLevel = True
                    break
            # If haven't found it - print
            if not foundLowerLevel:
                print(f'Not found lower energy level for {nucleus}')
        
            # Iterate over parameters of current spectral line
            for index, row in nuclei_data.iterrows():
                lamda0 = np.float64(row['obs_wl_vac(nm)'])  * 10**-9 
                Aki = np.float64(row['Aki(s^-1)'])
                Ek = np.float64(row['Ek(eV)'])
                Ei = np.float64(row['Ei(eV)'])
                gk = np.float64(row['g_k'])
                gi = np.float64(row['g_i'])

                
                # Round the wavelength to the closest from the generated grid
                if np.min(self.lamda) <= lamda0 <= np.max(self.lamda):
                    abs_val_array = np.abs(self.lamda - lamda0)
                    closest_wavelength = abs_val_array.argmin()
                    lamda0 = self.lamda[closest_wavelength]
                else:
                    continue

                # Calculating the amount of electrons in this exited state; and the line intensity
                Nk = N0 * gk/g0 * np.exp(- Ek * e / (k_b*T)) # !!! Is N0 here - total atomic amount (p=nkT) or only amount on base level?
                I_0 = (h*c/(4*np.pi*lamda0))*Aki*Nk


                # Calculating the base line width for the line ( В.Ф. Чиннов, Д.И. Кавыршин ИЗЛУЧАТЕЛЬНЫЕ СВОЙСТВА И СПЕКТРОСКОПИЯ НИЗКО- И ВЫСОКОТЕМПЕРАТУРНОЙ ПЛАЗМЫ
                exponent_base = (- M * c * (self.lamda - lamda0) ** 2 / (2*np.pi*k_b*T*lamda0**2))
                I_base = np.sqrt(M*c**2 / (2*np.pi*k_b*T*lamda0**2)) * np.exp(exponent_base)
                sigma_base = np.std(I_base) # Calculating standrd deviation for base line shape

                # Calculating standard deviation for doppler
                fwhm_doppler = 7.16*10**-8 * lamda0 * np.sqrt(T/M) # https://www.nist.gov/pml/atomic-spectroscopy-compendium-basic-ideas-notation-data-and-formulas/atomic-spectroscopy-6#:~:text=Doppler%20Broadening&text=ΔλD1%2F2,%2FM)1%2F2.&text=T%20is%20the%20temperature%20of,atomic%20mass%20units%20(amu)
                sigma_doppler = fwhm_doppler/2 * np.sqrt(2*np.log(2))
                # Doppler intensity distribution
                I_doppler =  1 / (sigma_doppler * np.sqrt(np.pi * 2)) * np.exp(- ((self.lamda - lamda0) ** 2) / sigma_doppler)
                
                # The resulting spectrum
                I_total = I_base + I_doppler

                total = np.sum(I_total)
                Normalized = 1
                if total != 0:
                    Normalized = I_total/total
                    I_total = Normalized*I_total
                    I_total = I_0*I_total
                spectrum += I_total

            cur_elem_index += 1
        spectrum = self.noisificator(spectrum, np.max(spectrum) * 0.01)
        return spectrum
    
    def noisificator(self, signal:np.ndarray, noise_level: float) -> np.ndarray:
        noised_signal = np.zeros_like(signal)
        for i in range(len(signal)):
            noise = random.random() * noise_level
            noised_signal[i] = signal[i] + noise
        return noised_signal


    def calculatePartialAmounts(self, T:float, elements: list, spectrum: np.ndarray) -> np.ndarray:
        amounts = np.zeros(len(elements))
        nuclei = elements
        cur_elem_index = 0
        for nucleus in nuclei: # iterating over all present elements
            try:
                nucleusScraper = NISTscrape.Scraper(nucleus)
                (nuclei_data, M) = nucleusScraper.get_data() # Get the NIST data
            except ValueError:
                print(f'Element {nucleus} returned bad data, can not calculate pressure')
                N0 = -23
                continue
            
            level_populations = np.zeros(nuclei_data.shape[0])
            foundZeroPopFlag = False
            foundZeroLevelFlag = False

            # Looking for base level stat weight
            g0 = 1
            for ind in nuclei_data.index:
                Energy = np.float64(nuclei_data['Ei(eV)'][ind])
                if Energy == .0:
                    g0 = np.float64(nuclei_data['g_i'][ind])
                    foundZeroLevelFlag = True
                    break
            # If haven't found it - print
            if not foundZeroLevelFlag:
                print(f'Not found lower energy level for {nucleus}')


            for index, row in nuclei_data.iterrows():
                lamda0 = np.float64(row['obs_wl_vac(nm)']) * 10 **-9
                Aki = np.float64(row['Aki(s^-1)'])
                Ek = np.float64(row['Ek(eV)'])
                Ei = np.float64(row['Ei(eV)'])
                gk = np.float64(row['g_k'])
                gi = np.float64(row['g_i'])

                
                # Round the wavelength to the closest from the generated grid
                if np.min(self.lamda) <= lamda0 <= np.max(self.lamda):
                    abs_val_array = np.abs(self.lamda - lamda0)
                    closest_wavelength = abs_val_array.argmin()
                    lamda0 = self.lamda[closest_wavelength]
                else:
                    continue

                I = spectrum[np.where(self.lamda == lamda0)][0] # Finding the intensity for each wavelength
                Nk = I * 4 * np.pi * lamda0 / (Aki * h * c) # Finding the population for the wavelength's level just in case
                if not foundZeroPopFlag:
                    N0 = Nk * g0/(gk * np.exp(- Ek * e / (k_b*T))) # Finding the population of base level once
                    foundZeroPopFlag = True
                level_populations[int(index)] = Nk # type: ignore
            amounts[cur_elem_index] = N0 # type: ignore
            cur_elem_index += 1
        return amounts

    def plotSpectrum(self, wavelength: np.ndarray, intensity: np.ndarray) -> None:
        fig, ax = plt.subplots()
        ax.plot(wavelength * 10**9, intensity)
        ax.set_xlabel('Wavelength, nm', fontsize=20)
        ax.set_ylabel('Total emitted intensity, radiance', fontsize=20)
        plt.show()