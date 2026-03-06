import creatorAnalyser

sigma_inst = 1
T = 5000 # Plasma temperature in Kelvin
p = 5 * 133 # Plagitsma pressure in Pascal

lowest_lamda = 600 * 10**-9 
highest_lamda = 700 * 10**-9 
step = 10000

nuclei = ['H', 'D', 'C'] 


calculate = creatorAnalyser.Calculator(lowest_lamda, highest_lamda, step)
synthethic_spectrum = calculate.calculateSpectrum(T, p, nuclei)
wavelength = calculate.lamda
calculate.plotSpectrum(wavelength, synthethic_spectrum)
calculatedAmounts = calculate.amounts
amounts = calculate.calculatePartialAmounts(T, nuclei, synthethic_spectrum)

for nucleus, amount, synth in zip(nuclei, amounts, calculatedAmounts): 
    print(f"Nuclei's {nucleus} amount is {amount}")
    print(f"Nuclei's {nucleus} synthetic amount is {amount}")


'''

sigma_dopp = lamda/c * np.sqrt(k_b*T/m) # Standard deviation for doppler for a line with center lamda
sigma = np.sqrt(sigma_inst + sigma_dopp) # Standard deviation of Gauss (Doppler + Instrument)
gamma = 1 # HWHM of Lorentz (Stark)
profile = voigt_profile(spectrum, sigma, gamma) # Calculating the profile for this line

exponent =  np.exp(-current_data['upper_energy'] [i] / (k_b * T))
I = current_data['stat_weights'] [i] * current_data['probabilities'] [i] * exponent # Calculating the line intensity

spectrum += I * profile
'''
