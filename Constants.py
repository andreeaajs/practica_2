import numpy as np

# PARÀMETRES DE L'ÒRBITA DE LA TERRA
a = (2*np.pi)**(-2/3) # semieix major de l'òrbita de la terra per GM=1
e = 0.01671123 # excentricitat de l'òrbita de la terra
h_s = 365.256 * 24 # hores en un any sideral
h = 1/(365.256 * 24) #passos d'1 hora en 1 any sideral

#Constants
UA=1.495978707e11
RTLL=384 #distància terr lluna en òrbita circular
G = 6.67430e-11 # Constant gravitacional (m^3 / (kg * s^2))
M_TERRA = 5.9722e24 # Massa de la Terra (kg)
R_LLUNA = 3.844e8 # Radi orbital mitjà de la Lluna (m)
M_LLUNA = 7.342e22  
M_SOL = 1.9885e30  
M=M_TERRA+M_LLUNA
L_UNIT = UA/a
V_UNIT = L_UNIT / (365.256*24*3600) 
