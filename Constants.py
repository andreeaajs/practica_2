import numpy as np

# PARÀMETRES DE L'ÒRBITA DE LA TERRA
a = (2*np.pi)**(-2/3) # semieix major de l'òrbita de la terra per GM=1
e = 0.01671123 # excentricitat de l'òrbita de la terra
h_s = 365.256 * 24 # hores en un any sideral
h = 1/(365.256 * 24) #passos d'1 hora en 1 any sideral

#Constants (lluna-terra)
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


#posició sol
w=2*np.pi/23.9345 #velocitat de rotacó de la terra
phi_0=np.radians(23.43928) #angle d'inlinació de la terra respecte de z
theta_0= np.radians(41.50) #latitud (revisar)
chi = np.radians(90 - 102.93768193) # longitud ecliptica del solstici - longitud ecliptica del periheli 
R_T=1 #radi de la terra


#energia
A=2 # area placa (canviar)
R_T_real = 6.371e6
P_s=3.828e26 #potencia emessa pel sol
P_teo=10**3*A # MODIFICAT (abans 20**3): potència que rep la placa a 10^3 W/m^2 -> dona els 400 W màxims

