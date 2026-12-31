import os
import numpy as np
import matplotlib.pyplot as plt


from posició_sol import altura, azimut

# DEFINIM L'HORITZÓ

DOC_HORITZ = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'horizon.txt')
AZ_HORITZ, H_HORITZ = np.loadtxt(DOC_HORITZ, unpack=True)

# creem una funció que per cada azimutal associa una altura i si no la te la interpola
def altura_horitzo(az):
    return np.interp(az, AZ_HORITZ, H_HORITZ, period=360)

x = np.linspace(0, 360, 721)
plt.fill_between(x, 0, altura_horitzo(x), color='sienna', alpha=0.5, label='Horitzó')
plt.xlim(45, 315)
plt.ylim(0, 75)
plt.xlabel('Azimut [°] (90 = E, 180 = S, 270 = O)')
plt.ylabel('Altura [°]')
plt.title('Obstacles i recorreguts del Sol a la UAB')
plt.legend(loc='upper right')
plt.show()