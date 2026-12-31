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

# definim la altura del sol en angles
altura_deg = np.degrees(altura)
azimut_deg = np.degrees(azimut) % 360

# imposem la condició per tal que el sol sigui visible
sol_visible = altura_deg > altura_horitzo(azimut_deg)

# definim la fracció de cel visible des d'una superfície horitz per tindrela en compte en la llum difusa
SVF = np.mean(np.cos(np.radians(np.maximum(H_HORITZ, 0.0)))**2)









if __name__ == "__main__":
    x = np.linspace(0, 360, 721)
    plt.fill_between(x, 0, altura_horitzo(x), color='sienna', alpha=0.5, label='Horitzó')
    dia = altura_deg > 0
    plt.scatter(azimut_deg[dia], altura_deg[dia], s=1, color='gray', label='Sol')
    plt.xlim(45, 315)
    plt.ylim(0, 75)
    plt.xlabel('Azimut [°] (90 = E, 180 = S, 270 = O)')
    plt.ylabel('Altura [°]')
    plt.title('Obstacles i recorreguts del Sol a la UAB')
    plt.legend(loc='upper right')
    plt.show()