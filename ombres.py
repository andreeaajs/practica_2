import os
import numpy as np
import matplotlib.pyplot as plt


from posició_sol import altura, azimut

# HORITZÓ (les dades estan obtingudes posant la placa a latitude 41.50259 N longitude 2.096907 E i 32 feet sobre el terra)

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




# EDIFICI

# definim les dadees de l'edifici
d_e=20.0    # distancia de la placa a l'edifici horitzontal
h_e= 5.0      # altura de l'edifici respecte la placa
az_e= 250 # azimutal en el que mirem l'edifici
x_esq= -15.0 # extrem esquerre desde az_e
x_dret= 15.0 # extrem dret desde az_e

def altura_edifici(az):
    delta = (az - az_e + 180) % 360 - 180 # angle entre la direccio a la que mires i la perp. a la facana
    davant = ((delta >= np.degrees(np.arctan(x_esq / d_e))) &
              (delta <= np.degrees(np.arctan(x_dret / d_e)))) # comprovació de que en aquesta direccio hi ha edifici
    h = np.degrees(np.arctan(h_e * np.cos(np.radians(delta)) / d_e)) # altura angular de la part de dalt de l'edifici
    return np.where(davant, h, 0.0) # torna h on hi ha edifici i 0 on no

# ARBRE
d_a=20.0    # distancia de la placa a l'arbre horitzontal
h_a= 5.0      # altura de l'arbre respecte la placa
az_a= 180 # azimutal en el que mirem l'arbre
r_a=2.5 # radi de l'arbre

def altura_arbre(az):
    delta = np.radians((az - az_a + 180) % 360 - 180)
    s = d_a * np.sin(delta)     # separació lateral respecte del tronc [m]
    davant = (np.abs(s) <= r_a) & (np.cos(delta) > 0)
    # capçada arrodonida: més alta al centre que als costats
    z = h_a - r_a + np.sqrt(np.maximum(r_a**2 - s**2, 0.0))
    h = np.degrees(np.arctan(z / d_a)) # altura angular de la part de dalt de l'arbre
    return np.where(davant, h, 0.0)



def altura_total(az):        # horitzó + edifici + arbre
    return np.maximum(np.maximum(altura_horitzo(az), altura_edifici(az)), altura_arbre(az))

# definim la fracció de cel visible des d'una superfície horitz per tindrela en compte en la llum difusa
AZ = np.linspace(0, 360, 2880, endpoint=False)
SVF = np.mean(np.cos(np.radians(altura_total(AZ)))**2)




# EL GRAFIC NO REPRESENTA UNA FAÇANA CORBA, PERO PEL TIPUS DE GRAFIC ES VEU AIXÍ.
if __name__ == "__main__":
    x = np.linspace(0, 360, 721)
    plt.fill_between(x, 0, altura_total(x), color='sienna', alpha=0.5, label='Horitzó')
    dia = altura_deg > 0
    plt.scatter(azimut_deg[dia], altura_deg[dia], s=1, color='gray', label='Sol')
    plt.xlim(45, 315)
    plt.ylim(0, 75)
    plt.xlabel('Azimut [°] (90 = E, 180 = S, 270 = O)')
    plt.ylabel('Altura [°]')
    plt.title('Obstacles i recorreguts del Sol a la UAB')
    plt.legend(loc='upper right')
    plt.show()