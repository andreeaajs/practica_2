import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


_show = plt.show
plt.show = lambda *a, **k: None
from Energia_placa_solar import E_diaria
plt.show = _show
plt.close('all')

dades = pd.read_csv(
    "curva_carga_horaria.csv",
    sep=";",
    decimal=",",
    skipfooter=1,
    engine="python"
)

'''
matriu_dades = dades.to_numpy()
consum_horari = matriu_dades.T[3]
dies = np.linspace(0,len(consum_horari), 8759)

# plt.plot(dies, P_gen)
plt.plot(dies, consum_horari)
plt.show()
'''


dades["Fecha"] = pd.to_datetime(
    dades["Fecha"],
    format="%d/%m/%Y"
)
consum_diari = dades.groupby("Fecha")["AE_kWh"].sum()

dies = consum_diari.index
E_diaria_consum = consum_diari.to_numpy()

periheli = pd.Timestamp(year=dies[0].year, month=1, day=4)   # periheli de l'any de les dades
shift = (dies[0] - periheli).days
E_diaria_alineada = np.roll(E_diaria, -shift)


# Cas on volem que per a tot l'any es pugui abastir amb l'energia creada al mateix dia
N = 1
E_diaria_alineada_N = E_diaria_alineada.copy()
diferencia = diferencia_2 = energia_total = [-1]*len(E_diaria_alineada_N)

while min(diferencia) < 0:
    diferencia = N*E_diaria_alineada - E_diaria_consum
    N += 1

# Cas on podem guardar tota la energia de més dels dies anteriors
N_2 = 1
while min(energia_total) < 0:
    diferencia_2 = N_2*E_diaria_alineada - E_diaria_consum
    energia_total = np.cumsum(diferencia_2)
    N_2 += 1



print(N-1)
print(N_2-1)

plt.plot(dies, E_diaria_consum)
plt.plot(dies, (N-1)*E_diaria_alineada)
plt.show()

plt.plot(dies, E_diaria_consum)
plt.plot(dies, (N_2-1)*E_diaria_alineada)
plt.show()