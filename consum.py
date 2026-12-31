# PART 1: COST ANUAL DE PANELLS + BATERIES  
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from energia import E_horaria_opt as E_horaria, E_diaria_opt as E_diaria
from math import ceil
from energia import E_horaria_mobil
from energia import Camp
from ombres import POSICIONS, N_PLAQUES, vectors


# DADES TÈCNIQUES DELS PANELS I BATERIES

preu_panell = 120
vida_panell = 25
capacitat_bateria = 5
potencia_maxima_bateria = 2.5
preu_bateria = 2000
vida_bateria = 12
preu_electricitat = 0.15
preu_electricitat_venda = 0.06

preu_tracker = 800            
vida_tracker = 20         
manteniment_tracker = 20      # €/any 
panells_per_tracker = 1       




dades = pd.read_csv("curva_carga_horaria.csv", sep=";", decimal=",", engine="python")
temps_format_data = pd.to_datetime(dades["Fecha"], format="%d/%m/%Y")
consum = dades["AE_kWh"].to_numpy()   

dia_periheli = pd.Timestamp(year = 2024, month = 1, day = 4)
dif_dies = (temps_format_data.iloc[0]- dia_periheli).days

hora_maxim_sol = np.median(np.argmax(E_horaria.reshape(-1, 24), axis = 1))
dif_hora = int(round(hora_maxim_sol)-13)

E_alineada = np.roll(E_horaria, -(dif_dies*24 + dif_hora))


def cost_anual(N_panells, N_bateries, E_alineada, consum):
    capacitat = N_bateries * capacitat_bateria
    E_emmagatzemada = 0.0
    E_importada = E_exportada = 0.0
    for E_panells, E_consumida in zip((N_panells*E_alineada), consum):
        dif_E = E_panells - E_consumida
        if dif_E >= 0:
            carrega = min(dif_E, capacitat - E_emmagatzemada, N_bateries*potencia_maxima_bateria)
            E_emmagatzemada += carrega
            E_exportada += (dif_E - carrega)
        else:
            descarrega = min(E_emmagatzemada, -dif_E, N_bateries*potencia_maxima_bateria)
            E_emmagatzemada -= descarrega
            E_importada += (- dif_E - descarrega)

    cost_panells = N_panells*preu_panell/vida_panell + N_bateries*preu_bateria/vida_bateria
    cost_electricitat = preu_electricitat*E_importada - preu_electricitat_venda*E_exportada
    cost_total = cost_panells + cost_electricitat
    return cost_total

N_panells = np.arange(0,20)
N_bateries = np.arange(0,20)

cost = np.array([[cost_anual(N_p, N_b, E_alineada, consum) for N_b in N_bateries] for N_p in N_panells])

i, j = np.unravel_index(cost.argmin(), cost.shape)
print(N_panells[i], N_bateries[j])

fig = plt.figure(figsize=(9, 6))                        # crea la figura
ax = fig.add_subplot(111, projection="3d")              # eixos en 3D
X, Y = np.meshgrid(N_bateries, N_panells)                            # X = bateries, Y = panells; mateixa forma que `cost` (files = panells, columnes = bateries)
sup = ax.plot_surface(X, Y, cost, cmap="viridis", alpha=0.85)   # superfície del cost anual
fig.colorbar(sup, ax=ax, shrink=0.6, label="Cost anual (€)")    # barra de colors
ax.set_xlabel("N bateries")
ax.set_ylabel("N panells")
ax.set_zlabel("Cost anual (€)")
plt.show()

# ======================================================================
# CONSUM DIARI: nombre de panells necessaris 
# ======================================================================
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




E_alineada_mobil = np.roll(E_horaria_mobil, -(dif_dies*24 + dif_hora))

def cost_anual_mobil(N_p, N_b, E_al_mobil, consum):
    cost_base = cost_anual(N_p, N_b, E_al_mobil, consum)   # reutilitza la teva funció
    N_trackers = ceil(N_p / panells_per_tracker)
    return cost_base + N_trackers*(preu_tracker/vida_tracker + manteniment_tracker)

cost_mobil = np.array([[cost_anual_mobil(N_p, N_b, E_alineada_mobil, consum)
                        for N_b in N_bateries] for N_p in N_panells])

i2, j2 = np.unravel_index(cost_mobil.argmin(), cost_mobil.shape)
print(f"FIXA:  {N_panells[i]} panells, {N_bateries[j]} bateries, {cost[i,j]:.2f} €/any")
print(f"MÒBIL: {N_panells[i2]} panells, {N_bateries[j2]} bateries, {cost_mobil[i2,j2]:.2f} €/any")
print(f"Estalvi del mòbil respecte la fixa: {cost[i,j] - cost_mobil[i2,j2]:+.2f} €/any")

# cost òptim del cas mòbil SENSE comptar el seguidor
cost_mobil_sense = np.array([[cost_anual(N_p, N_b, E_alineada_mobil, consum)
                              for N_b in N_bateries] for N_p in N_panells])
c_ms = cost_mobil_sense.min()
i3, _ = np.unravel_index(cost_mobil_sense.argmin(), cost_mobil_sense.shape)

estalvi_brut = cost[i, j] - c_ms                     # €/any que "regala" el moviment
N_t = ceil(N_panells[i3] / panells_per_tracker)
preu_max = (estalvi_brut / N_t - manteniment_tracker) * vida_tracker
print(f"Preu màxim rendible per seguidor: {preu_max:.0f} €")






# DIVERSES PLAQUES

N_BAT_PLAQUES = 0
BETAS = np.arange(0, 61, 10)
GAMMAS = np.arange(90, 271, 15)    # 90 = est, 180 = sud, 270 = oest
CANDIDATS = [(0, 180)] + [(int(b), int(g)) for b in BETAS[1:] for g in GAMMAS]

def alinea(E):
    return np.roll(E, -(dif_dies*24 + dif_hora)) # alineem amb el calendari del consum

def cost_camp(camp):
    E_mitjana = alinea(camp.E.sum(axis=0))/N_PLAQUES     # cost_anual multiplica per N
    return cost_anual(N_PLAQUES, N_BAT_PLAQUES, E_mitjana, consum)

# funcions a maximitzar 
OBJECTIUS = {"energia": lambda camp: camp.E.sum(), "cost": lambda camp: -cost_camp(camp)}

# 


# A) TOTES AMB LA MATEIXA ORIENTACIÓ (ÒPTIMA)