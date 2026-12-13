import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from energia import E_horaria

dades = pd.read_csv("curva_carga_horaria.csv", sep=";", decimal=",", engine="python")
temps_format_data = pd.to_datetime(dades["Fecha"], format="%d/%m/%Y")
consum = dades["AE_kWh"].to_numpy()   

dia_periheli = pd.Timestamp(year = 2024, month = 1, day = 4)
dif_dies = (temps_format_data.iloc[0]- dia_periheli).days

hora_maxim_sol = np.median(np.argmax(E_horaria.reshape(-1, 24), axis = 1))
dif_hora = int(round(hora_maxim_sol)-13)

E_alineada = np.roll(E_horaria, -(dif_dies*24 + dif_hora))

#revisar dades
preu_panell = 500
vida_panell = 25
capacitat_bateria = 5
potencia_maxima_bateria = 2.5
preu_bateria = 100
vida_bateria = 12
preu_electricitat = 0.15
preu_electricitat_venda = 0.06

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