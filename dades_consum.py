import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


dades = pd.read_csv(
    "curva_carga_horaria.csv",
    sep=";",
    decimal=",",
    skipfooter=1,
    engine="python"
)
matriu_dades = dades.to_numpy()
consum_horari = matriu_dades.T[3]
print(consum_horari)

dades["Fecha"] = pd.to_datetime(
    dades["Fecha"],
    format="%d/%m/%Y"
)

consum_diari = dades.groupby("Fecha")["AE_kWh"].sum()

E_diaria = consum_diari.to_numpy()
dies = consum_diari.index

plt.plot(dies, E_diaria)
plt.show()
    