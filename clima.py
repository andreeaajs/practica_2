import numpy as np
import matplotlib.pyplot as plt

from posició_sol import t_h, T0, s_zenit

CLIMA=True # si volem tindre en compte el clima, posem a True, si no, posem a False


T_MENSUAL=np.array([7.0, 8.0, 11.0, 13.0, 17.0, 21.0, 24.0, 24.0, 21.0, 17.0, 11.0, 8.0])  # [°C] temperatura mitjana treta de https://es.weatherspark.com/y/47247/Tiempo-promedio-en-Cerdanyola-del-Vall%C3%A8s-Espa%C3%B1a-durante-todo-el-a%C3%B1o
CSI_MENSUAL_PLA = np.array([0.864, 0.842, 0.818, 0.793, 0.831, 0.865, 0.895, 0.860, 0.823, 0.791, 0.812, 0.844]) # clear sky index per a la placa plana amb les dades extretes de https://re.jrc.ec.europa.eu/pvg_tools/en/ i feta la mitjanamensual amb les dades de Cerdanyola del Vallès
# estaria bé ferho també per l'angle ideal

AMPLITUD_T=6.3 # variació de la temperatura al llarg del dia, treta de https://re.jrc.ec.europa.eu/pvg_tools/en/ calculada la mitjana sobre cada mes
HORA_T_MAX=13.1 # hora del dia en que es dona la temperatura màxima, treta de https://re.jrc.ec.europa.eu/pvg_tools/en/ calculada la mitjana sobre cada mes

DIA_PERIHELI =4 
ALBEDO=0.12 # reflectivitat del terra (asfalt gastat) https://es.wikipedia.org/wiki/Albedo

COEF_T=-0.0034 # coeficient de perdua de potencia per cada grau de temperatura per sobre de 25°C, treta de https://solarplus.es/influencia-de-la-temperatura-en-las-celulas-fotovoltaicas-y-la-eficiencia
T_REF=25.0  # temperatura de la cèl·lula a les condicions nominals (400 W)
NOCT = 45.0  # temperatura de funcionament nominal de la cèl·lula

DOY_MIG_MES = np.array([16, 45.5, 75, 105.5, 136, 166.5, 197, 228, 258.5, 289, 319.5, 350]) # dia de l'any al mig de cada mes

DIES_MES = np.array([31, 28, 31, 30, 31, 30,31, 31, 30, 31, 30, 31]) # dies de cada mes

# ara establim el calendari de la simulació
dia_cal = ((t_h + T0) // 24).astype(int)

hora_sol = (t_h + T0) % 24

doy = (DIA_PERIHELI - 1 + dia_cal) % 365 + 1

# Mes corresponent a cada hora
mes = np.searchsorted(np.cumsum(DIES_MES), doy, side="left")

# CSI corresponent a cada hora
if CLIMA:
    CSI_h = CSI_MENSUAL_PLA[mes]
else:
    CSI_h = np.ones_like(t_h)


# ============================================================
# MODEL ATMOSFÈRIC DE CEL CLAR
# ============================================================

sin_h = np.maximum(s_zenit, 0.0)

AM = 1 / np.clip(s_zenit, 0.02, 1.0)

tau_feix = 0.7 ** (AM ** 0.678)

tau_difusa = 0.271 - 0.294 * tau_feix


# ============================================================
# MODEL DE TEMPERATURA
# ============================================================

# Temperatura ambient mensual amb variació diària
T_amb = (
    T_MENSUAL[mes]
    + AMPLITUD_T * np.sin(
        2 * np.pi * (hora_sol - HORA_T_MAX) / 24
    )
)

