
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from energia import E_horaria_opt as E_horaria, E_diaria_opt as E_diaria, E_horaria_mobil,E_horaria_opt, F, SVF, s_zenit, s_nord, s_est, sol_visible, n_dies, tau_feix, tau_difusa, CSI_h, T_amb, NOCT, COEF_T, T_REF, ALBEDO
from math import ceil
from functools import lru_cache


# PARÀMETRES 

preu_panell, vida_panell = 120, 25
capacitat_bateria, potencia_maxima_bateria, preu_bateria, vida_bateria = 5, 2.5, 2000, 12
preu_electricitat, preu_electricitat_venda = 0.15, 0.06

preu_tracker, vida_tracker, manteniment_tracker, panells_per_tracker = 800, 20, 20, 1

N_PANELLS = np.arange(20)
N_BATERIES = np.arange(20)

FONS, L, NF, PF = 7.0, 1.0, 5, 5        # fons, costat inclinat, fileres, plaques/filera
N, PAS = NF*PF, (FONS - L)/(NF - 1)

BETES, GAMMES = range(0, 51, 5), range(90, 271, 15)
CONFS = [(b, g) for b in range(0, 51, 3) for g in range(90, 271, 6)]






# DADES I ALINEACIÓ TEMPORAL AMB EL FITXER


dades = pd.read_csv("curva_carga_horaria.csv", sep=";", decimal=",", engine="python")
dates = pd.to_datetime(dades["Fecha"], format="%d/%m/%Y")
consum = dades["AE_kWh"].to_numpy()   
mes = pd.factorize(dates.dt.to_period("M"))[0]

# les series d'energia comencen al periheli (4 de gener)

periheli = pd.Timestamp(year=dates.iloc[0].year, month=1, day=4)
DIF_DIES = (dates.iloc[0] - periheli).days
# Desplaçament perquè el màxim solar caigui a l'índex horari 13
DIF_HORA = int(round(np.median(E_horaria_opt.reshape(-1, 24).argmax(axis=1)))) - 13
E_alineada = np.roll(E_horaria, -(DIF_DIES*24 + DIF_HORA))

MU = np.maximum(s_zenit, 0)





# SIMULACIÓ DE BATERIES I COSTOS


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



dades["Fecha"] = pd.to_datetime(dades["Fecha"],format="%d/%m/%Y")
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




E_alineada_mobil = np.roll(E_horaria_mobil, -(DIF_DIES*24 + DIF_HORA))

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



# considerem un terrat de 70 m^2, omplint el terrat de plaques optimitzem l'angle si totes han de tindre el mateix

# limitació (podriem considerar lo que ocupen les plaques segons la seva inclinacio pero no ho fem)
# considerem plaques de 2m^2 separades 1,5m per manteniment


LIMIT_COMPENSACIO = False
mu = np.maximum(s_zenit, 0)
mes = pd.factorize(dates.dt.to_period("M"))[0]

@lru_cache(maxsize=4000)

# producció horaria d'una placa
def placa(beta, gamma, davant=None):
    b, g = np.radians(beta), np.radians(gamma)      #conversio a radians
    s_h = np.sin(g)*s_est + np.cos(g)*s_nord
    cos_inc = np.sin(b)*s_h + np.cos(b)*s_zenit
    directa = F*tau_feix*np.where(sol_visible, np.maximum(cos_inc, 0), 0)
    vf_cel, vf_terra = (1 + np.cos(b))/2, (1 - np.cos(b))/2 # quina part del que veu es cel i quina part es terra
    if davant is not None:              # si no es la primera filera, cal calcular l'ombra de la filera del davant
        x, h_f = PAS - L*np.cos(np.radians(davant)), L*np.sin(np.radians(davant))
        a, h = L*np.cos(b), L*np.sin(b)
        D = np.where(cos_inc > 1e-6, cos_inc, 1)
        ombra = np.clip((h_f*s_h - mu*x)/(L*D), 0, 1)
        directa = directa*(1 - np.where((cos_inc > 1e-6) & (mu > 0), ombra, 0))
        vf_cel = (L + np.hypot(x + a, h_f - h) - np.hypot(x, h_f))/(2*L)
        vf_terra = (L + PAS - np.hypot(PAS + a, h))/(2*L)
    G = CSI_h*(directa + F*mu*(tau_difusa*vf_cel*SVF + (tau_feix + tau_difusa)*ALBEDO*vf_terra))
    P = np.maximum(G/1000*400*(1 + COEF_T*(T_amb + (NOCT - 20)/800*G - T_REF)), 0)/1000
    return np.roll(P[:n_dies*24], -(DIF_DIES*24 + DIF_HORA))

# definim una funció per quan considerem el cas en que totes les plaques tenen la mateixa inclinació i orientació
def igual(b, g):
    return PF*(placa(b, g) + (NF - 1)*placa(b, g, b))

def costos(E):
    cap, pot = N_bateries*capacitat_bateria, N_bateries*potencia_maxima_bateria
    estat = np.zeros((len(E), len(N_bateries))) # matriu que indica l'energia emmagatzemada a les bat. per cada configuració
    imp = np.zeros((mes.max() + 1,) + estat.shape)
    exp = imp.copy()
    for t, c in enumerate(consum):
        dif = E[:, t, None] - c
        flux = np.clip(dif, -np.minimum(estat, pot), np.minimum(cap - estat, pot))  # +càrrega, -descàrrega
        estat += flux
        imp[mes[t]] += np.maximum(flux - dif, 0)
        exp[mes[t]] += np.maximum(dif - flux, 0)
    compra, venda = preu_electricitat*imp, preu_electricitat_venda*exp
    if LIMIT_COMPENSACIO:
        venda = np.minimum(venda, compra)
    return N*preu_panell/vida_panell + N_bateries*preu_bateria/vida_bateria + (compra - venda).sum(0)


def obj_energia(E): return -E.sum(1)
def obj_cost(E): return costos(E).min(1)

def cerca(obj, betas, gammes):
    confs = [(b, g) for b in betas for g in gammes]
    valors = obj(np.array([igual(*c) for c in confs]))
    return confs[valors.argmin()], valors

def optimitza(obj, b0, g0, max_passades=10):
    """Canvia les plaques d'una en una fins que cap canvi millora l'objectiu."""
    B, G = np.full((NF, PF), b0), np.full((NF, PF), g0)

    def parella(f, c, b, g):            # la placa i la de darrere, a qui fa ombra
        P = placa(b, g, B[f-1, c] if f else None)
        return P + placa(B[f+1, c], G[f+1, c], b) if f < NF - 1 else P

    E = igual(b0, g0)
    millor = obj(E[None])[0]
    for _ in range(max_passades):
        canvis = False
        for f, c in np.ndindex(B.shape):
            base = E - parella(f, c, B[f, c], G[f, c])
            cands = np.array([base + parella(f, c, b, g) for b, g in CONFS])
            v = obj(cands)
            i = v.argmin()
            if v[i] < millor - 1e-6:
                (B[f, c], G[f, c]), E, millor, canvis = CONFS[i], cands[i], v[i], True
        if not canvis:
            break
    return B, G, E


# 1. Totes iguals: cerca gruixuda i refinament
betas, gammes = range(0, 51, 5), range(90, 271, 15)
optims = []
for nom, obj in ("ENERGÈTIC", obj_energia), ("ECONÒMIC", obj_cost):
    (b, g), mapa = cerca(obj, betas, gammes)
    b, g = cerca(obj, range(max(b-4, 0), min(b+5, 51)),
                 range(max(g-12, 90), min(g+13, 271), 3))[0]
    optims.append((nom, obj, b, g))
    E = igual(b, g)
    print(f"\nÒPTIM {nom}\nInclinació: {b}°\nOrientació: {g}°\n"
          f"Producció: {E.sum():.2f} kWh/any\nCost: {obj_cost(E[None])[0]:.2f} €/any")

# mapa, b i g són els de l'última volta (cas econòmic)
plt.figure(figsize=(8, 4.5))
plt.contourf(gammes, betas, mapa.reshape(len(betas), -1), 30, cmap="viridis_r")
plt.colorbar(label="Cost anual mínim (€/any)")
plt.plot(g, b, "r*", ms=12, label="Òptim")
plt.gca().set(xlabel="Azimut [°] (180° = sud)", ylabel="Inclinació [°]",
              title="Terrat de 70 m²: cost anual segons l'orientació")
plt.legend()
plt.show()

# 2. Plaques independents
for nom, obj, b, g in optims:
    B, G, E = optimitza(obj, b, g)
    E0 = igual(b, g)
    print(f"\nÒPTIM {nom} (plaques independents)\n"
          f"Inclinacions (fila 1 = la del davant):\n{B}\nOrientacions:\n{G}\n"
          f"Producció: {E.sum():.2f} kWh/any (totes iguals: {E0.sum():.2f})\n"
          f"Cost: {obj_cost(E[None])[0]:.2f} €/any (totes iguals: {obj_cost(E0[None])[0]:.2f})")


