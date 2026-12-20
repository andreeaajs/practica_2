import matplotlib.pyplot as plt
import numpy as np

import Solucions_analítiques as solan
import orbita_terrasola as TS
a=solan.a
x4, y4, r4, s_3D4, t_h4 = TS.rk4()
x2, y2,r2,s_3D2, t_h2 = TS.rk2()
x4, y4, x2, y2 = map(np.array, (x4, y4, x2, y2))

assert len(solan.x) == len (x4) == len(x2)

err4 = np.hypot(x4-solan.x, y4-solan.y)/a
err2 = np.hypot(x2-solan.x, y2-solan.y)/a
print(f"error màxim RK4 = {err4.max():.2e} UA")
print(f"error màxim RK2 = {err2.max():.2e} UA")

if __name__ == "__main__":
    # 1) òrbites, eixos NO iguals (figsize 8x4.5)
    plt.figure(figsize=(8, 4.5))
    plt.plot(solan.x/a, solan.y/a, "k", lw=4, alpha=.25, label="Analítica")
    plt.plot(x4/a, y4/a, label="RK4")
    plt.plot(x2/a, y2/a, "--", label="RK2")
    plt.plot(0, 0, "o", color="gold", ms=9, label="Sol")
    plt.xlabel("x (UA)"); plt.ylabel("y (UA)")
    plt.legend(loc="center", fontsize=8)
    plt.title("Òrbita de la Terra (eixos amb escala diferent)")
    plt.show()


    # 2) Error respecte l'analítica (escala logarítmica)
    plt.figure(figsize=(8, 4.5))
    plt.semilogy(solan.dies, err4 + 1e-17, label="RK4")
    plt.semilogy(solan.dies, err2 + 1e-17, label="RK2")
    plt.xlabel("dies"); plt.ylabel("|posició numèrica − analítica| (UA)")
    plt.title("Error dels mètodes numèrics")
    plt.legend()
    plt.show()
