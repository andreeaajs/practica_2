import matplotlib.pyplot as plt

'''''
x_t, y_t, r, s_3D, t_h = rk4(X0CM,Y0CM, VX0CM, VY0CM)
from orbita_terrasola import x_t as x_tT, y_t as y_tT, t_h as t_hT

if __name__ == "__main__": # per tal de que no s'executi quan es fa importació del mòdul

    x_cm, y_cm = np.array(x_t)/a, np.array(y_t)/a
    x_T, y_T = np.array(x_tT)/a, np.array(y_tT)/a
    r_cm = np.hypot(x_cm, y_cm)
    r_T = np.hypot(x_T, y_T)
    dies = t_h/24

    plt.figure(figsize=(8, 4.5))
    plt.plot(x_tT, y_tT, "k", lw=4, alpha=0.25, label="Terra sola")
    plt.plot(x_t, y_t, label="CM Terra-Lluna")

     # 2) Distància al Sol
    plt.figure(figsize=(8, 4.5))
    plt.plot(dies, r_T, "k", lw=4, alpha=0.25, label="Terra sola")
    plt.plot(dies, r_cm, label="CM Terra-Lluna")
    plt.xlabel("dies"); plt.ylabel("r (UA)")
    plt.title("Distància al Sol")
    plt.legend(fontsize=8)
    
    # 3) Diferència de distància al Sol
    plt.figure(figsize=(8, 4.5))
    plt.plot(dies, (r_cm - r_T)*1e3)
    plt.xlabel("dies"); plt.ylabel("r_CM − r_Terra (10⁻³ UA)")
    plt.title("Diferència de distància al Sol")
    plt.show()
'''''