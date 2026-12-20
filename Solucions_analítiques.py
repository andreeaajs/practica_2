import matplotlib.pyplot as plt
import numpy as np

#per resoldre analíticament sense lluna
a= (2*np.pi)**(-2/3) # semieix major de l'òrbita de la terra per GM=1
e = 0.01671123 # excentricitat de l'òrbita de la terra
x_0 = a*(1 - e)
GM=1
v_y_0 = np.sqrt((1/a)*(1+e)/(1-e))
L=x_0*v_y_0

def f(u, L):
    return 1/L**2 - u

#solució general

def g(theta,A,B):
    return 1/L^2+A*np.cos(theta)+B*np.sin(theta)

#apliquem condicions inicials u'=0 per tant B=0 i u=1/a(1-e)), per tant A=e/(a(1-e^2))

#per tant solució final fent canvi u=1/r:

def r(theta):
    return a*(1-e**2)/(1+e*np.cos(theta))

#definim E= anomalia excèntrica theta es canvia per E, per poder trobar x(t), y(t)
n=np.sqrt(GM/a**3)


def kepler(M, e, eps=1e-14):  # equació de Kepler: E - e sin E = n t, M=nt
    E = M.copy()
    for _ in range(50):       # Newton-Rapson
        dE = (E - e*np.sin(E) - M)/(1 - e*np.cos(E))
        E = E - dE
        if np.max(np.abs(dE)) < eps:
            break
    return E

h=1/(365.256*24)
t=np.arange(0,1+h,h)
E=kepler(n*t,e)
theta=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2))
x=r(theta)*np.cos(theta)
y=r(theta)*np.sin(theta)
dies=t*36.256

plt.figure(figsize=(8, 4.5))
plt.plot(x, y, label="Solució analítica")
plt.plot(0, 0, "o", color="gold", ms=9, label="Sol")
plt.xlabel("x (unitats GM=1)"); plt.ylabel("y (unitats GM=1)")
plt.title("Òrbita de la Terra (eixos amb escala diferent)")
plt.legend(loc="center", fontsize=8)
plt.show()

