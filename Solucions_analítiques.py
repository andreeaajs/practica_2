import matplotlib.pyplot as plt
import numpy as np

#per resoldre analíticament sense lluna
a= (2*np.pi)**(-2/3) # semieix major de l'òrbita de la terra per GM=1
e = 0.01671123 # excentricitat de l'òrbita de la terra
x_0 = a*(1 - e)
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
    return a(1-e^2)/(1+e*np.cos(theta))

#definim E= anomalia excèntrica theta es canvia per E.
n=np.sqrt(GM/a^3)