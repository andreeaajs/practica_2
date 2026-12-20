import matplotlib.pyplot as plt
import numpy as np
import math as math

#Ho farem calculant l'òrbita del centre de masses i després trobant com es mouen la terra i la lluna respecte aquest

#eq's a resoldre

def der_vx(x,y):
    dervx = -x/((x**2+y**2)**(3/2))
    return dervx

def der_vy(x,y):
    dervy = -y/((x**2+y**2)**(3/2))
    return dervy

#constants
UA=1.495978707e11
a= (2*np.pi)**(-2/3) # semieix major de l'òrbita de la terra per GM=1
e = 0.01671123 # excentricitat de l'òrbita de la terra
h = 365.256 * 24 # hores en un any sideral
RTLL=384 #distància terr lluna en òrbita circular
G = 6.67430e-11 # Constant gravitacional (m^3 / (kg * s^2))
M_TERRA = 5.9722e24 # Massa de la Terra (kg)
R_LLUNA = 3.844e8 # Radi orbital mitjà de la Lluna (m)
M_LLUNA = 7.342e22  
M_SOL = 1.9885e30  
M=M_TERRA+M_LLUNA
L_UNIT = UA/a
V_UNIT = L_UNIT / (365.256*24*3600) 

#condicions inicials terra (coses repetides que s'hauran de treure)
x_0T = a*(1 - e)
v_y_0T = np.sqrt((1/a)*(1+e)/(1-e)) 
y_0T = 0
v_x_0T = 0

#Lluna = Terra + moviment relatiu, passat a les mateixes unitats
phi = 0                                    # fase de la Lluna a t=0
d     = R_LLUNA / L_UNIT                   # posició relativa
v_rel = np.sqrt(G*M/R_LLUNA) / V_UNIT      # velocitat orbital relativa (perpendicular)


x_0L=x_0T+d*np.cos(phi)
y_0L=y_0T+d*np.sin(phi)
v_x_0L= v_x_0T-v_rel*np.sin(phi)
v_y_0L=v_y_0T+v_rel*np.cos(phi)


#cndicions incials CM
X0CM= X0 = (M_TERRA*x_0T + M_LLUNA*x_0L) / (M)
Y0CM = (M_TERRA*y_0T + M_LLUNA*y_0L) / (M)

VX0CM = (M_TERRA*v_x_0T + M_LLUNA*v_x_0L) / (M)
VY0CM = (M_TERRA*v_y_0T + M_LLUNA*v_y_0L) / (M)
h = 1/(365.256 * 24)

def rk4(x0, y0, vx0, vy0):
    r = [x0, y0, vx0, vy0]
    x_t =[x0]
    y_t=[y0]
    t_t = [0]
    t = 0 

    #[fx,fy,fvx,fvy]
    while t<1:
        t = t + h
        K1 = [r[2], r[3], der_vx(r[0],r[1]), der_vy(r[0],r[1])]
        K2 = [(r[2] + (h/2)*K1[2]),(r[3] + (h/2)*K1[3]), der_vx(r[0] + (h/2)*K1[0], r[1] + (h/2)*K1[1]), der_vy(r[0] + (h/2)*K1[0], r[1] + (h/2)*K1[1])]
        K3 = [(r[2] + (h/2)*K2[2]),(r[3] + (h/2)*K2[3]), der_vx(r[0] + (h/2)*K2[0], r[1] + (h/2)*K2[1]), der_vy(r[0] + (h/2)*K2[0], r[1] + (h/2)*K2[1])]
        K4 = [(r[2] + h*K3[2]),(r[3] + h*K3[3]), der_vx(r[0] + h*K3[0], r[1] + h*K3[1]), der_vy(r[0] + h*K3[0], r[1] + h*K3[1])]
        r = [r[i] + (h/6)*(K1[i] +2*(K2[i] + K3[i]) + K4[i]) for i in range(4)]
        x_t.append(r[0])
        y_t.append(r[1])
        t_t.append(t) 

    # vector de direcció CM-sol

    r = np.array([x_t, y_t]) 
    dist = np.linalg.norm(r, axis=0)
    s = -r / dist
    s_3D = np.vstack([s, np.zeros(s.shape[1])])

    # temps en hores
    t_h = np.array(t_t)*365.256*24 

    return x_t, y_t, r, s_3D, t_h

x_t, y_t, r, s_3D, t_h = rk4(X0CM,Y0CM, VX0CM, VY0CM)
from orbita_terrasola import x_t as x_tT, y_t as y_tT, t_h as t_hT

#ara volem la posició de la terra

t_s = t_h*3600                          # temps en segons
w = np.sqrt(G*M/R_LLUNA**3)             # velocitat angular Terra-Lluna (rad/s)

# vector relatiu Lluna - Terra, en les unitats del CM
relx = d*np.cos(phi + w*t_s)
rely = d*np.sin(phi + w*t_s)

# Terra
x_tTL = np.array(x_t) - (M_LLUNA/M)*relx
y_tTL = np.array(y_t) - (M_LLUNA/M)*rely



if __name__ == "__main__": # per tal de que no s'executi quan es fa importació del mòdul

    x_cm, y_cm = np.array(x_t)/a, np.array(y_t)/a
    x_T, y_T = np.array(x_tT)/a, np.array(y_tT)/a
    r_cm = np.hypot(x_cm, y_cm)
    r_T = np.hypot(x_T, y_T)
    dies = t_h/24

    plt.figure(figsize=(8, 4.5))
    plt.plot(x_t, y_t, label="CM Terra-Lluna")

    plt.figure(figsize=(8, 4.5))
    plt.plot(x_tTL, y_tTL, label="Posició Terra")
    plt.show()

K = 2000       # factor d'exageració del zig-zag
x_exag = np.array(x_t) - K*(M_LLUNA/M)*relx
y_exag = np.array(y_t) - K*(M_LLUNA/M)*rely

plt.figure(figsize=(6, 6))
plt.plot(np.array(x_t)/a, np.array(y_t)/a, "k", lw=0.8, label="CM")
plt.plot(x_exag/a, y_exag/a, lw=0.5, label=f"Terra (zig-zag ×{K})")
plt.axis("equal"); plt.legend(); plt.show()




    
