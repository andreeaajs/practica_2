import matplotlib.pyplot as plt
import numpy as np

from Constants import a, h, e, R_LLUNA, L_UNIT, G, M, V_UNIT, M_TERRA, M_LLUNA

# ======================================================================
# 1. ÒRBITA TERRA-SOL (RK4 i RK2)   
# ======================================================================

def der_vx(x,y):
    dervx = -x/((x**2+y**2)**(3/2))
    return dervx

def der_vy(x,y):
    dervy = -y/((x**2+y**2)**(3/2))
    return dervy

x_0 = a*(1 - e)
v_y_0 = np.sqrt((1/a)*(1+e)/(1-e)) 
y_0 = 0
v_x_0 = 0

# MÈTODE DE RUNGE-KUTTA D'ORDRE 4 PER RESOLDRE L'EDO DE L'ÒRBITA DE LA TERRA

def rk4():
    r = [x_0, y_0, v_x_0, v_y_0]
    x_t =[x_0]
    y_t=[y_0]
    t_t = [0]

    t = 0 

    #[fx,fy,fvx,fvy]
    while t < 1:
        t = t + h
        K1 = [r[2], r[3], der_vx(r[0],r[1]), der_vy(r[0],r[1])]
        K2 = [(r[2] + (h/2)*K1[2]),(r[3] + (h/2)*K1[3]), der_vx(r[0] + (h/2)*K1[0], r[1] + (h/2)*K1[1]), der_vy(r[0] + (h/2)*K1[0], r[1] + (h/2)*K1[1])]
        K3 = [(r[2] + (h/2)*K2[2]),(r[3] + (h/2)*K2[3]), der_vx(r[0] + (h/2)*K2[0], r[1] + (h/2)*K2[1]), der_vy(r[0] + (h/2)*K2[0], r[1] + (h/2)*K2[1])]
        K4 = [(r[2] + h*K3[2]),(r[3] + h*K3[3]), der_vx(r[0] + h*K3[0], r[1] + h*K3[1]), der_vy(r[0] + h*K3[0], r[1] + h*K3[1])]
        r = [r[i] + (h/6)*(K1[i] +2*(K2[i] + K3[i]) + K4[i]) for i in range(4)]
        x_t.append(r[0])
        y_t.append(r[1])
        t_t.append(t) 

    # vector de direcció terra-sol

    r = np.array([x_t, y_t]) 
    dist = np.linalg.norm(r, axis=0)
    s = -r / dist
    s_3D = np.vstack([s, np.zeros(s.shape[1])])

    # temps en hores
    t_h = np.array(t_t)*365.256*24 

    return x_t, y_t, r, s_3D, t_h


# MÈTODE DE RUNGE-KUTTA D'ORDRE 2 PER RESOLDRE L'EDO DE L'ÒRBITA DE LA TERRA

def rk2():
    r = [x_0, y_0, v_x_0, v_y_0]
    x_t =[x_0]
    y_t=[y_0]
    t_t = [0]

    t = 0 

    #[fx,fy,fvx,fvy]
    while t < 1:
        t = t + h
        K1 = [r[2], r[3], der_vx(r[0],r[1]), der_vy(r[0],r[1])]
        K2 = [(r[2] + (h/2)*K1[2]), (r[3] + (h/2)*K1[3]), (der_vx(r[0] + (h/2)*K1[0], r[1] + (h/2)*K1[1])), (der_vy(r[0] + (h/2)*K1[0], r[1] + (h/2)*K1[1]))]
        r = [r[i] + h*K2[i] for i in range(4)]
        x_t.append(r[0])
        y_t.append(r[1])
        t_t.append(t)

    # vector de direcció terra-sol

    r = np.array([x_t, y_t])
    dist = np.linalg.norm(r, axis=0)
    s = -r / dist
    s_3D = np.vstack([s, np.zeros(s.shape[1])])

    # temps en hores
    t_h = np.array(t_t)*365.256*24

    return x_t, y_t, r, s_3D, t_h


# RESULTAT RK4
x_t, y_t, r, s_3D, t_h = rk4()

# ======================================================================
# 2. SOLUCIÓ ANALÍTICA (Kepler)   
# ======================================================================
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

def r_kepler(theta):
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
x=r_kepler(theta)*np.cos(theta)
y=r_kepler(theta)*np.sin(theta)
dies=t*36.256

# ======================================================================
# 3. ÒRBITA TERRA-LLUNA (centre de masses)  
# ======================================================================
#Ho farem calculant l'òrbita del centre de masses i després trobant com es mouen la terra i la lluna respecte aquest
#eq's a resoldre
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

def rk4_CM(x0, y0, vx0, vy0):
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

x_tCM, y_tCM, rCM, s_3DCM, t_hCM = rk4_CM(X0CM,Y0CM, VX0CM, VY0CM)
x_tT, y_tT, t_hT = x_t, y_t, t_h   # òrbita Terra-Sol (calculada a la secció 1)

#ara volem la posició de la terra

t_s = t_hCM*3600                          # temps en segons
w = np.sqrt(G*M/R_LLUNA**3)             # velocitat angular Terra-Lluna (rad/s)

# vector relatiu Lluna - Terra, en les unitats del CM
relx = d*np.cos(phi + w*t_s)
rely = d*np.sin(phi + w*t_s)

# Terra
x_tTL = np.array(x_tCM) - (M_LLUNA/M)*relx
y_tTL = np.array(y_tCM) - (M_LLUNA/M)*rely

# ======================================================================
# GRÀFIQUES (només s'executen si corres orbita.py directament)
# ======================================================================
if __name__ == "__main__": # per tal de que no s'executi quan es fa importació del mòdul
    # --- 1. Terra-Sol ---
    plt.figure(figsize=(8, 4.5))
    plt.plot(x_t, y_t)
    plt.show()

    x_t2, y_t2, r2, s_3D2, t_h2 = rk2()
    plt.plot(x_t, y_t, label="RK4")
    plt.plot(x_t2, y_t2, "--", label="RK2")
    plt.legend()
    plt.show()

    # --- 2. Solució analítica ---
    plt.figure(figsize=(8, 4.5))
    plt.plot(x, y, label="Solució analítica")
    plt.plot(0, 0, "o", color="gold", ms=9, label="Sol")
    plt.xlabel("x (unitats GM=1)"); plt.ylabel("y (unitats GM=1)")
    plt.title("Òrbita de la Terra (eixos amb escala diferent)")
    plt.legend(loc="center", fontsize=8)
    plt.show()

    # --- Comparació RK4 / RK2 / analítica   [abans: comparacio_metodes.py] ---
    x4, y4, r4, s_3D4, t_h4 = rk4()
    x2, y2,r2,s_3D2, t_h2 = rk2()
    x4, y4, x2, y2 = map(np.array, (x4, y4, x2, y2))

    assert len(x) == len (x4) == len(x2)

    err4 = np.hypot(x4-x, y4-y)/a
    err2 = np.hypot(x2-x, y2-y)/a
    print(f"error màxim RK4 = {err4.max():.2e} UA")
    print(f"error màxim RK2 = {err2.max():.2e} UA")

    # 1) òrbites, eixos NO iguals (figsize 8x4.5)
    plt.figure(figsize=(8, 4.5))
    plt.plot(x/a, y/a, "k", lw=4, alpha=.25, label="Analítica")
    plt.plot(x4/a, y4/a, label="RK4")
    plt.plot(x2/a, y2/a, "--", label="RK2")
    plt.plot(0, 0, "o", color="gold", ms=9, label="Sol")
    plt.xlabel("x (UA)"); plt.ylabel("y (UA)")
    plt.legend(loc="center", fontsize=8)
    plt.title("Òrbita de la Terra (eixos amb escala diferent)")
    plt.show()


    # 2) Error respecte l'analítica (escala logarítmica)
    plt.figure(figsize=(8, 4.5))
    plt.semilogy(dies, err4 + 1e-17, label="RK4")
    plt.semilogy(dies, err2 + 1e-17, label="RK2")
    plt.xlabel("dies"); plt.ylabel("|posició numèrica − analítica| (UA)")
    plt.title("Error dels mètodes numèrics")
    plt.legend()
    plt.show()

    # --- 3. Terra-Lluna ---
    x_cm, y_cm = np.array(x_tCM)/a, np.array(y_tCM)/a
    x_T, y_T = np.array(x_tT)/a, np.array(y_tT)/a
    r_cm = np.hypot(x_cm, y_cm)
    r_T = np.hypot(x_T, y_T)
    dies = t_hCM/24

    plt.figure(figsize=(8, 4.5))
    plt.plot(x_tCM, y_tCM, label="CM Terra-Lluna")

    plt.figure(figsize=(8, 4.5))
    plt.plot(x_tTL, y_tTL, label="Posició Terra")
    plt.show()

    K = 2000       # factor d'exageració del zig-zag
    x_exag = np.array(x_tCM) - K*(M_LLUNA/M)*relx
    y_exag = np.array(y_tCM) - K*(M_LLUNA/M)*rely

    plt.figure(figsize=(8, 4.5))
    plt.plot(x_tCM, y_tCM, label='Posició terra', color='pink')
    plt.plot(x_exag, y_exag, label="Posició Terra zigzag")
    plt.show()




    
