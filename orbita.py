import matplotlib.pyplot as plt
import numpy as np

from Constants import a, h, e, R_LLUNA, L_UNIT, G, M, V_UNIT, M_TERRA, M_LLUNA, M_SOL

def der_vx(x,y):
    dervx = -x/((x**2+y**2)**(3/2))
    return dervx

def der_vy(x,y):
    dervy = -y/((x**2+y**2)**(3/2))
    return dervy

# MÈTODE DE RUNGE-KUTTA D'ORDRE 4 

def rk4(x0, y0, vx0, vy0):
    r = [x0, y0, vx0, vy0]
    x_t =[x0]
    y_t=[y0]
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

def rk2(X0, Y0, VX0, VY0):
    r = [X0, Y0, VX0, VY0]
    x_t =[X0]
    y_t=[Y0]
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


# ORBITA TERRA-SOL (sense lluna) RK4
x_0 = a*(1 - e)
v_y_0 = np.sqrt((1/a)*(1+e)/(1-e)) 
y_0 = 0
v_x_0 = 0

x_t4, y_t4, r4, s_3D4, t_h4 = rk4(x_0, y_0, v_x_0, v_y_0)

x_t2, y_t2, r2, s_3D2, t_h2 = rk4(x_0, y_0, v_x_0, v_y_0)

# ======================================================================
# 2. SOLUCIÓ ANALÍTICA SENSE LLUNA (Kepler)   
# ======================================================================
#per resoldre analíticament sense lluna

GM=1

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

t=t_h4/(365.256*24)
E=kepler(n*t,e)
theta=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2))
x=r_kepler(theta)*np.cos(theta)
y=r_kepler(theta)*np.sin(theta)
dies=t*365.256

# ======================================================================
# 3. ÒRBITA TERRA-LLUNA (centre de masses)  
# ======================================================================
#Ho farem calculant l'òrbita del centre de masses i després trobant com es mouen la terra i la lluna respecte aquest


#Lluna = Terra + moviment relatiu, passat a les mateixes unitats
phi = 0                                    # fase de la Lluna a t=0
d     = R_LLUNA / L_UNIT                   # posició relativa
v_rel = np.sqrt(G*M/R_LLUNA) / V_UNIT      # velocitat orbital relativa (perpendicular)

# Condicions inicials Lluna 
x_0L=x_0+d*np.cos(phi)
y_0L=y_0+d*np.sin(phi)
v_x_0L= v_x_0-v_rel*np.sin(phi)
v_y_0L=v_y_0+v_rel*np.cos(phi)


#cndicions incials CM

X0CM= (M_TERRA*x_0 + M_LLUNA*x_0L) / (M)
Y0CM = (M_TERRA*y_0 + M_LLUNA*y_0L) / (M)

VX0CM = (M_TERRA*v_x_0 + M_LLUNA*v_x_0L) / (M)
VY0CM = (M_TERRA*v_y_0 + M_LLUNA*v_y_0L) / (M)

x_CM, y_CM, rCM, s_3DCM, t_hCM = rk4(X0CM,Y0CM, VX0CM, VY0CM)

#ara volem la posició de la terra

t_s = t_hCM*3600                          # temps en segons
w = np.sqrt(G*M/R_LLUNA**3)             # velocitat angular Terra-Lluna (rad/s)

# vector relatiu Lluna - Terra, en les unitats del CM
relx = d*np.cos(phi + w*t_s)
rely = d*np.sin(phi + w*t_s)

# Terra
x_TL = np.array(x_CM) - (M_LLUNA/M)*relx
y_TL = np.array(y_CM) - (M_LLUNA/M)*rely

# ======================================================================
# 4. SOLUCIÓ ANALÍTICA AMB LLUNA (Kepler)   
# ======================================================================
#per resoldre analíticament AMB lluna

mu= 1 #paràmetre gravitatori

#CONDICIONS INICIALS
r0=np.sqrt(X0CM**2+Y0CM**2)
v02=VX0CM**2+VY0CM**2

eps=v02/2-mu/r0 #energia específica
L=X0CM*VY0CM-Y0CM*VX0CM #MOMENT ANGULAR ESPECÍFIC
b=-mu/(2*eps) #semieix major, a ja ho fem servir abans per això poso b

#vect excentricitat en coord cartesianes
ex=VY0CM*L/mu-X0CM/r0
ey=-VX0CM*L/mu-Y0CM/r0
e_ana=np.sqrt(ex**2+ey**2)
varpi=np.arctan2(ey,ex)

n=np.sqrt(mu/b**3)#moviment mitjà
 #anomalia excèntrica
E0=np.arctan2((X0CM*VX0CM+Y0CM*VY0CM)/np.sqrt(e_ana**2*mu*b),(1-r0/b)/e_ana)

#anomalia mitjana inicial
M0=E0-e_ana*np.sin(E0)

t=t_hCM*3600

#anomalia mitjana
mean=M0+n*t_hCM/(365.256*24)
E = mean.copy()
#resolem l'eq de keppler amb newton-raphson
for i in range(50):
    dE = (E - e_ana*np.sin(E) - mean)/(1 - e_ana*np.cos(E))
    E = E - dE
    if np.max(np.abs(dE)) < 1e-14:
        break

#coord del CM
XCM_ana = b*(np.cos(E)-e_ana)*np.cos(varpi) \
          - b*np.sqrt(1-e_ana**2)*np.sin(E)*np.sin(varpi)

YCM_ana = b*(np.cos(E)-e_ana)*np.sin(varpi) \
          + b*np.sqrt(1-e_ana**2)*np.sin(E)*np.cos(varpi)

w = np.sqrt(G*M/R_LLUNA**3)
#reconstrucció posició terra
relx = d*np.cos(phi+w*t)
rely = d*np.sin(phi+w*t)

x_T_ana = XCM_ana - (M_LLUNA/M)*relx
y_T_ana = YCM_ana - (M_LLUNA/M)*rely
#CM fa òrbita keppleriana (aproximació), tbe que la lluna orbita circularment i en un pla
#mateixes condicions que abans

# ======================================================================
# GRÀFIQUES (només s'executen si corres orbita.py directament)
# ======================================================================
if __name__ == "__main__": # per tal de que no s'executi quan es fa importació del mòdul
    # --- 1. Terra-Sol ---
    
    plt.figure(figsize=(8, 4.5))
    plt.plot(x_t4, y_t4, label= "Òrbita Terra-Sol", color='pink')
    plt.legend()
    plt.show()

    x_t2, y_t2, r2, s_3D2, t_h2 = rk2(x_0, y_0, v_x_0, v_y_0)
    plt.plot(x_t4, y_t4, label="RK4 sense lluna")
    plt.plot(x_t2, y_t2, "--", label="RK2 sense lluna")
    plt.legend()
    plt.show()

    # --- 2. Solució analítica 
    plt.figure(figsize=(8, 4.5))
    plt.plot(x, y, label="Solució analítica")
    plt.plot(0, 0, "o", color="gold", ms=9, label="Sol")
    plt.xlabel("x (unitats GM=1)"); plt.ylabel("y (unitats GM=1)")
    plt.title("Òrbita de la Terra (eixos amb escala diferent)")
    plt.legend(loc="center", fontsize=8)
    plt.show()

    # --- Comparació RK4 / RK2 / analítica 
    x4, y4= np.array(x_t4), np.array(y_t4)
    x2, y2= np.array(x_t2), np.array(y_t2)  
    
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
    x_cm, y_cm = np.array(x_CM)/a, np.array(y_CM)/a
    x_T, y_T = np.array(x_t4)/a, np.array(y_t4)/a
    r_cm = np.hypot(x_cm, y_cm)
    r_T = np.hypot(x_T, y_T)
    dies = t_hCM/24

    plt.figure(figsize=(8, 4.5))
    plt.plot(x_cm, y_cm, label="CM Terra-Lluna", color='orange')
    plt.legend()
    plt.show()

    plt.figure(figsize=(8, 4.5))
    plt.plot(x_TL, y_TL, label="Posició Terra", color='hotpink')
    plt.legend()
    plt.show()

    K = 2000       # factor d'exageració del zig-zag
    x_exag = np.array(x_CM) - K*(M_LLUNA/M)*relx
    y_exag = np.array(y_CM) - K*(M_LLUNA/M)*rely

    plt.figure(figsize=(8, 4.5))
    plt.plot(x_CM, y_CM, label='Posició centre de masses', color='pink')
    plt.plot(x_exag, y_exag, label="Posició Terra zigzag")
    plt.legend()
    plt.show()

  
    # Terra-Lluna analítica
    plt.figure(figsize=(10,8))
    plt.plot(x_T_ana, y_T_ana, label="Terra: solució analítica amb lluna")
    plt.scatter(0, 0, color="orange", s=100, label="Sol")
    plt.xlabel("X (unitats de longitud)")
    plt.ylabel("Y (unitats de longitud)")
    plt.title("Òrbita analítica de la Terra tenint en compte la Lluna")
    plt.axis("equal")
    plt.grid()
    plt.legend()
    plt.show()

    #errors
    t_dies = t_hCM/24

    # 1) Terra amb lluna: RK4 vs analítica (en UA, com els altres errors)
    dist_err = np.hypot(x_TL - x_T_ana, y_TL - y_T_ana) / a

    plt.figure(figsize=(8, 4.5))
    plt.semilogy(t_dies, dist_err + 1e-17)
    plt.xlabel("dies"); plt.ylabel("distància (UA)")
    plt.title("Terra amb lluna: |RK4 − analítica|")
    plt.show()


    # 2) Terra amb lluna vs sense lluna, totes dues amb RK4 (en km)
    dist_lluna = np.hypot(x_TL - np.array(x_t4), y_TL - np.array(y_t4)) * L_UNIT/1000

    plt.figure(figsize=(8, 4.5))
    plt.plot(t_dies, dist_lluna, color="hotpink")
    plt.xlabel("dies"); plt.ylabel("distància (km)")
    plt.title("Distància Terra amb lluna − sense lluna")
    plt.show()

    # Diferència de distància al Sol: Terra amb lluna − sense lluna (RK4)
    t_dies = t_hCM/24
    r_amb   = np.hypot(x_TL, y_TL)                        # Terra-Sol amb lluna
    r_sense = np.hypot(np.array(x_t4), np.array(y_t4))    # Terra-Sol sense lluna
    dr = (r_amb - r_sense) * L_UNIT/1000                  # en km

    plt.figure(figsize=(8, 4.5))
    plt.plot(t_dies, dr, color="purple")
    plt.xlabel("dies"); plt.ylabel("r amb lluna − r sense lluna (km)")
    plt.title("Diferència de la distància Terra-Sol")
    plt.savefig("dif_distancia_sol.png", dpi=150)
    plt.show()