import matplotlib.pyplot as plt
import numpy as np

# PARÀMETRES DE L'ÒRBITA DE LA TERRA
a= (2*np.pi)**(-2/3) # semieix major de l'òrbita de la terra per GM=1
e = 0.01671123 # excentricitat de l'òrbita de la terra
h = 365.256 * 24 # hores en un any sideral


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

h = 1/(365.256 * 24)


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

if __name__ == "__main__": # per tal de que no s'executi quan es fa importació del mòdul
    plt.figure(figsize=(8, 4.5))
    plt.plot(x_t, y_t)
    plt.show()

    x_t2, y_t2, r2, s_3D2, t_h2 = rk2()
    plt.plot(x_t, y_t, label="RK4")
    plt.plot(x_t2, y_t2, "--", label="RK2")
    plt.legend()
    plt.show()

# TERRA - LLUNA
'''
ml = 1
M = 3
mt = 2

def der_vx_t(x_t,y_t,x_l,y_l):
    dervx = -x_t/((x_t**2+y_t**2)**(3/2)) - (x_t - x_l)*((ml/M)(1/((x_t - x_l)**2 + (y_t - y_l)**2)**(3/2)))
    return dervx

def der_vy_t(x_t,y_t,x_l,y_l):
    dervy = -y/((x_t**2+y_t**2)**(3/2)) - (y_t - y_l)*((ml/M)(1/((x_t - x_l)**2 + (y_t - y_l)**2)**(3/2)))
    return dervy

def der_vx_l(x_t,y_t,x_l,y_l):
    dervx = -x_l/((x_l**2+y_l**2)**(3/2)) + (x_t - x_l)*((mt/M)(1/((x_t - x_l)**2 + (y_t - y_l)**2)**(3/2)))
    return dervx

def der_vy_l(x_t,y_t,x_l,y_l):
    dervy = -y_l/((x_l**2+y_l**2)**(3/2)) + (y_t - y_l)*((mt/M)(1/((x_t - x_l)**2 + (y_t - y_l)**2)**(3/2)))
    return dervy

#FALTA ACABAR I MODIFICAR A PARTIR D'AQUI!!!!!
'''