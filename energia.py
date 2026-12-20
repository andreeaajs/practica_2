import numpy as np
import matplotlib.pyplot as plt

# dades de l'òrbita i de la posició del Sol (orbita.py i posicio_sol.py)
from clima import T_REF, CSI_h, T_amb, NOCT, COEF_T
from orbita import a 
from posició_sol import x_t, y_t, t_h, s_zenit, u_Z, s_I, s_nord, s_est, R_T
from Constants import UA, R_T_real,A, P_s, P_teo


d= np.sqrt(x_t**2+y_t**2)*UA/a # per passar de unitats reduides a metres 
d_obs= np.sqrt(d**2+R_T_real**2-2*d*R_T_real*s_zenit)# passar R_T a metres


F=P_s/(4*np.pi*d_obs**2) #flux de radiació solar a una distancia d (hem de ficar la distancia del nostre punt al sol en funció del temps, en unitats del SI, no GM=1)

# angle zenital = angle respecte la normal a la superficie de la terra
# ens volem quedar amb la component perpendicular del feix a la placa
# per lo petita que es la placa, podem considerar que nomès arriben els raigs en una direccio, que sera exactament la del vector que uneix el nostre punt amb el sol

# PLACA HORITZONTAL

P_cel_clar=F*np.maximum(0.0, s_zenit)*A #potencia que arriba a la placa solar (np.maximum per evitar potencies negatives de nit)
P=P_cel_clar*CSI_h #potencia que arriba a la placa solar amb el clima (np.maximum per evitar potencies negatives de nit)
P_gen=(P/P_teo)*400

# Irradiància sobre el panell [W/m²]
G_panel = P / A

# Temperatura de la cèl·lula [°C]
T_cel = T_amb + ((NOCT-20)/800)*G_panel

# Factor de correcció per temperatura
factor_temp = 1 + COEF_T*(T_cel-T_REF)

# Potència final
P_gen = P_gen * factor_temp

P_gen = np.maximum(P_gen, 0)


n_dies = len(P_gen) // 24

E_horaria = P_gen[:n_dies*24] / 1000.0
E_diaria = P_gen[:n_dies * 24].reshape(n_dies, 24).sum(axis=1) / 1000.0

# OPTIMITZACIÓ NOMÉS DE LA INCLINACIÓ beta

def optimitza_beta(A):

    beta = np.linspace(-np.pi/2, np.pi/2, 101) #vect de angles de prova

    E_annual=[]
    for b in beta:
        u_beta = np.array([0, -np.sin(b), np.cos(b)])
        s_beta = u_beta[1]*s_nord + u_beta[2]*s_zenit
        s_beta_util = np.where(s_zenit > 0, np.maximum(0.0, s_beta), 0.0)
        P_cel_clar = F * s_beta_util * A  #potencia que arriba a la placa solar (np.maximum per evitar potencies negatives de nit)
        P = P_cel_clar * CSI_h
        n_dies = len(P) // 24
        E_diaria = P[:n_dies * 24].reshape(n_dies, 24).sum(axis=1) / 1000.0
        E_annual.append(np.sum(E_diaria))

        

    E_max=np.max(E_annual)
    for i in range(len(beta)):
        if E_annual[i] == E_max:
            beta_max=beta[i]

    print(beta_max)

    print(E_max)

    plt.figure(figsize=(8, 4.5))
    plt.plot(beta, E_annual, color='#2a78d6', lw=1.8)
    plt.xlabel('Inclinació de la placa respecte eix nord')
    plt.ylabel('Energia incident annual [kWh/dia]')
    plt.title(f'Energia solar anual sobre una placa horitzontal de {A:.0f} m²')
    plt.tick_params(direction='in')
    plt.show()

    return beta_max, E_max

# OPTIMITZACIÓ D'INCLINACIÓ beta I ORIENTACIÓ gamma

def optimitza_beta_gamma(A):
    beta = np.linspace(0, np.pi/2, 101) #vect de angles de prova
    gamma=np.linspace(0, 2*np.pi, 201)

    E_annual=[]
    for b in beta:
        E_annual_gamma=[]
        for g in gamma:
            u_beta_gamma= np.array([np.sin(g)*np.sin(b), np.sin(b)*np.cos(g), np.cos(b)])
            s_beta_gamma = u_beta_gamma[0]*s_est + u_beta_gamma[1]*s_nord + u_beta_gamma[2]*s_zenit
            s_beta_gamma_util = np.where(s_zenit > 0, np.maximum(0.0, s_beta_gamma), 0.0)
            P_cel_clar = F * s_beta_gamma_util * A
            # Aplicar CSI mensual
            P = P_cel_clar * CSI_h
            # Potència elèctrica generada
            P_gen = (P/P_teo)*400
            n_dies = len(P_gen) // 24
            E_diaria = P_gen[:n_dies * 24].reshape(n_dies, 24).sum(axis=1) / 1000.0
            E_annual_gamma.append(np.sum(E_diaria))
        E_annual.append(E_annual_gamma)
            

    E_max=np.max(E_annual)
    for i in range(len(beta)):
        for j in range(len(gamma)):
            if E_annual[i][j] == E_max:
                beta_max=beta[i]
                gamma_max=gamma[j]

    print(beta_max)
    print(gamma_max)
    print(E_max)



    plt.figure(figsize=(8, 4.5))
    plt.plot(beta, E_annual, color='#2a78d6', lw=1.8)
    plt.xlabel('Inclinació de la placa respecte eix nord')
    plt.ylabel('Energia incident annual [kWh/dia]')
    plt.title(f'Energia solar anual sobre una placa horitzontal de {A:.0f} m²')
    plt.tick_params(direction='in')
    plt.show()



    fig = plt.figure()
    ax = fig.add_subplot(111, projection='3d')
    X,Y = np.meshgrid(beta, gamma)
    Z=np.array(E_annual).T
    ax.plot_surface(X, Y, Z, cmap='viridis')
    ax.set_xlabel('X')
    ax.set_ylabel('Y')
    ax.set_zlabel('Z')
    plt.show()

    return beta_max, gamma_max, E_max


# PLACA MÒBIL (2 eixos: la normal sempre apunta al Sol) 
cos_mobil = np.where(s_zenit > 0, 1.0, 0.0)   # incidència perpendicular tot el dia
P_mobil = F * cos_mobil * A * CSI_h
P_gen_mobil = (P_mobil / P_teo) * 400
T_cel_mobil = T_amb + ((NOCT - 20) / 800) * (P_mobil / A)
P_gen_mobil = P_gen_mobil * (1 + COEF_T * (T_cel_mobil - T_REF))
P_gen_mobil = np.maximum(P_gen_mobil, 0)

E_horaria_mobil = P_gen_mobil / 1000.0    # kWh/h per placa

# GRAFICS
if __name__ == "__main__":
    # Només s'executa si corres energia.py directament (consum.py no el dispara)
    plt.figure(figsize=(8, 4.5))
    plt.plot(np.arange(n_dies), E_diaria, color='#2a78d6', lw=1.8)
    plt.xlabel('Dia des del periheli')
    plt.ylabel('Energia incident diària [kWh/dia]')
    plt.title(f'Energia solar diària sobre una placa horitzontal de {A:.0f} m²')
    plt.tick_params(direction='in')
    plt.show()

    optimitza_beta(A)
    optimitza_beta_gamma(A)