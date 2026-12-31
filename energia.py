import numpy as np
import matplotlib.pyplot as plt

from clima import T_REF, CSI_h, T_amb, NOCT, COEF_T, tau_feix, tau_difusa, ALBEDO
from orbita import a 
from posició_sol import x_t, y_t, t_h, s_zenit, u_Z, s_I, s_nord, s_est, R_T
from Constants import UA, R_T_real,A, P_s, P_teo
from ombres import sol_visible, SVF


# calculem la distancia del sol a la terra i a la placa en metres

d= np.sqrt(x_t**2+y_t**2)*UA/a 
d_obs= np.sqrt(d**2+R_T_real**2-2*d*R_T_real*s_zenit)



# flux solar si no hi ha atmosfera a la distancia placa-sol (W/m²)

F=P_s/(4*np.pi*d_obs**2) 




# definim la funció que calcula la potencia cada hora, tenint en compte:
    # la llum directa que ve en linia recta del sol
    # la llum difusa que ve de tot el cel
    # la llum reflectida pel terra (albedo)

def potencia(cos_inc, cos_beta):
    mu=np.maximum(s_zenit, 0.0) # altura del sol posada a 0 de nit
    directa=F*tau_feix*np.where(sol_visible,np.maximum(cos_inc,0.0),0.0)    # llum directa (val 0 de nit, amb el Sol tapat per l'horitzó o darrere la placa)
    difusa=F*tau_difusa*mu*(1+cos_beta)/2*SVF    
    reflectida=F*(tau_feix+tau_difusa)*mu*ALBEDO*(1-cos_beta)/2
    G=CSI_h*(directa+difusa+reflectida) # les 3 llums amb el factor dels nuvols
    T_cel=T_amb+(NOCT-20)/800*G # temperatura de la cèl·lula 
    P=G*A/P_teo*400*(1+COEF_T*(T_cel-T_REF))
    return np.maximum(P,0.0)




# calculem la potencia generada per una placa horitzontal (beta=0) cada hora

P_gen=potencia(s_zenit,1.0)



# calculem quants dies complets hi ha a la simulació 

n_dies=len(P_gen)//24


E_horaria=P_gen[:n_dies*24]/1000.0 # kW/h
E_diaria=P_gen[:n_dies*24].reshape(n_dies,24).sum(axis=1)/1000.0 # kW/h





# OPTIMITZACIÓ DE L'INCLINACIÓ BETA (gamma=0, cap al sud)

def optimitza_beta(A, grafica=True):

    beta=np.linspace(-np.pi/2,np.pi/2,101)

    E_annual=[]
    
    for b in beta:
        u_beta=np.array([0,-np.sin(b),np.cos(b)])
        s_beta=u_beta[1]*s_nord+u_beta[2]*s_zenit
        P=potencia(s_beta,np.cos(b))
        n_dies=len(P)//24
        E_diaria=P[:n_dies*24].reshape(n_dies,24).sum(axis=1)/1000.0
        E_annual.append(np.sum(E_diaria))


    E_max=np.max(E_annual)
    for i in range(len(beta)):
        if E_annual[i] == E_max:
            beta_max=beta[i]

    if grafica:
        print(beta_max)
        print(E_max)

        plt.figure(figsize=(8, 4.5))
        plt.plot(np.degrees(beta), E_annual, color='#2a78d6', lw=1.8)
        plt.xlabel('Inclinació cap al sud [°]')
        plt.ylabel('Energia elèctrica anual [kWh/any]')
        plt.title('Producció anual segons la inclinació (placa de 400 W)')
        plt.tick_params(direction='in')
        plt.show()

    return beta_max, E_max

# PLACA FIXA AMB INCLINACIÓ ÒPTIMA 
b_opt, _ = optimitza_beta(A, grafica=False)
s_opt = -np.sin(b_opt)*s_nord + np.cos(b_opt)*s_zenit
E_horaria_opt = potencia(s_opt, np.cos(b_opt))[:n_dies*24] / 1000.0
E_diaria_opt = E_horaria_opt.reshape(n_dies, 24).sum(axis=1)



# OPTIMITZACIÓ D'INCLINACIÓ BETA I ORIENTACIÓ GAMMA

def optimitza_beta_gamma(A):
    beta = np.linspace(0, np.pi/2, 101) #vect de angles de prova
    gamma=np.linspace(0, 2*np.pi, 201)

    E_annual=[]
    for b in beta:
        E_annual_gamma=[]
        for g in gamma:
            u_beta_gamma= np.array([np.sin(g)*np.sin(b), np.sin(b)*np.cos(g), np.cos(b)])
            s_beta_gamma = u_beta_gamma[0]*s_est + u_beta_gamma[1]*s_nord + u_beta_gamma[2]*s_zenit
            P_gen = potencia(s_beta_gamma, np.cos(b))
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
    cf = plt.contourf(np.degrees(gamma), np.degrees(beta), E_annual, levels=30, cmap='viridis')
    plt.colorbar(cf, label='Energia elèctrica anual [kWh/any]')
    plt.plot(np.degrees(gamma_max), np.degrees(beta_max), 'r*', ms=12, label='Òptim')
    plt.xlabel('Azimut [°] (180° = sud)')
    plt.ylabel('Inclinació [°]')
    plt.title('Producció anual segons l’orientació')
    plt.legend()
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


# PLACA MÒBIL 

P_gen_mobil=potencia(1.0,np.maximum(s_zenit,0.0))

E_horaria_mobil=P_gen_mobil[:n_dies*24]/1000.0


# GRAFICS
if __name__ == "__main__":
    # Només s'executa si corres energia.py directament (consum.py no el dispara)
    plt.figure(figsize=(8, 4.5))
    plt.plot(np.arange(n_dies), E_diaria, color='#2a78d6', lw=1.8)
    plt.xlabel('Dia des del periheli')
    plt.ylabel('Energia elèctrica diària [kWh/dia]')
    plt.title('Producció diària d’una placa horitzontal de 400 W')
    plt.tick_params(direction='in')
    plt.show()

    optimitza_beta(A)
    optimitza_beta_gamma(A)

    