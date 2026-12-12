import numpy as np
import matplotlib.pyplot as plt

_show = plt.show
plt.show = lambda *a, **k: None
from antics_codis.ResolucioEDO_RK4 import a 
from antics_codis.trajectoria_sol_desde_terra import  x_t, y_t, t_h, s_zenit, u_Z, s_I, s_nord, s_est
from antics_codis.Coordenades_respecte_centre_de_la_terra import R_T
plt.show = _show
plt.close('all')

UA = 1.495978707e11
A=2 # area placa (canviar)
R_T_real = 6.371e6
P_s=3.828e26 #potencia emessa pel sol
P_teo=20**3

d= np.sqrt(x_t**2+y_t**2)*UA/a # per passar de unitats reduides a metres 
d_obs= np.sqrt(d**2+R_T_real**2-2*d*R_T_real*s_zenit)# passar R_T a metres


F=P_s/(4*np.pi*d_obs**2) #flux de radiació solar a una distancia d (hem de ficar la distancia del nostre punt al sol en funció del temps, en unitats del SI, no GM=1)

# angle zenital = angle respecte la normal a la superficie de la terra
# ens volem quedar amb la component perpendicular del feix a la placa
# per lo petita que es la placa, podem considerar que nomès arriben els raigs en una direccio, que sera exactament la del vector que uneix el nostre punt amb el sol


beta = np.linspace(0, np.pi/2, 101) #vect de angles de prova
gamma=np.linspace(0, 2*np.pi, 201)

E_annual=[]
for b in beta:
    E_annual_gamma=[]
    for g in gamma:
        u_beta_gamma= np.array([np.sin(g)*np.sin(b), np.sin(b)*np.cos(g), np.cos(b)])
        s_beta_gamma = u_beta_gamma[0]*s_est + u_beta_gamma[1]*s_nord + u_beta_gamma[2]*s_zenit
        s_beta_gamma_util = np.where(s_zenit > 0, np.maximum(0.0, s_beta_gamma), 0.0)
        P=F*s_beta_gamma_util*A #potencia que arriba a la placa solar (np.maximum per evitar potencies negatives de nit)
        P_gen=(P/P_teo)*400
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