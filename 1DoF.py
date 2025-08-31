import numpy as np
import matplotlib.pyplot as plt

#       Parámetros del cohete con sus respectivas unidades 
m_seca = 2.2         # kg
m_fuel_total = 0.625 # kg
Cd = 0.75
diam = 0.086         # m
rho_air = 1.0        # kg/m^3
g = 9.78             # m/s^2
v_e = 960            # m/s
A = np.pi * (diam/2)**2

#       Flujo másico 
def mdot_fuel(t):
    return 5/16 if t <= 2 else 0

#       Configuración de decimales para imprimir 
DECIMALS_PRINT = 6
DECIMALS_LABEL = 3

#       Inicislización 
dt = 0.01
t_max = 200
N = int(t_max/dt)

t = np.zeros(N)
h = np.zeros(N)
v = np.zeros(N)
m = np.zeros(N)
m[0] = m_seca + m_fuel_total

F_thrust = np.zeros(N)
F_drag   = np.zeros(N)
F_weight = np.zeros(N)
a = np.zeros(N)

def sign_for_thrust(vi):
    return 1.0 if vi >= 0 else -1.0

#       Integración Euler 
for i in range(N-1):
    ti, hi, vi, mi = t[i], h[i], v[i], m[i]

    # Fuerzas con signo 
    #  peso siempre hacia abajo
    W_signed = -mi * g
    #  drag opuesto a V 
    D_signed = -0.5 * rho_air * Cd * A * vi * abs(vi)
    #  empuje con factor V/|V| 
    s = sign_for_thrust(vi)
    T_mag = mdot_fuel(ti) * v_e
    T_signed = s * T_mag

    # aceleración 
    ai = (T_signed + D_signed + W_signed) / mi

    # integración Euler
    h[i+1] = hi + vi*dt
    v[i+1] = vi + ai*dt
    m[i+1] = mi - mdot_fuel(ti)*dt
    t[i+1] = ti + dt

    # fuerzas y a(t)
    F_thrust[i] = T_signed
    F_drag[i]   = D_signed
    F_weight[i] = W_signed
    a[i] = ai

    # condición de suelo
    if h[i+1] < 0:
        h, v, m, t, a = h[:i+2], v[:i+2], m[:i+2], t[:i+2], a[:i+2]
        F_thrust, F_drag, F_weight = F_thrust[:i+2], F_drag[:i+2], F_weight[:i+2]
        break

#       Reportes
idx_meco = int(2/dt) if len(t) > int(2/dt) else len(t)-1
h_meco, v_meco = h[idx_meco], v[idx_meco]

idx_apogeo = int(np.argmax(h))
t_apogeo, h_apogeo = t[idx_apogeo], h[idx_apogeo]

print("===== REPORTES DEL VUELO =====")
print(f"Altura en M.E.C.O: {h_meco:.{DECIMALS_PRINT}f} m")
print(f"Velocidad en M.E.C.O: {v_meco:.{DECIMALS_PRINT}f} m/s")
print(f"Tiempo hasta apogeo: {t_apogeo:.{DECIMALS_PRINT}f} s")
print(f"Altura máxima: {h_apogeo:.{DECIMALS_PRINT}f} m")
print(f"Velocidad máxima: {np.max(v):.{DECIMALS_PRINT}f} m/s")
print(f"Aceleración máxima: {np.max(a):.{DECIMALS_PRINT}f} m/s²")

#     Gráficas 
plt.figure(figsize=(14,10))

# Altura
plt.subplot(2,2,1)
plt.plot(t, h, label="Altura (m)")
plt.scatter(t[idx_meco], h_meco, label=f"MECO ({h_meco:.{DECIMALS_LABEL}f} m)")
plt.scatter(t_apogeo, h_apogeo, label=f"Apogeo ({h_apogeo:.{DECIMALS_LABEL}f} m)")
plt.xlabel("Tiempo (s)"); plt.ylabel("Altura (m)")
plt.title("Altura vs Tiempo"); plt.grid(); plt.legend()

# Velocidad
plt.subplot(2,2,2)
plt.plot(t, v, label="Velocidad (m/s)")
plt.scatter(t[idx_meco], v_meco, label=f"v MECO ({v_meco:.{DECIMALS_LABEL}f} m/s)")
plt.xlabel("Tiempo (s)"); plt.ylabel("Velocidad (m/s)")
plt.title("Velocidad vs Tiempo"); plt.grid(); plt.legend()

# Aceleración
plt.subplot(2,2,3)
plt.plot(t, a, label="Aceleración (m/s²)")
plt.scatter(t[np.argmax(a)], np.max(a), label=f"a máx ({np.max(a):.{DECIMALS_LABEL}f})")
plt.xlabel("Tiempo (s)"); plt.ylabel("Aceleración (m/s²)")
plt.title("Aceleración vs Tiempo"); plt.grid(); plt.legend()

# Masa
plt.subplot(2,2,4)
plt.plot(t, m, label="Masa (kg)")
plt.axhline(m_seca, color="black", ls="--", label="Masa seca")
plt.xlabel("Tiempo (s)"); plt.ylabel("Masa (kg)")
plt.title("Masa vs Tiempo"); plt.grid(); plt.legend()

plt.tight_layout()
plt.show()

# Fuerzas 
plt.figure(figsize=(10,6))
plt.plot(t, F_thrust, label="Thrust (N)")
plt.plot(t, F_drag,   label="Drag (N)")     
plt.plot(t, F_weight, label="Peso (N)")     
plt.axhline(0, color='k', lw=0.8)
plt.xlabel("Tiempo (s)"); plt.ylabel("Fuerza (N)")
plt.title("Fuerzas vs Tiempo")
plt.grid(); plt.legend()
plt.show()
