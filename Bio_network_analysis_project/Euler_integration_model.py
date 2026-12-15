import numpy as np
import matplotlib.pyplot as plt 

#parameters
v = 1.0      # production rate
mu_m = np.log(2)/24.1   #degradation rate mRNA
mu_p = np.log(2)/22.2   # degradation rate protein
alpha_p = 1.0   #alpha
M0 = 0.0     # starting concentration (nM)

#time setup
T = 500      # how long to simulate (minutes)
dt = 0.1   # step size (minutes)
N = int(T / dt)
t = np.arange(N) * dt

M = np.zeros(N)
P = np.zeros(N)
M[0] = M0

for i in range (N - 1):
    M_rate = v - (mu_m * M[i])
    M[i + 1] = M[i] + (M_rate * dt)
    P_rate = (alpha_p * M[i]) - (mu_p * P[i])
    P[i + 1] = P[i] + (P_rate * dt)

M_exact = (v / mu_m) + (M0 - (v / mu_m)) * np.exp(-mu_m * t)


plt.plot(t, M, label="mRNA")
plt.plot(t, P, label = "Protein")
plt.plot(t, M_exact, "--", label="Exact")
plt.axhline(v/mu_m, color="grey", linestyle=":", label="steady state v/mu_m")
plt.xlabel("Time (min)")
plt.ylabel("Amount (a.u. )")
plt.legend()
plt.show()

