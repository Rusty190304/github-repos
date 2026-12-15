import numpy as np
import matplotlib.pyplot as plt 

#parameters
v = 1.0      # production rate
mu_m = np.log(2)/24.1   #degradation rate mRNA
mu_p = np.log(2)/22.2   # degradation rate protein
alpha_p = 1.0
alpha_m = 1.0
M0 = 0.0     # starting concentration (nM)
P0 = 100
n = 5
#time setup
T = 500      # how long to simulate (minutes)
dt = 0.1   # step size (minutes)
N = int(T / dt)
t = np.arange(N) * dt
M = np.zeros(N)
P = np.zeros(N)
M[0] = M0

for i in range (N - 1):
    M_rate = (alpha_m/(1+(P[i]/P0)**n)) - (mu_m * M[i])
    M[i + 1] = M[i] + (M_rate * dt)
    P_rate = (alpha_p * M[i]) - (mu_p * P[i])
    P[i + 1] = P[i] + (P_rate * dt)




plt.plot(t, M/M.max(), label="mRNA")
plt.plot(t, P/P.max(), label = "Protein")
plt.xlabel("Time (min)")
plt.ylabel("Normalised Amount (a.u. )")
plt.legend()
plt.show()

