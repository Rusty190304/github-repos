import numpy as np
import matplotlib.pyplot as plt 

#parameters
v = 1.0      # production rate
k = 0.03      # degradation rate constant (per min)
M0 = 0.0     # starting concentration (nM)

#time setup
T = 200      # how long to simulate (minutes)
dt = 0.1   # step size (minutes)
N = int(T / dt)
t = np.arange(N) * dt

M = np.zeros(N)
M[0] = M0

for i in range (N - 1):
    rate = v - (k * M[i])
    M[i + 1] = M[i] + (rate * dt)

M_exact = (v / k) + (M0 - (v / k)) * np.exp(-k * t)

plt.plot(t, M, label="Euler")
plt.plot(t, M_exact, "--", label="Exact")
plt.axhline(v/k, color="grey", linestyle=":", label="steady state v/k")   # 5.
plt.xlabel("Time (min)")
plt.ylabel("M")
plt.legend()
plt.show()

