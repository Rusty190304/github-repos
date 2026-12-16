import numpy as np
import matplotlib.pyplot as plt 

#parameters
v = 1.0      # production rate
mu_m = np.log(2)/24.1   #degradation rate mRNA
mu_p = np.log(2)/22.2   # degradation rate protein
alpha_p = 1.0
alpha_m = 1.0
M0 = 0.0     # starting concentration (nM)
repression_threshold = 100
hill_coeff = 5
#time setup
Total_time = 1000      # how long to simulate (minutes)
dt = 0.1   # step size (minutes)
N_steps = int(Total_time / dt)
t = np.arange(N_steps) * dt
tau = 18.5
delay_steps = int(round(tau / dt))
mRNA = np.zeros(N_steps)
Protein = np.zeros(N_steps)
mRNA[0] = M0

for i in range (N_steps - 1):
    Protein_delayed = Protein[i - delay_steps] if i >= delay_steps else 0.0
    mRNA_rate = (alpha_m/(1+(Protein_delayed/repression_threshold)**hill_coeff)) - (mu_m * mRNA[i])
    mRNA[i + 1] = mRNA[i] + (mRNA_rate * dt)
    Protein_rate = (alpha_p * mRNA[i]) - (mu_p * Protein[i])
    Protein[i + 1] = Protein[i] + (Protein_rate * dt)




plt.plot(t, mRNA/mRNA.max(), label="mRNA")
plt.plot(t, Protein/Protein.max(), label = "Protein")
plt.xlabel("Time (min)")
plt.ylabel("Normalised Amount (a.u. )")
plt.legend()
plt.show()

