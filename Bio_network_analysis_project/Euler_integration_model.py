import numpy as np
import matplotlib.pyplot as plt 

#parameters

mu_m = np.log(2)/24.1   #degradation rate mRNA
mu_p = np.log(2)/22.2   # degradation rate protein
alpha_p = 1.0
alpha_m = 1.0
repression_threshold = 100
hill_coeff = 5

def simulate(tau, dt, Total_time):
    N_steps = int(Total_time / dt)
    delay_steps = int(round(tau / dt))
    t = np.arange(N_steps) * dt
    mRNA = np.zeros(N_steps)
    Protein = np.zeros(N_steps)

    for i in range (N_steps - 1):
        Protein_delayed = Protein[i - delay_steps] if i >= delay_steps else 0.0
        mRNA_rate = (alpha_m/(1+(Protein_delayed/repression_threshold)**hill_coeff)) - (mu_m * mRNA[i])
        mRNA[i + 1] = mRNA[i] + (mRNA_rate * dt)
        Protein_rate = (alpha_p * mRNA[i]) - (mu_p * Protein[i])
        Protein[i + 1] = Protein[i] + (Protein_rate * dt)
    return t, mRNA, Protein

t1, mRNA1, Protein1 = simulate(tau = 0, dt = 0.1, Total_time = 1000)
t2, mRNA2, Protein2 = simulate(tau = 18.5, dt = 0.1, Total_time = 1000)

plt.plot(t1, Protein1, label = "No delay")
plt.plot(t2, Protein2, label = "With delay")
plt.xlabel("Time (min)")
plt.ylabel("Hes1 protein (a.u. )")
plt.title("Protein levels with and without a delay")
plt.legend()
plt.show()

