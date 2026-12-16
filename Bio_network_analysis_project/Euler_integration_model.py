import numpy as np
import matplotlib.pyplot as plt 

#parameters
mu_m = np.log(2)/24.1   #decay rate mRNA - half-life of 24.1 min (Hirata et al., 2002) 
mu_p = np.log(2)/22.2   #decay rate of Protein - half-life of 22.2 min (Hirata et al., 2002)
alpha_p = 1.0 #translation rate - equivalent to (Monk, 2003) rescaling
alpha_m = 1.0 #transcription rate - equivalent to (Monk, 2003) rescaling
repression_threshold = 100 # P0 (Monk, 2003)
hill_coeff = 5 #n (Monk, 2003)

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
t2, mRNA2, Protein2 = simulate(tau = 18.5, dt = 0.1, Total_time = 1000) #tau = 18.5 min (Monk, 2003)
t3, mRNA3, Protein3 = simulate(tau = 18.5, dt = 0.05, Total_time = 1000) #tau = 18.5 min (Monk, 2003)

#Graph 1 = comparing proteins without delay
plt.figure()
plt.plot(t1, mRNA1/mRNA1.max(), label="mRNA")
plt.plot(t1, Protein1/Protein1.max(), label = "Protein")
plt.ylabel("Normalised amount")
plt.title("Comparing mRNA and protein levels without a delay")
plt.xlabel("Time (min)")
plt.legend()

#Graph 2 = comparing proteins with and without delay
plt.figure()
plt.plot(t1, Protein1, label = "No delay")
plt.plot(t2, Protein2, label = "With delay")
plt.title("Comparing protein levels with and without a delay")
plt.ylabel("Hes1 protein (a.u. )")
plt.xlabel("Time (min)")
plt.legend()


#Graph 3 = comparing protein and mRNA levels with a delay
plt.figure()
plt.plot(t2, mRNA2/mRNA2.max(), label="mRNA")
plt.plot(t2, Protein2/Protein2.max(), label = "Protein")
plt.ylabel("Normalised amount")
plt.title("Comparing mRNA and protein levels with a delay")
plt.xlabel("Time (min)")
plt.legend()

#Graph 4 = comparing protein levels with dt=0.1 and 0.05
plt.figure()
plt.plot(t2, Protein2, label = "dt = 0.1 min")
plt.plot(t3, Protein3, ("--"), label = "dt = 0.05 min")
plt.title("Comparing protein levels with dt=0.1 and 0.05")
plt.ylabel("Hes1 protein (a.u. )")
plt.xlabel("Time (min)")
plt.legend()
plt.show()