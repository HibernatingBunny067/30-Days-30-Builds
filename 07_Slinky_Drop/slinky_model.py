import numpy as np
import math
import matplotlib.pyplot as plt
import time
import pandas as pd
from pathlib import Path
from hand_calculation import t_c, IDEAL, SLINKY_A, MEASURED_T_C_A, OBSERVED_CLOSED_TURNS_A

#CONSTANTS: Slinky A, metal (Cross & Wheatland 2012, Tables I and II)
N = 86 # turns
M = 0.2155 # kg
L_collapsed = 0.058 # m, length with all turns touching
X_b = 1.26 #m, hanging length
g = 9.81 #m/s^2
K = 0.69 # N/m, fitted spring constant

#Ideal zero-length spring (the first version of the model), kept as a regression case
M_IDEAL = 0.25 # kg
X_B_IDEAL = 1.0 # m
K_IDEAL = M_IDEAL*g/(2*X_B_IDEAL)

class Slinky_Model:
    def __init__(self,M,K,X_b,N,L_collapsed=0.0,T=2,g=g):
        self.m = M/N
        self.N = N
        self.k = K*(N-1)
        self.g = g

        self.k_c = 2000*self.k #contact stifness
        self.c = 2*math.sqrt(self.k_c*self.m*0.5)#damping coefficient

        # tension spring: turns touch at gap d, and need a minimum tension f1 to open
        self.l = L_collapsed
        self.d = L_collapsed/(N-1) # gap between two touching turns
        self.n1 = math.sqrt((X_b - L_collapsed)*2*K/(M*g)) # stretched mass fraction, from X_b = l1 + (Mg/2K) n1^2
        if self.n1 > 1 + 1e-9:
            raise ValueError("this K, X_b and L_collapsed can't hang: the spring would need negative pre-tension")
        self.n1 = min(self.n1, 1.0)
        self.f1 = M*g*(1 - self.n1) # minimum tension: the weight below the stretched part

        self.dt = 0.2/math.sqrt(self.k_c/self.m) #based on verlet stability
        self.T = T #total Time

        #Initialize the state vector
        self.x_ = np.zeros(N,dtype=np.float64) 
        self.v_ = np.zeros(N,dtype=np.float64)
        self.a_ = np.full(N,self.g,dtype=np.float64)

        self.streches_ = np.zeros(N-1,dtype=np.float64)
        self.forces_ = np.zeros(N-1,dtype=np.float64)

        self._equillibrium()
    

    def _equillibrium(self):
        """
        Calculates the equillibrium position of the masses before being         released from the top
        """ 
        self.x_[0] = 0.0
        for i in range(1,self.N):
            weight = (self.N - i)*self.m*self.g # carried by the gap above mass i
            if weight > self.f1:
                gap = self.d + (weight - self.f1)/self.k # turns pulled apart
            else:
                gap = self.d - (self.f1 - weight)/self.k_c # turns stay closed, contact squeezed slightly
            self.x_[i] = self.x_[i-1] + gap

    def _acceleration(self,top_held):

        self.a_[:] = self.g

        self.streches_ = np.diff(self.x_)


        opening = self.streches_ - self.d # how far each gap is past "turns touching"

        self.forces_ = np.where(opening > 0,
                                self.f1 + self.k*opening,
                                self.f1 + self.k_c*opening + self.c*np.diff(self.v_))

        self.a_[0:self.N-2+1] += self.forces_[0:self.N-2+1] /self.m
        self.a_[1:self.N-1+1] -= self.forces_[0:self.N-2+1] /self.m

        if top_held:
            self.a_[0] = 0.0

    def _release(self,top_held=False,save_interval=1e-3):
        """
        Function to simulate the release of the discreet sklinky
        """

        N_total = int(round(self.T/self.dt))
        save_steps = max(1,int(round(save_interval/self.dt)))
        buffer_rows = N_total//save_steps


        self.data_ = np.zeros((buffer_rows+1,self.N,2),dtype=np.float64)
        self.times_ = np.zeros(buffer_rows+1)

        self.data_[0,:,0] = self.x_
        self.data_[0,:,1] = self.v_
        self.times_[0] = 0

        self._acceleration(top_held)

        for steps in range(1,N_total+1):

            self.v_ += 0.5*self.dt*self.a_
            self.x_ += self.dt*self.v_

            self._acceleration(top_held)

            self.v_ += 0.5*self.dt*self.a_

            if(steps%save_steps == 0):

                self.data_[steps//save_steps,:,0] = self.x_
                self.data_[steps//save_steps,:,1] = self.v_
                self.times_[steps//save_steps] = steps*self.dt






def make_slinky(n_masses, t_end, ideal=False):
    '''Slinky A (the default), or the ideal zero-length spring used as a regression case.'''
    if ideal:
        return Slinky_Model(M_IDEAL,K_IDEAL,X_B_IDEAL,n_masses,T=t_end)
    return Slinky_Model(M,K,X_b,n_masses,L_collapsed=L_collapsed,T=t_end)


def release_time(model, threshold=1e-4):
    '''First saved time at which the bottom mass has moved more than threshold (m).'''
    moved = model.data_[:,-1,0] - model.data_[0,-1,0] > threshold
    return model.times_[np.argmax(moved)] if moved.any() else np.nan


def spring_energy(model, gaps):
    '''Energy stored in every gap: f1*opening + k/2*opening^2, with k_c once the turns touch.'''
    opening = gaps - model.d
    stiffness = np.where(opening > 0, model.k, model.k_c)
    return np.sum(model.f1*opening + 0.5*stiffness*opening**2)


def energy(model, row):
    '''Total mechanical energy at a saved row: kinetic + spring/contact + gravity.'''
    x = model.data_[row,:,0]
    v = model.data_[row,:,1]
    kinetic = 0.5*model.m*np.sum(v**2)
    gravity = -model.m*model.g*np.sum(x)
    return kinetic + spring_energy(model, np.diff(x)) + gravity


def closed_turns(model, x):
    '''Turns touching their neighbour (n closed gaps join n + 1 turns).'''
    closed_gaps = int(np.sum(np.diff(x) <= model.d))
    return closed_gaps + 1 if closed_gaps else 0


def collapsing_turns(model, row):
    '''Gaps that have started to close (moved 1% of the way) but are not yet within 5% of touching.'''
    start = np.diff(model.data_[0,:,0])
    now = np.diff(model.data_[row,:,0])
    travel = start - model.d
    stretched = travel > 0
    started = now < start - 0.01*travel
    done = now < model.d + 0.05*travel
    return int(np.sum(stretched & started & ~done))


def run_checks(n_masses, t_end=0.32, save_interval=1e-4, ideal=False):
    '''Release one slinky and return every check as a dict (one CSV row).'''
    model = make_slinky(n_masses, t_end, ideal)
    target = IDEAL.t_c if ideal else t_c
    x_start = model.x_.copy()
    model._release(save_interval=save_interval)

    t = model.times_
    x = model.data_[:,:,0]
    v = model.data_[:,:,1]
    total_mass = model.m*model.N
    com = x.mean(axis=1)
    com_error = np.abs(com - (x_start.mean() + 0.5*model.g*t**2)).max()
    momentum_error = np.abs(model.m*v.sum(axis=1) - total_mass*model.g*t).max()

    t_release = release_time(model)
    row = np.argmax(t >= t_release)
    lost = energy(model,0) - energy(model,row)       # J, taken out by the contact dampers
    available = spring_energy(model, np.diff(x_start)) + total_mass*model.g*(com[row] - com[0])
    return dict(
        N=n_masses,
        dt_s=model.dt,
        hanging_length_m=x_start[-1],
        closed_turns=closed_turns(model, x_start),
        release_time_s=t_release,
        error_pct=100*(t_release/target - 1),
        collapsing_turns_mid_fall=collapsing_turns(model, np.argmax(t >= target/2)),
        energy_lost_pct=100*lost/available,
        worst_overlap_mm=1e3*max(0.0, (model.d - np.diff(x, axis=1)).max()),
        com_error_m=com_error,
        momentum_error_Ns=momentum_error,
    )


if __name__ == "__main__":

    here = Path(__file__).parent
    (here / "figures").mkdir(exist_ok=True)
    (here / "results").mkdir(exist_ok=True)

    # 1. hold test: top held for 0.5 s, nothing should move
    model = make_slinky(N, 0.5)
    x_start = model.x_.copy()
    model._release(top_held=True)
    hold = np.abs(model.data_[:,:,0] - x_start).max()
    print(f"Hold test (Slinky A, N = {N}): largest movement {hold:.1e} m  ->  {'PASS' if hold < 1e-6 else 'FAIL'}")

    # 2. regression: the ideal zero-length spring must still match its own hand calc
    ideal = run_checks(100, ideal=True)
    print(f"Ideal spring (N = 100): release {ideal['release_time_s']:.4f} s vs {IDEAL.t_c:.4f} s ({ideal['error_pct']:+.2f}%)")

    # 3. Slinky A, one mass per turn, against the paper
    real = run_checks(N)
    print(f"\nSlinky A, one mass per turn (N = {N})         model    hand calc   measured")
    print(f"  hanging length (m)                        {real['hanging_length_m']:7.3f}    {SLINKY_A.X_b:7.3f}    {1.26:7.2f}")
    print(f"  closed turns while hanging                {real['closed_turns']:7d}    {(1 - SLINKY_A.n1)*N:7.1f}    {OBSERVED_CLOSED_TURNS_A:7d}")
    print(f"  bottom starts moving (s)                  {real['release_time_s']:7.4f}    {t_c:7.4f}    {MEASURED_T_C_A:7.2f}")
    print(f"  turns collapsing at once, mid-fall        {real['collapsing_turns_mid_fall']:7d}    {'instant':>7}    {'~4 (fit)':>8}")
    print(f"  energy lost in collisions                 {real['energy_lost_pct']:6.1f}%")

    # 4. convergence study on Slinky A (more masses than turns: the continuum limit)
    print(f"\nTarget release time t_c = sqrt(M n1^3 / 3K) = {t_c:.4f} s")
    rows = []
    for n in np.arange(10,500,50):
        start = time.time()
        rows.append(run_checks(n))
        r = rows[-1]
        print(f"N = {n:>3}: release {r['release_time_s']:.4f} s ({r['error_pct']:+.2f}%), "
              f"overlap {r['worst_overlap_mm']:.3f} mm, COM error {r['com_error_m']:.0e} m  [{time.time() - start:.1f} s]")

    table = pd.DataFrame(rows)
    table.to_csv(here / "results" / "07_results_table.csv", index=False, float_format="%.6g")

    # 5. pass criteria
    checks = {
        "COM follows free fall (< 1e-9 m)": (table.com_error_m < 1e-9).all(),
        "momentum = M g t (< 1e-9 N s)": (table.momentum_error_Ns < 1e-9).all(),
        "ideal spring still within 1.5% of its hand calc": abs(ideal["error_pct"]) < 1.5,
        "release time within 2% of the hand calc at N = 86": abs(real["error_pct"]) < 2,
        "release time within 3% of the measured 0.27 s": abs(real["release_time_s"]/MEASURED_T_C_A - 1) < 0.03,
        "closed turns within 1 of the observed 10": abs(real["closed_turns"] - OBSERVED_CLOSED_TURNS_A) <= 1,
        "release time converged in N (last two within 0.1 points)": abs(table.error_pct.iloc[-1] - table.error_pct.iloc[-2]) < 0.1,
    }
    print()
    for name, ok in checks.items():
        print(f"{'PASS' if ok else 'FAIL'}  {name}")

    # 6. convergence plot
    fig, ax = plt.subplots(figsize=(6.5, 4))
    ax.loglog(table.N, table.error_pct, "o-", color="#257de0", lw=2, ms=7)
    ax.axvline(N, color="#666666", lw=1, ls=":")
    ax.text(N*1.04, table.error_pct.max(), f"one mass per turn\n(N = {N})", color="#666666", fontsize=9, va="top")
    for n, e in zip(table.N, table.error_pct):
        ax.annotate(f"{e:.2f}%", (n, e), textcoords="offset points", xytext=(5, 5), fontsize=8, color="#191919")
    ticks = [t for t in [0.25, 0.5, 1, 2, 4, 8] if table.error_pct.min()/1.5 <= t <= table.error_pct.max()*1.5]
    ax.set_xticks(table.N, [str(n) for n in table.N], fontsize=8)
    ax.set_yticks(ticks, [f"{t:g}" for t in ticks])
    ax.minorticks_off()
    ax.set_xlabel("Number of masses N")
    ax.set_ylabel("Release time error vs √(M n₁³/3K)  (%)")
    ax.set_title("Slinky A: the discrete model converges to the hand calc", loc="left")
    ax.grid(True, which="both", color="#e6e6e6", lw=0.8)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(here / "figures" / "07_convergence.png", dpi=200)
    print("\nWrote results/07_results_table.csv and figures/07_convergence.png")
