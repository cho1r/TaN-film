import numpy as np
import scipy as ss
from c import *
import matplotlib.pyplot as plt

################# CHAMBER QUALITIES
V = .02
At = 0.002027
As = 0.0065
S = .02
Fin = 4.4e18

# mag qualities
U = 500
Ii = 0.1

########## Give pressure in mTorr and use Pa(p) to convert


################
def Gamma(p):
    return p / np.sqrt(2 * np.pi * mN2 * kB * T)


class state:
    def __init__(self, initial=[0, 0, 0]):
        self.y = np.array(initial)

        K = np.sqrt(2 * np.pi * mN2 * kB * T)

        # Pressure coefficients
        self.a1 = S / V + kB * T * (2 * alfat * At + 2 * alfas * As + kw) / (2 * V * K)
        self.a2 = kB * T * alfat * At / (V * K)
        self.a3 = kB * T * alfas * As / (V * K)

        # Target coefficients
        self.b1 = 2 * alfat / (nt * K)
        self.b2 = Ii * YN / (e * nt * At)

        # Substrate coefficients
        self.c1 = 2 * alfas / (ns * K)
        self.c2 = fs * Ii * YN / (e * ns * As)
        self.c3 = fs * Ii * Ym / (e * ns * As)
        self.c4 = fs * Ii * (Ym - Yc - YN) / (e * ns * As)

        # Source term
        self.q = kB * T * Fin / V

    def step(self, dt):
        p, Ct, Cs = self.y
        dp = -self.a1 * p + self.a2 * p * Ct + self.a3 * p * Cs + self.q
        dCt = self.b1 * p - (self.b1 * p + self.b2) * Ct
        dCs = self.c1 * p + self.c2 * Ct  +(self.c4 * Ct - self.c1 * p - self.c3) * Cs
        self.y = self.y + dt * np.array([dp, dCt, dCs])




dt = 1e-5;tf=15
chamber = state()
ts = []
states = []

states.append(chamber.y.copy()), ts.append(0)

for k in range(int(tf/dt)):
    chamber.step(dt)
    if k==int((tf/dt)//2):

        chamber.q=0
    states.append(chamber.y.copy()), ts.append((k+1)*dt)

states = np.array(states)

fig, ax = plt.subplots(3, 1, sharex=True, figsize=(8, 7))

ax[0].plot(ts, states[:, 0], color="blue")
ax[0].set_ylabel("Pressure [Pa]")

ax[1].plot(ts, states[:, 1], color="red")
ax[1].set_ylabel("Tgt coverage")

ax[2].plot(ts, states[:, 2], color="green")
ax[2].set_ylabel("Sub coverage")
ax[2].set_xlabel("Time [s]")

for a in ax:
    a.grid(alpha=0.3)

plt.tight_layout()
plt.savefig('time.png',dpi=300)
# plt.show()
plt.clf()













##### eq analysis

ps = np.linspace(0.001, 100, 100000)
targets = []
subs = []
for k in ps:

    G = Gamma(Pa(k))
    Cteq = 2 * alfat * G / (2 * alfat * G + Ii * Yc / e / At)

    DN = fs * Ii / e * YN * Cteq
    Dc = fs * Ii / e * Yc * Cteq
    Dm = fs * Ii / e * Ym * (1 - Cteq)

    Cseq = (DN + 2 * alfas * G * As) / (Dm + Dc + DN + 2 * alfas * G * As)
    targets.append(Cteq)
    subs.append(Cseq)

    # print(f"TARGET EQ: {Cteq:.4f}")
    # print(f"SUB EQ: {Cseq:.4f}")


# plt.semilogx(ps/.133322,targets,label="Target Concentrations")
# plt.semilogx(ps/.133322,subs,label="Substrate Concentrations")
plt.semilogx(ps * 0.01, targets, label="Target Concentrations")
plt.semilogx(ps * 0.01, subs, label="Substrate Concentrations")
plt.axvline(0.01333, label="10 mTorr")
plt.xlabel("Pressure (mbar)")
plt.ylabel("% Coated")
plt.title("Poison % vs. N2 partial p")
plt.legend()
plt.savefig('steadyAnalysis.png',dpi=300)