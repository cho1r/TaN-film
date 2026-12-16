import numpy as np
import scipy as ss
from c import *
import matplotlib.pyplot as plt

################# CHAMBER QUALITIES
V = 1
At = 0.002027
As = 0.0065
S = 1
Fin = 1

# mag qualities
U = 500
Ii = 0.1

########## Give pressure in mTorr and use Pa(p) to convert


################
def Gamma(p):
    return p / np.sqrt(2 * np.pi * mN2 * kB * T)


class state:
    def __init__(self, params):

        self.a1 = S / V + kB * T * (2 * alfat * At + 2 * alfas * As + kw) / (
            2 * V * np.sqrt(2 * np.pi * mN2 * kB * T)
        )
        self.a2=kB






















##### eq analysis

ps=np.linspace(.001,100,100000)
targets=[]
subs=[]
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
plt.semilogx(ps*.01,targets,label="Target Concentrations")
plt.semilogx(ps*.01,subs,label="Substrate Concentrations")
plt.axvline(.01333,label="10 mTorr")
plt.xlabel("Pressure (mbar)")
plt.ylabel("% Coated")
plt.title("Poison % vs. N2 partial p")
plt.legend()
plt.show()