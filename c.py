"""coefficients used in main"""

kB = 1.380649e-23
e = 1.602176634e-19
mN2 = 4.652e-26
NA = 6.02214e23
TaM = 180.948
NM = 14.007

alfat = 0.33
alfas = 0.9
nt = 5e18
ns = 5e18  # areal site density in m-2
Ym = 0.61  # yield per incident ion. taken from 500 V sputtering data
Yc = 0.49
YN = 0.49
T = 300  # K


#### assumption variables

fs = 0.3
kw = 0.5

Pa = lambda x: 0.133322 * x
