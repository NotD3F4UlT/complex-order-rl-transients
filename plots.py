import mpmath as mp
import numpy as np
import matplotlib.pyplot as plt
from operators import exp2, exp, t_exp

mp.mp.dps = 60
omega = mp.mpf(1)
alpha = mp.mpc("0.5", "1.0")
xs = np.logspace(-5, 0, 500)

causal = np.array([complex(exp2(omega, mp.mpf(str(x)), alpha)) for x in xs])
weyl = np.array([complex(exp(omega, mp.mpf(str(x)), alpha)) for x in xs])
transient = causal - weyl

plt.figure()
plt.semilogx(xs, causal.real, label="Causal RL: real part")
plt.semilogx(xs, weyl.real, label="Weyl: real part")
plt.xlabel("x")
plt.ylabel("Real part")
plt.title("Causal and infinite-domain operators near x=0")
plt.grid(True)
plt.legend()
plt.tight_layout()
plt.savefig("near_origin_real.png", dpi=200)

plt.figure()
plt.loglog(xs, np.abs(transient), label="|Causal - Weyl|")
plt.loglog(xs, np.abs(weyl), label="|Weyl|")
plt.xlabel("x")
plt.ylabel("Magnitude")
plt.title("Boundary transient magnitude")
plt.grid(True, which="both")
plt.legend()
plt.tight_layout()
plt.savefig("transient_magnitude.png", dpi=200)

print("Saved near_origin_real.png and transient_magnitude.png")
