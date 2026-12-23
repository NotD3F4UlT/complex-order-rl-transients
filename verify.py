import mpmath as mp
from operators import (
    exp2, exp2_quad, t_exp, exp,
    t_1, rl_sin, paired_rl_sin,
)

mp.mp.dps = 50
W = mp.mpf(1)


def fmt(z, digits=8):
    return mp.nstr(z, digits)


def test_series_vs_quad():
    print("\nTEST 1 — Series vs direct quadrature")
    print("sigma  lambda   x       absolute error")
    for lam in (-1, 0, 1):
        for x in (mp.mpf("0.01"), mp.mpf("0.5"), mp.mpf("5.0")):
            alpha = mp.mpc("0.5", lam)
            err = abs(exp2(W, x, alpha) - exp2_quad(W, x, alpha))
            print(f"0.5    {lam:>+2}      {str(x):>5}    {fmt(err, 12)}")


def test_collapse():
    print("\nTEST 2 — Integer-order collapse")
    print("alpha   x       |causal - Weyl|")
    for sigma in (0, mp.mpf("0.5"), mp.mpf("0.9999"), 1, 2):
        for x in (1, 3):
            err = abs(t_exp(W, x, mp.mpc(sigma, 0)))
            print(f"{str(sigma):>6}  {x:<5}   {fmt(err, 12)}")


def test_near_origin():
    print("\nTEST 3 — Near-origin leading-term comparison")
    print("lambda   x        relative error")
    sigma = mp.mpf("0.5")
    for lam in (-1, 0, mp.mpf("0.5"), 1, 2):
        alpha = mp.mpc(sigma, lam)
        for x in (mp.mpf("1e-4"), mp.mpf("1e-3"),
                  mp.mpf("1e-2"), mp.mpf("1e-1")):
            exact = t_exp(W, x, alpha)
            leading = t_1(W, x, alpha)
            rel = abs(exact - leading) / max(abs(exact), mp.mpf("1e-80"))
            print(f"{str(lam):>5}  {mp.nstr(x, 3):>7}    {fmt(rel, 10)}")


def test_frequency_scaling():
    print("\nTEST 4 — Frequency scaling spot-check")
    alpha = mp.mpc("0.5", "0.75")
    x = mp.mpf("0.4")
    a = exp2(1, x, alpha)
    b = exp2(5, x / 5, alpha)
    print("same omega*x, different x: values need not be equal because x**(-alpha)")
    print("omega=1, x=0.4:", fmt(a, 14))
    print("omega=5, x=0.08:", fmt(b, 14))


def test_conjugate_pairing():
    print("\nTEST 5 — Conjugate pairing")
    print("x       |Im(paired)|       |Im(single)|")
    for x in (mp.mpf("0.01"), mp.mpf("0.1"), 1, 3):
        single = rl_sin(1, x, mp.mpc("0.5", 1))
        paired = paired_rl_sin(1, x, mp.mpf("0.5"), 1)
        print(f"{str(x):>5}   {fmt(abs(mp.im(paired)), 10):>14}   "
              f"{fmt(abs(mp.im(single)), 10):>14}")


if __name__ == "__main__":
    test_series_vs_quad()
    test_collapse()
    test_near_origin()
    test_frequency_scaling()
    test_conjugate_pairing()
    print("\nFinished. Inspect errors and convergence before drawing conclusions.")
