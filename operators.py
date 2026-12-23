import mpmath as mp

mp.mp.dps = 50


def mpc(value):
    return (mp.mpc(value))


def exp(omega, x, alpha):
    omega = mp.mpf(omega)
    x = mp.mpf(x)
    alpha = mpc(alpha)

    if omega == 0:
        if alpha == 0:
            power = mp.mpf(1)
        elif mp.re(alpha) > 0:
            power = mp.mpf(0)
        else:
            raise ValueError("omega=0 is singular here")
    
    else:
        angle = mp.sign(omega) * mp.pi / 2
        power = mp.exp(alpha * (mp.log(abs(omega)) + 1j * angle))

    return (power * mp.exp(1j * omega * x))


def exp2(omega, x, alpha, tol=mp.mpf("1e-35"), max_terms=5000):
    
    omega = mp.mpf(omega)
    x = mp.mpf(x)
    alpha = mpc(alpha)
    if x <= 0:
        raise ValueError("x must be > 0")

    z = 1j * omega * x
    total = mp.mpc(0)
    z_power = mp.mpc(1)
    small_count = 0
    for k in range(max_terms):
        term = z_power * mp.rgamma(k + 1 - alpha)
        total += term

        if k > abs(z) + 20 and abs(term) <= tol * max(1, abs(total)):
            small_count += 1
            
            if small_count >= 4:
                break
        else:
            small_count=0

        z_power *= z
    else:
        raise RuntimeError(
            f"Series did not converge within "
            f"max_terms={max_terms}. "
            "Increase max_terms or precision."
        )

    return (x ** (-alpha) * total)


def exp2_quad(omega, x, alpha):
 
    omega = mp.mpf(omega)
    x = mp.mpf(x)
    alpha = mpc(alpha)

    if x <= 0:
        raise ValueError("x must be > 0")
    if not (0 < mp.re(alpha) < 1):
        raise ValueError("Check requires 0 < Re(alpha) < 1")

    gamma_factor = mp.gamma(1 - alpha)
    integral = mp.quad(
        lambda t: (x - t) ** (-alpha) * mp.exp(1j * omega * t),
        [0, x],
    )
    return (x ** (-alpha) / gamma_factor + 1j * omega * integral / gamma_factor)


def t_exp(omega, x, alpha):
   
    return (exp2(omega, x, alpha) - exp(omega, x, alpha))


def t_1(omega, x, alpha):
 
    omega = mp.mpf(omega)
    x = mp.mpf(x)
    alpha = mpc(alpha)
    return (x ** (-alpha) / mp.gamma(1 - alpha) - exp(omega, 0, alpha))


def wx(sigma, lam):
    raise NotImplementedError (
        "Confirm the exact wx formula before using this estimate."
    )


def rl_sin(omega, x, alpha):
    return (exp2(omega, x, alpha) - exp2(-omega, x, alpha)) / (2j)


def paired_rl_sin(omega, x, sigma, lam):
    alpha = mp.mpc(sigma, lam)
    alpha_conj = mp.conj(alpha)
    return (rl_sin(omega, x, alpha) + rl_sin(omega, x, alpha_conj)) / 2
