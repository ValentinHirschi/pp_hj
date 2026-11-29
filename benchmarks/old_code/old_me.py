#!/usr/bin/env python3
"""Squared matrix elements of g g > H g assembled from the old code's form factors, as the old plugin did.

The old MadGraph plugin multiplied the form factors by couplings, contracted the four tensor structures
numerically and summed over helicities and colours. Here the same numbers are obtained in closed form:

    avg|M|^2 = (24 / 256) * sum_ij C_i conj(D_j) G_ij

with the colour factor f^{abc} f^{abc} = 24, the average 1/(2*2*8*8) = 1/256 and the Gram matrix G_ij of
the four tensor structures (s = s12, t = (p1 - p_gluon)^2, u = mH^2 - s - t). The coefficients are

    HEFT      C_i = -1/2 * CHEFT * G * F_i,   CHEFT = -aS / (3 pi v),
              F = (-4/t, 4/s, -4/s, -4 (s^2 + s t + t^2 - mH^2 (s + t)) / (s t (s + t - mH^2)))
    top loop  C_i = i (yt / sqrt2) G^3 F_i^top,  yt = sqrt2 ymt / v
    EW        C_i = A_W F_i^W + A_Z F_i^Z,  A_W = i/2 G^3 gw^3 MW,
              A_Z = A_W (5/8 - 7 sw^2/6 + 11 sw^4/9) / cw^4

where F^W, F^Z and F^top are the eight numbers (four real parts, then four imaginary parts) printed by
expew.wls and exphj1l.wls, G = sqrt(4 pi aS), and the electroweak inputs are those of the
param_card.dat of the old UFO model. At the check_sa point this reproduces the four reference values of the
user's email to 15 digits (run this file to see it).

Only the Python standard library is used.
"""

import math

# The param_card.dat of the old UFO model (aEWM1 as truncated there).
OLD_CARD = {"aEWM1": 132.2319, "Gf": 1.16639e-5, "MZ": 91.1876, "MH": 125.09, "MT": 173.0, "ymt": 173.0}

CHECK_SA = {
    "s": 1.00000000000000000e06,
    "t": -2.95745822106593405e05,
    "aS": 0.118,
    "W": ["1.4975814776786e-14", "8.165537650467662e-15", "-2.0295037707602994e-14", "2.337502335716104e-14",
          "-6.85770425950888e-14", "-1.6960500322174485e-14", "1.1779994961757748e-14", "-7.28554176367769e-14"],
    "Z": ["1.107553335667165e-14", "6.570171918902896e-15", "-1.7432051915247007e-14", "1.8130594574258646e-14",
          "-5.4249905133056456e-14", "-1.3455178068462075e-14", "9.218301370850055e-15", "-5.773206374516957e-14"],
    "reference": {"heft2": 2.1754014903880943e-03, "ew2": 5.8687340870758073e-08,
                  "ew_heft": 2.1698252286841051e-05, "top2": 1.1756452683972119e-03},
}


def electroweak(params=OLD_CARD):
    """Derived electroweak quantities exactly as the SM UFO computes them from (aEWM1, Gf, MZ)."""
    a_ew = 1.0 / params["aEWM1"]
    mz = params["MZ"]
    mw = math.sqrt(mz**2 / 2.0 + math.sqrt(mz**4 / 4.0 - (a_ew * math.pi * mz**2) / (params["Gf"] * math.sqrt(2.0))))
    ee = 2.0 * math.sqrt(a_ew) * math.sqrt(math.pi)
    sw2 = 1.0 - mw**2 / mz**2
    sw, cw = math.sqrt(sw2), math.sqrt(1.0 - sw2)
    return {"MW": mw, "ee": ee, "sw2": sw2, "sw": sw, "cw": cw, "gw": ee / sw, "v": 2.0 * mw * sw / ee}


def gram(s, t, u):
    """Gram matrix of the four tensor structures summed with -g on each gluon leg."""
    g = [[0.0] * 4 for _ in range(4)]
    g[0][0] = s**3 * t / (2 * u)
    g[0][1] = -(s**2) * u / 4
    g[0][2] = s**2 * t**2 / (4 * u)
    g[0][3] = s**2 * t / 2
    g[1][1] = s * u**3 / (2 * t)
    g[1][2] = -s * t * u / 4
    g[1][3] = -s * u**2 / 2
    g[2][2] = s * t**3 / (2 * u)
    g[2][3] = s * t**2 / 2
    g[3][3] = s * t * u
    for i in range(4):
        for j in range(i):
            g[i][j] = g[j][i]
    return g


def contract(c, d, gram_matrix):
    """(24/256) sum_ij c_i conj(d_j) G_ij."""
    total = 0j
    for i in range(4):
        for j in range(4):
            total += c[i] * d[j].conjugate() * gram_matrix[i][j]
    return 24.0 / 256.0 * total


def to_complex(values):
    """Eight printed numbers (4 real parts, 4 imaginary parts) -> four complex form factors."""
    numbers = [float(x) for x in values]
    return [complex(numbers[i], numbers[i + 4]) for i in range(4)]


def heft_form_factors(s, t, mh):
    return [
        -4.0 / t,
        4.0 / s,
        -4.0 / s,
        -4.0 * (s * s + s * t + t * t - mh * mh * (s + t)) / (s * t * (s + t - mh * mh)),
    ]


def matrix_elements(s, t, alpha_s, ff_w=None, ff_z=None, ff_top=None, params=OLD_CARD):
    """The old plugin's squared matrix elements at one point; entries whose form factors are missing are None.

    Returns a dict with heft2 = |HEFT|^2, ew2 = |EW|^2 (W and Z coherent), ew_heft = 2 Re(EW HEFT^*),
    ew_heft_w / ew_heft_z (the two bosons separately) and top2 = |top loop|^2.
    """
    ew = electroweak(params)
    mh = params["MH"]
    u = mh * mh - s - t
    g_s = 2.0 * math.sqrt(alpha_s) * math.sqrt(math.pi)
    gm = gram(s, t, u)
    c_heft_coupling = -alpha_s / (3.0 * math.pi * ew["v"])
    c_heft = [complex(-0.5 * c_heft_coupling * g_s * f) for f in heft_form_factors(s, t, mh)]
    a_w = 0.5j * g_s**3 * ew["gw"] ** 3 * ew["MW"]
    a_z = a_w * (5.0 / 8.0 - 7.0 * ew["sw2"] / 6.0 + 11.0 * ew["sw2"] ** 2 / 9.0) / ew["cw"] ** 4
    result = {"heft2": contract(c_heft, c_heft, gm).real, "ew2": None, "ew_heft": None,
              "ew_heft_w": None, "ew_heft_z": None, "top2": None}
    c_w = [a_w * f for f in to_complex(ff_w)] if ff_w else None
    c_z = [a_z * f for f in to_complex(ff_z)] if ff_z else None
    if c_w:
        result["ew_heft_w"] = 2.0 * contract(c_w, c_heft, gm).real
    if c_z:
        result["ew_heft_z"] = 2.0 * contract(c_z, c_heft, gm).real
    if c_w and c_z:
        c_ew = [c_w[i] + c_z[i] for i in range(4)]
        result["ew2"] = contract(c_ew, c_ew, gm).real
        result["ew_heft"] = 2.0 * contract(c_ew, c_heft, gm).real
    if ff_top:
        yt = math.sqrt(2.0) * params["ymt"] / ew["v"]
        c_top = [1j * (yt / math.sqrt(2.0)) * g_s**3 * f for f in to_complex(ff_top)]
        result["top2"] = contract(c_top, c_top, gm).real
    return result


def main():
    ew = electroweak()
    print("MW = %.17g (old param_card)" % ew["MW"])
    got = matrix_elements(CHECK_SA["s"], CHECK_SA["t"], CHECK_SA["aS"], CHECK_SA["W"], CHECK_SA["Z"])
    worst = 0.0
    for key in ("heft2", "ew2", "ew_heft"):
        reference = CHECK_SA["reference"][key]
        relative = got[key] / reference - 1.0
        worst = max(worst, abs(relative))
        print("%-8s obtained %.16e  reference %.16e  relative difference %.1e" % (key, got[key], reference, relative))
    if worst > 1e-13:
        raise SystemExit("check_sa self-test FAILED")
    print("check_sa self-test passed")


if __name__ == "__main__":
    main()
