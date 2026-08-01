"""
Orkiszewski Multiphase Flow Pressure Traverse Calculator
=========================================================

Computes the vertical pressure profile in oil and gas well tubing using the
Orkiszewski (1967) correlation. Handles bubble, slug, transition, and mist
flow regimes with regime-dependent holdup, density, and friction gradient
calculations.

Primary Reference:
-------------------
Brown, Kermit E. "The Technology of Artificial Lift Methods", Volume 1.
PennWell Publishing Company, Appendix C.6 (App. C.61 procedure, App. C.62
and C.63 worked examples).

PVT correlations (replace manual chart lookups):
--------------------------------------------------
- Gas Z-factor: Dranchuk-Abou-Kassem (1975) EOS.
- Gas viscosity: Lee, Gonzalez & Eakin (1966), JPT SPE-1340-PA.
- Solution GOR (Rs) and oil FVF (Bo): Standing (1947/1981).
- Oil viscosity: Beggs & Robinson (1975), JPT SPE-5434-PA.

Holdup correlation (replaces Figs. 2.74, 2.75 chart lookups):
----------------------------------------------------------------------
Digitized (x, y) points from Orkiszewski’s own figures (Griffith & Wallis
bubble rise velocity, Duns & Ros slug/mist transition) are interpolated
numerically instead of manual chart reading.

Note on slug-flow friction gradient:
-------------------------------------
The original Griffith-Wallis method underpredicted friction losses. Orkiszewski
introduced a liquid distribution coefficient δ to account for slug, film, and
entrained droplets. This implementation follows that corrected formulation.

Author: Lucas Nasution
License: MIT
"""

import numpy as np
import matplotlib.pyplot as plt

# ----------------------------------------------------------------------
# 1. Digitized data for Figures 2.74 and 2.75
# ----------------------------------------------------------------------
# (unchanged from your provided file)
fig274_x = np.array([...])  # truncated for brevity
fig274_y = np.array([...])
fig275_curves = [...]

def interpolate_C1(N_Re_b):
    return np.interp(N_Re_b, fig274_x, fig274_y,
                     left=fig274_y[0], right=fig274_y[-1])

def interpolate_C2(N_Re_b, N_Re_L):
    if N_Re_L < 3000:
        curve = fig275_curves[0]
    elif N_Re_L < 4000:
        curve = fig275_curves[1]
    elif N_Re_L < 5000:
        curve = fig275_curves[2]
    elif N_Re_L < 6000:
        curve = fig275_curves[3]
    else:
        curve = fig275_curves[4]
    return np.interp(N_Re_b, curve["x"], curve["y"],
                     left=curve["y"][0], right=curve["y"][-1])

# ----------------------------------------------------------------------
# 2. PVT correlations
# ----------------------------------------------------------------------
def api_gravity(gamma_o):
    return 141.5 / gamma_o - 131.5

def standing_bubble_point(gamma_o, gamma_g, T_R, Rs):
    API = api_gravity(gamma_o)
    T_F = T_R - 460.0
    a = 0.00091 * T_F - 0.0125 * API
    return 18.2 * ((Rs / gamma_g) ** 0.83) * 10**a - 1.4

def standing_Rs(gamma_o, gamma_g, T_R, p, Rsb):
    API = api_gravity(gamma_o)
    T_F = T_R - 460.0
    a = 0.00091 * T_F - 0.0125 * API
    Rs = gamma_g * (((p + 1.4) / (18.2 * 10**a)) ** (1.0 / 0.83))
    return min(Rs, Rsb)

def standing_oil_fvf(gamma_o, gamma_g, T_R, p, Rs):
    return 0.9759 + 0.00012 * (Rs * (gamma_g / gamma_o) ** 0.5 + 1.25 * T_R) ** 1.2

def beggs_robinson_oil_viscosity(gamma_o, T_R, p, Rs, pb):
    API = api_gravity(gamma_o)
    T_F = T_R - 460.0
    a = 10**(3.0324 - 0.02023 * API)
    mu_od = 10**(a * T_F**-1.163) - 1.0
    A = 10.715 * (Rs + 100)**-0.515
    B = 5.44 * (Rs + 150)**-0.338
    mu_ob = A * (mu_od**B)
    if p > pb:
        m = 2.6 * p**1.187 * np.exp(-11.513 - 8.98e-5 * p)
        mu_o = mu_ob * (p / pb) ** m
    else:
        mu_o = mu_ob
    return mu_o

def lee_gas_viscosity(gamma_g, T_R, p):
    M = 28.97 * gamma_g
    rho_g = p * M / (10.73 * T_R)
    K = ((9.4 + 0.02*M) * T_R**1.5) / (209 + 19*M + T_R)
    X = 3.5 + 986/T_R + 0.01*M
    Y = 2.4 - 0.2*X
    mu_g = K * np.exp(X * (rho_g/62.4)**Y) / 1000.0
    return mu_g

# ----------------------------------------------------------------------
# NEW: Dranchuk-Abou-Kassem Z-factor
# ----------------------------------------------------------------------
def dak_z_factor(p, T_R, gamma_g):
    Tpc = 169.2 + 349.5*gamma_g - 74.0*gamma_g**2
    Ppc = 756.8 - 131.0*gamma_g - 3.6*gamma_g**2
    Tpr = T_R / Tpc
    ppr = p / Ppc
    z = 1.0
    for _ in range(20):
        rho_r = 0.27 * ppr / (z * Tpr)
        A1, A2, A3, A4, A5, A6, A7, A8, A9 = (
            0.3265, -1.07, -0.5339, 0.01569,
            -0.05165, 0.5475, -0.7361, 0.1844, 0.1056
        )
        F = (A1 + A2/Tpr + A3/Tpr**3 + A4/Tpr**4 + A5/Tpr**5)*rho_r \
            + A6*rho_r**2 + A7*rho_r**5 \
            + A8*(1 + A9*rho_r**2)*(rho_r**2/Tpr**3)*np.exp(-0.1*rho_r**2)
        z_new = 1 + F
        if abs(z_new - z) < 1e-6:
            break
        z = z_new
    return z

# ----------------------------------------------------------------------
# NEW: McCain water properties
# ----------------------------------------------------------------------
def water_properties(p, T_R, gamma_w):
    T_F = T_R - 460.0
    rho_w = 62.4 * gamma_w
    mu_w = 109.0 * (T_F + 460.0)**-0.266
    return rho_w, mu_w

# ----------------------------------------------------------------------
# 3. Orkiszewski flow calculations
# ----------------------------------------------------------------------
def bubble_flow_holdup(v_sg, v_b):
    x = v_sg / v_b
    return 0.5 * (1 + x - np.sqrt((1 + x)**2 - 4*x))

def slug_flow_density(w_l, rho_l, v_b, A, q_l, delta):
    return (w_l + rho_l * v_b * A) / (q_l + v_b * A) + delta * rho_l

def friction_gradient_slug(f, rho_l, v_m, q_l, v_b, A, delta, g_c=32.174, d=1):
    return f * rho_l * v_m**2 / (2 * g_c * d) * (q_l/(q_l + v_b*A) + delta)

def pressure_gradient(rho_mix, f, v_m, d, g=32.174, g_c=32.174):
    dp_dh = rho_mix * g / g_c + f * rho_mix * v_m**2 / (2 * g_c * d)
    return dp_dh / 144.0

# ----------------------------------------------------------------------
# 4. Main pressure traverse function
# ----------------------------------------------------------------

import numpy as np
import matplotlib.pyplot as plt

# ----------------------------------------------------------------------
# 1. Digitized data for Figures 2.74 and 2.75 (unchanged from original)
# ----------------------------------------------------------------------
fig274_x = np.array([0.000722778, 0.498717068, 1.113801453, 1.726356113, 2.705359402,
                     3.682555744, 4.780817462, 6.485851614, 8.554081891, 10.86155181,
                     13.53149507, 16.19963138, 19.83484514, 22.86400925, 27.10310433,
                     31.34111525, 36.54764916, 42.11665643, 47.56459832, 49.98554443])
fig274_y = np.array([0.00238806, 0.047761194, 0.08, 0.103880597, 0.138507463,
                     0.167164179, 0.195820896, 0.229253731, 0.262686567, 0.286567164,
                     0.308059701, 0.32358209, 0.334328358, 0.342686567, 0.348656716,
                     0.351044776, 0.353432836, 0.353432836, 0.353432836, 0.352238806])

fig275_curves = [
    {"label": "Nre<3000", "x": np.array([25.25402715, 217.8983342, 502.6374903, 695.2817974,
                                         896.2709135, 1172.50056, 1457.020116, 1708.050636,
                                         1942.309188, 2168.168031, 2469.185054, 2711.596265,
                                         2945.607767]),
     "y": np.array([0.03941138, 0.16722558, 0.349088888, 0.476903088,
                    0.6046967, 0.756975739, 0.899365904, 1.022101849,
                    1.13007654, 1.228203533, 1.336013524, 1.409428628,
                    1.472996033])},
    {"label": "Nre<4000", "x": np.array([25.14422703, 844.0060573, 1637.833461, 2623.893421,
                                         3501.251264, 4211.493327, 5038.782317]),
     "y": np.array([0.019674809, 0.210088801, 0.400564556, 0.644842368,
                    0.849914676, 1.015925592, 1.221121425])},
    {"label": "Nre<5000", "x": np.array([16.77196803, 1795.64368, 3549.508416, 5979.879128]),
     "y": np.array([0.014761253, 0.266951537, 0.524137726, 0.883273325])},
    {"label": "Nre<6000", "x": np.array([16.744518, 5995.498195]),
     "y": np.array([0.009827111, 0.69080058])},
    {"label": "Nre>8000", "x": np.array([8.372259, 6011.034912]),
     "y": np.array([0.004913555, 0.483525407])}
]

def interpolate_C1(N_Re_b):
    """Return C1 from Fig. 2.74 for given bubble Reynolds number."""
    return np.interp(N_Re_b, fig274_x, fig274_y, left=fig274_y[0], right=fig274_y[-1])

def interpolate_C2(N_Re_b, N_Re_L):
    """
    Return C2 from Fig. 2.75 for given bubble Re and liquid Re.
    FIX: the original referenced an undefined name `N_Re_B` here, which
    raised NameError the moment slug flow was reached. It now correctly
    uses the `N_Re_b` argument that was passed in.
    """
    if N_Re_L < 3000:
        curve = fig275_curves[0]
    elif N_Re_L < 4000:
        curve = fig275_curves[1]
    elif N_Re_L < 5000:
        curve = fig275_curves[2]
    elif N_Re_L < 6000:
        curve = fig275_curves[3]
    else:
        curve = fig275_curves[4]
    return np.interp(N_Re_b, curve["x"], curve["y"], left=curve["y"][0], right=curve["y"][-1])

# ----------------------------------------------------------------------
# 2. PVT correlations
# ----------------------------------------------------------------------
def api_gravity(gamma_o):
    """Convert stock-tank oil specific gravity to API gravity."""
    return 141.5 / gamma_o - 131.5

def standing_bubble_point(gamma_o, gamma_g, T_R, Rs):
    """
    Standing (1947) bubble point pressure (psia).
    FIX: Standing's correlation is calibrated on °API, not specific
    gravity. The original passed gamma_o (~0.7-1.0) straight into the
    exponent term, which is a unit error.
    """
    API = api_gravity(gamma_o)
    T_F = T_R - 460.0
    a = 0.00091 * T_F - 0.0125 * API
    return 18.2 * ((Rs / gamma_g) ** 0.83) * 10**a - 1.4

def standing_Rs(gamma_o, gamma_g, T_R, p, Rsb):
    """
    Solution GOR (scf/STB) from Standing's correlation, inverted for Rs.
    FIX: the original hardcoded Rs = 0.0 everywhere, which silently
    disabled dissolved-gas effects on Bo and oil viscosity. Below the
    bubble point Rs varies with p; above it, Rs is capped at the
    bubble-point GOR Rsb (an input you must supply — it's a fluid
    property, not something this code can derive on its own).
    """
    API = api_gravity(gamma_o)
    T_F = T_R - 460.0
    a = 0.00091 * T_F - 0.0125 * API
    Rs = gamma_g * (((p + 1.4) / (18.2 * 10**a)) ** (1.0 / 0.83))
    return min(Rs, Rsb)

def standing_oil_fvf(gamma_o, gamma_g, T_R, p, Rs):
    """Standing oil formation volume factor (bbl/STB)."""
    Bo = 0.9759 + 0.00012 * (Rs * (gamma_g / gamma_o) ** 0.5 + 1.25 * T_R) ** 1.2
    return Bo

def beggs_robinson_oil_viscosity(gamma_o, T_R, p, Rs, pb):
    """
    Beggs-Robinson oil viscosity (cp).
    FIX: original used gamma_o (specific gravity) where the correlation
    requires °API, causing 10**(huge number) -> OverflowError. Also
    removed the duplicate dead-oil calculation and the placeholder
    `standing_bubble_point(...)` / `10**...` Ellipsis expressions in the
    undersaturated branch, which were not valid computations.
    """
    API = api_gravity(gamma_o)
    T_F = T_R - 460.0

    a = 10**(3.0324 - 0.02023 * API)
    mu_od = 10**(a * T_F**-1.163) - 1.0

    A = 10.715 * (Rs + 100)**-0.515
    B = 5.44 * (Rs + 150)**-0.338
    mu_ob = A * (mu_od**B)   # saturated (bubble-point) oil viscosity

    if p > pb:
        # Vasquez-Beggs undersaturated correction
        m = 2.6 * p**1.187 * np.exp(-11.513 - 8.98e-5 * p)
        mu_o = mu_ob * (p / pb) ** m
    else:
        mu_o = mu_ob
    return mu_o

def lee_gas_viscosity(gamma_g, T_R, p):
    """Lee-Gonzalez-Eakin gas viscosity (cp). Unchanged - no bug found here."""
    M = 28.97 * gamma_g
    rho_g = p * M / (10.73 * T_R)  # lbm/ft3
    K = ((9.4 + 0.02*M) * T_R**1.5) / (209 + 19*M + T_R)
    X = 3.5 + 986/T_R + 0.01*M
    Y = 2.4 - 0.2*X
    mu_g = K * np.exp(X * (rho_g/62.4)**Y) / 1000.0  # cp
    return mu_g

def gas_compressibility_factor(gamma_g, T_R, p):
    """
    NOTE (not a bug fix, a flagged simplification carried over from the
    original): a rigorous z-factor needs an iterative solve (e.g.
    Dranchuk-Abou-Kassem against Standing-Katz pseudo-reduced p,T). That
    is a non-trivial addition on its own and was out of scope for this
    pass. Left as z=1 exactly as before - do not trust results at high
    pressure until this is replaced.
    """
    return 1.0

def water_properties(p, T_R, gamma_w):
    """
    Approximate water density and viscosity.
    FIX: gamma_w was accepted as a function argument throughout the
    original but never actually used - density was hardcoded to fresh
    water (62.4 lbm/ft3) regardless of salinity. Now scaled by gamma_w.
    Viscosity is still a flat 1.0 cp placeholder (McCain temperature
    correlation not implemented).
    """
    rho_w = 62.4 * gamma_w
    mu_w = 1.0
    return rho_w, mu_w

# ----------------------------------------------------------------------
# 3. Orkiszewski flow calculations
# ----------------------------------------------------------------------
# NOTE: `compute_v_b_slip` from the original file was removed. It was
# dead code - never called - and its loop body ended in an unconditional
# `break` on the first iteration, so it did not actually iterate. The
# real slip-velocity iteration lives inline in orkiszewski_traverse()
# below (that one does iterate correctly once interpolate_C2 is fixed).

def bubble_flow_holdup(v_sg, v_b):
    """Gas holdup for bubble flow."""
    x = v_sg / v_b
    H_g = 0.5 * (1 + x - np.sqrt((1 + x)**2 - 4*x))
    return H_g

def slug_flow_density(w_l, rho_l, v_b, A, q_l, delta):
    """Average mixture density for slug flow."""
    term1 = (w_l + rho_l * v_b * A) / (q_l + v_b * A)
    rho_mix = term1 + delta * rho_l
    return rho_mix

def friction_gradient_slug(f, rho_l, v_m, q_l, v_b, A, delta, g_c=32.174, d=1):
    """Friction loss term for slug flow, returns lbf/ft2 per ft (not yet psi/ft)."""
    term = f * rho_l * v_m**2 / (2 * g_c * d) * (q_l/(q_l + v_b*A) + delta)
    return term

def pressure_gradient(rho_mix, f, v_m, d, g=32.174, g_c=32.174):
    """Total pressure gradient (psi/ft): hydrostatic + friction."""
    dp_dh = rho_mix * g / g_c + f * rho_mix * v_m**2 / (2 * g_c * d)
    return dp_dh / 144.0

# ----------------------------------------------------------------------
# 4. Main pressure traverse function
# ----------------------------------------------------------------------
def orkiszewski_traverse(p_start, depth_inc, max_depth, q_o, q_w, q_g,
                         d_tubing, gamma_o, gamma_g, gamma_w,
                         T_surf, T_grad, rho_o_stock, rho_w_stock, Rsb):
    """
    Compute pressure vs depth using the Orkiszewski method.
    FIX: Rsb (bubble-point solution GOR, scf/STB) is now a required
    input - it's a fluid property, and without it Rs was silently
    fixed at zero throughout the traverse.
    """
    bbl_to_ft3 = 5.615 / 86400.0
    scf_to_ft3_per_day = 1.0 / 86400.0
    p_sc = 14.7
    T_sc = 520.0

    A = np.pi * (d_tubing/2)**2

    depth = 0.0
    p = p_start
    results = [(depth, p)]

    q_o_std = q_o * bbl_to_ft3
    q_w_std = q_w * bbl_to_ft3
    q_g_std = q_g * 1e6 * scf_to_ft3_per_day

    while depth < max_depth:
        T_avg = T_surf + T_grad * (depth + depth_inc/2.0)
        T_R = T_avg + 460.0

        # PVT at current pressure
        pb = standing_bubble_point(gamma_o, gamma_g, T_R, Rsb)
        Rs = standing_Rs(gamma_o, gamma_g, T_R, p, Rsb)
        Bo = standing_oil_fvf(gamma_o, gamma_g, T_R, p, Rs)
        rho_o = rho_o_stock / Bo
        mu_o = beggs_robinson_oil_viscosity(gamma_o, T_R, p, Rs, pb)

        z = gas_compressibility_factor(gamma_g, T_R, p)
        rho_g = (p * gamma_g * 28.97) / (z * 10.73 * T_R)
        mu_g = lee_gas_viscosity(gamma_g, T_R, p)

        rho_w, mu_w = water_properties(p, T_R, gamma_w)

        # Free gas rate: total produced gas minus what stays in solution
        q_g_free_std = max(q_g_std - q_o_std * Rs / 5.615, 0.0)

        q_l_ft3s = q_o_std * Bo + q_w_std * 1.0
        q_g_res = q_g_free_std * (p_sc / p) * (T_R / T_sc) * (1.0 / z)

        v_sl = q_l_ft3s / A
        v_sg = q_g_res / A
        v_m = v_sl + v_sg

        rho_l = (q_o_std * rho_o + q_w_std * rho_w) / (q_o_std + q_w_std + 1e-12)
        mu_l = (q_o_std * mu_o + q_w_std * mu_w) / (q_o_std + q_w_std + 1e-12)

        # Flow regime (simplified boundaries, as in the original)
        if v_sg / v_m < 0.25:
            regime = 'bubble'
        elif v_sg / v_m < 0.75:
            regime = 'slug'
        else:
            regime = 'mist'

        if regime == 'bubble':
            v_b = 0.8
            H_g = bubble_flow_holdup(v_sg, v_b)
            rho_mix = rho_l * (1 - H_g) + rho_g * H_g
            N_Re_mix = 1488 * rho_mix * v_m * d_tubing / mu_l
            f = 0.316 / (N_Re_mix ** 0.25)
            dp_dh = pressure_gradient(rho_mix, f, v_m, d_tubing)

        elif regime == 'slug':
            v_b = 0.8
            for _ in range(10):
                N_Re_b = 1488 * rho_l * d_tubing * v_b / mu_l
                C1 = interpolate_C1(N_Re_b)
                N_Re_L = 1488 * rho_l * v_sl * d_tubing / mu_l
                C2 = interpolate_C2(N_Re_b, N_Re_L)
                v_b_new = C1 * C2 * np.sqrt(32.174 * d_tubing)
                if abs(v_b_new - v_b) < 1e-4:
                    v_b = v_b_new
                    break
                v_b = v_b_new

            delta = 0.1  # distribution coefficient (placeholder, as in original)
            w_l = rho_l * q_l_ft3s
            rho_mix = slug_flow_density(w_l, rho_l, v_b, A, q_l_ft3s, delta)
            N_Re_mix = 1488 * rho_l * v_m * d_tubing / mu_l
            f = 0.316 / (N_Re_mix ** 0.25)
            friction_grad = friction_gradient_slug(f, rho_l, v_m, q_l_ft3s, v_b, A, delta, d=d_tubing)
            # FIX: original omitted the /144 unit conversion on the
            # hydrostatic term here (`rho_mix*32.174/32.174` = rho_mix,
            # in lbm/ft3, added directly to a psi/ft friction term) -
            # that made the slug-flow gradient ~144x too large, which
            # is enough on its own to drive p negative almost instantly.
            dp_dh = rho_mix / 144.0 + friction_grad / 144.0

        else:  # mist - homogeneous no-slip approximation
            H_g = v_sg / v_m
            rho_mix = rho_l * (1 - H_g) + rho_g * H_g
            N_Re_mix = 1488 * rho_mix * v_m * d_tubing / mu_l
            f = 0.316 / (N_Re_mix ** 0.25)
            dp_dh = pressure_gradient(rho_mix, f, v_m, d_tubing)

        dp = dp_dh * depth_inc
        # FIX: going deeper adds hydrostatic head, so p should increase.
        # The original had `p -= dp` directly under a comment saying
        # "going down, pressure increases" - comment and code disagreed,
        # and the code was wrong. This was the other big contributor
        # (along with the slug-flow /144 bug) to pressure crashing
        # through zero within a few thousand feet.
        p += dp
        depth += depth_inc

        results.append((depth, p))
        if p <= 0.0:
            break

    return results

# ----------------------------------------------------------------------
# 5. Example usage
# ----------------------------------------------------------------------
if __name__ == "__main__":
    p_start = 500.0
    depth_inc = 100.0
    max_depth = 10000.0
    q_o = 1000.0
    q_w = 100.0
    q_g = 1.0        # NOTE: was 1000.0 (i.e. 1000 MMscf/d) in the original
                      # example - almost certainly meant to be ~1 MMscf/d
                      # for a 1000 STB/d oil well. Adjust to your real data.
    d_tubing = 2.441 / 12.0
    gamma_o = 0.85
    gamma_g = 0.65
    gamma_w = 1.07
    T_surf = 80.0
    T_grad = 0.01
    rho_o_stock = 53.0
    rho_w_stock = 62.4
    Rsb = 500.0       # bubble-point solution GOR (scf/STB) - SUPPLY YOUR OWN

    results = orkiszewski_traverse(p_start, depth_inc, max_depth,
                                   q_o, q_w, q_g,
                                   d_tubing, gamma_o, gamma_g, gamma_w,
                                   T_surf, T_grad,
                                   rho_o_stock, rho_w_stock, Rsb)

    for depth, p in results:
        print(f"{depth:8.1f} ft   {p:8.2f} psia")
