"""Bus-voltage channel calculations for xTerra DAQ V1.

Run:  python calc/voltage_channel.py
Writes results/voltage_channel.json and plots/*.png
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy import signal
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from params import ADC, FS, DIV, VCM, STAGE_A, STAGE_B, BUFFER, DRIVE, CAL

ROOT = Path(__file__).resolve().parent.parent
(ROOT / "results").mkdir(exist_ok=True)
(ROOT / "plots").mkdir(exist_ok=True)
R = {}


# ---------------------------------------------------------------------------
# 1. Divider
# ---------------------------------------------------------------------------
r_top = DIV["r_top_each"] * DIV["n_top"]
r_bot = DIV["r_bot"]
k = r_bot / (r_top + r_bot)
r_th = r_top * r_bot / (r_top + r_bot)
i_div = DIV["bus_max"] / (r_top + r_bot)
R["divider"] = dict(
    ratio=k, one_over_ratio=1 / k, thevenin_ohm=r_th,
    current_mA=i_div * 1e3, power_total_mW=DIV["bus_max"] * i_div * 1e3,
    v_per_top_resistor=i_div * DIV["r_top_each"],
    p_per_top_resistor_mW=i_div ** 2 * DIV["r_top_each"] * 1e3,
    fuse_A=DIV["fuse_A"],
)


# ---------------------------------------------------------------------------
# 2. Filter sections
# ---------------------------------------------------------------------------
def mfb(st):
    """Second-order MFB low-pass, per leg. Returns DC gain, f0, Q."""
    c1 = 2 * st["c_node_diff"]
    c2 = st["c_fb"]
    w0 = 1 / math.sqrt(st["r_fb"] * st["r3"] * c1 * c2)
    q = w0 * c1 / (1 / st["r_in"] + 1 / st["r_fb"] + 1 / st["r3"])
    return dict(gain=st["r_fb"] / st["r_in"], w0=w0, f0=w0 / (2 * math.pi), q=q)


A, B = mfb(STAGE_A), mfb(STAGE_B)
w_tap = 1 / (r_th * DIV["c_tap"])
c_leg = 2 * DRIVE["c_diff"] + DRIVE["c_cm"]
tau_rc = DRIVE["r_iso"] * c_leg
w_rc = 1 / tau_rc
G = A["gain"] * B["gain"]
R["filter_sections"] = dict(
    tap_pole_kHz=w_tap / (2 * math.pi) / 1e3,
    stage_a=dict(gain=A["gain"], f0_kHz=A["f0"] / 1e3, Q=A["q"]),
    stage_b=dict(gain=B["gain"], f0_kHz=B["f0"] / 1e3, Q=B["q"]),
    drive_rc_MHz=w_rc / (2 * math.pi) / 1e6, drive_tau_ns=tau_rc * 1e9,
    order=5,
)

# Whole chain as one transfer function (ideal amplifiers)
num = [k * G * A["w0"] ** 2 * B["w0"] ** 2 * w_tap * w_rc]
den = np.polymul(np.polymul([1, w_tap], [1, A["w0"] / A["q"], A["w0"] ** 2]),
                 np.polymul([1, B["w0"] / B["q"], B["w0"] ** 2], [1, w_rc]))
H = signal.TransferFunction(num, den)

f = np.logspace(2, 7.3, 4000)
_, h = signal.freqresp(H, 2 * np.pi * f)
mag = 20 * np.log10(abs(h))
dc = mag[0]
f3 = f[np.argmax(mag < dc - 3)]
at = lambda fx: float(np.interp(fx, f, mag) - dc)
ph = np.unwrap(np.angle(h))
gd = -np.gradient(ph, 2 * np.pi * f)
pb = f < 0.92 * f3
R["frequency_response"] = dict(
    f3dB_kHz=f3 / 1e3,
    ripple_max_dB=float(mag[pb].max() - dc), ripple_min_dB=float(mag[pb].min() - dc),
    att_1MHz_dB=at(1e6), att_1p5MHz_dB=at(1.5e6), att_2MHz_dB=at(2e6),
    group_delay_dc_ns=float(gd[0] * 1e9), group_delay_peak_ns=float(gd.max() * 1e9),
)

# ---------------------------------------------------------------------------
# 3. Comparison with an ideal 5th-order 0.5 dB Chebyshev prototype
# ---------------------------------------------------------------------------
z, p_ideal, _ = signal.cheb1ap(5, 0.5)
p_design = np.roots(den)


def describe(p):
    """Return (f0 kHz, Q) for each pole pair / real pole, sorted by Q."""
    out = []
    for pp in p:
        if pp.imag < -1e-6 * abs(pp):
            continue
        w0 = abs(pp)
        q = w0 / (-2 * pp.real) if abs(pp.imag) > 1e-6 * w0 else 0.5
        out.append((w0, q))
    return sorted(out, key=lambda x: x[1])


d_ideal = describe(p_ideal)                      # 3 sections, normalised (rad/s)
d_design = [d for d in describe(p_design) if d[0] < 2 * np.pi * 3e6]   # drop the 6.6 MHz drive pole
# Choose one frequency scale for the prototype: geometric mean of the three section ratios
ratios = [dd[0] / di[0] for dd, di in zip(sorted(d_design), sorted(d_ideal))]
w_scale = float(np.exp(np.mean(np.log(ratios))))
R["chebyshev_check"] = dict(
    prototype="5th-order Chebyshev type I, 0.5 dB ripple",
    sections=[dict(ideal_f0_kHz=wi * w_scale / (2 * math.pi) / 1e3, ideal_Q=qi,
                   design_f0_kHz=wd / (2 * math.pi) / 1e3, design_Q=qd,
                   f0_error_pct=(wd / (wi * w_scale) - 1) * 100)
              for (wi, qi), (wd, qd) in zip(sorted(d_ideal), sorted(d_design))],
    extra_pole="33 ohm / 728 pF ADC drive RC at 6.6 MHz, 6x above the corner",
)

# ---------------------------------------------------------------------------
# 4. Step response
# ---------------------------------------------------------------------------
# Work in microseconds so the polynomial coefficients stay well scaled.
den_us = np.polymul(np.polymul([1, w_tap * 1e-6], [1, A["w0"] * 1e-6 / A["q"], (A["w0"] * 1e-6) ** 2]),
                    np.polymul([1, B["w0"] * 1e-6 / B["q"], (B["w0"] * 1e-6) ** 2], [1, w_rc * 1e-6]))
H_us = signal.TransferFunction([den_us[-1]], den_us)          # unity DC gain
t_us = np.linspace(0, 20, 40001)
_, y = signal.step(H_us, T=t_us)
t = t_us * 1e-6
t10, t90 = t[np.argmax(y >= 0.1)], t[np.argmax(y >= 0.9)]
outside = np.where(abs(y - 1) > 1e-3)[0]
R["step_response"] = dict(
    rise_10_90_ns=(t90 - t10) * 1e9,
    overshoot_pct=float((y.max() - 1) * 100),
    settle_0p1pct_us=float(t[outside[-1]] * 1e6),
    settle_samples_at_2MSPS=float(t[outside[-1]] * FS),
)

# ---------------------------------------------------------------------------
# 5. Scaling, resolution, pin voltages
# ---------------------------------------------------------------------------
vcm = ADC["vref"] / 2
scale = k * G                       # differential V at ADC per bus volt
offset = -G * vcm                   # differential V at ADC at 0 V bus
v_fs = (ADC["fs_diff"] / G + vcm) / k
pins = lambda vb: (vcm + 0.5 * G * (k * vb - vcm), vcm - 0.5 * G * (k * vb - vcm))
v_pin_lim = ((ADC["pin_max"] - vcm) * 2 / G + vcm) / k
v_pin_abs = ((ADC["pin_abs_max"] - vcm) * 2 / G + vcm) / k
R["scaling"] = dict(
    total_gain_after_divider=G,
    mV_at_adc_per_bus_V=scale * 1e3,
    adc_diff_at_0V=offset, adc_diff_at_100V=scale * 100 + offset,
    lsb_at_adc_uV=ADC["lsb"] * 1e6, lsb_bus_mV=ADC["lsb"] / scale * 1e3,
    full_scale_bus_V=v_fs, headroom_pct=(v_fs / DIV["bus_max"] - 1) * 100,
    pins_at_0V=pins(0), pins_at_100V=pins(100),
    bus_V_at_pin_limit_2p6=v_pin_lim, bus_V_at_pin_abs_max_2p8=v_pin_abs,
)

# ---------------------------------------------------------------------------
# 6. ADC-drive settling vs sample rate (charge kick-back)
# ---------------------------------------------------------------------------
kick_lsb = ADC["c_sample"] / (ADC["c_sample"] + c_leg) * 2 ** ADC["bits"]
n_tau_half_lsb = math.log(kick_lsb / 0.5)
settle = []
for fs in (1e6, 2e6, 2.5e6, 3e6, 4e6):
    t_acq = 1 / fs - ADC["t_conv"]
    n = t_acq / tau_rc
    resid = kick_lsb * math.exp(-n)
    settle.append(dict(rate_MSPS=fs / 1e6, t_acq_ns=t_acq * 1e9, n_tau=n,
                       residual_LSB=resid, settles=resid < 0.5))
R["settling"] = dict(kickback_LSB=kick_lsb, tau_needed_half_lsb=n_tau_half_lsb,
                     table=settle,
                     max_rate_that_settles_MSPS=max(s["rate_MSPS"] for s in settle if s["settles"]))

# ---------------------------------------------------------------------------
# 7. Error budget
# ---------------------------------------------------------------------------
tol = DIV["tol"]
gain_terms = {
    "divider_ratio": (r_top / (r_top + r_bot)) * 2 * tol,
    "stage_A_ratio": 2 * tol,
    "stage_B_ratio": 2 * tol,
    "adc_gain": ADC["gain_err"],
    "adc_reference": ADC["vref_tol"],
}
nga = 1 + STAGE_A["r_fb"] / STAGE_A["r_in"]
ngb = 1 + STAGE_B["r_fb"] / STAGE_B["r_in"]
to_bus = 1 / scale        # differential volts at ADC -> bus volts
offset_terms = {
    # VCM error appears as G * dVcm at the ADC, i.e. dVcm / k at the bus
    "vcm_divider": vcm * 2 * VCM["tol"] * 0.5 * G * to_bus,
    "ada4807_x2": BUFFER["vos"] * BUFFER["n"] * G * to_bus,
    "ada4940_A": STAGE_A["vos"] * nga * B["gain"] * to_bus,
    "ada4940_B": STAGE_B["vos"] * ngb * to_bus,
    "adc_offset": ADC["offset_V"] * to_bus,
}
wc = lambda d: sum(abs(v) for v in d.values())
rss = lambda d: math.sqrt(sum(v * v for v in d.values()))
inl_bus = ADC["inl_lsb"] * ADC["lsb"] * to_bus
dT = CAL["delta_T"]
drift_gain = {
    "divider_tcr": (r_top / (r_top + r_bot)) * 2 * DIV["tcr_ppm"] * 1e-6 * dT,
    "stage_A_tcr": 2 * DIV["tcr_ppm"] * 1e-6 * dT,
    "stage_B_tcr": 2 * DIV["tcr_ppm"] * 1e-6 * dT,
    "adc_gain_ref": (ADC["vref_drift_ppm"] + ADC["gain_drift_ppm"]) * 1e-6 * dT * 2,
}
drift_off = {
    "vcm_tcr": vcm * 2 * VCM["tcr_ppm"] * 1e-6 * dT * 0.5 * G * to_bus,
    "opamp_drift": (BUFFER["vos_drift"] * BUFFER["n"] * G
                    + STAGE_A["vos_drift"] * nga * B["gain"]
                    + STAGE_B["vos_drift"] * ngb) * dT * to_bus,
}
R["error_budget"] = dict(
    gain_terms_pct={kk: v * 100 for kk, v in gain_terms.items()},
    offset_terms_mV={kk: v * 1e3 for kk, v in offset_terms.items()},
    uncal_gain_worst_pct=wc(gain_terms) * 100, uncal_gain_rss_pct=rss(gain_terms) * 100,
    uncal_offset_worst_mV=wc(offset_terms) * 1e3, uncal_offset_rss_mV=rss(offset_terms) * 1e3,
    cal_gain_pct=CAL["ref_unc"] * 100, cal_offset_mV=inl_bus * 1e3,
    cal_at_100V_mV=(CAL["ref_unc"] * 100 + inl_bus) * 1e3,
    drift_gain_pct=wc(drift_gain) * 100, drift_offset_mV=wc(drift_off) * 1e3,
    after_cal_plus_10K_gain_pct=(CAL["ref_unc"] + wc(drift_gain)) * 100,
    after_cal_plus_10K_offset_mV=(inl_bus + wc(drift_off)) * 1e3,
)

# ---------------------------------------------------------------------------
# 8. Monte Carlo of the uncalibrated reading (new)
# ---------------------------------------------------------------------------
rng = np.random.default_rng(2026)
N = 200_000
u = lambda n, t: 1 + rng.uniform(-t, t, n)
rt = sum(DIV["r_top_each"] * u(N, tol) for _ in range(DIV["n_top"]))
rb = r_bot * u(N, tol)
k_mc = rb / (rt + rb)
ga = STAGE_A["r_fb"] * u(N, tol) / (STAGE_A["r_in"] * u(N, tol))
gb = STAGE_B["r_fb"] * u(N, tol) / (STAGE_B["r_in"] * u(N, tol))
vref_mc = ADC["vref"] * u(N, ADC["vref_tol"])
adc_g = u(N, ADC["gain_err"])
vcm_mc = vref_mc * VCM["r_bot"] * u(N, VCM["tol"]) / (VCM["r_top"] * u(N, VCM["tol"]) + VCM["r_bot"] * u(N, VCM["tol"]))
os_mc = (rng.uniform(-1, 1, N) * BUFFER["vos"] * BUFFER["n"] * ga * gb
         + rng.uniform(-1, 1, N) * STAGE_A["vos"] * (1 + ga) * gb
         + rng.uniform(-1, 1, N) * STAGE_B["vos"] * (1 + gb)
         + rng.uniform(-1, 1, N) * ADC["offset_V"])
mc = {}
for vb in (10.0, 50.0, 100.0):
    v_adc = ga * gb * (k_mc * vb - vcm_mc) + os_mc
    code = v_adc * adc_g / vref_mc * ADC["vref"]           # what the ADC reports, in nominal volts
    v_read = (code - offset) / scale                       # firmware uses nominal scale/offset
    err = v_read - vb
    mc[f"{vb:.0f}V"] = dict(mean_mV=float(err.mean() * 1e3), std_mV=float(err.std() * 1e3),
                            p99_7_abs_mV=float(np.percentile(abs(err), 99.7) * 1e3),
                            max_abs_mV=float(abs(err).max() * 1e3))
    if vb == 100.0:
        err100 = err
R["monte_carlo_uncalibrated"] = dict(trials=N, distribution="uniform within tolerance", results=mc)

# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------
plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.3})

fig, ax = plt.subplots(2, 1, figsize=(6.4, 5.2), sharex=True)
ax[0].semilogx(f, mag - dc, color="#1f5fa8")
ax[0].axvline(f3, ls="--", c="grey", lw=0.8)
ax[0].axvline(FS / 2, ls=":", c="#c0392b", lw=0.8)
ax[0].text(FS / 2 * 1.05, -60, "Nyquist\n1 MHz", color="#c0392b", fontsize=8)
ax[0].set_ylim(-80, 5); ax[0].set_ylabel("Gain re DC (dB)")
ax[0].set_title(f"Voltage channel: 5th-order 0.5 dB Chebyshev, -3 dB at {f3/1e3:.0f} kHz")
ax[1].semilogx(f, gd * 1e9, color="#1f5fa8")
ax[1].set_ylabel("Group delay (ns)"); ax[1].set_xlabel("Frequency (Hz)")
fig.tight_layout(); fig.savefig(ROOT / "plots/frequency_response.png", dpi=150); plt.close(fig)

fig, ax = plt.subplots(figsize=(6.4, 3.4))
ax.plot(t * 1e6, y, color="#1f5fa8")
ax.axhline(1.001, c="grey", lw=0.6, ls=":"); ax.axhline(0.999, c="grey", lw=0.6, ls=":")
ax.set_xlim(0, 10); ax.set_xlabel("Time (µs)"); ax.set_ylabel("Normalised output")
ax.set_title(f"Step response: rise {R['step_response']['rise_10_90_ns']:.0f} ns, "
             f"overshoot {R['step_response']['overshoot_pct']:.1f} %")
fig.tight_layout(); fig.savefig(ROOT / "plots/step_response.png", dpi=150); plt.close(fig)

fig, ax = plt.subplots(figsize=(6.4, 3.4))
rates = [s["rate_MSPS"] for s in settle]
ax.semilogy(rates, [max(s["residual_LSB"], 1e-6) for s in settle], "o-", color="#1f5fa8")
ax.axhline(0.5, c="#c0392b", ls="--", lw=0.8); ax.text(1.05, 0.6, "½ LSB", color="#c0392b")
ax.set_xlabel("Sample rate (MSPS)"); ax.set_ylabel("Residual kick-back error (LSB)")
ax.set_title("ADC-drive settling (33 Ω / 728 pF per leg)")
fig.tight_layout(); fig.savefig(ROOT / "plots/settling_vs_rate.png", dpi=150); plt.close(fig)

fig, ax = plt.subplots(figsize=(6.4, 3.4))
ax.hist(err100 * 1e3, bins=120, color="#1f5fa8")
ax.set_xlabel("Uncalibrated error at 100 V (mV)"); ax.set_ylabel("Trials")
ax.set_title(f"Monte Carlo, {N:,} boards, 0.1 % resistors")
fig.tight_layout(); fig.savefig(ROOT / "plots/monte_carlo_100V.png", dpi=150); plt.close(fig)

(ROOT / "results/voltage_channel.json").write_text(json.dumps(R, indent=2, default=float))
print(json.dumps(R, indent=2, default=float))
