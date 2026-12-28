"""Component values and datasheet limits for the bus-voltage channel.

Signal path:
    BUS+ -> F1001 fuse -> divider (4 x 97.6k + 10k) -> ADA4807 buffer
         -> ADA4940 MFB stage A -> ADA4940 MFB stage B -> 33 ohm / 330 pF RC -> AD7380 AINB

All resistances in ohms, capacitances in farads, frequencies in hertz.
Values marked ASSUMPTION are not from a datasheet and should be replaced
with measured values once the board is built.
"""

# --- AD7380 dual 16-bit SAR ADC --------------------------------------------
ADC = dict(
    bits=16,
    vref=2.5,              # internal reference, V
    vref_tol=0.08e-2,      # +/-0.08 % max
    vref_drift_ppm=10.0,   # ppm/K max
    gain_err=0.015e-2,     # +/-0.015 % FS
    gain_drift_ppm=0.5,    # ppm/K (ASSUMPTION, typical-class value)
    offset_V=0.5e-3,       # +/-0.5 mV max at the input
    inl_lsb=2.0,           # +/-2 LSB max
    c_sample=18e-12,       # sampling capacitor per input
    t_conv=190e-9,         # conversion time (acquisition = 1/fs - t_conv)
    pin_min=-0.1,          # V, input range per pin
    pin_max=2.6,
    pin_abs_max=2.8,
)
ADC["fs_diff"] = ADC["vref"]                       # +/-Vref differential
ADC["lsb"] = 2 * ADC["vref"] / 2 ** ADC["bits"]     # 76.3 uV

FS = 2.0e6   # chosen sample rate, S/s

# --- Divider -----------------------------------------------------------------
DIV = dict(
    r_top_each=97.6e3, n_top=4,     # R1001..R1004, 1206
    r_bot=10.0e3,                   # R1005, 0603
    c_tap=43e-12,                   # C1001 at the tap -> real pole
    tol=0.1e-2, tcr_ppm=25.0,       # thin film, ERA-8AEB / ERA-3AEB class
    bus_max=100.0,
    fuse_A=0.062,                   # Littelfuse 0451.062MRL, 125 VDC
)

# --- Common-mode reference ---------------------------------------------------
VCM = dict(
    r_top=10e3, r_bot=10e3,         # R1006/R1007, Vref/2 = 1.25 V
    tol=0.1e-2, tcr_ppm=25.0,
)

# --- MFB stages (per leg of the fully differential amplifier) ---------------
# c_node_diff is connected node-to-node, so it looks like 2C to the virtual centre.
STAGE_A = dict(r_in=976.0, r_fb=1.78e3, r3=383.0, c_node_diff=1.5e-9, c_fb=12e-12,
               vos=0.4e-3, vos_drift=1.2e-6)      # ADA4940-1
STAGE_B = dict(r_in=681.0, r_fb=681.0, r3=1.96e3, c_node_diff=470e-12, c_fb=47e-12,
               vos=0.4e-3, vos_drift=1.2e-6)
BUFFER = dict(vos=125e-6, vos_drift=3.7e-6, n=2)   # ADA4807 x2 (signal + VCM)

# --- ADC drive network --------------------------------------------------------
DRIVE = dict(r_iso=33.0, c_diff=330e-12, c_cm=68e-12)

# --- Calibration (ASSUMPTIONS) -----------------------------------------------
CAL = dict(points_V=(10.0, 90.0), ref_unc=0.02e-2, delta_T=10.0)
