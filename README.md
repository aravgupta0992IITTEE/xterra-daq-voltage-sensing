# xTerra DAQ V1: Bus Voltage-Sensing Channel

Design calculations for the **0–100 V bus voltage-sensing channel** of xTerra DAQ V1, an isolated data-acquisition board built for **Inter IIT Tech Meet 2026, IIT Guwahati**.

> **Status:** design stage. The board has not been built, so every figure here is a calculated or simulated value, not a measurement.

---

## The board in brief

DAQ V1 is a USB-powered data-acquisition board for the xTerra robot. Its main jobs are:

| Block | What it does |
|---|---|
| **Voltage / current (V/I) front end** | Samples bus voltage (0–100 V) and bus current (0–200 A, off-board shunt) **at the same instant**, 2 MSPS per channel, on one AD7380 dual 16-bit ADC |
| **Isolation** | The V/I front end sits on its own isolated island (2.5 kV rms), so the robot's power ground never touches the laptop's USB ground |
| **Temperature** | 28 NTC thermistors on a separate Thermistor Board (ADS1115 + 4 × TMUX1208), about 20 Hz per channel |
| **CAN FD** | Two isolated CAN FD buses (ADM3055E), listen-only at boot |
| **Controllers** | RP2354A handles cycle-exact ADC timing over the isolators; STM32H723 handles USB, Ethernet, CAN and the thermistors |
| **Links** | USB 2.0 High-Speed to the laptop (8 MB/s ADC stream); 100 Mbit Ethernet between robots |

```
 BUS+ ──► fuse ──► divider ──► buffer ──► MFB A ──► MFB B ──► RC ──► AD7380 AINB ┐
                                                                                  ├─► isolators ─► RP2354A ─► STM32H723 ─► USB ─► laptop
 Shunt ──► INA851 ──────────────────────────────────────────────► AD7380 AINA ────┘
           (current channel, not covered in this repo)
```

## My part: the voltage-sensing channel

I designed the bus voltage-sensing channel, from the BUS+ input terminal to the AD7380's channel B input:

1. **Input protection:** 62 mA, 125 VDC fuse (Littelfuse 0451.062MRL)
2. **Attenuator:** 4 × 97.6 kΩ + 10 kΩ divider, ratio 1/40.04
3. **Buffer and common mode:** ADA4807 buffers the divider tap; a second ADA4807 drives V<sub>CM</sub> = 1.25 V
4. **Anti-aliasing filter:** 5th-order 0.5 dB Chebyshev, built from a real pole at the divider tap plus two ADA4940 fully differential **multiple-feedback (MFB)** stages
5. **ADC drive:** 33 Ω / 330 pF network into the AD7380

The rest of the board (current channel, isolation, controllers, CAN, thermistors, power) was done by other team members and is only summarised above.

---

## Key results

All values from `calc/voltage_channel.py` (also saved to `results/voltage_channel.json`).

### Scaling and resolution

| Quantity | Value |
|---|---|
| Divider ratio | 1 / 40.04 |
| Divider current / power at 100 V | 0.25 mA / 25 mW |
| Stress per 97.6 kΩ resistor | 24.4 V, 6.1 mW |
| Gain at the ADC | 45.55 mV per bus volt |
| Resolution | **1.67 mV / LSB** (16-bit, ±2.5 V differential) |
| Full scale | 104.9 V (4.9 % headroom over 100 V) |
| Bus voltage where an ADC pin hits 2.6 V / 2.8 V abs. max | 109.3 V / 118.1 V |

### Anti-aliasing filter

| Section | Components | f<sub>0</sub> | Q |
|---|---|---|---|
| Real pole at divider tap | 43 pF with 9.75 kΩ Thevenin | 380 kHz | 0.5 |
| Stage B, ADA4940 MFB | 681 Ω / 681 Ω / 1.96 kΩ, 470 pF, 47 pF | 655 kHz | 1.12 |
| Stage A, ADA4940 MFB | 976 Ω / 1.78 kΩ / 383 Ω, 1.5 nF, 12 pF | 1016 kHz | 4.56 |
| ADC drive RC | 33 Ω, 2 × 330 pF + 68 pF per leg | 6.6 MHz | — |

**Check against an ideal 5th-order 0.5 dB Chebyshev prototype:** the high-Q pair lands within 0.1 % of the ideal frequency (Q 4.56 vs 4.54), and the other two sections within ±5 % (Q 1.12 vs 1.18). The 6.6 MHz drive pole is far enough above the corner to leave the shape intact.

| Response | Value |
|---|---|
| −3 dB corner | **1.04 MHz** (ngspice: 1.02 MHz) |
| Attenuation at 1.5 MHz / 2 MHz | −27.6 dB / −43.1 dB |
| Group delay at DC | 694 ns |
| Step: 10–90 % rise / overshoot | **462 ns / 12.6 %** |
| Settling to 0.1 % | 7.6 µs (15 samples at 2 MSPS) |

![Frequency response](plots/frequency_response.png)
![Step response](plots/step_response.png)

### Why 2 MSPS

After each conversion, the AD7380's 18 pF sampling capacitor kicks charge back onto the 728 pF per leg of the drive network (τ = 24 ns). Settling the kick-back to ½ LSB needs 8.1 τ.

| Rate | Acquisition time | Time constants | Residual | Result |
|---|---|---|---|---|
| 1 MSPS | 810 ns | 33.7 τ | ≈ 0 LSB | settles |
| **2 MSPS** | **310 ns** | **12.9 τ** | **0.004 LSB** | **settles** |
| 2.5 MSPS | 210 ns | 8.7 τ | 0.25 LSB | settles (tight) |
| 3 MSPS | 143 ns | 6.0 τ | 4.1 LSB | fails |
| 4 MSPS | 60 ns | 2.5 τ | 130 LSB | fails |

![Settling vs rate](plots/settling_vs_rate.png)

### Accuracy (0.1 %, 25 ppm/K thin-film resistors)

| Condition | Error |
|---|---|
| Uncalibrated, worst case | ±(0.69 % of reading + 113 mV) |
| Uncalibrated, RSS | ±(0.35 % + 60 mV) |
| After 2-point calibration (10 V, 90 V) | **±(0.02 % + 3.3 mV)** |
| After calibration, ±10 K drift | ±(0.19 % + 20 mV) |

The offset is dominated by the V<sub>CM</sub> divider: a V<sub>CM</sub> error is multiplied by 40 when referred to the bus.

**Monte Carlo (new):** 200,000 simulated boards with every resistor, the reference, op-amp offsets and ADC gain drawn uniformly within tolerance. At 100 V the uncalibrated error has σ = 105 mV, and 99.7 % of boards fall within ±297 mV. The worst-case stack-up (±803 mV) is a loose bound, so calibration is still needed, but most boards will sit well inside it.

![Monte Carlo](plots/monte_carlo_100V.png)

---

## Open items on the voltage channel

1. **Filter corner sits on Nyquist.** The filter was tuned for 3 MSPS; at 2 MSPS, Nyquist is 1 MHz, so rejection there is only about 1.4 dB. Retune to a ~400–500 kHz corner, or oversample and decimate in firmware.
2. **Resistor grade.** These figures assume 0.1 % thin film. With 1 % / 100 ppm/K thick film the uncalibrated error grows to about ±(6 % + 564 mV).
3. **V–I alignment.** The voltage path has ~0.7 µs group delay that the current path does not; correct it in firmware after measuring with a common step.

## Run it

```bash
pip install -r requirements.txt
python calc/voltage_channel.py
```

Component values and datasheet limits are in `calc/params.py`. Values marked **ASSUMPTION** there should be replaced with measured values once hardware exists.

## Repository layout

```
calc/params.py            component values and datasheet limits
calc/voltage_channel.py   all calculations and plots
results/                  JSON output
plots/                    figures
```
