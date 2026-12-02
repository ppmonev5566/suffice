# suffice

A tiny, purpose-built circuit simulator ("mini SPICE") for **one** circuit: the
EE315 BC547 common-emitter amplifier (voltage-divider bias, unbypassed R_E,
10 kΩ load). It is not a general simulator and does not try to be.

```
VCC = 9 V
R1 = 5.6k (VCC→B), R2 = 1k (B→GND), RC = 2.2k, RE = 330 Ω (no bypass cap)
C1 = C2 = 10 µF coupling, RL = 10k, input 1 kHz sine
Q1 = BC547B (NXP Gummel-Poon model)
```

## Visual viewer

```
python3 viewer.py
```

Opens http://127.0.0.1:8766/. From WSL, if no browser opens, paste that URL
into a Windows browser. Stop it with `Ctrl+C`.

- **Live schematic:** wires are colored by node voltage and moving dots show
  current flow, animated through the input cycle. Hover any component for its
  current, voltage and power at that instant.
- **Side panel:** edit V_CC, the resistors, v_in and the frequency, or flip the
  transistor around; the circuit re-simulates in under a second. Every result
  sits next to the day-1 and day-2 measurements from the report.
- **Charts:** input/output waveform, I_C vs I_B over the cycle (its slope is
  the small-signal β), DC/AC load lines with the simulated and
  measured Q-points plus the moving operating point, and gain vs frequency.
- **Presets** for each configuration below. The URL keeps the parameters, so a
  link reopens the same circuit.

Options: `--port 8800`, `--no-browser`.

## What it does

- **DC operating point:** Newton-Raphson on the KCL equations with source stepping.
- **AC small-signal:** linearises about the Q-point and sweeps |A_v| from 1 Hz to 100 kHz.
- **Transient:** trapezoidal integration with a full nonlinear solve every 5 µs.

The transistor is the Gummel-Poon model with the NXP BC547B parameters, the
same `.model` card LTspice ships. Junction capacitances are left out; they only
matter in the MHz range.

Pure Python standard library, no dependencies. For the static report figures
and tables, run:

```
python3 minispice.py
```

The script writes these files to `out/`:

| File | Contents |
|---|---|
| `results.md` | Simulated vs measured Q-point and gain for all configurations |
| `fig_waveform_plan.*` | v_in / v_out at 1 kHz, "according to plan" |
| `fig_loadlines.*` | DC/AC load lines with simulated and measured Q-points |
| `fig_gain_vs_freq.*` | \|A_v\| vs frequency, normal vs reversed transistor |
| `tran_*.csv` | Raw transient waveforms |

## Configurations simulated

1. As designed (nominal parts)
2. **According to plan**: measured parts, transistor the right way round
3. Transistor reversed (C and E swapped), measured parts. Compare with day 1
4. Day 2: R1 = 2.05 kΩ, normal orientation
5. Day 2: R1 = 2.05 kΩ, reversed

## Cross-check with a real SPICE

`ee315.cir` is the same circuit as a netlist for LTspice (File → Open) or
ngspice (`ngspice -b ee315.cir`). Edit the `.param` line to switch component
values, and swap the commented `Q1` line to reverse the transistor.

LTspice 26.1.1 on the as-designed circuit agrees with minispice to within
0.01% on every quantity:

| Quantity | LTspice | minispice |
|---|---|---|
| V_B | 1.35747 V | 1.35754 V |
| V_E | 0.69950 V | 0.69957 V |
| V_C | 4.35239 V | 4.35199 V |
| I_C | 2.11251 mA | 2.11273 mA |
| I_B | 7.1817 µA | 7.1825 µA |
| v_out (p-p, 19.4 mVp-p in) | 101.527 mV | 101.521 mV |

All numbers produced here are **simulation results**, not measurements.
