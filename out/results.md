# EE315 BC547 CE amplifier - minispice results

Simulated with minispice.py (Gummel-Poon, NXP BC547B model, 27 C). "According to plan" = measured resistor values + VCC = 9.196 V, transistor the right way round. Input 19.4 mVp-p at 1 kHz (as in Table 4).

| Quantity | As designed | **According to plan** | Reversed (meas. parts) | Measured day 1 | R1=2.05k | R1=2.05k reversed | Measured day 2 |
|---|---|---|---|---|---|---|---|
| V_B (V) | 1.358 | **1.372** | 1.214 | 1.200 | 2.248 | 2.238 | 2.360 |
| V_E (V) | 0.700 | **0.714** | 0.570 | 0.532 | 1.540 | 1.545 | 0.570 |
| V_C (V) | 4.352 | **4.583** | 5.918 | 6.070 | 1.563 | 1.567 | 4.600 |
| V_BE (V) | 0.658 | **0.658** | 0.644 | 0.668 | 0.708 | 0.693 | 0.680 |
| V_CE (V) | 3.652 | **3.869** | 5.347 | 5.540 | 0.022 | 0.022 | 4.700 |
| I_C (mA) | 2.11 | **2.16** | 1.53 | 1.46 | 3.57 | 3.57 | 2.15 |
| I_E (mA) | 2.12 | **2.16** | 1.73 | 1.61 | 4.67 | 4.68 | 1.73 |
| I_B (uA) | 7.2 | **7.3** | 196.3 | 150-210 | 1100.3 | 1115.2 | 1930 (KCL 2380) |
| beta = I_C/I_B | 294.2 | **295.1** | 7.8 | 7-10 | 3.2 | 3.2 | ~1 |
| v_out (mVp-p) | 101.5 | **98.4** | 85.7 | | 17.7 | 16.3 | 80.4 |
| A_v, transient | -5.23 | **-5.07** | -4.42 | | 0.91 | 0.84 | -4.14 |
| A_v, small-signal AC | -5.22 | **-5.06** | -4.41 | | 0.91 | 0.84 | |

Measured gain (-4.14) is listed under day 2, as in the report. I_C/I_E/I_B are taken from the voltages across R_C, R_E and R1/R2, like in the lab.
