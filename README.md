# SSSC (Static Synchronous Series Compensator) Control in Python

A dq-averaged simulation of a series-connected SSSC on a 380 V, 50 Hz line. The converter injects a controlled series voltage that holds the load voltage at 1.000 pu through load steps and grid sags/swells of ±5 %. The control structure follows the Simulink control diagram: PI voltage loop with current gate, PI DC-link loop, mode switch (V/X), and the injection law `v_inj* = (−V_p* + j·V_q*)·î`.

## Model

- **Power circuit:** grid source behind `Z_src` → series injection `v_inj` → line `Z_line` → load `Z_load`.
- **Converter:** DC-link capacitor `C_dc` supplies the injection through the converter loss `R_f`. A first-order lag `τ` represents the PWM and filter dynamics.
- **Time base:** 20 µs step, phasor (grid-synchronous dq) frame.
- **Controller:** 20 µs discrete PI loops with the gating and clamping shown in the diagram.

## Files

| File | Contents |
|---|---|
| `params.py` | All system, converter and controller parameters with their source |
| `sssc_sim.py` | Plant, controller, scenarios, injection-limit study and plots |
| `results/summary.json` | Metrics from the last run |
| `results/run_log.txt` | Console output of the last run |
| `results/scenario_timeseries.png` | Load voltage, DC-link voltage and injected voltage over the scenario |
| `results/sag_limit_curve.png` | Injection demand versus grid sag |

## Scenario

| Time (s) | Event |
|---|---|
| 0.3 | Load power +50 % |
| 0.8 | Grid voltage −5 % |
| 1.2 | Grid voltage +5 % |
| 1.6 | Grid and load return to nominal |

## Results

Settling time is the time after each event until the load voltage stays within ±2 % of 1.000 pu.

| Event | Settling time (ms) | Load voltage in window (pu) |
|---|---|---|
| Load +50 % (0.3 s) | 0.0 | 0.992 – 1.000 |
| Grid −5 % (0.8 s) | 22.3 | 0.951 – 0.991 |
| Grid +5 % (1.2 s) | 39.7 | 1.000 – 1.087 |
| Grid and load return (1.6 s) | 9.5 | 0.959 – 1.000 |

- Without compensation the load voltage ranges from 0.926 to 1.024 pu after 0.2 s.
- With compensation the DC-link voltage stays between 699.89 V and 700.11 V after start-up.
- The sag-limit study gives a maximum compensable grid sag of **5.4 %** at nominal load and **4.6 %** at +50 % load, within the ±0.2 pu per-axis injection limit. At 5 % sag and +50 % load the injection saturates and the load voltage settles at 0.991 pu.
- The +5 % swell overshoot (1.087 pu) occurs at the instant of the step, before the controller acts. The model has no sensing or PWM delay, so this peak is set by the plant response alone.

## Parameters

| Parameter | Value | Source |
|---|---|---|
| Grid voltage | 380 V line-to-line, 50 Hz | Matches `V2ref` = 310.27 V peak |
| Load voltage reference `V2_ref` | 310.2687 V peak | Diagram |
| DC-link reference `V_dc*` | 700 V | Diagram |
| PWM frequency | 10 kHz | Diagram |
| Simulink sample time | 2 µs | Diagram (powergui). Model step: 20 µs |
| Control mode | 1 (V-control) | Diagram |
| Source impedance | 0.02 + j0.063 Ω (0.2 mH) | Chosen |
| Line impedance | 0.3 + j0.30 Ω (0.95 mH) | Chosen, ~1 km LV feeder |
| Load | 5 kW, 3-phase, pf 0.9 lagging | Chosen |
| DC-link capacitor `C_dc` | 2.2 mF | Chosen, ~0.5 J at 700 V |
| Filter `L_f`, `R_f` | 3 mH, 0.1 Ω | Chosen |
| Filter capacitor `C_f` | 10 µF | Chosen (not used in the averaged model) |
| Injection lag `τ` | 0.5 ms | Chosen |
| Injection limit | ±0.2 pu per axis (62 V peak) | Chosen, typical SSSC rating |
| Voltage PI | Kp = 1.0, Ki = 110 | Chosen |
| DC-link PI | Kp = 3.7, Ki = 83 | Chosen (ω_n ≈ 31 rad/s, ζ ≈ 0.7) |
| Current gate `I_on` | 0.5 A | Chosen |
| X-mode reactance `X_c` | 1.0 Ω | Chosen (mode 1 is active) |

### Design notes

- A 9 mH line (X ≈ 3.1 Ω) cannot hold 1.000 pu at 5 % sag with a ±0.2 pu injection limit, because the required quadrature injection exceeds 62 V. The 1 km feeder value keeps the 5 % sag within the limit.
- The DC link has no external energy source, so in steady state the injection is quadrature to the line current, `Re(v_inj·conj(î)) ≈ 0`. The sag-limit study applies this condition.
- Voltage-loop gains were chosen from a sweep over Kp ∈ {0.5, 1, 2} and Ki ∈ {30, 60, 110, 200}. A larger Ki shortens the settling time. The swell overshoot is unchanged by the gains.

## Run

```powershell
python -m pip install numpy scipy matplotlib
python sssc_sim.py
```

Video: https://www.youtube.com/watch?v=0ou74zetuW8
