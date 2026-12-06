"""Parameters for the SSSC replication (phasor / dq-averaged model, 380 V, 50 Hz).

GIVEN   = read from the Simulink model diagrams / video description.
ASSUMED = chosen here for a 380 V, 5 kW, 50 Hz test system (no original .slx on disk).
See README.md, section "Parameters", for the reasoning behind each ASSUMED value.
"""
import numpy as np

# --- System ---------------------------------------------------------------
F_GRID = 50.0                                # Hz                       ASSUMED
W_GRID = 2 * np.pi * F_GRID
V_LL_RMS = 380.0                             # V, line-to-line          ASSUMED
V_PEAK = V_LL_RMS * np.sqrt(2 / 3)           # 310.27 V phase peak      matches GIVEN V2ref

# Grid source impedance (behind Z_source)
R_SRC, L_SRC = 0.02, 0.2e-3                  # ohm, H                   ASSUMED
Z_SRC = R_SRC + 1j * W_GRID * L_SRC

# Transmission line between B1s and B2: ~1 km LV feeder, X ~ 0.3 ohm/km
# (a first attempt with L = 9 mH, X = 3.1 ohm could not hold 1.000 pu at 5 % sag;
#  see README "Design notes").
R_LINE, L_LINE = 0.3, 0.95e-3                # ohm, H                   ASSUMED
Z_LINE = R_LINE + 1j * W_GRID * L_LINE

# Load (per phase). Total 5 kW at pf 0.9 lagging.
P_LOAD_TOTAL = 5000.0                        # W                        ASSUMED
PF_LOAD = 0.9
P_LOAD_PH = P_LOAD_TOTAL / 3
Q_LOAD_PH = P_LOAD_PH * np.tan(np.arccos(PF_LOAD))

# --- SSSC converter -------------------------------------------------------
VDC_REF = 700.0                              # V                        GIVEN (Vdcref)
V2_REF = 310.2687007525359                   # V peak, phase            GIVEN (V2ref)
F_PWM = 10e3                                 # Hz                       GIVEN
TS_MODEL = 2e-6                              # s (Simulink powergui)    GIVEN
DT = 20e-6                                   # s, averaged sim step     ASSUMED
MODE = 1                                     # 1 = V-control, 0 = X-control   GIVEN

C_DC = 2.2e-3                                # F                        ASSUMED
L_F = 3.0e-3                                 # H                        ASSUMED
R_F = 0.1                                    # ohm                      ASSUMED
C_F = 10e-6                                  # F (not in phasor model)  ASSUMED
TAU_INJ = 0.5e-3                             # s, PWM + filter lag      ASSUMED

# Injection limit: +/-0.2 pu on each axis of the current frame (the diagram's
# "PI, +/-V_max" blocks). Magnitude can reach 0.28 pu when both axes saturate.
V_AXIS_MAX = 0.2 * V_PEAK                    # 62.05 V                  ASSUMED

# --- Controller (discrete PI, gains ASSUMED, tuned in sssc_sim.py) --------
KP_V, KI_V = 1.0, 110.0                      # voltage loop (V_q)
KP_DC, KI_DC = 3.7, 83.0                     # DC-link loop (V_p)
I_ON = 0.5                                   # A peak, gate for V loop  ASSUMED
XC = 1.0                                     # ohm, X-mode reactance    ASSUMED
EPS = 1e-3                                   # A, avoids divide by 0 in i/(|i|+eps)

# --- Scenario schedule (times in s) ---------------------------------------
T_END = 2.0
LOAD_EVENTS = [(0.3, 1.5), (1.6, 1.0)]       # (time, load power scale)
GRID_EVENTS = [(0.8, -0.05), (1.2, +0.05), (1.6, 0.0)]  # (time, grid deviation)
