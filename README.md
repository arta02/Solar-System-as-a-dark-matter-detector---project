# Flyby removal comparison — 100 Myr

# Objective

Assess whether earlier removal of outgoing stellar flybys reduces the computational cost of the overlapping-flyby model while preserving the relevant orbital perturbations of a Sun–Neptune system in a Milky Way core environment.

# Setup for 5 configurations
-Same encounter catalogue (8,196,714 arrivals over 100 Myr), 
-same initial Neptune orbit (a = 30.069 AU), 
-IAS15,
-30,000 AU entry radius, 
-10 yr output interval, 
-and neglected mutual stellar flyby gravity while retaining flyby interactions with the Sun and Neptune. 
-Stellar arrivals were handled at their catalogue times. 
The reference is the existing 30,000 AU outgoing removal criterion.

The fixed-radius methods remove outgoing objects at 20,000, 15,000 or 10,000 AU. The adaptive method uses a relative tidal-strength proxy proportional to M/r^3 and additional distance and removal conditions. These adaptive tolerances are experimental and do not bound accumulated orbital error.

# Results

| Method | Slurm job | Node | Elapsed | Maximum active | Final active | Final Δa/a | Peak absolute Δa/a | First sampled crossing (yr) | Δa/a at crossing |
|---|---|---|---|---:|---:|---:|---:|---:|---:|
| Reference (30,000 AU) | 61887714_1 | asterix207 | 05:11:58 | 150 | 95 | 0.2054228571 | 0.2056669933 | 310000 | 0.0014007174 |
| 20,000 AU | 61887714_2 | asterix248 | 02:11:49 | 115 | 68 | 2.7268562500 | 3.1300109904 | 310000 | 0.0014115042 |
| 15,000 AU | 61887732_3 | asterix219 | 02:03:25 | 102 | 47 | 0.2180660695 | 0.2842061428 | 310000 | 0.0014168883 |
| 10,000 AU | 61887732_4 | asterix219 | 01:56:55 | 88 | 41 | 0.1128551736 | 0.1267896896 | 310000 | 0.0014056942 |
| Adaptive | 61887790_5 | asterix219 | 02:20:00 | 134 | 73 | 0.4069322416 | 0.4359955301 | 310000 | 0.0013923619 |


# Preliminary interpretation

-Earlier removal reduces the peak active population and observed runtime.
-All configurations reproduce the same first sampled crossing of |Δa/a| > 10^-3 in this shared realization.
-The 100 Myr endpoints and peak perturbations differ substantially. The 15,000 AU case is closest at the endpoint, but this alone does not establish accuracy.

# Full trajectory analysis

Each history contains 10,000,001 samples at 10 yr intervals. 
Method | Mean active stars | Mean absolute difference | RMSE vs reference | Maximum difference in first 1 Myr | First difference > 10⁻³ (Myr) |
|---|---:|---:|---:|---:|---:|
| Reference | 96.1757 | 0 | 0 | 0 | — |
| 20k AU | 72.4114 | 1.122118 | 1.690987 | 3.0690e-4 | 1.214100 |
| 15k AU | 58.3537 | 0.126855 | 0.150021 | 3.0934e-4 | 1.348630 |
| 10k AU | 51.1315 | 0.056331 | 0.068883 | 1.7488e-4 | 1.554430 |
| Adaptive | 78.8422 | 0.153879 | 0.187353 | 8.7825e-5 | 1.214100 |

The 10k method has the lowest RMSE over 100 Myr, while the adaptive method has the smallest maximum discrepancy over the first 1 Myr. 
# Strong encounter at 57.437 Myr

All five histories show a jump between 57,437,280 and 57,437,290 yr. Likely perturber: mass 1.302659 M, speed 343.661 km/s, impact parameter 6.822 AU, nominal periapsis 6.805 AU, and predicted periapsis time 57,437,284.57 yr.

# Relation to Brown & Rein (2022)
Their successive-flyby Milky Way core simulations report a critical-perturbation waiting time of (1.54 ± 0.91) Myr across an ensemble. Our 0.310 Myr crossing is one realization with a different encounter treeatment.

# Issue and next steps

A prior 1 Gyr run failed at approximately 454.79 Myr on asterix201 (exit code 7:0). From rebound this return 7 error means that a collison occured, but that is unconfirmed. The successful 100 Myr tests do not demonstrate that the earlier failure has been resolved.

1. Run 10 independent catalogues for 10 Myr each, with reference, 10k, 15k and adaptive removal for every seed.
2. Compare the ensemble results with Brown & Rein, taking account of differences in encounter modelling and threshold definitions.

