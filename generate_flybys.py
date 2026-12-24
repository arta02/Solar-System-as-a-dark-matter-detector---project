import argparse
import json
import math
import secrets
import time
from pathlib import Path

import astropy
import numpy as np
import scipy
from astropy import constants as const
from astropy import units as u
from scipy.stats import norm

# Defaults shared with flyby_100k.c (AU, yr, solar masses).
DURATION_YR = 100000.0
DT_YR = 0.25
G = const.G.to(
    u.au**3 / (u.M_sun * u.yr**2)
)
BOUNDARY_AU = 30000.0

# Match the checked-in Python sampling model.
DENSITY_PC3 = 10000
B_MAX = 20000.0
MASS_MIN = 0.01
MASS_MAX = 10.0
MAXWELL_SCALE_KMS = 170.0  

HEADER = (
    "entry_time_yr,mass_msun,v_inf_kms,b_au,nominal_q_au,"
    "inclination_rad,node_rad,periapsis_rad"
)


def parse_args():
    parser = argparse.ArgumentParser(description="Generate a random stellar flyby catalogue.")
    parser.add_argument("output", nargs="?", type=Path, default=Path("flybys.csv"),
                        help="Output CSV path (default: flybys.csv)")
    parser.add_argument("--seed", type=int, default=None,
                    help="Random seed (default: generated from system clock)")
    parser.add_argument("--duration", type=float, default=DURATION_YR,
                        help="Simulation duration in years (default: 100000)")
    parser.add_argument("--boundary", type=float, default=BOUNDARY_AU,
                        help="Simulation boundary in AU (default: 30000)")
    parser.add_argument("--dt", type=float, default=DT_YR)    
    return parser.parse_args()


def clock_seed():
    return time.time_ns() ^ secrets.randbits(128)

def sample_masses(rng, count):
    # Chabrier below 1 solar mass, Salpeter above, in log10(mass).
    chabrier = norm(loc=np.log10(0.079), scale=0.69)
    slope = 1.35
    tail_end = MASS_MAX ** (-slope)
    low_edge = chabrier.cdf(np.log10(MASS_MIN))
    low_area = chabrier.cdf(0.0) - low_edge
    high_area = chabrier.pdf(0.0) * (1 - tail_end) / (slope * np.log(10))

    draws = rng.uniform(0, low_area + high_area, size=count)
    low = draws < low_area
    log_masses = np.empty(count)
    log_masses[low] = chabrier.ppf(low_edge + draws[low])
    fraction = (draws[~low] - low_area) / high_area
    log_masses[~low] = -np.log10(1 - fraction * (1 - tail_end)) / slope
    return 10 ** log_masses


def generate(params, seed):
    duration = params["duration_yr"]
    dt = params["dt_yr"]
    boundary = params["boundary_au"]

    if not (all(math.isfinite(x) for x in (duration, dt, boundary))
            and duration > 0 and dt > 0  and boundary > B_MAX):
        raise ValueError("Invalid duration, dt, or boundary")
    n_steps = round(duration / dt)
    if not math.isclose(duration / dt, n_steps, rel_tol=0, abs_tol=1e-9):
        raise ValueError("Duration must be a multiple of dt")

    scale = MAXWELL_SCALE_KMS
    mean_speed = scale * math.sqrt(8 / math.pi)
    # Astropy unit conversions for the encounter rate.
    density = DENSITY_PC3 / u.pc**3
    b_max = B_MAX * u.au
    mean_velocity = mean_speed * u.km / u.s
    gamma = (density * math.pi * b_max**2 * mean_velocity).to_value(1 / u.yr)
    probability = gamma * dt
    if not 0 <= probability <= 1:
        raise ValueError("Encounter probability must lie in [0, 1]")

    # Independent random streams for timing and stellar properties.
    timing_seed, flyby_seed = np.random.SeedSequence(seed).spawn(2)
    timing_rng = np.random.default_rng(timing_seed)
    flyby_rng = np.random.default_rng(flyby_seed)

    # Each step accepts at most one arrival, as required by the current C
    accepted_steps = []
    chunk_steps = 1000000
    for start in range(0, n_steps, chunk_steps):
        count = min(chunk_steps, n_steps - start)
        hits = np.flatnonzero(timing_rng.random(count) < probability)
        accepted_steps.append(start + hits + 1)

    entry_times = np.concatenate(accepted_steps) * dt if accepted_steps else np.empty(0)
    count = len(entry_times)
    mass = sample_masses(flyby_rng, count)
    speed = np.linalg.norm(flyby_rng.normal(0, scale, size=(count, 3)), axis=1)
    b = B_MAX * np.sqrt(flyby_rng.random(count))
    inc = np.arccos(flyby_rng.uniform(-1, 1, count))
    node = flyby_rng.uniform(0, math.tau, count)
    periapsis = flyby_rng.uniform(0, math.tau, count)

    # Nominal two-body periapsis; C reconstructs the same hyperbola.
    total_mass = (1.0 + mass) * u.M_sun
    velocity = speed * u.km / u.s
    abs_a = (G * total_mass / velocity**2).to(u.au)
    impact_parameter = b * u.au
    eccentricity = np.hypot(1,(impact_parameter / abs_a).to_value(u.one))
    nominal_q = (impact_parameter**2 / abs_a / (1 + eccentricity)).to_value(u.au)
    events = np.column_stack(
        (entry_times, mass, speed, b, nominal_q, inc, node, periapsis)
    )
    return events, gamma


def main():
    args = parse_args()
    params = {
        "duration_yr": args.duration,
        "boundary_au": args.boundary,
         "dt_yr": args.dt,
    }
    events_path = args.output
    seed_path = events_path.with_name(events_path.stem + "_seed.json")
    # Always generate a fresh seed from the system clock.
    #seed = clock_seed()
    seed=args.seed if args.seed is not None else clock_seed()

    events, gamma = generate(params, seed)

    np.savetxt(events_path, events, delimiter=",", header=HEADER,
               comments="", fmt="%.17g")
    metadata = {
        "seed": str(seed),
        "numpy_version": np.__version__,
        "scipy_version": scipy.__version__,
        "astropy_version": astropy.__version__,
        "duration_yr": params["duration_yr"],
        "dt_yr": params["dt_yr"],
        "boundary_au": params["boundary_au"],
        "density_pc3": DENSITY_PC3,
        "b_max_au": B_MAX,
        "mass_min_msun": MASS_MIN,
        "mass_max_msun": MASS_MAX,
        "velocity_component_std_kms": MAXWELL_SCALE_KMS,
        "gamma_per_yr": gamma,
        "event_count": len(events),
    }
    seed_path.write_text(json.dumps(metadata, indent=2) + "\n")

    print(f"Seed: {seed}")
    print(f"Encounter rate: {gamma:.8f} per year")
    print(f"Flybys: {len(events):,} (expected {gamma * params['duration_yr']:,.1f})")
    print(f"Saved {events_path} and {seed_path}")


if __name__ == "__main__":
    main()
