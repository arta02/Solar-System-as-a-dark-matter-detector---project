#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <errno.h>

#include "rebound.h"

#define PI 3.141592653589793238462643383279502884
#define KMS_TO_AU_PER_YR (365.25 * 86400.0 / 149597870.7)
#define NEPTUNE_MASS 5.15e-5
#define NEPTUNE_A 30.069
#define NEPTUNE_E 0.0086
#define THRESHOLD 1e-3
static const double G = 39.476926421373001;

typedef struct {
    double initial_phase_rad;
    double duration_yr;
    double dt_yr;
    double boundary_au;
} Params;

typedef struct {
    double time;
    double mass;
    double speed_kms;
    double b;
    double nominal_q;
    double inc;
    double node;
    double periapsis;
} Event;


/* Error handling */
static void fail(const char *message)
{
    fprintf(stderr, "ERROR: %s\n", message);
    exit(EXIT_FAILURE);
}


/* Command-line parameters (same as the Python generator). */

static double parse_number(const char *value)
{
    char *end;
    errno = 0;
    const double x = strtod(value, &end);
    if (errno || end == value || *end != '\0' || !isfinite(x))
        fail("Invalid numeric command-line argument");
    return x;
}

static void usage(const char *program)
{
    printf("Usage: %s [-i flybys.csv] [-o core_history.csv] "
           "[-duration 100000] [-dt 0.25] "
           "[-boundary 30000] [-phase 2.2600019972935397]\n", program);
    printf("Units: years, AU, solar masses; phase in radians.\n");
}

static Params parse_args(int argc, char **argv,
                         const char **input, const char **output)
{
    Params p = {
        .initial_phase_rad = 2.2600019972935397,
        .duration_yr = 100000.0,
        .dt_yr = 0.25,
        .boundary_au = 30000.0
    };
    *input = "flybys.csv";
    *output = "core_history.csv";

    for (int i = 1; i < argc; i++) {
        const char *flag = argv[i];
        if (strcmp(flag, "-h") == 0 || strcmp(flag, "--help") == 0) {
            usage(argv[0]);
            exit(EXIT_SUCCESS);
        }
        if (i + 1 >= argc)
            fail("Missing command-line argument value");
        const char *value = argv[++i];

        if (strcmp(flag, "-i") == 0)
            *input = value;
        else if (strcmp(flag, "-o") == 0)
            *output = value;
        else if (strcmp(flag, "-phase") == 0)
            p.initial_phase_rad = parse_number(value);
        else if (strcmp(flag, "-duration") == 0)
            p.duration_yr = parse_number(value);
        else if (strcmp(flag, "-dt") == 0)
            p.dt_yr = parse_number(value);
        else if (strcmp(flag, "-boundary") == 0)
            p.boundary_au = parse_number(value);
        else {
            fprintf(stderr, "Unknown option: %s\n", flag);
            usage(argv[0]);
            exit(EXIT_FAILURE);
        }
    }

    if (!(p.dt_yr > 0.0 &&
          p.boundary_au > 0.0 && p.duration_yr > 0.0))
        fail("Invalid simulation parameters");
    if (strcmp(*input, *output) == 0)
        fail("Input and output paths must differ");

    return p;
}


/* Read stellar encounter catalogue */

static Event *read_events(const char *path, size_t *count)
{
    FILE *f = fopen(path, "r");
    size_t capacity = 1024;
    *count = 0;
    Event *events = malloc(capacity * sizeof(Event));

    if (!events)
        fail("Event allocation failed");

    char line[2048];

    /* Skip CSV header */
    fgets(line, sizeof(line), f);

    while (fgets(line, sizeof(line), f)) {

        if (line[0] == '\n' || line[0] == '\r')
            continue;

        Event e = {0};

        int fields = sscanf(
            line,
            "%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf",
            &e.time,
            &e.mass,
            &e.speed_kms,
            &e.b,
            &e.nominal_q,
            &e.inc,
            &e.node,
            &e.periapsis
        );

        if (fields != 8)
            fail("Malformed event row");

        if (*count > 0 &&
            e.time <= events[*count - 1].time)
            fail("Event times must increase strictly");

        if (*count == capacity) {

            capacity *= 2;

            Event *temp = realloc(
                events,
                capacity * sizeof(Event)
            );

            if (!temp)
                fail("Event reallocation failed");

            events = temp;
        }

        events[*count] = e;
        (*count)++;
    }

    fclose(f);

    return events;
}


/* Add an incoming stellar flyby */

static void add_flyby(
    struct reb_simulation *sim,
    const Event *e,
    double boundary_au
)
{
    const struct reb_particle sun = sim->particles[0];
    const double v_inf =e->speed_kms * KMS_TO_AU_PER_YR;
    const double abs_a =sim->G * (sun.m + e->mass) /(v_inf * v_inf);
    const double ecc = hypot(1.0, e->b / abs_a);
    const double semilatus_rectum = e->b * e->b / abs_a;
    const double cos_f =(semilatus_rectum / boundary_au - 1.0) / ecc;

    if (cos_f < -1.0 - 1e-12 ||
        cos_f >  1.0 + 1e-12)
        fail("Star cannot cross the entry boundary");

    const double inbound_f =
        -acos(fmax(-1.0, fmin(1.0, cos_f)));

    const struct reb_particle star =reb_particle_from_orbit(
            sim->G,
            sun,
            e->mass,
            -abs_a,
            ecc,
            e->inc,
            e->node,
            e->periapsis,
            inbound_f
        );

    reb_simulation_add(sim, star);
}


/* Remove outgoing stars */
static void remove_departed_stars(
    struct reb_simulation *sim,
    double boundary_au
)
{
    const double radius_sq_max =
        boundary_au * boundary_au;
    /* Walk backwards to preserve Sun and Neptune indices */
    for (size_t i = sim->N; i-- > 2;) {
        const struct reb_particle *sun = &sim->particles[0];

        const struct reb_particle *star = &sim->particles[i];
        const double dx = star->x - sun->x;
        const double dy = star->y - sun->y;
        const double dz = star->z - sun->z;
        const double radius_sq =dx * dx + dy * dy + dz * dz;
        const double radial_motion =dx * (star->vx - sun->vx)+ dy * (star->vy - sun->vy)+ dz * (star->vz - sun->vz);
        if (radius_sq >= radius_sq_max &&
            radial_motion > 0.0)
            reb_simulation_remove_particle(sim, i);
    }
}

/* Calculate Neptune's semimajor axis */
static double neptune_semimajor_axis(
    struct reb_simulation *sim
)
{
    const struct reb_orbit orb= reb_orbit_from_particle(
            sim->G,
            sim->particles[1],
            sim->particles[0]
        );

    return orb.a;
}


/* Main simulation */

static void run(
    const Params *p,
    const Event *events,
    size_t event_count,
    bool no_flybys,
    const char *out_name
)
{
   // const double raw_steps =p->duration_yr / p->dt_yr;

   // const size_t steps =(size_t)llround(raw_steps);

   // if (fabs(raw_steps - (double)steps) > 1e-9)
     //   fail("Duration must be a multiple of the output step");
const size_t steps = (size_t)ceil(p->duration_yr / p->dt_yr);

    struct reb_simulation *sim = reb_simulation_create();
    if (!sim)
        fail("REBOUND allocation failed");
    sim->G =G;
reb_simulation_set_integrator(sim, "ias15");
sim->exact_finish_time = 1;
    /* Add the Sun */

    struct reb_particle sun = {0};

    sun.m = 1.0;

    reb_simulation_add(sim, sun);

    /* Add Neptune */

    const double f0 =
        reb_M_to_f(
            NEPTUNE_E,
            p->initial_phase_rad
        );

    const struct reb_particle neptune =
        reb_particle_from_orbit(
            sim->G,
            sim->particles[0],
            NEPTUNE_MASS,
            NEPTUNE_A,
            NEPTUNE_E,
            0.0,
            0.0,
            0.0,
            f0
        );

    reb_simulation_add(sim, neptune);
    /*Optimize gravitational calc*/
    #ifdef NO_STAR_STAR
    sim->N_active = 2;
    sim->testparticle_type = 1;
    #endif

    reb_simulation_move_to_com(sim);

    const double a0 =
        neptune_semimajor_axis(sim);

    /* Open output CSV */

    FILE *out = fopen(out_name, "w");

    if (!out)
        fail("Cannot open output file");

    fprintf(
        out,
        "time_yr,signed_delta_a_over_a0,active_stars\n"
    );

    fprintf(out, "0,0,0\n");

    size_t event_index = 0;
    size_t added = 0;
    size_t max_active = 0;

    double max_abs = 0.0;
    double last_delta = 0.0;

    double first_cross_time = NAN;
    double first_cross_value = NAN;

    const size_t progress_steps =
        (size_t)llround(10000.0 / p->dt_yr);


    /* Integration loop */

   /* for (size_t step = 1; step <= steps; step++) {

        const double target =
            (double)step * p->dt_yr;

        if (reb_simulation_integrate(sim, target)
            != REB_STATUS_SUCCESS) {

            fprintf(
                stderr,
                "IAS15 stopped early at year %.17g\n",
                target
            );

            exit(EXIT_FAILURE);
        }

        remove_departed_stars(
            sim,
            p->boundary_au
        );


        /* Add arriving stars after integration */

       /* if (!no_flybys) {

            while (
                event_index < event_count &&
                events[event_index].time < target + 1e-10
            ) {

                if (fabs(
                    events[event_index].time - target
                ) > 1e-9)
                    fail("Unexpected catalogue event time");

                add_flyby(
                    sim,
                    &events[event_index],
                    p->boundary_au
                );

                event_index++;
                added++;
            }
        }*/
/* Integration loop */

for (size_t step = 1; step <= steps; step++) {

    const double target = fmin(
        (double)step * p->dt_yr,
        p->duration_yr
    );

    /* Integrate to each stellar arrival within the interval */

    while (!no_flybys &&
           event_index < event_count &&
           events[event_index].time <= target) {

        const double event_time = events[event_index].time;

        if (event_time < sim->t)
            fail("Event time is before current simulation time");

        if (event_time > sim->t) {

            if (reb_simulation_integrate(sim, event_time)
                != REB_STATUS_SUCCESS)
                fail("IAS15 integration failed before stellar arrival");
        }

        remove_departed_stars(sim, p->boundary_au);

        add_flyby(sim, &events[event_index], p->boundary_au);

        event_index++;
        added++;

        const size_t active = sim->N - 2;

        if (active > max_active)
            max_active = active;
    }

    /* Integrate to the regular output time */

    if (sim->t < target) {

        if (reb_simulation_integrate(sim, target)
            != REB_STATUS_SUCCESS)
            fail("IAS15 integration failed");
    }

    remove_departed_stars(sim, p->boundary_au);

        /* Calculate Neptune's perturbation */

        const size_t active = sim->N - 2;

        if (active > max_active)
            max_active = active;

        const double a =
            neptune_semimajor_axis(sim);

        last_delta = (a - a0) / a0;

        max_abs = fmax(max_abs, fabs(last_delta));

        fprintf(
            out,
            "%.17g,%.17g,%zu\n",
            target,
            last_delta,
            active
        );

        /* First threshold crossing */

        if (isnan(first_cross_time) &&
            fabs(last_delta) > THRESHOLD) {

            first_cross_time = target;
            first_cross_value = last_delta;
        }


        /* Progress every 10,000 years */

        if (progress_steps &&
            step % progress_steps == 0) {

            fprintf(
                stderr,
                "Year %.17g | stars added: %zu\n",
                target,
                added
            );
        }
    }

    fclose(out);


    /* Print simulation summary */

    printf(
        "Initial Neptune phase (deg): %.17g\n",
        p->initial_phase_rad * 180.0 / PI
    );

    printf("Initial a (AU): %.17g\n", a0);

    printf("Stars added: %zu\n", added);

    printf(
        "Max simultaneously active: %zu\n",
        max_active
    );

    printf(
        "Stars still active: %zu\n",
        (size_t)(sim->N - 2)
    );

    printf(
        "Final signed delta a/a0: %.17g\n",
        last_delta
    );

    printf(
        "Peak |delta a/a0|: %.17g\n",
        max_abs
    );

    if (isfinite(first_cross_time)) {

        printf(
            "First sampled crossing: %.17g yr; "
            "delta a/a0 = %.17g\n",
            first_cross_time,
            first_cross_value
        );

    } else {

        printf(
            "No sampled crossing of 1e-3 in %.17g yr.\n",
            p->duration_yr
        );
    }

    printf("Output: %s\n", out_name);

    reb_simulation_free(sim);
}


/* Program entry point */

int main(int argc, char **argv)
{
    const char *input;
    const char *output;
    const Params p = parse_args(argc, argv, &input, &output);

    size_t event_count = 0;
    Event *events = read_events(input, &event_count);

    run(
        &p,
        events,
        event_count,
        false,
        output
    );

    free(events);

    return EXIT_SUCCESS;
}
