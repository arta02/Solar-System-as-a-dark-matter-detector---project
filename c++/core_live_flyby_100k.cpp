#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>


//extern "C" {
#include "rebound.h"
//}
using namespace std;
namespace {
constexpr double PI = 3.141592653589793238462643383279502884;
constexpr double KMS_TO_AU_PER_YR = 365.25 * 86400.0 / 149597870.7;
constexpr double NEPTUNE_MASS = 5.15e-5;
constexpr double NEPTUNE_A = 30.069;
constexpr double NEPTUNE_E = 0.0086;
constexpr double THRESHOLD = 1e-3;

struct Params {
    double G = 0;
    double initial_phase_rad = 0;
    double duration_yr = 100000;
    double dt_yr = 0.25;
    double boundary_au = 30000;
};
struct Event {
    double time = 0;
    double mass = 0;
    double speed_kms = 0;
    double b = 0;
    double nominal_q = 0;
    double inc = 0;
    double node = 0;
    double periapsis = 0;
};

Params read_params(const string& path) {
    ifstream f(path);
    if (!f) throw runtime_error("Cannot read " + path);
    Params p;
   // bool got_g = false, got_phase = false;
    for (string line; getline(f, line); ) {
        auto pos = line.find('=');
        if (pos == string::npos) continue;
        const string key = line.substr(0, pos);
        double v = stod(line.substr(pos + 1));
        if (key == "G") { p.G = v; /*got_g = true;*/ }
        else if (key == "initial_phase_rad") { p.initial_phase_rad = v; /*got_phase = true;*/ }
        else if (key == "duration_yr") p.duration_yr = v;
        else if (key == "dt_yr") p.dt_yr = v;
        else if (key == "boundary_au") p.boundary_au = v;
    }
   /* if (!got_g || !got_phase || p.G <= 0 || p.dt_yr <= 0 || p.boundary_au <= 0)
        throw runtime_error("Invalid or incomplete parameter file: " + path);
    */return p;
}

vector<Event> read_events(const string& path) {
    ifstream f(path);
    if (!f) throw runtime_error("Cannot read " + path);
    vector<Event> events;
    string line;
    getline(f, line); // header
    while (getline(f, line)) {
        if (line.empty()) continue;
        replace(line.begin(), line.end(), ',', ' ');
        istringstream s(line);
        Event e;
       s >> e.time >> e.mass >> e.speed_kms >> e.b >> e.nominal_q
                >> e.inc >> e.node >> e.periapsis;
            //throw runtime_error("Malformed event row: " + line);
       /* if (!isfinite(e.time) || !(e.mass > 0) || !(e.speed_kms > 0) || !(e.b >= 0))
            throw runtime_error("Invalid event parameters");*/
        if (!events.empty() && e.time <= events.back().time)
            throw runtime_error("Event times must increase strictly");
        events.push_back(e);
    }
    return events;
}

void add_flyby(reb_simulation* sim, const Event& e, double boundary_au) {
    const reb_particle sun = sim->particles[0];
    const double v_inf = e.speed_kms * KMS_TO_AU_PER_YR;
    const double abs_a = sim->G * (sun.m + e.mass) / (v_inf * v_inf);
    const double ecc = hypot(1.0, e.b / abs_a);
    const double semilatus_rectum = e.b * e.b / abs_a;
    const double cos_f = (semilatus_rectum / boundary_au - 1.0) / ecc;
    if (cos_f < -1.0 - 1e-12 || cos_f > 1.0 + 1e-12)
        throw runtime_error("Star cannot cross the specified entry boundary");
    const double inbound_f = -acos(clamp(cos_f, -1.0, 1.0));
    const reb_particle star = reb_particle_from_orbit(sim->G, sun, e.mass,
                          -abs_a, ecc, e.inc, e.node, e.periapsis, inbound_f);
    reb_simulation_add(sim, star);
}

void remove_departed_stars(reb_simulation* sim, double boundary_au) {
    const double radius_sq_max = boundary_au * boundary_au;
    // Walk backwards so removing flybys never changes the Sun / Neptune indices.
    for (size_t i = sim->N; i-- > 2;) {
        const reb_particle& sun = sim->particles[0];
        const reb_particle& star = sim->particles[i];
        const double dx = star.x - sun.x, dy = star.y - sun.y, dz = star.z - sun.z;
        const double radius_sq = dx * dx + dy * dy + dz * dz;
        const double radial_motion = dx * (star.vx - sun.vx)
                                   + dy * (star.vy - sun.vy)
                                   + dz * (star.vz - sun.vz);
        if (radius_sq >= radius_sq_max && radial_motion > 0)
            reb_simulation_remove_particle(sim, i);
    }
}

double neptune_semimajor_axis(reb_simulation* sim) {
    const reb_orbit orb = reb_orbit_from_particle(sim->G, sim->particles[1], sim->particles[0]);
    return orb.a;
}

void run(const Params& p, const vector<Event>& events,
         double years, bool no_flybys, const string& out_name) {
    if (!(years > 0) || years > p.duration_yr + 1e-9)
        throw runtime_error("Years must be between 0 and the generated catalogue duration");
    const double raw_steps = years / p.dt_yr;
    const auto steps = static_cast<size_t>(llround(raw_steps));
    if (abs(raw_steps - static_cast<double>(steps)) > 1e-9)
        throw runtime_error("Years must be a multiple of 0.25 (the output step)");

    unique_ptr<reb_simulation, decltype(&reb_simulation_free)>
        sim(reb_simulation_create(), &reb_simulation_free);
    if (!sim) throw runtime_error("REBOUND allocation failed");
    sim->G = p.G; // Crucial: G is NOT 1 in yr / AU / solar mass units.
    reb_simulation_set_integrator(sim.get(), "ias15");
    reb_particle sun{};
    sun.m = 1.0;
    reb_simulation_add(sim.get(), sun);
    const double f0 = reb_M_to_f(NEPTUNE_E, p.initial_phase_rad);
    const reb_particle neptune = reb_particle_from_orbit(sim->G, sim->particles[0],
        NEPTUNE_MASS, NEPTUNE_A, NEPTUNE_E, 0.0, 0.0, 0.0, f0);
    reb_simulation_add(sim.get(), neptune);
    reb_simulation_move_to_com(sim.get());

    const double a0 = neptune_semimajor_axis(sim.get());
    ofstream out(out_name);
    if (!out) throw runtime_error("Cannot open output " + out_name);
    out << "time_yr,signed_delta_a_over_a0,active_stars\n";
    out << setprecision(17);
    out << "0,0,0\n";

    size_t event_index = 0, added = 0, max_active = 0;
    double max_abs = 0.0, last_delta = 0.0, pilot_delta = numeric_limits<double>::quiet_NaN();
    double first_cross_time = numeric_limits<double>::quiet_NaN();
    double first_cross_value = numeric_limits<double>::quiet_NaN();
    auto progress_steps = static_cast<size_t>(llround(10000.0 / p.dt_yr));

    for (size_t step = 1; step <= steps; ++step) {
        const double target = static_cast<double>(step) * p.dt_yr;
        if (reb_simulation_integrate(sim.get(), target) != REB_STATUS_SUCCESS)
            throw runtime_error("IAS15 stopped early at year " + to_string(target));
        remove_departed_stars(sim.get(), p.boundary_au);

        // arrivals happen after integration to the step boundary.
        if (!no_flybys) {
            while (event_index < events.size() && events[event_index].time < target + 1e-10) {
                if (abs(events[event_index].time - target) > 1e-9)
                    throw runtime_error("Unexpected catalogue event time");
                add_flyby(sim.get(), events[event_index], p.boundary_au);
                ++event_index;
                ++added;
            }
        }

        const auto active = sim->N - 2;
        max_active = max(max_active, active);
        const double a = neptune_semimajor_axis(sim.get());
        last_delta = (a - a0) / a0;
        max_abs = max(max_abs, abs(last_delta));
        out << target << ',' << last_delta << ',' << active << '\n';
        if (abs(target - 1000.0) < 1e-10) pilot_delta = last_delta;
        if (isnan(first_cross_time) && abs(last_delta) > THRESHOLD) {
            first_cross_time = target;
            first_cross_value = last_delta;
        }
        if (progress_steps && step % progress_steps == 0) {
            cerr << "Year " << target << " | stars added: " << added << '\n';
        }
    }
    out.close();
   /*/ FILE* gp = popen("gnuplot", "w");

if (!gp) {
    throw runtime_error("Could not start Gnuplot");
}

fprintf(gp, "set terminal pngcairo size 1400,800 enhanced\n");
fprintf(gp, "set output 'core_cpp_neptune.png'\n");
fprintf(gp, "set title 'Neptune response to stellar flybys'\n");
fprintf(gp, "set xlabel 'Time [yr]'\n");
fprintf(gp, "set ylabel '|Delta a / a_0|'\n");
fprintf(gp, "set logscale x\n");
fprintf(gp, "set logscale y\n");
fprintf(gp, "set xrange [100:100000]\n");
fprintf(gp, "set grid\n");
fprintf(gp, "set key top left\n");
fprintf(gp, "set datafile separator ','\n");

fprintf(gp,
    "plot '%s' every ::1 using 1:(abs($2)>0 ? abs($2) : 1/0) "
    "with lines lw 1.5 title 'Milky Way core', "
    "1e-3 with lines dt 2 lw 2 title 'Threshold 10^{-3}'\n",
    out_name.c_str()
);

cout << "Plot saved: core_cpp_neptune.png\n";*/

    cout << setprecision(17)
              << "G: " << p.G << "\nInitial Neptune phase (deg): "
              << p.initial_phase_rad * 180.0 / PI
              << "\nInitial a (AU): " << a0
              << "\nStars added: " << added
              << "\nMax simultaneously active: " << max_active
              << "\nStars still active: " << sim->N - 2
              << "\nFinal signed delta a/a0: " << last_delta
              << "\nPeak |delta a/a0|: " << max_abs << '\n';
    if (isfinite(pilot_delta)) cout << "At year 1000: " << pilot_delta << '\n';
    if (isfinite(first_cross_time))
        cout << "First sampled crossing: " << first_cross_time
                  << " yr; delta a/a0 = " << first_cross_value << '\n';
    else cout << "No sampled crossing of 1e-3 in " << years << " yr.\n";
    cout << "Output: " << out_name << '\n';
}
}

int main() {
    try {
        const Params p = read_params("core_cpp_params.txt");
        const auto events = read_events("core_cpp_events_input.csv");

        run(p, events, p.duration_yr, false, "core_cpp_history.csv");

        return 0;

    } catch (const exception& e) {
        cerr << "ERROR: " << e.what() << '\n';
        return 1;
    }
}
