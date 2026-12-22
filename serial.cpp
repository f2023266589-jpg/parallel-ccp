// =============================================================================
// serial.cpp  --  SmogCast serial baseline (CC425, Phase 1, activity A1.3)
// Group: Parallel Pair (Zoobia Manzoor f2023266589, Laiba Nadeem f2023266585)
//
// What it does:
//   Forecasts PM2.5 on an N x N grid for 48 simulated hours. Each time step
//   updates every cell from itself and its 4 neighbours (5-point stencil):
//   upwind wind movement + spreading + decay + new smog. Two grids are used
//   (current -> next) so the update never reads a half-updated value.
//   Every simulated hour it reduces the field to district statistics and the
//   top-20 hotspot cells.
//
// INPUT: the two CSV files made by generate_smogcast_dataset.py
//   initial_conditions.csv : row,col,pm25_ug_m3
//   hourly_forcing.csv     : hour,row,col,emission_ug_m3_h,wind_u,wind_v,temp,humidity
//   (temperature and humidity are read past: the model equation does not use them)
//
// ASSUMPTIONS (the dataset does not give these; confirm with the instructor):
//   - district mask, population grid and east-edge inflow are our TEST values
//   - decay rate LAMBDA is a TEST value
//   - row 0 is north, u > 0 is towards the east, v > 0 is towards the south
//   - west, north and south edges are free outflow
//
// Build:  g++ -O2 -std=c++17 serial.cpp -o serial        (no -ffast-math)
// Run:    ./serial <S|M|L|XL> <data folder> <output folder> [repeats]
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
using namespace std;
using Clock = chrono::steady_clock;

// ---------------- model constants ----------------
static const double REGION_M  = 120000.0;  // 120 km x 120 km
static const double K_DIFF    = 50.0;      // spreading, m^2/s (from the project)
static const double U_MAX     = 3.0;       // max |u|, |v| in m/s (from the project)
static const double LAMBDA    = 2.0e-5;    // decay per second      TEST VALUE
static const double THR1      = 150.0;     // threshold 1 (ug/m3)
static const double THR2      = 250.0;     // threshold 2 (ug/m3)
static const int    NDIST     = 9;         // 9 districts
static const int    HOURS     = 48;
static const int    TOPK      = 20;

struct Tier { const char* name; int N; int expected_steps; };
static const Tier TIERS[] = { {"S", 120, 1200}, {"M", 480, 5232},
                              {"L", 1200, 15360}, {"XL", 2400, 38400} };

// ---------------- inputs ----------------
struct Inputs {
    vector<double> initial;            // N*N, ug/m3
    vector<double> emission, u, v;     // HOURS*N*N (emission is per SECOND here)
    vector<int>    district;           // N*N, 0..8          ASSUMED
    vector<double> population;         // N*N                ASSUMED
    vector<vector<double>> inflow_east;// per hour, N values  ASSUMED
};

static void fail(const string& msg) { fprintf(stderr, "ERROR: %s\n", msg.c_str()); exit(1); }

// reads the next number of a CSV line and moves past the comma
static double next_num(const char*& p, const string& file) {
    char* end;
    double x = strtod(p, &end);
    if (end == p || !std::isfinite(x)) fail("bad number in " + file);
    p = (*end == ',') ? end + 1 : end;
    return x;
}

static void load_initial(const string& file, int N, vector<double>& f) {
    FILE* in = fopen(file.c_str(), "r");
    if (!in) fail("cannot open " + file);
    f.assign((size_t)N * N, 0.0);
    vector<char> seen((size_t)N * N, 0);
    char line[512]; size_t count = 0;
    if (!fgets(line, sizeof line, in)) fail("empty file " + file);   // header
    while (fgets(line, sizeof line, in)) {
        const char* p = line;
        int i = (int)next_num(p, file), j = (int)next_num(p, file);
        if (i < 0 || i >= N || j < 0 || j >= N) fail("grid in " + file + " does not match this tier");
        size_t k = (size_t)i * N + j;
        if (seen[k]) fail("repeated cell in " + file);
        seen[k] = 1; f[k] = next_num(p, file); count++;
    }
    fclose(in);
    if (count != (size_t)N * N) fail("missing cells in " + file + " (wrong grid size?)");
}

static void load_forcing(const string& file, int N, Inputs& d) {
    FILE* in = fopen(file.c_str(), "r");
    if (!in) fail("cannot open " + file);
    const size_t cells = (size_t)N * N, all = cells * HOURS;
    d.emission.assign(all, 0.0); d.u.assign(all, 0.0); d.v.assign(all, 0.0);
    vector<char> seen(all, 0);
    char line[512]; size_t count = 0;
    if (!fgets(line, sizeof line, in)) fail("empty file " + file);
    while (fgets(line, sizeof line, in)) {
        const char* p = line;
        int h = (int)next_num(p, file), i = (int)next_num(p, file), j = (int)next_num(p, file);
        if (h < 0 || h >= HOURS || i < 0 || i >= N || j < 0 || j >= N)
            fail("hour or cell out of range in " + file);
        size_t k = (size_t)h * cells + (size_t)i * N + j;
        if (seen[k]) fail("repeated record in " + file);
        seen[k] = 1;
        d.emission[k] = next_num(p, file) / 3600.0;     // per hour -> per second
        d.u[k] = next_num(p, file);
        d.v[k] = next_num(p, file);
        count++;
    }
    fclose(in);
    if (count != all) fail("missing records in " + file);
}

// Values the dataset does not contain. ASSUMED, not instructor data.
static void make_assumed_fields(int N, Inputs& in) {
    in.district.assign((size_t)N * N, 0);
    in.population.assign((size_t)N * N, 0.0);
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++) {
            size_t k = (size_t)i * N + j;
            in.district[k] = min(2, i * 3 / N) * 3 + min(2, j * 3 / N);
            double ci = (i - N / 2.0) / N, cj = (j - N / 2.0) / N;
            in.population[k] = 1000.0 * exp(-(ci * ci + cj * cj) * 30.0);
        }
    in.inflow_east.assign(HOURS, vector<double>(N, 0.0));
    for (int h = 0; h < HOURS; h++) {
        double A = 120.0 + 100.0 * sin(h * 0.13 + 1.0);   // crop-burning band
        for (int i = N / 4; i < N / 2; i++) in.inflow_east[h][i] = A;
    }
}

// ---------------- one time step: reads cur, writes nxt ----------------------
// Convention: j grows to the east, i grows to the south.
// u > 0 blows towards the east, v > 0 blows towards the south.
static void step_once(const vector<double>& cur, vector<double>& nxt, const Inputs& in,
                      int N, double dx, double dt, int h) {
    const size_t off = (size_t)h * N * N;              // start of this hour
    const double* U = in.u.data() + off;
    const double* V = in.v.data() + off;
    const double* E = in.emission.data() + off;
    const vector<double>& inflowE = in.inflow_east[h];
    const double dif = K_DIFF / (dx * dx);
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            size_t k = (size_t)i * N + j;
            double c  = cur[k];
            const double up = max(U[k], 0.0), um = min(U[k], 0.0);   // upwind helpers
            const double vp = max(V[k], 0.0), vm = min(V[k], 0.0);
            // Edges: west, north, south = free outflow (copy own value).
            // East edge = crop-burning inflow value from the input.
            double cW = (j == 0)     ? c : cur[k - 1];
            double cE = (j == N - 1) ? inflowE[i] : cur[k + 1];
            double cN = (i == 0)     ? c : cur[k - N];
            double cS = (i == N - 1) ? c : cur[k + N];
            double adv = (up * (c - cW) + um * (cE - c)
                        + vp * (c - cN) + vm * (cS - c)) / dx;
            double spread = dif * (cE + cW + cN + cS - 4.0 * c);
            nxt[k] = c + dt * (-adv + spread - LAMBDA * c + E[k]);
        }
    }
}

// ---------------- hourly reduction ----------------
struct Hot { double val; int i, j; };
struct HourStats {
    double mean[NDIST + 1], mx[NDIST + 1], popw[NDIST + 1];
    long   n1[NDIST + 1], n2[NDIST + 1];   // index NDIST = whole region
    Hot    top[TOPK];
};

static void hourly_reduce(const vector<double>& f, const Inputs& in, int N, HourStats& s) {
    double sum[NDIST + 1] = {0}, wsum[NDIST + 1] = {0}, psum[NDIST + 1] = {0};
    long   cnt[NDIST + 1] = {0};
    for (int d = 0; d <= NDIST; d++) { s.mx[d] = -1e300; s.n1[d] = s.n2[d] = 0; }
    int nt = 0;
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++) {
            size_t k = (size_t)i * N + j;
            double c = f[k], p = in.population[k];
            int d = in.district[k];
            for (int t = 0; t < 2; t++) {            // t=0 district, t=1 whole region
                int idx = t ? NDIST : d;
                sum[idx] += c; wsum[idx] += c * p; psum[idx] += p; cnt[idx]++;
                if (c > s.mx[idx]) s.mx[idx] = c;
                if (c > THR1) s.n1[idx]++;
                if (c > THR2) s.n2[idx]++;
            }
            // top-20 hotspots: keep a sorted list (value desc, then i, then j)
            if (nt < TOPK || c > s.top[nt - 1].val) {
                int pos = (nt < TOPK) ? nt++ : TOPK - 1;
                while (pos > 0 && s.top[pos - 1].val < c) { s.top[pos] = s.top[pos - 1]; pos--; }
                s.top[pos] = {c, i, j};
            }
        }
    for (int d = 0; d <= NDIST; d++) {
        s.mean[d] = cnt[d] ? sum[d] / cnt[d] : 0.0;
        s.popw[d] = psum[d] > 0 ? wsum[d] / psum[d] : 0.0;
    }
}

// ---------------- one full 48-hour run ----------------
struct Times { double stencil = 0, reduce = 0, total = 0; };
static double since(Clock::time_point t) { return chrono::duration<double>(Clock::now() - t).count(); }

static Times run_once(int N, int sph, double dt, const Inputs& in,
                      vector<HourStats>& stats, vector<double>& cur) {
    double dx = REGION_M / N;
    cur = in.initial;                                  // start from the data
    vector<double> nxt((size_t)N * N, 0.0);
    stats.assign(HOURS, HourStats());
    Times t;
    auto start = Clock::now();
    for (int h = 0; h < HOURS; h++) {
        auto a = Clock::now();
        for (int s = 0; s < sph; s++) {
            step_once(cur, nxt, in, N, dx, dt, h);
            swap(cur, nxt);                            // new becomes old
        }
        t.stencil += since(a);
        auto b = Clock::now();
        hourly_reduce(cur, in, N, stats[h]);
        t.reduce += since(b);
    }
    t.total = since(start);
    return t;
}

static void write_outputs(const string& dir, const vector<HourStats>& st) {
    string p1 = dir + "/hourly_stats.csv", p2 = dir + "/hotspots.csv";
    FILE* a = fopen(p1.c_str(), "w"); FILE* b = fopen(p2.c_str(), "w");
    if (!a || !b) { fprintf(stderr, "cannot write output files in '%s'\n", dir.c_str()); exit(1); }
    fprintf(a, "hour,district,mean,max,pop_weighted,cells_above_150,cells_above_250\n");
    fprintf(b, "hour,rank,row_i,col_j,value\n");
    for (int h = 0; h < HOURS; h++) {
        for (int d = 0; d <= NDIST; d++) {
            char label[8];
            if (d == NDIST) snprintf(label, sizeof label, "all");
            else            snprintf(label, sizeof label, "D%d", d + 1);
            fprintf(a, "%d,%s,%.17g,%.17g,%.17g,%ld,%ld\n", h + 1, label,
                    st[h].mean[d], st[h].mx[d], st[h].popw[d], st[h].n1[d], st[h].n2[d]);
        }
        for (int r = 0; r < TOPK; r++)
            fprintf(b, "%d,%d,%d,%d,%.17g\n", h + 1, r + 1, st[h].top[r].i, st[h].top[r].j, st[h].top[r].val);
    }
    fclose(a); fclose(b);
}

// final field: the reference that Phase 2 versions are compared with, cell by cell
static void write_field(const string& dir, const vector<double>& f, int N) {
    string p = dir + "/final_field.csv";
    FILE* out = fopen(p.c_str(), "w");
    if (!out) fail("cannot write " + p);
    fprintf(out, "row,col,pm25\n");
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++) fprintf(out, "%d,%d,%.17g\n", i, j, f[(size_t)i * N + j]);
    fclose(out);
}

int main(int argc, char** argv) {
    if (argc < 4) { fprintf(stderr, "usage: %s <S|M|L|XL> <datadir> <outdir> [repeats]\n", argv[0]); return 1; }
    string tname = argv[1], datadir = argv[2], outdir = argv[3];
    int reps = argc > 4 ? atoi(argv[4]) : 5;
    const Tier* T = nullptr;
    for (auto& t : TIERS) if (tname == t.name) T = &t;
    if (!T || reps < 1) fail("unknown tier or repeats < 1");

    int N = T->N; double dx = REGION_M / N;
    // Stability rule from the project: whole number of steps per hour.
    double dtmax = 0.9 / ((U_MAX + U_MAX) / dx + 4.0 * K_DIFF / (dx * dx));
    int sph = (int)ceil(3600.0 / dtmax - 1e-9);
    double dt = 3600.0 / sph;
    int total = sph * HOURS;
    printf("Tier %s: grid %d x %d, dx = %.0f m, dt = %.4f s, %d steps/hour, %d steps in 48 h (%s)\n",
           T->name, N, N, dx, dt, sph, total, total == T->expected_steps ? "matches work table" : "MISMATCH");

    auto r0 = Clock::now();
    Inputs in;
    load_initial(datadir + "/initial_conditions.csv", N, in.initial);
    load_forcing(datadir + "/hourly_forcing.csv", N, in);
    double read_sec = since(r0);
    make_assumed_fields(N, in);

    // the data may have stronger wind than the stated 3 m/s, so check the real values
    double umax = 0, vmax = 0;
    for (double x : in.u) umax = max(umax, fabs(x));
    for (double x : in.v) vmax = max(vmax, fabs(x));
    double real_limit = 0.9 / ((umax + vmax) / dx + 4.0 * K_DIFF / (dx * dx));
    printf("Data wind: max|u| = %.3f, max|v| = %.3f m/s -> dt limit %.4f s\n", umax, vmax, real_limit);
    if (dt > real_limit) fail("time step is not stable for this wind");

    vector<HourStats> stats; vector<double> field;
    double sum = 0, best = 1e300, first_check = 0;
    for (int r = 0; r < reps; r++) {
        Times t = run_once(N, sph, dt, in, stats, field);
        double check = 0;
        for (double x : field) check += x;
        if (r == 0) first_check = check;
        else if (check != first_check) fail("checksum changed between runs");
        sum += t.total; best = min(best, t.total);
        printf("run %d: total %.4f s  (stencil %.4f, hourly stats %.4f)\n", r + 1, t.total, t.stencil, t.reduce);
    }
    auto w0 = Clock::now();
    write_outputs(outdir, stats);
    write_field(outdir, field, N);
    double write_sec = since(w0);

    printf("read input:  %.4f s\n", read_sec);
    printf("compute:     average %.4f s, minimum %.4f s over %d runs\n", sum / reps, best, reps);
    printf("write output: %.4f s\n", write_sec);
    printf("end to end (read + min compute + write): %.4f s\n", read_sec + best + write_sec);
    printf("time per cell update: %.3f ns\n", best / ((double)total * N * N) * 1e9);
    printf("Final-field checksum: %.17g\n", first_check);
    return 0;
}
