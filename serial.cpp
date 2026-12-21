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
// IMPORTANT (read before submitting):
//   1) The instructor has not given the input file format in the documents we
//      have, so the real data loader is NOT written. Inputs come from the
//      built-in TEST generator in make_test_inputs(). Replace that function
//      with the instructor's loader when the format is announced.
//   2) The update formula in step_once() is the standard first-order upwind
//      advection-diffusion update. Compare it line by line with the discrete
//      update given by the instructor and change it if they differ.
//   3) Constants marked "TEST VALUE" are placeholders.
//
// Build:  g++ -O2 -std=c++17 serial.cpp -o serial        (no -ffast-math)
// Run:    ./serial S 5 out        (tier S, 5 repeats, output folder "out")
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

// ---------------- inputs (replace the generator with the real loader) -------
struct Inputs {
    vector<double> emission;           // N*N, ug/m3 per second added in each cell
    vector<int>    district;           // N*N, 0..8
    vector<double> population;         // N*N
    vector<double> u, v;               // per hour wind (m/s), same for whole grid
    vector<vector<double>> inflow_east;// per hour: N values entering at east edge
};

// TEST generator. NOT the instructor's data. Replace with the real loader.
static void make_test_inputs(int N, Inputs& in) {
    in.emission.assign((size_t)N * N, 0.0);
    in.district.assign((size_t)N * N, 0);
    in.population.assign((size_t)N * N, 0.0);
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++) {
            size_t k = (size_t)i * N + j;
            int di = min(2, i * 3 / N), dj = min(2, j * 3 / N);
            in.district[k] = di * 3 + dj;                    // 3 x 3 districts
            double ci = (i - N / 2.0) / N, cj = (j - N / 2.0) / N;
            double r2 = ci * ci + cj * cj;
            in.population[k] = 1000.0 * exp(-r2 * 30.0);      // dense in the middle
            in.emission[k]   = 0.002 + 0.02 * exp(-r2 * 60.0);// city-centre traffic
        }
    // a few "industry" hot cells
    in.emission[(size_t)(N / 2 + N / 10) * N + (N / 2 - N / 10)] += 0.3;
    in.emission[(size_t)(N / 2 - N / 8) * N + (N / 2 + N / 12)]  += 0.2;
    in.u.resize(HOURS); in.v.resize(HOURS); in.inflow_east.resize(HOURS);
    for (int h = 0; h < HOURS; h++) {
        in.u[h] = -1.5 + 1.0 * sin(h * 0.26);   // mostly blowing towards the west
        in.v[h] =  0.8 * cos(h * 0.31);
        double A = 120.0 + 100.0 * sin(h * 0.13 + 1.0);  // crop-burning band, TEST
        in.inflow_east[h].assign(N, 0.0);
        for (int i = N / 4; i < N / 2; i++) in.inflow_east[h][i] = A;
    }
}

// ---------------- one time step: reads cur, writes nxt ----------------------
// Convention: j grows to the east, i grows to the south.
// u > 0 blows towards the east, v > 0 blows towards the south.
static void step_once(const vector<double>& cur, vector<double>& nxt, const Inputs& in,
                      int N, double dx, double dt, double u, double v,
                      const vector<double>& inflowE) {
    const double up = max(u, 0.0), um = min(u, 0.0);   // upwind helpers
    const double vp = max(v, 0.0), vm = min(v, 0.0);
    const double dif = K_DIFF / (dx * dx);
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            size_t k = (size_t)i * N + j;
            double c  = cur[k];
            // Edges: west, north, south = free outflow (copy own value).
            // East edge = crop-burning inflow value from the input.
            double cW = (j == 0)     ? c : cur[k - 1];
            double cE = (j == N - 1) ? inflowE[i] : cur[k + 1];
            double cN = (i == 0)     ? c : cur[k - N];
            double cS = (i == N - 1) ? c : cur[k + N];
            double adv = (up * (c - cW) + um * (cE - c)
                        + vp * (c - cN) + vm * (cS - c)) / dx;
            double spread = dif * (cE + cW + cN + cS - 4.0 * c);
            nxt[k] = c + dt * (-adv + spread - LAMBDA * c + in.emission[k]);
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
static double run_once(int N, int total_steps, int sph, double dt, const Inputs& in,
                       vector<HourStats>& stats, double& checksum) {
    double dx = REGION_M / N;
    vector<double> cur((size_t)N * N, 0.0), nxt((size_t)N * N, 0.0);
    stats.assign(HOURS, HourStats());
    auto t0 = Clock::now();
    for (int s = 0; s < total_steps; s++) {
        int h = s / sph;
        step_once(cur, nxt, in, N, dx, dt, in.u[h], in.v[h], in.inflow_east[h]);
        swap(cur, nxt);                               // new becomes old
        if ((s + 1) % sph == 0) hourly_reduce(cur, in, N, stats[(s + 1) / sph - 1]);
    }
    double sec = chrono::duration<double>(Clock::now() - t0).count();
    checksum = 0.0;
    for (double x : cur) checksum += x;
    return sec;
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
            fprintf(a, "%d,%s,%.10g,%.10g,%.10g,%ld,%ld\n", h + 1, label,
                    st[h].mean[d], st[h].mx[d], st[h].popw[d], st[h].n1[d], st[h].n2[d]);
        }
        for (int r = 0; r < TOPK; r++)
            fprintf(b, "%d,%d,%d,%d,%.10g\n", h + 1, r + 1, st[h].top[r].i, st[h].top[r].j, st[h].top[r].val);
    }
    fclose(a); fclose(b);
}

int main(int argc, char** argv) {
    string tname = argc > 1 ? argv[1] : "S";
    int reps = argc > 2 ? atoi(argv[2]) : 5;
    string outdir = argc > 3 ? argv[3] : ".";
    const Tier* T = nullptr;
    for (auto& t : TIERS) if (tname == t.name) T = &t;
    if (!T || reps < 1) { fprintf(stderr, "usage: %s <S|M|L|XL> [repeats] [outdir]\n", argv[0]); return 1; }

    int N = T->N; double dx = REGION_M / N;
    // Stability rule from the project: integer steps per hour, dt rounded down.
    double dtmax = 0.9 / ((U_MAX + U_MAX) / dx + 4.0 * K_DIFF / (dx * dx));
    int sph = (int)ceil(3600.0 / dtmax - 1e-9);
    double dt = 3600.0 / sph;
    int total = sph * HOURS;
    printf("Tier %s: grid %d x %d, dx = %.0f m, dt = %.4f s (limit %.4f), %d steps/hour, %d steps in 48 h\n",
           T->name, N, N, dx, dt, dtmax, sph, total);
    printf("Work table check: expected %d steps -> %s\n", T->expected_steps, total == T->expected_steps ? "OK" : "MISMATCH");
    printf("Cell updates per run: %.3e\n", (double)total * N * N);
    printf("INPUT: built-in TEST generator (not the instructor data)\n");

    Inputs in; make_test_inputs(N, in);
    vector<HourStats> stats; double checksum = 0;
    vector<double> times;
    for (int r = 0; r < reps; r++) {
        double sec = run_once(N, total, sph, dt, in, stats, checksum);
        times.push_back(sec);
        printf("run %d: %.4f s   (checksum %.17g)\n", r + 1, sec, checksum);
    }
    auto t0 = Clock::now();
    write_outputs(outdir, stats);
    double out_sec = chrono::duration<double>(Clock::now() - t0).count();

    double avg = 0, mn = times[0];
    for (double t : times) { avg += t; mn = min(mn, t); }
    avg /= times.size();
    printf("compute time (loop + hourly statistics): average %.4f s, minimum %.4f s over %d runs\n", avg, mn, reps);
    printf("output writing time: %.4f s\n", out_sec);
    printf("time per cell update (minimum run): %.3f ns\n", mn / ((double)total * N * N) * 1e9);
    printf("Final-field checksum: %.17g\n", checksum);
    printf("Wrote %s/hourly_stats.csv and %s/hotspots.csv\n", outdir.c_str(), outdir.c_str());
    return 0;
}
