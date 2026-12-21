// serial.cpp - SmogCast verified serial baseline (CC425 PDC, CCP-1, Phase 1)
//
// Build : g++ -std=c++17 -O3 -msse2 -mfpmath=sse -ffp-contract=off serial.cpp -o serial
// Run   : ./serial ref64            official reference run (64 x 64)
//         ./serial S                tier S (120 x 120, 1 km)
//         ./serial M                tier M (480 x 480, 250 m)
//         ./serial S members=16 reps=5     ensemble members, timed repetitions
//         ./serial test             verification tests
// (On Windows type serial.exe instead of ./serial)
//
// Grid: row 0 = south edge, col 0 = west edge; u > 0 blows east, v > 0 north.
// Every field has a 1-cell halo (ghost ring) that holds the boundary values.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
using namespace std;
using Clock = chrono::steady_clock;

// make a folder (works on Windows and Linux, also with old compilers)
#ifdef _WIN32
#include <direct.h>
void make_dir(const string& p) { _mkdir(p.c_str()); }
#else
#include <sys/stat.h>
void make_dir(const string& p) { mkdir(p.c_str(), 0755); }
#endif

// ---------------- model constants ([ASSUMED] = not given by the client) ----------------
const double K = 50.0;              // diffusion m2/s                         [brief]
const double LAMBDA = 1.0e-5;       // decay 1/s (e-folding ~28 h)            [ASSUMED A3]
const double UMAX = 3.0, VMAX = 3.0;// wind bounds for the dt rule m/s        [brief]
const double SAFETY = 0.9;          // safety factor in the dt rule           [brief]
const int    HOURS = 48;            //                                        [brief]
const double BC_BG = 35.0;          // inflow PM2.5 on W, S, N edges          [ASSUMED A4]
const double BC_EAST = 135.0;       // east edge: 35 + 100 crop burning       [ASSUMED A4]
const double THR[2] = {150, 250};   // thresholds ug/m3, "exceeds" means >   [brief, A16]
const int    TOPK = 20;             //                                        [brief]
const double PERTURB = 0.10;        // member wind speed x (1 +/- 0.10)       [ASSUMED A8]
const int    NDIST = 9;             // 3 x 3 equal districts                  [ASSUMED A5]

// ---------------- grid helpers ----------------
struct Grid {
    int rows, cols;
    double dx;
    size_t idx(int r, int c) const { return (size_t)(r + 1) * (cols + 2) + (c + 1); }  // padded index
    size_t size() const { return (size_t)(rows + 2) * (cols + 2); }
};

// dt rule from the brief, rounded so an integer number of steps fills each hour
int steps_per_hour(double dx) {
    double dt_max = SAFETY / ((UMAX + VMAX) / dx + 4.0 * K / (dx * dx));
    return (int)ceil(3600.0 / dt_max - 1e-9);
}

// Boundary: fixed values in the halo (dirichlet), or copy of the edge cell (closed box, for tests)
void fill_halo(vector<double>& C, const Grid& g, bool closed, double west = BC_BG, double east = BC_EAST,
               double south = BC_BG, double north = BC_BG) {
    for (int c = 0; c < g.cols; ++c) {
        C[g.idx(-1, c)]     = closed ? C[g.idx(0, c)] : south;
        C[g.idx(g.rows, c)] = closed ? C[g.idx(g.rows - 1, c)] : north;
    }
    for (int r = 0; r < g.rows; ++r) {
        C[g.idx(r, -1)]     = closed ? C[g.idx(r, 0)] : west;
        C[g.idx(r, g.cols)] = closed ? C[g.idx(r, g.cols - 1)] : east;
    }
}

// One time step: reads cur ONLY, writes nxt ONLY (double buffering).
// C' = C + dt [ K(E+W+N+S-4C)/dx^2 - A - lambda C + Src ],  A = first-order upwind advection
void step(const vector<double>& cur, vector<double>& nxt, const vector<double>& u, const vector<double>& v,
          const vector<double>& src, const Grid& g, double dt, double scale, double lam = LAMBDA, double k = K) {
    const size_t W = g.cols + 2;
    const double kdx2 = k / (g.dx * g.dx), inv_dx = 1.0 / g.dx;
    for (int r = 0; r < g.rows; ++r) {
        for (int c = 0; c < g.cols; ++c) {
            const size_t i = g.idx(r, c), f = (size_t)r * g.cols + c;
            const double C = cur[i], Wc = cur[i - 1], Ec = cur[i + 1], Sc = cur[i - W], Nc = cur[i + W];
            const double uu = scale * u[f], vv = scale * v[f];
            const double diff = kdx2 * (Ec + Wc + Nc + Sc - 4.0 * C);
            const double adv = (max(uu, 0.0) * (C - Wc) + min(uu, 0.0) * (Ec - C) +
                                max(vv, 0.0) * (C - Sc) + min(vv, 0.0) * (Nc - C)) * inv_dx;
            nxt[i] = C + dt * (diff - adv - lam * C + src[f]);
        }
    }
}

// Deterministic random number in [0,1) (splitmix64): same ensemble on every compiler
double rand01(uint64_t a, uint64_t b) {
    uint64_t x = 42 ^ (a * 1000003ULL + b);
    for (int k = 0; k < 2; ++k) {
        x += 0x9E3779B97F4A7C15ULL;
        x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
        x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
        x ^= x >> 31;
    }
    return (double)(x >> 11) / 9007199254740992.0;
}
double member_scale(int m, int h) { return m == 0 ? 1.0 : 1.0 + PERTURB * (2.0 * rand01(m, h) - 1.0); }

// Bit-exact fingerprint (FNV-1a) of the final field: equal hash = identical result
uint64_t field_hash(const vector<double>& C, const Grid& g) {
    uint64_t h = 1469598103934665603ULL;
    for (int r = 0; r < g.rows; ++r)
        for (int c = 0; c < g.cols; ++c) {
            const unsigned char* b = (const unsigned char*)&C[g.idx(r, c)];
            for (int k = 0; k < 8; ++k) { h ^= b[k]; h *= 1099511628211ULL; }
        }
    return h;
}

struct Hot { double v; int r, c; };
bool hotter(const Hot& a, const Hot& b) {  // larger first; ties by row, then col (deterministic)
    return a.v != b.v ? a.v > b.v : (a.r != b.r ? a.r < b.r : a.c < b.c);
}

// ---------------- CSV reading (fgets + strtod: fast and portable) ----------------
FILE* open_csv(const string& path) {
    FILE* f = fopen(path.c_str(), "r");
    if (!f) { printf("ERROR: cannot open %s (did you run make_data.py?)\n", path.c_str()); exit(1); }
    char line[512];
    if (!fgets(line, sizeof line, f)) exit(1);  // skip header
    return f;
}
bool read_row(FILE* f, double* x, int n) {
    char line[512];
    if (!fgets(line, sizeof line, f)) return false;
    char* p = line;
    for (int i = 0; i < n; ++i) { char* e; x[i] = strtod(p, &e); p = (*e == ',') ? e + 1 : e; }
    return true;
}

// ---------------- one complete forecast ----------------
struct Times { double total = 0, input = 0, stencil = 0, reduce = 0, output = 0; };
double secs(Clock::time_point a) { return chrono::duration<double>(Clock::now() - a).count(); }

// Smallest step the clock can measure (best of 20 tries)
double timer_resolution() {
    double best = 1e9;
    for (int k = 0; k < 20; ++k) {
        auto t0 = Clock::now(), t1 = t0;
        while ((t1 = Clock::now()) == t0) {}
        best = min(best, chrono::duration<double>(t1 - t0).count());
    }
    return best;
}

Times forecast(const string& tier, const Grid& g, int members, bool write, uint64_t* hash_out) {
    Times t;
    auto t_start = Clock::now(), t0 = t_start;
    const string dir = "data/" + tier + "/", out = "output/" + tier + "/";
    const int sph = steps_per_hour(g.dx);
    const double dt = 3600.0 / sph;
    const size_t n = (size_t)g.rows * g.cols;

    // static inputs: initial field; districts and population are placeholders (A5, A6)
    vector<double> init(n), pop(n), u(n), v(n), src(n), x(8);
    vector<int> dist(n);
    FILE* f = open_csv(dir + "initial_conditions.csv");
    for (size_t i = 0; i < n; ++i) { read_row(f, x.data(), 3); init[i] = x[2]; }
    fclose(f);
    const double ci = (g.rows - 1) / 2.0, cj = (g.cols - 1) / 2.0, sig = 0.22 * min(g.rows, g.cols);
    for (int r = 0; r < g.rows; ++r)
        for (int c = 0; c < g.cols; ++c) {
            const size_t i = (size_t)r * g.cols + c;
            dist[i] = (r * 3 / g.rows) * 3 + (c * 3 / g.cols);
            const double d2 = (r - ci) * (r - ci) + (c - cj) * (c - cj);
            pop[i] = (300.0 + 3000.0 * exp(-d2 / (2 * sig * sig))) * (64.0 * 64.0) / n;
        }
    t.input += secs(t0);

    // two fields per member: cur and nxt (double buffering)
    vector<vector<double>> cur(members, vector<double>(g.size(), 0.0)), nxt = cur;
    for (int m = 0; m < members; ++m)
        for (int r = 0; r < g.rows; ++r)
            for (int c = 0; c < g.cols; ++c) cur[m][g.idx(r, c)] = init[(size_t)r * g.cols + c];
    const int fac = max(1, (int)lround(1000.0 / g.dx));            // 1 km probability map
    const int mr = (g.rows % fac == 0) ? g.rows / fac : g.rows, mc = (g.rows % fac == 0) ? g.cols / fac : g.cols;
    const int ff = (g.rows % fac == 0) ? fac : 1;
    vector<uint8_t> exceed((size_t)members * 2 * mr * mc, 0);

    string summary = "member,hour,domain_mean,domain_max,pop_exposure,cells_above_150,cells_above_250\n";
    string districts = "member,hour,district,mean,max,pop_exposure\n", hot = "member,hour,rank,row,col,pm25\n";
    char buf[200];

    auto reduce = [&](int m, int hour) {   // hourly statistics for member m
        auto ta = Clock::now();
        vector<double> s(NDIST, 0), mx(NDIST, -1e300), pc(NDIST, 0), ps(NDIST, 0);
        vector<long> cnt(NDIST, 0);
        long above[2] = {0, 0};
        vector<Hot> top;
        for (int r = 0; r < g.rows; ++r)
            for (int c = 0; c < g.cols; ++c) {
                const size_t i = (size_t)r * g.cols + c;
                const double val = cur[m][g.idx(r, c)];
                const int d = dist[i];
                s[d] += val; cnt[d]++; mx[d] = max(mx[d], val); pc[d] += pop[i] * val; ps[d] += pop[i];
                for (int k = 0; k < 2; ++k)
                    if (val > THR[k]) {
                        above[k]++;
                        if (hour > 0) exceed[(((size_t)m * 2 + k) * mr + r / ff) * mc + c / ff] = 1;
                    }
                Hot h{val, r, c};
                if ((int)top.size() < TOPK || hotter(h, top.back())) {
                    top.insert(upper_bound(top.begin(), top.end(), h, hotter), h);
                    if ((int)top.size() > TOPK) top.pop_back();
                }
            }
        double S = 0, MX = -1e300, PC = 0, PS = 0;
        for (int d = 0; d < NDIST; ++d) {
            S += s[d]; MX = max(MX, mx[d]); PC += pc[d]; PS += ps[d];
            snprintf(buf, sizeof buf, "%d,%d,%d,%.10g,%.10g,%.10g\n", m, hour, d, s[d] / cnt[d], mx[d], pc[d] / ps[d]);
            districts += buf;
        }
        snprintf(buf, sizeof buf, "%d,%d,%.10g,%.10g,%.10g,%ld,%ld\n", m, hour, S / n, MX, PC / PS, above[0], above[1]);
        summary += buf;
        for (int k = 0; k < (int)top.size(); ++k) {
            snprintf(buf, sizeof buf, "%d,%d,%d,%d,%d,%.10g\n", m, hour, k + 1, top[k].r, top[k].c, top[k].v);
            hot += buf;
        }
        t.reduce += secs(ta);
    };
    for (int m = 0; m < members; ++m) reduce(m, 0);

    // time loop
    f = open_csv(dir + "hourly_forcing.csv");
    for (int h = 0; h < HOURS; ++h) {
        t0 = Clock::now();
        double umax = 0, vmax = 0;
        for (size_t i = 0; i < n; ++i) {   // columns: hour,row,col,emission,u,v,temperature,humidity
            if (!read_row(f, x.data(), 8)) { printf("ERROR: forcing file ends early\n"); exit(1); }
            src[i] = x[3] / 3600.0;        // ug/m3 per hour -> per second
            u[i] = x[4]; v[i] = x[5];
            umax = max(umax, fabs(u[i])); vmax = max(vmax, fabs(v[i]));
        }
        t.input += secs(t0);
        for (int m = 0; m < members; ++m) {
            const double sc = member_scale(m, h);
            if (sc * (umax + vmax) > UMAX + VMAX) {   // stability guard
                printf("ERROR: hour %d: wind %.3f m/s exceeds the %.1f m/s used for dt\n", h, sc * (umax + vmax), UMAX + VMAX);
                exit(1);
            }
            t0 = Clock::now();
            for (int k = 0; k < sph; ++k) {
                fill_halo(cur[m], g, false);
                step(cur[m], nxt[m], u, v, src, g, dt, sc);
                swap(cur[m], nxt[m]);      // O(1) swap, no copy
            }
            t.stencil += secs(t0);
            reduce(m, h + 1);
        }
    }
    fclose(f);

    // outputs
    t0 = Clock::now();
    if (write) {
        make_dir("output");
        make_dir(out);
        auto save = [&](const string& name, const string& body) { FILE* o = fopen((out + name).c_str(), "w"); fputs(body.c_str(), o); fclose(o); };
        save("hourly_summary.csv", summary);
        save("district_stats.csv", districts);
        save("hotspots.csv", hot);
        string fld = "row,col,pm25\n", prob = "map_row,map_col,p_exceed_150,p_exceed_250\n";
        for (int r = 0; r < g.rows; ++r)
            for (int c = 0; c < g.cols; ++c) { snprintf(buf, sizeof buf, "%d,%d,%.17g\n", r, c, cur[0][g.idx(r, c)]); fld += buf; }
        for (int r = 0; r < mr; ++r)
            for (int c = 0; c < mc; ++c) {
                int k0 = 0, k1 = 0;
                for (int m = 0; m < members; ++m) {
                    k0 += exceed[(((size_t)m * 2 + 0) * mr + r) * mc + c];
                    k1 += exceed[(((size_t)m * 2 + 1) * mr + r) * mc + c];
                }
                snprintf(buf, sizeof buf, "%d,%d,%.6f,%.6f\n", r, c, (double)k0 / members, (double)k1 / members);
                prob += buf;
            }
        save("final_field_member0.csv", fld);
        save("exceedance_probability.csv", prob);
    }
    t.output = secs(t0);
    t.total = secs(t_start);
    *hash_out = field_hash(cur[0], g);
    return t;
}

// ---------------- verification tests ----------------
int fails = 0;
void check(const char* name, bool ok, double val) {
    printf("[%s] %-48s %.3e\n", ok ? "PASS" : "FAIL", name, val);
    if (!ok) fails++;
}
double rnd(int i) { return rand01(7, i); }

int run_tests() {
    // T1 work table from the brief: 1,200 / 5,232 / 15,360 / 38,400 steps
    check("T1 step counts S, M, L, XL match the brief",
          48 * steps_per_hour(1000) == 1200 && 48 * steps_per_hour(250) == 5232 &&
          48 * steps_per_hour(100) == 15360 && 48 * steps_per_hour(50) == 38400, 0);

    Grid g{40, 53, 1000};
    const size_t n = (size_t)g.rows * g.cols;
    vector<double> C(g.size(), 35.0), N(g.size()), u(n), v(n), s(n, 0.0);
    for (size_t i = 0; i < n; ++i) { u[i] = 3 * (2 * rnd(i) - 1); v[i] = 3 * (2 * rnd(i + 9999) - 1); }
    auto sum = [&](vector<double>& A) { double t = 0; for (int r = 0; r < g.rows; ++r) for (int c = 0; c < g.cols; ++c) t += A[g.idx(r, c)]; return t; };

    // T2 constant field equal to the boundary value never changes, whatever the wind
    for (int k = 0; k < 500; ++k) { fill_halo(C, g, false, 35, 35, 35, 35); step(C, N, u, v, s, g, 144, 1.0, 0.0); swap(C, N); }
    double e = 0; for (int r = 0; r < g.rows; ++r) for (int c = 0; c < g.cols; ++c) e = max(e, fabs(C[g.idx(r, c)] - 35));
    check("T2 constant field stays exactly constant", e == 0, e);

    // T3 pure decay: C = C0 (1 - lambda dt)^n
    vector<double> z(n, 0.0);
    C.assign(g.size(), 100.0);
    for (int k = 0; k < 1200; ++k) { fill_halo(C, g, true); step(C, N, z, z, z, g, 144, 1.0, LAMBDA, 0.0); swap(C, N); }
    double ex = 100 * pow(1 - LAMBDA * 144, 1200);
    check("T3 pure decay matches the exact answer", fabs(C[g.idx(7, 7)] - ex) / ex < 1e-12, fabs(C[g.idx(7, 7)] - ex) / ex);

    // T4 closed box, diffusion only: mass conserved
    for (int r = 0; r < g.rows; ++r) for (int c = 0; c < g.cols; ++c) C[g.idx(r, c)] = 20 + 200 * rnd(r * 53 + c);
    double m0 = sum(C);
    for (int k = 0; k < 5000; ++k) { fill_halo(C, g, true); step(C, N, z, z, z, g, 144, 1.0, 0.0); swap(C, N); }
    check("T4 mass conserved in a closed box", fabs(sum(C) - m0) / m0 < 1e-12, fabs(sum(C) - m0) / m0);

    // T5 closed box + source: mass grows by exactly n dt sum(S)
    double ssum = 0; for (size_t i = 0; i < n; ++i) ssum += (s[i] = (2 + 10 * rnd(i + 500)) / 3600.0);
    m0 = sum(C);
    for (int k = 0; k < 1200; ++k) { fill_halo(C, g, true); step(C, N, z, z, s, g, 144, 1.0, 0.0); swap(C, N); }
    double expect = m0 + 1200 * 144 * ssum;
    check("T5 source adds exactly n dt sum(S)", fabs(sum(C) - expect) / expect < 1e-12, fabs(sum(C) - expect) / expect);

    // T6 upwind: a puff moves exactly u t downwind (east, west, north, south)
    Grid p{60, 60, 1000};
    for (int dir = -1; dir <= 1; dir += 2)
        for (int ax = 0; ax < 2; ++ax) {
            vector<double> A(p.size(), 0.0), B(p.size()), uu(3600, 0.0), vv(3600, 0.0), zz(3600, 0.0);
            double mm = 0, x0 = 0, x1 = 0;
            for (int r = 0; r < 60; ++r) for (int c = 0; c < 60; ++c) {
                A[p.idx(r, c)] = 100 * exp(-((r - 30.0) * (r - 30.0) + (c - 30.0) * (c - 30.0)) / 8);
                (ax == 0 ? uu : vv)[r * 60 + c] = 2.0 * dir;
                mm += A[p.idx(r, c)]; x0 += (ax == 0 ? c : r) * A[p.idx(r, c)];
            }
            for (int k = 0; k < 25; ++k) { fill_halo(A, p, false, 0, 0, 0, 0); step(A, B, uu, vv, zz, p, 144, 1.0, 0.0, 0.0); swap(A, B); }
            for (int r = 0; r < 60; ++r) for (int c = 0; c < 60; ++c) x1 += (ax == 0 ? c : r) * A[p.idx(r, c)];
            double shift = (x1 - x0) / mm;
            check(ax == 0 ? (dir > 0 ? "T6 u>0 moves puff east 7.2 cells" : "T6 u<0 moves puff west 7.2 cells")
                          : (dir > 0 ? "T6 v>0 moves puff north 7.2 cells" : "T6 v<0 moves puff south 7.2 cells"),
                  fabs(shift - dir * 7.2) < 1e-9, shift);
        }

    // T7 no negative values at maximum wind (stability limit respected)
    Grid q{48, 48, 250};
    vector<double> A(q.size()), B(q.size()), uu(48 * 48), vv(48 * 48), zz(48 * 48, 0.0);
    for (int i = 0; i < 48 * 48; ++i) { A[q.idx(i / 48, i % 48)] = rnd(i) < 0.05 ? 500 : 0; uu[i] = rnd(i + 5000) < .5 ? 3 : -3; vv[i] = rnd(i + 9000) < .5 ? 3 : -3; }
    const int sq = steps_per_hour(250);
    for (int k = 0; k < 2 * sq; ++k) { fill_halo(A, q, false, 0, 0, 0, 0); step(A, B, uu, vv, zz, q, 3600.0 / sq, 1.0); swap(A, B); }
    double mn = 1e300; for (int r = 0; r < 48; ++r) for (int c = 0; c < 48; ++c) mn = min(mn, A[q.idx(r, c)]);
    check("T7 no negative concentrations at max wind", mn >= 0, mn);

    // T8 determinism: same input twice gives a bit-identical field
    uint64_t h[2];
    for (int rep = 0; rep < 2; ++rep) {
        for (int r = 0; r < g.rows; ++r) for (int c = 0; c < g.cols; ++c) C[g.idx(r, c)] = 30 + 100 * rnd(r * 53 + c);
        for (int k = 0; k < 1200; ++k) { fill_halo(C, g, false); step(C, N, u, v, s, g, 144, member_scale(3, 0)); swap(C, N); }
        h[rep] = field_hash(C, g);
    }
    check("T8 bit-identical rerun", h[0] == h[1], 0);

    // T9 top-k ordering with ties, and strict threshold (150.0 is NOT above 150)
    vector<Hot> top;
    double vals[6] = {9, 150, 9, 150.0000001, 149.9999999, 5};
    for (int i = 0; i < 6; ++i) { Hot hh{vals[i], i / 3, i % 3}; top.insert(upper_bound(top.begin(), top.end(), hh, hotter), hh); }
    int above = 0; for (double val : vals) above += val > THR[0];
    check("T9 top-k order, tie-break, strict threshold",
          top[0].v == 150.0000001 && top[1].v == 150 && top[2].v == 149.9999999 && top[3].c == 0 && top[4].c == 2 && above == 1, 0);

    // T10 why double buffering: in-place update gives a different, order-dependent answer
    Grid w{40, 40, 1000};
    vector<double> S0(w.size()), ux(1600, 2.0), vy(1600, 1.0), z2(1600, 0.0);
    for (int r = 0; r < 40; ++r) for (int c = 0; c < 40; ++c) S0[w.idx(r, c)] = 30 + 100 * rnd(r * 40 + c);
    vector<double> D = S0, E(w.size());
    for (int k = 0; k < 25; ++k) { fill_halo(D, w, false); step(D, E, ux, vy, z2, w, 144, 1.0); swap(D, E); }
    auto inplace = [&](bool fwd) {
        vector<double> A2 = S0;
        for (int k = 0; k < 25; ++k) {
            fill_halo(A2, w, false);
            for (int t = 0; t < 1600; ++t) {
                int id = fwd ? t : 1599 - t, r = id / 40, c = id % 40;
                size_t i = w.idx(r, c);
                double c0 = A2[i];
                double diff = K / 1e6 * (A2[i + 1] + A2[i - 1] + A2[i + 42] + A2[i - 42] - 4 * c0);
                double adv = (2.0 * (c0 - A2[i - 1]) + 1.0 * (c0 - A2[i - 42])) / 1000.0;
                A2[i] = c0 + 144 * (diff - adv - LAMBDA * c0);
            }
        }
        return A2;
    };
    vector<double> F = inplace(true), Bk = inplace(false);
    double e1 = 0, e2 = 0;
    for (int r = 0; r < 40; ++r) for (int c = 0; c < 40; ++c) {
        e1 = max(e1, fabs(F[w.idx(r, c)] - D[w.idx(r, c)])); e2 = max(e2, fabs(F[w.idx(r, c)] - Bk[w.idx(r, c)]));
    }
    check("T10 in-place update is wrong (max error, ug/m3)", e1 > 1, e1);
    check("T10 in-place depends on loop order (ug/m3)", e2 > 1, e2);

    printf("\n%s (%d failed)\n", fails ? "SOME TESTS FAILED" : "ALL TESTS PASSED", fails);
    return fails ? 1 : 0;
}

// ---------------- main ----------------
int main(int argc, char** argv) {
    string tier = argc > 1 ? argv[1] : "ref64";
    if (tier == "test") return run_tests();
    int members = 1, reps = 1;
    for (int i = 2; i < argc; ++i) {
        string a = argv[i];
        if (a.rfind("members=", 0) == 0) members = atoi(a.c_str() + 8);
        if (a.rfind("reps=", 0) == 0) reps = atoi(a.c_str() + 5);
    }
    Grid g;
    if (tier == "ref64")  g = {64, 64, 1875};   // 120 km / 64 cells  [ASSUMED A2]
    else if (tier == "S") g = {120, 120, 1000};
    else if (tier == "M") g = {480, 480, 250};
    else { printf("usage: serial ref64|S|M [members=N] [reps=N]   or   serial test\n"); return 1; }

    const int sph = steps_per_hour(g.dx);
    const double updates = (double)g.rows * g.cols * sph * HOURS * members;
    printf("SmogCast serial | tier %s | %d x %d | dx %.0f m | dt %.3f s | %d steps | %d member(s)\n",
           tier.c_str(), g.rows, g.cols, g.dx, 3600.0 / sph, sph * HOURS, members);

    // reps > 1: one untimed warm-up, then reps timed runs; report minimum and mean
    vector<Times> T;
    uint64_t hash = 0;
    if (reps > 1) forecast(tier, g, members, false, &hash);
    for (int r = 0; r < reps; ++r) T.push_back(forecast(tier, g, members, true, &hash));
    auto mn = [&](double Times::*p) { double x = 1e300; for (auto& t : T) x = min(x, t.*p); return x; };
    auto av = [&](double Times::*p) { double x = 0; for (auto& t : T) x += t.*p; return x / T.size(); };
    printf("timer        std::chrono::steady_clock, resolution %.3g s\n", timer_resolution());
    printf("final hash   %08x%08x\n", (unsigned)(hash >> 32), (unsigned)(hash & 0xffffffffu));
    printf("time [s]     total | input | stencil | reductions | output\n");
    printf("  minimum    %.4f | %.4f | %.4f | %.4f | %.4f\n", mn(&Times::total), mn(&Times::input), mn(&Times::stencil), mn(&Times::reduce), mn(&Times::output));
    printf("  mean (%d)   %.4f | %.4f | %.4f | %.4f | %.4f\n", reps, av(&Times::total), av(&Times::input), av(&Times::stencil), av(&Times::reduce), av(&Times::output));
    printf("ns per cell update (stencil, minimum): %.3f\n", 1e9 * mn(&Times::stencil) / updates);
    printf("outputs written to output/%s/\n", tier.c_str());
    return 0;
}
