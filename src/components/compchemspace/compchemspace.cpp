// CompChem Space: a map of where computational chemistry calculations live, on three axes
//   X: Atom-steps         (atoms x configurations computed: a single point is atoms x 1, MD atoms x System Time / time step)
//      or System Time     (the time span of the system that is computed; a static calculation sits at the low end)
//   Y: Execution Time     (wall-clock time of the calculation)
//   Z: Energy Consumption (of the resources used)
// all on log10 scales. The map is drawn in log10 coordinates, the axes labelled in units.
//
// The QM, ML and MM regions are fixed, defined from accumulated data and not by the user: each is the contour of the
// literature reference points of its family (data/compchemspace/references.json), an isosurface of a sum of
// Gaussians centred on them, joined along their minimum spanning tree so that each region is in one piece. The reference points and own runs (data/compchemspace/runs.json) are drawn as spheres,
// with a card on hover.

#include <core/md_common.h>
#include <core/md_log.h>
#include <core/md_json.h>
#include <core/md_file.h>
#include <core/md_arena_allocator.h>

#include <resource_path.h>
#include <viamd_event.h>
#include <window_menu.h>
#include <viamd.h>
#include <event.h>

#include <imgui.h>
#include <implot3d.h>
#include <implot3d_internal.h>

#include <algorithm>
#include <cfloat>
#include <cstdint>
#include <vector>
#include <string>
#include <cmath>
#include <cstdio>

namespace {

enum Axis { Axis_X, Axis_ExecutionTime, Axis_Energy, Axis_Count };

// What the X axis shows
enum XMode { XMode_AtomSteps, XMode_SystemTime, XMode_Count };

static const char* x_lbl[XMode_Count] = { "Atom-steps", "System Time" };
static const char* axis_lbl[Axis_Count] = { nullptr, "Execution Time", "Energy Consumption" };

// Limits of the map, log10 of atom-steps or seconds, seconds and kWh
static const float x_min[XMode_Count] = {  0.0f, -16.0f };
static const float x_max[XMode_Count] = { 18.0f,   0.0f };
static const float axis_min[Axis_Count] = { 0.0f, 0.0f, -4.0f };    // X: x_min
static const float axis_max[Axis_Count] = { 0.0f, 8.0f,  6.0f };    // X: x_max

static float lim_min(int a, int mode) { return a == Axis_X ? x_min[mode] : axis_min[a]; }
static float lim_max(int a, int mode) { return a == Axis_X ? x_max[mode] : axis_max[a]; }

// The literature reference points that define the regions (see load_cases)
static const char* REFERENCES_FILE = "data/compchemspace/references.json";
// Own runs, same format: drawn as points, not used for the regions
static const char* RUNS_FILE = "data/compchemspace/runs.json";

// The contour of a region, in the map normalized to [0, 1] along each axis: Gaussians of width CONTOUR_SIGMA around
// its points, cut at CONTOUR_ISO. A lone point is wrapped in a sphere of radius sigma * sqrt(2 ln(1 / iso)).
constexpr float CONTOUR_SIGMA = 0.055f;
constexpr float CONTOUR_ISO = 0.5f;
constexpr int CONTOUR_GRID = 64;        // Grid nodes along each axis
constexpr int SHADOW_GRID = 64;

constexpr float PERSPECTIVE_FOV = 0.5236f;   // Radians, 30 degrees, as the Shapespace's

// A region's contour for one X mode, in map (log10) coordinates
struct Contour {
    std::vector<double> x, y, z;
    std::vector<double> nx, ny, nz;     // Gradient of the field, along the normalized axes, pointing out
    std::vector<unsigned int> idx;
    double label[3] = {};
    std::vector<float> shadow[Axis_Count];  // The field projected along each axis, on a SHADOW_GRID^2 grid
    int num_refs = 0;
};

struct Region {
    const char* name;
    ImVec4 color;
    bool show = true;
    Contour contour[XMode_Count];
};

static const Region region_defs[] = {
    { "QM", ImVec4(0.95f, 0.55f, 0.20f, 1.0f) },
    { "ML", ImVec4(0.65f, 0.40f, 0.90f, 1.0f) },
    { "MM", ImVec4(0.20f, 0.65f, 0.90f, 1.0f) },
};

static constexpr int NUM_REGIONS = (int)(sizeof(region_defs) / sizeof(region_defs[0]));

// A calculation: a literature reference point or an own run
struct Point {
    std::string family_name, task, method, system, software, hardware, energy_src, assumption, steps_note, citation, link;
    int64_t atoms = -1;
    double steps = -1.0;
    int family = -1;                // Its region; -1 for a family without one
    double x_value[XMode_Count];    // Atom-steps, System Time (s); -1 when not available
    double value[Axis_Count];       // X of the current mode, s, kWh; -1 when not available
    double xpos[XMode_Count];       // On the map (log10), per mode
    double pos[Axis_Count];         // On the map (log10), X of the current mode
    bool xplaced[XMode_Count] = {};
    bool yz_placed = false;
    bool literature = true;
    bool campaign = false;
    bool placed(int mode) const { return xplaced[mode] && yz_placed; }
};

static std::string fmt_scaled(double v, const double* scale, const char* const* unit, int n) {
    int u = 0;
    while (u + 1 < n && v >= scale[u + 1]) ++u;
    char buf[64];
    const double x = v / scale[u];
    snprintf(buf, sizeof(buf), x < 10.0 ? "%.3g %s" : "%.0f %s", x, unit[u]);
    return buf;
}

static std::string fmt_count(double v) {
    if (v < 0.0) return "n/a";
    static const double scale[] = { 1.0, 1e3, 1e6, 1e9, 1e12, 1e15, 1e18 };
    static const char* unit[] = { "", "k", "M", "G", "T", "P", "E" };
    return fmt_scaled(v, scale, unit, 7);
}

static std::string fmt_system_time(double s) {
    if (s < 0.0) return "n/a";
    if (s == 0.0) return "static";
    static const double scale[] = { 1e-15, 1e-12, 1e-9, 1e-6, 1e-3, 1.0 };
    static const char* unit[] = { "fs", "ps", "ns", "\xC2\xB5s", "ms", "s" };
    return fmt_scaled(s, scale, unit, 6);
}

static std::string fmt_execution_time(double s) {
    if (s < 0.0) return "n/a";
    static const double scale[] = { 1.0, 60.0, 3600.0, 86400.0, 365.0 * 86400.0 };
    static const char* unit[] = { "s", "min", "h", "days", "years" };
    return fmt_scaled(s, scale, unit, 5);
}

static std::string fmt_energy(double kwh) {
    if (kwh < 0.0) return "n/a";
    static const double scale[] = { 1e-6, 1e-3, 1.0, 1e3, 1e6 };
    static const char* unit[] = { "mWh", "Wh", "kWh", "MWh", "GWh" };
    return fmt_scaled(kwh, scale, unit, 5);
}

struct Ticks {
    std::vector<double> values;
    std::vector<std::string> labels;
    std::vector<const char*> ptrs;

    void add(double v, const char* lbl) {
        values.push_back(v);
        labels.push_back(lbl);
    }
    void finish() {
        ptrs.clear();
        for (auto& l : labels) ptrs.push_back(l.c_str());
    }
};

// One tick per decade, named in the largest unit not above it
static void decade_ticks(Ticks& t, int first, int last, const char* const* units, const int* unit_exp, int num_units) {
    for (int e = first; e <= last; ++e) {
        int u = 0;
        while (u + 1 < num_units && e >= unit_exp[u + 1]) ++u;
        char buf[32];
        snprintf(buf, sizeof(buf), "%g %s", std::pow(10.0, e - unit_exp[u]), units[u]);
        t.add(e, buf);
    }
    t.finish();
}

// Marching tetrahedra over a grid of n^3 nodes of field f (inside where f > iso), in normalized coordinates [0, 1].
// Each cube is split into six tetrahedra around its main diagonal, which splits the faces of neighbouring cubes alike:
// the surface is closed. Emits positions and the field's gradient (from central differences) at each vertex.
static void march_tetrahedra(const std::vector<float>& f, int n, float iso,
                             std::vector<double> (&pos)[3], std::vector<double> (&grad)[3], std::vector<unsigned int>& idx) {
    auto at = [&](int i, int j, int k) { return f[((size_t)k * n + j) * n + i]; };
    auto gradient = [&](int i, int j, int k, double g[3]) {
        const float h = 1.0f / (n - 1);
        g[0] = (at(MD_MIN(i + 1, n - 1), j, k) - at(MD_MAX(i - 1, 0), j, k)) / ((MD_MIN(i + 1, n - 1) - MD_MAX(i - 1, 0)) * h);
        g[1] = (at(i, MD_MIN(j + 1, n - 1), k) - at(i, MD_MAX(j - 1, 0), k)) / ((MD_MIN(j + 1, n - 1) - MD_MAX(j - 1, 0)) * h);
        g[2] = (at(i, j, MD_MIN(k + 1, n - 1)) - at(i, j, MD_MAX(k - 1, 0))) / ((MD_MIN(k + 1, n - 1) - MD_MAX(k - 1, 0)) * h);
    };
    static const int corner[8][3] = { {0,0,0}, {1,0,0}, {1,1,0}, {0,1,0}, {0,0,1}, {1,0,1}, {1,1,1}, {0,1,1} };
    static const int tets[6][4] = { {0,5,1,6}, {0,1,2,6}, {0,2,3,6}, {0,3,7,6}, {0,7,4,6}, {0,4,5,6} };
    const double h = 1.0 / (n - 1);

    for (int k = 0; k < n - 1; ++k) for (int j = 0; j < n - 1; ++j) for (int i = 0; i < n - 1; ++i) {
        float v[8];
        bool any_in = false, any_out = false;
        for (int c = 0; c < 8; ++c) {
            v[c] = at(i + corner[c][0], j + corner[c][1], k + corner[c][2]);
            (v[c] > iso ? any_in : any_out) = true;
        }
        if (!any_in || !any_out) continue;

        double p[8][3], g[8][3];
        for (int c = 0; c < 8; ++c) {
            const int ci = i + corner[c][0], cj = j + corner[c][1], ck = k + corner[c][2];
            p[c][0] = ci * h; p[c][1] = cj * h; p[c][2] = ck * h;
            gradient(ci, cj, ck, g[c]);
        }
        auto emit = [&](int a, int b) {
            const double t = (iso - v[a]) / (v[b] - v[a]);
            for (int d = 0; d < 3; ++d) {
                pos[d].push_back(p[a][d] + t * (p[b][d] - p[a][d]));
                grad[d].push_back(-(g[a][d] + t * (g[b][d] - g[a][d])));     // Outwards: where the field falls
            }
            idx.push_back((unsigned)idx.size());
        };
        for (const auto& tet : tets) {
            int in[4], out[4], ni = 0, no = 0;
            for (int c : tet) (v[c] > iso ? in[ni++] : out[no++]) = c;
            if (ni == 1) {
                emit(in[0], out[0]); emit(in[0], out[1]); emit(in[0], out[2]);
            } else if (ni == 3) {
                emit(out[0], in[0]); emit(out[0], in[1]); emit(out[0], in[2]);
            } else if (ni == 2) {
                emit(in[0], out[0]); emit(in[0], out[1]); emit(in[1], out[1]);
                emit(in[0], out[0]); emit(in[1], out[1]); emit(in[1], out[0]);
            }
        }
    }
}

// Squared distance from p to the segment ab, along the axes in use (a 2D projection leaves one out)
static double seg_dist2(const double p[3], const double a[3], const double b[3], const bool use[3]) {
    double ab2 = 0.0, t = 0.0;
    for (int d = 0; d < 3; ++d) if (use[d]) { ab2 += (b[d] - a[d]) * (b[d] - a[d]); t += (p[d] - a[d]) * (b[d] - a[d]); }
    t = ab2 > 0.0 ? MD_CLAMP(t / ab2, 0.0, 1.0) : 0.0;
    double d2 = 0.0;
    for (int d = 0; d < 3; ++d) if (use[d]) { const double x = p[d] - (a[d] + t * (b[d] - a[d])); d2 += x * x; }
    return d2;
}

struct CompChemSpace : viamd::EventHandler {
    bool show_window = false;

    Region regions[NUM_REGIONS];
    float opacity = 0.25f;
    bool shading = true;
    bool shadows = true;
    bool perspective = false;
    bool reset_view = false;
    bool reset_limits = false;
    int x_mode = XMode_AtomSteps;

    Ticks x_ticks[XMode_Count];
    Ticks ticks[Axis_Count];

    std::vector<Point> points;
    int hovered = -1;
    bool show_references = true;
    bool show_runs = true;

    // Scratch, per mesh drawn
    std::vector<double> vx, vy, vz;
    std::vector<ImU32> fill;
    std::vector<unsigned int> pidx;
    // A coarse unit sphere for the points
    std::vector<double> point_sphere_x, point_sphere_y, point_sphere_z;
    std::vector<unsigned int> point_sphere_idx;
    // The SHADOW_GRID^2 grid of the shadows
    std::vector<unsigned int> shadow_idx;

    CompChemSpace() { viamd::event_system_register_handler(*this); }

    void process_events(const viamd::Event* events, size_t num_events) final {
        for (size_t i = 0; i < num_events; ++i) {
            const viamd::Event& e = events[i];
            switch (e.type) {
            case viamd::EventType_ViamdInitialize:
                workspace_register_window("CompChem Space", &show_window);
                init();
                break;
            case viamd::EventType_ViamdFrameTick:
                draw_window();
                break;
            case viamd::EventType_ViamdWindowMenuRequest:
                viamd::window_menu_add(e, "Analysis/CompChem Space", &show_window, {.order = 80});
                break;
            default:
                break;
            }
        }
    }

    void init() {
        for (int i = 0; i < NUM_REGIONS; ++i) regions[i] = region_defs[i];
        load_cases(REFERENCES_FILE, true);
        load_cases(RUNS_FILE, false);
        for (int i = 0; i < NUM_REGIONS; ++i) {
            for (int m = 0; m < XMode_Count; ++m) build_contour(i, m);
        }
        set_x_mode(x_mode);

        {
            static const char* units[] = { "", "k", "M", "G", "T", "P", "E" };
            static const int   exps[]  = { 0, 3, 6, 9, 12, 15, 18 };
            decade_ticks(x_ticks[XMode_AtomSteps], 0, 18, units, exps, 7);
        }
        {
            static const char* units[] = { "fs", "ps", "ns", "\xC2\xB5s", "ms", "s" };
            static const int   exps[]  = { -15, -12, -9, -6, -3, 0 };
            Ticks& t = x_ticks[XMode_SystemTime];
            decade_ticks(t, -16, 0, units, exps, 6);
            // A static calculation has no system time: it sits at the low end
            t.labels[0] = "static";
            t.finish();
        }
        {
            Ticks& t = ticks[Axis_ExecutionTime];
            t.add(0.0, "1 s");
            t.add(std::log10(60.0), "1 min");
            t.add(std::log10(3600.0), "1 h");
            t.add(std::log10(86400.0), "1 day");
            t.add(std::log10(7 * 86400.0), "1 week");
            t.add(std::log10(30 * 86400.0), "1 month");
            t.add(std::log10(365 * 86400.0), "1 year");
            t.finish();
        }
        {
            static const char* units[] = { "Wh", "kWh", "MWh", "GWh" };
            static const int   exps[]  = { -3, 0, 3, 6 };
            decade_ticks(ticks[Axis_Energy], -4, 6, units, exps, 4);
        }

        for (int j = 0; j + 1 < SHADOW_GRID; ++j) {
            for (int i = 0; i + 1 < SHADOW_GRID; ++i) {
                const unsigned a = j * SHADOW_GRID + i, b = a + 1, c = a + SHADOW_GRID, d = c + 1;
                shadow_idx.insert(shadow_idx.end(), { a, b, c, b, d, c });
            }
        }
        make_sphere(point_sphere_x, point_sphere_y, point_sphere_z, point_sphere_idx, 8, 14);
    }

    void set_x_mode(int mode) {
        x_mode = mode;
        for (Point& p : points) {
            p.value[Axis_X] = p.x_value[mode];
            p.pos[Axis_X] = p.xpos[mode];
        }
        hovered = -1;
    }

    // Latitude-longitude unit sphere
    static void make_sphere(std::vector<double>& x, std::vector<double>& y, std::vector<double>& z, std::vector<unsigned int>& idx,
                            int n_lat, int n_lon) {
        const double pi = 3.14159265358979323846;
        for (int i = 0; i <= n_lat; ++i) {
            const double th = pi * i / n_lat;
            for (int j = 0; j <= n_lon; ++j) {
                const double ph = 2.0 * pi * j / n_lon;
                x.push_back(std::sin(th) * std::cos(ph));
                y.push_back(std::sin(th) * std::sin(ph));
                z.push_back(std::cos(th));
            }
        }
        for (int i = 0; i < n_lat; ++i) {
            for (int j = 0; j < n_lon; ++j) {
                const unsigned a = i * (n_lon + 1) + j, b = a + n_lon + 1;
                if (i != 0)         { idx.push_back(a); idx.push_back(b); idx.push_back(a + 1); }
                if (i != n_lat - 1) { idx.push_back(a + 1); idx.push_back(b); idx.push_back(b + 1); }
            }
        }
    }

    // The contour of region i for X mode m, from its literature points (campaigns, aggregates of many jobs, excluded)
    void build_contour(int i, int m) {
        Contour& ct = regions[i].contour[m];
        std::vector<double> u[Axis_Count];
        for (const Point& p : points) {
            if (!p.literature || p.campaign || p.family != i || !p.placed(m)) continue;
            for (int a = 0; a < Axis_Count; ++a) {
                const double x = a == Axis_X ? p.xpos[m] : p.pos[a];
                u[a].push_back((x - lim_min(a, m)) / (lim_max(a, m) - lim_min(a, m)));
            }
        }
        ct.num_refs = (int)u[0].size();
        if (ct.num_refs == 0) return;

        const int n = CONTOUR_GRID;
        const double h = 1.0 / (n - 1);
        const double k2 = 1.0 / (2.0 * CONTOUR_SIGMA * CONTOUR_SIGMA);
        // Separable: the Gaussian of each point along each axis, at each grid node
        std::vector<float> e[Axis_Count];
        for (int a = 0; a < Axis_Count; ++a) {
            e[a].resize((size_t)ct.num_refs * n);
            for (int q = 0; q < ct.num_refs; ++q) {
                for (int g = 0; g < n; ++g) {
                    const double d = g * h - u[a][q];
                    e[a][(size_t)q * n + g] = (float)std::exp(-d * d * k2);
                }
            }
        }
        // One region, not islands: the points are joined by the edges of their minimum spanning tree (Prim), each a
        // tube as thick as a lone point's sphere
        const int np = ct.num_refs;
        std::vector<double> pt((size_t)np * 3);
        for (int q = 0; q < np; ++q) for (int a = 0; a < 3; ++a) pt[(size_t)q * 3 + a] = u[a][q];
        std::vector<int> edges;     // Pairs of point indices
        {
            std::vector<double> best(np, DBL_MAX);
            std::vector<int> from(np, -1);
            std::vector<bool> in(np, false);
            int cur = 0;
            in[0] = true;
            for (int it = 1; it < np; ++it) {
                int next = -1;
                for (int q = 0; q < np; ++q) {
                    if (in[q]) continue;
                    double d2 = 0.0;
                    for (int a = 0; a < 3; ++a) { const double d = pt[(size_t)q * 3 + a] - pt[(size_t)cur * 3 + a]; d2 += d * d; }
                    if (d2 < best[q]) { best[q] = d2; from[q] = cur; }
                    if (next < 0 || best[q] < best[next]) next = q;
                }
                in[next] = true;
                edges.push_back(from[next]);
                edges.push_back(next);
                cur = next;
            }
        }
        const int ne = (int)edges.size() / 2;
        const bool all_axes[3] = { true, true, true };

        std::vector<float> f((size_t)n * n * n, 0.0f);
        for (int k = 1; k < n - 1; ++k) for (int j = 1; j < n - 1; ++j) for (int i0 = 1; i0 < n - 1; ++i0) {
            // The boundary stays at 0: the contour closes inside the box, flat against a wall it reaches
            float s = 0.0f;
            for (int q = 0; q < np; ++q) s += e[0][(size_t)q * n + i0] * e[1][(size_t)q * n + j] * e[2][(size_t)q * n + k];
            const double g[3] = { i0 * h, j * h, k * h };
            for (int b = 0; b < ne && s < 1.0f; ++b) {
                const double d2 = seg_dist2(g, &pt[(size_t)edges[2 * b] * 3], &pt[(size_t)edges[2 * b + 1] * 3], all_axes);
                s = MD_MAX(s, (float)std::exp(-d2 * k2));
            }
            f[((size_t)k * n + j) * n + i0] = s;
        }

        std::vector<double> pos[3], grad[3];
        march_tetrahedra(f, n, CONTOUR_ISO, pos, grad, ct.idx);
        std::vector<double>* out[3] = { &ct.x, &ct.y, &ct.z };
        for (int a = 0; a < Axis_Count; ++a) {
            const double lo = lim_min(a, m), size = lim_max(a, m) - lo;
            out[a]->resize(pos[a].size());
            for (size_t v = 0; v < pos[a].size(); ++v) (*out[a])[v] = lo + pos[a][v] * size;
        }
        ct.nx = std::move(grad[0]); ct.ny = std::move(grad[1]); ct.nz = std::move(grad[2]);

        // The label above the highest point of the contour
        size_t top = 0;
        for (size_t v = 1; v < ct.z.size(); ++v) if (ct.z[v] > ct.z[top]) top = v;
        if (!ct.z.empty()) { ct.label[0] = ct.x[top]; ct.label[1] = ct.y[top]; ct.label[2] = ct.z[top]; }

        // Shadows: the points' Gaussians along the other two axes, seen down axis a
        const int ns = SHADOW_GRID;
        for (int a = 0; a < Axis_Count; ++a) {
            const int au = (a + 1) % 3, aw = (a + 2) % 3;
            std::vector<float>& s = ct.shadow[a];
            s.assign((size_t)ns * ns, 0.0f);
            for (int q = 0; q < np; ++q) {
                for (int j = 0; j < ns; ++j) {
                    const double dw = (double)j / (ns - 1) - u[aw][q];
                    const double ew = std::exp(-dw * dw * k2);
                    if (ew < 1e-4) continue;
                    for (int i0 = 0; i0 < ns; ++i0) {
                        const double du = (double)i0 / (ns - 1) - u[au][q];
                        s[(size_t)j * ns + i0] += (float)(ew * std::exp(-du * du * k2));
                    }
                }
            }
            // The tree's edges too, seen down the axis
            bool use[3] = { true, true, true };
            use[a] = false;
            for (int j = 0; j < ns; ++j) {
                for (int i0 = 0; i0 < ns; ++i0) {
                    float& v = s[(size_t)j * ns + i0];
                    double g[3] = {};
                    g[au] = (double)i0 / (ns - 1);
                    g[aw] = (double)j / (ns - 1);
                    for (int b = 0; b < ne && v < 1.0f; ++b) {
                        const double d2 = seg_dist2(g, &pt[(size_t)edges[2 * b] * 3], &pt[(size_t)edges[2 * b + 1] * 3], use);
                        v = MD_MAX(v, (float)std::exp(-d2 * k2));
                    }
                }
            }
        }
    }

    // ImPlot3D has no lighting: shaded per corner (Gouraud), in view space so the light follows the viewer. The NDC box is
    // turned by the plot's rotation into view space, the eye along +z (NDCToPixels). The edges are more opaque than
    // the middle, as of a translucent shell seen through: the outline of the volume reads, and what is behind it too.
    void draw_region(const ImPlot3DPlot& plot, const Region& r) {
        const Contour& ct = r.contour[x_mode];
        if (ct.idx.empty()) return;

        // The field's gradient is along the normalized axes; in NDC each axis is stretched by NDCScale / its shown share
        double s[3];
        for (int a = 0; a < Axis_Count; ++a) {
            const ImPlot3DAxis& ax = plot.Axes[a];
            s[a] = (ax.Range.Max - ax.Range.Min) / ((lim_max(a, x_mode) - lim_min(a, x_mode)) * ax.NDCScale);
        }

        const ImPlot3DPoint L = ImPlot3DPoint(-0.35, 0.55, 1.0).Normalized();    // From the upper left, in front
        const ImPlot3DPoint H = (L + ImPlot3DPoint(0, 0, 1)).Normalized();

        const size_t ni = ct.idx.size();
        fill.resize(ni);
        for (size_t k = 0; k < ni; ++k) {
            const unsigned v = ct.idx[k];
            const ImPlot3DPoint n = (plot.Rotation * ImPlot3DPoint(ct.nx[v] * s[0], ct.ny[v] * s[1], ct.nz[v] * s[2])).Normalized();
            float shade = 1.0f, spec = 0.0f;
            if (shading) {
                const double d = n.Dot(L);
                shade = 0.35f + 0.65f * (float)(d > 0.0 ? d : 0.0);
                const double hs = n.Dot(H);
                spec = hs > 0.0 ? 0.3f * (float)std::pow(hs, 64.0) : 0.0f;
            }
            const float edge = 1.0f - (float)std::fabs(n.z);
            const float alpha = MD_MIN(1.0f, opacity * (0.4f + 1.8f * edge * edge));
            const ImVec4 col(MD_MIN(1.0f, r.color.x * shade + spec), MD_MIN(1.0f, r.color.y * shade + spec),
                             MD_MIN(1.0f, r.color.z * shade + spec), MD_MIN(1.0f, alpha + spec));
            fill[k] = ImGui::ColorConvertFloat4ToU32(col);
        }

        ImPlot3DSpec spec;
        spec.FillColors = fill.data();
        spec.Flags = ImPlot3DMeshFlags_NoFit | ImPlot3DMeshFlags_NoLines | ImPlot3DMeshFlags_NoMarkers;
        char id[32];
        snprintf(id, sizeof(id), "%s##region", r.name);
        ImPlot3D::PlotMesh(id, ct.x.data(), ct.y.data(), ct.z.data(), ct.idx.data(), (int)ct.x.size(), (int)ni, spec);

        ImPlot3D::PushStyleColor(ImPlot3DCol_InlayText, ImVec4(r.color.x, r.color.y, r.color.z, 1.0f));
        ImPlot3D::PlotText(r.name, ct.label[0], ct.label[1], ct.label[2], 0.0, ImVec2(0, -10));
        ImPlot3D::PopStyleColor();
    }

    // The region's shadow on each of the three walls at the back of the box (those facing the eye, where ImPlot3D
    // draws the grid): the density of its points seen down the axis, fading from where they gather to nothing
    void draw_shadows(const ImPlot3DPlot& plot, const Region& r) {
        const Contour& ct = r.contour[x_mode];
        if (ct.num_refs == 0) return;
        const int ns = SHADOW_GRID;
        for (int a = 0; a < Axis_Count; ++a) {
            ImPlot3DPoint out(0, 0, 0);
            out[a] = 1.0;
            const bool back_is_max = (plot.Rotation * out).z < 0.0;     // The wall at the max of the axis faces away
            const ImPlot3DRange& range = plot.Axes[a].Range;
            // A hair inside the wall, so the shadow sorts in front of it
            const double wall = back_is_max ? range.Max - 1e-3 * range.Size() : range.Min + 1e-3 * range.Size();
            const int au = (a + 1) % 3, aw = (a + 2) % 3;
            const double lo_u = lim_min(au, x_mode), sz_u = lim_max(au, x_mode) - lo_u;
            const double lo_w = lim_min(aw, x_mode), sz_w = lim_max(aw, x_mode) - lo_w;

            std::vector<double>* xs[3] = { &vx, &vy, &vz };
            for (auto* x : xs) x->resize((size_t)ns * ns);
            for (int j = 0; j < ns; ++j) {
                for (int i = 0; i < ns; ++i) {
                    const size_t v = (size_t)j * ns + i;
                    (*xs[a])[v] = wall;
                    (*xs[au])[v] = lo_u + sz_u * i / (ns - 1);
                    (*xs[aw])[v] = lo_w + sz_w * j / (ns - 1);
                }
            }

            // The floor (under Energy Consumption, the vertical) the most: the side walls only hint
            const float alpha = a == Axis_Energy ? 0.35f : 0.12f;
            fill.resize(shadow_idx.size());
            for (size_t k = 0; k < shadow_idx.size(); ++k) {
                const float d = MD_MIN(1.0f, ct.shadow[a][shadow_idx[k]]);
                fill[k] = ImGui::ColorConvertFloat4ToU32(ImVec4(r.color.x, r.color.y, r.color.z, alpha * d * d));
            }

            char id[48];
            snprintf(id, sizeof(id), "%s##shadow%d", r.name, a);
            ImPlot3DSpec fs;
            fs.FillColors = fill.data();
            fs.Flags = ImPlot3DMeshFlags_NoFit | ImPlot3DMeshFlags_NoLines | ImPlot3DMeshFlags_NoMarkers;
            ImPlot3D::PlotMesh(id, vx.data(), vy.data(), vz.data(), shadow_idx.data(), ns * ns, (int)shadow_idx.size(), fs);
        }
    }

    // Reads the cases of a file into points. Literature cases (references.json) also define the regions
    // (build_contour); other files (own runs) are points only.
    bool load_cases(const char* file, bool literature) {
        md_allocator_i* temp = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
        md_str_writer_t sb = md_str_writer_create(temp);
        const md_str_t path = viamd::resource_path(&sb, md_str_from_cstr(file));
        const md_str_t text = md_str_empty(path) ? md_str_t{} : md_load_textfile(path, temp);
        md_json_t* doc = text.len ? md_json_parse(text, temp, nullptr) : nullptr;
        if (!doc) {
            MD_LOG_DEBUG("CompChem Space: could not read '%s'", file);
            md_arena_allocator_destroy(temp);
            return false;
        }
        const md_json_val_t root = md_json_root(doc);

        auto str = [](md_json_val_t v) {
            char buf[1024];
            md_json_string_copy(buf, sizeof(buf), v);
            return std::string(buf);
        };
        // null or absent: not available (-1)
        auto num = [](md_json_val_t v) {
            double x;
            return md_json_f64(&x, v) && x >= 0.0 ? x : -1.0;
        };

        // Reference id -> citation and link
        std::vector<std::string> ref_id, ref_cite, ref_link;
        const md_json_val_t refs = md_json_get(root, MD_STR_LIT("references"));
        for (md_json_val_t r = md_json_first(refs); md_json_valid(r); r = md_json_next(r)) {
            ref_id.push_back(str(md_json_get(r, MD_STR_LIT("id"))));
            ref_cite.push_back(str(md_json_get(r, MD_STR_LIT("citation"))));
            const md_json_val_t doi = md_json_get(r, MD_STR_LIT("doi"));
            ref_link.push_back(md_json_valid(doi) ? "doi:" + str(doi) : str(md_json_get(r, MD_STR_LIT("url"))));
        }

        const md_json_val_t cases = md_json_get(root, MD_STR_LIT("cases"));
        for (md_json_val_t c = md_json_first(cases); md_json_valid(c); c = md_json_next(c)) {
            Point pt;
            pt.literature   = literature;
            pt.family_name  = str(md_json_get(c, MD_STR_LIT("family")));
            pt.task         = str(md_json_get(c, MD_STR_LIT("task")));
            pt.method       = str(md_json_get(c, MD_STR_LIT("method")));
            pt.system       = str(md_json_get(c, MD_STR_LIT("system")));
            pt.software     = str(md_json_get(c, MD_STR_LIT("software")));
            pt.hardware     = str(md_json_get(c, MD_STR_LIT("hardware")));
            pt.energy_src   = str(md_json_get(c, MD_STR_LIT("energy_source")));
            pt.assumption   = str(md_json_get(c, MD_STR_LIT("assumption")));
            pt.steps_note   = str(md_json_get(c, MD_STR_LIT("steps_note")));
            pt.campaign     = md_json_string_eq(md_json_get(c, MD_STR_LIT("scope")), MD_STR_LIT("campaign"));
            const double atoms = num(md_json_get(c, MD_STR_LIT("atoms")));
            pt.atoms = atoms > 0.0 ? (int64_t)atoms : -1;
            pt.steps = num(md_json_get(c, MD_STR_LIT("steps")));
            const std::string ref = str(md_json_get(c, MD_STR_LIT("ref")));
            for (size_t k = 0; k < ref_id.size(); ++k) {
                if (ref_id[k] == ref) { pt.citation = ref_cite[k]; pt.link = ref_link[k]; }
            }
            for (int i = 0; i < NUM_REGIONS; ++i) {
                if (pt.family_name == regions[i].name) pt.family = i;
            }

            pt.x_value[XMode_AtomSteps] = pt.atoms > 0 && pt.steps > 0.0 ? (double)pt.atoms * pt.steps : -1.0;
            pt.x_value[XMode_SystemTime] = num(md_json_get(c, MD_STR_LIT("system_time_s")));
            for (int m = 0; m < XMode_Count; ++m) {
                const double v = pt.x_value[m];
                // A System Time of 0 is a static calculation, at the low end of the axis
                pt.xplaced[m] = v > 0.0 || (v == 0.0 && m == XMode_SystemTime);
                pt.xpos[m] = v > 0.0 ? std::log10(v) : x_min[m];
            }
            pt.value[Axis_ExecutionTime] = num(md_json_get(c, MD_STR_LIT("execution_time_s")));
            pt.value[Axis_Energy] = num(md_json_get(c, MD_STR_LIT("energy_kwh")));
            pt.yz_placed = true;
            for (int a = Axis_ExecutionTime; a < Axis_Count; ++a) {
                if (pt.value[a] > 0.0) pt.pos[a] = std::log10(pt.value[a]);
                else pt.yz_placed = false;
            }
            points.push_back(pt);
        }
        md_arena_allocator_destroy(temp);
        return true;
    }

    int num_unplaced() const {
        int n = 0;
        for (const Point& p : points) n += p.literature && !p.placed(x_mode);
        return n;
    }

    ImVec4 point_color(const Point& p) const {
        if (!p.literature) return ImVec4(1.0f, 1.0f, 1.0f, 1.0f);
        if (p.family >= 0) return regions[p.family].color;
        return ImVec4(0.55f, 0.80f, 0.45f, 1.0f);   // A family without a region (QM/MM)
    }

    bool point_visible(const Point& p) const {
        if (!p.placed(x_mode)) return false;
        if (p.literature && !show_references) return false;
        if (!p.literature && !show_runs) return false;
        return p.family < 0 || regions[p.family].show;
    }

    // All points as one mesh, so that ImPlot3D sorts their triangles together. Constant size on screen: the half
    // extent along each axis is the same in NDC.
    void draw_points(const ImPlot3DPlot& plot) {
        const size_t nv = point_sphere_x.size(), ni = point_sphere_idx.size();
        vx.clear(); vy.clear(); vz.clear(); pidx.clear(); fill.clear();
        const ImPlot3DPoint L = ImPlot3DPoint(-0.35, 0.55, 1.0).Normalized();
        const ImPlot3DPoint H = (L + ImPlot3DPoint(0, 0, 1)).Normalized();
        for (size_t k = 0; k < points.size(); ++k) {
            const Point& p = points[k];
            if (!point_visible(p)) continue;
            const double r_ndc = (int)k == hovered ? 0.04 : (p.literature ? 0.022 : 0.03);
            double h[3];
            for (int a = 0; a < Axis_Count; ++a) {
                const ImPlot3DAxis& ax = plot.Axes[a];
                h[a] = r_ndc * (ax.Range.Max - ax.Range.Min) / ax.NDCScale;
            }
            const unsigned base = (unsigned)vx.size();
            for (size_t i = 0; i < nv; ++i) {
                vx.push_back(p.pos[0] + h[0] * point_sphere_x[i]);
                vy.push_back(p.pos[1] + h[1] * point_sphere_y[i]);
                vz.push_back(p.pos[2] + h[2] * point_sphere_z[i]);
            }
            const ImVec4 c = point_color(p);
            // Estimated energies are lighter: what is measured stands out
            const bool measured = p.energy_src == "measured" || p.energy_src == "derived";
            const float alpha = measured || !p.literature ? 1.0f : 0.8f;
            for (size_t j = 0; j < ni; ++j) {
                const unsigned v = point_sphere_idx[j];
                pidx.push_back(base + v);
                const ImPlot3DPoint n = (plot.Rotation * ImPlot3DPoint(point_sphere_x[v], point_sphere_y[v], point_sphere_z[v])).Normalized();
                const double d = n.Dot(L), hs = n.Dot(H);
                const float shade = 0.4f + 0.6f * (float)(d > 0.0 ? d : 0.0);
                const float spec = hs > 0.0 ? 0.5f * (float)std::pow(hs, 48.0) : 0.0f;
                fill.push_back(ImGui::ColorConvertFloat4ToU32(ImVec4(MD_MIN(1.0f, c.x * shade + spec), MD_MIN(1.0f, c.y * shade + spec),
                                                                     MD_MIN(1.0f, c.z * shade + spec), alpha)));
            }
        }
        if (pidx.empty()) return;
        ImPlot3DSpec spec;
        spec.FillColors = fill.data();
        spec.Flags = ImPlot3DMeshFlags_NoFit | ImPlot3DMeshFlags_NoLines | ImPlot3DMeshFlags_NoMarkers;
        ImPlot3D::PlotMesh("##points", vx.data(), vy.data(), vz.data(), pidx.data(), (int)vx.size(), (int)pidx.size(), spec);

        // The hovered point: dropped to the floor, so its place in the other two axes reads
        if (hovered >= 0) {
            const Point& p = points[hovered];
            const double xs[2] = { p.pos[0], p.pos[0] }, ys[2] = { p.pos[1], p.pos[1] };
            const double zs[2] = { p.pos[2], plot.Axes[Axis_Energy].Range.Min };
            ImPlot3DSpec ls;
            ls.LineColor = ImVec4(1, 1, 1, 0.6f);
            ls.LineWeight = 1.5f;
            ImPlot3D::PlotLine("##drop", xs, ys, zs, 2, ls);
        }
    }

    // The point under the mouse: the nearest on screen within its radius
    void find_hovered(const ImPlot3DPlot& plot) {
        hovered = -1;
        if (!plot.Hovered) return;
        const ImVec2 m = ImGui::GetMousePos();
        float best = 10.0f * 10.0f;
        for (size_t k = 0; k < points.size(); ++k) {
            if (!point_visible(points[k])) continue;
            const ImVec2 s = ImPlot3D::PlotToPixels(points[k].pos[0], points[k].pos[1], points[k].pos[2]);
            const float d = (s.x - m.x) * (s.x - m.x) + (s.y - m.y) * (s.y - m.y);
            if (d < best) { best = d; hovered = (int)k; }
        }
    }

    void draw_card(const Point& p) {
        ImGui::BeginTooltip();
        ImGui::PushTextWrapPos(ImGui::GetFontSize() * 32.0f);
        const ImVec4 c = point_color(p);
        ImGui::TextColored(c, "%s", p.family_name.c_str());
        ImGui::SameLine();
        ImGui::TextDisabled(p.literature ? (p.campaign ? "literature, campaign" : "literature") : "own run");
        ImGui::TextUnformatted(p.task.c_str());
        ImGui::Separator();

        char buf[64];
        auto row = [](const char* lbl, const std::string& v) {
            if (v.empty()) return;
            ImGui::TextDisabled("%-15s", lbl);
            ImGui::SameLine();
            ImGui::TextWrapped("%s", v.c_str());
        };
        row("Method", p.method);
        std::string sys = p.system;
        if (p.atoms > 0) { snprintf(buf, sizeof(buf), " (%lld atoms)", (long long)p.atoms); sys += buf; }
        row("System", sys);
        row("Software", p.software);
        row("Hardware", p.hardware);
        ImGui::Separator();
        std::string steps = fmt_count(p.steps);
        if (!p.steps_note.empty()) steps += "  (" + p.steps_note + ")";
        row("Steps", steps);
        row("Atom-steps", fmt_count(p.x_value[XMode_AtomSteps]));
        row("System Time", fmt_system_time(p.x_value[XMode_SystemTime]));
        row("Execution Time", fmt_execution_time(p.value[Axis_ExecutionTime]));
        row("Energy", fmt_energy(p.value[Axis_Energy]) + "  (" + p.energy_src + ")");
        row("Assumption", p.assumption);
        if (!p.citation.empty()) {
            ImGui::Separator();
            ImGui::TextWrapped("%s", p.citation.c_str());
            if (!p.link.empty()) ImGui::TextDisabled("%s", p.link.c_str());
        }
        ImGui::PopTextWrapPos();
        ImGui::EndTooltip();
    }

    void draw_controls() {
        for (int i = 0; i < NUM_REGIONS; ++i) {
            Region& r = regions[i];
            ImGui::PushID(i);
            if (i > 0) ImGui::SameLine();
            ImGui::ColorEdit3("##col", &r.color.x, ImGuiColorEditFlags_NoInputs);
            ImGui::SameLine(0, 4);
            ImGui::Checkbox(r.name, &r.show);
            if (ImGui::IsItemHovered()) {
                const int n = r.contour[x_mode].num_refs;
                if (n > 0) ImGui::SetTooltip("Contour of %d literature reference points", n);
                else ImGui::SetTooltip("No literature reference points (%s)", REFERENCES_FILE);
            }
            ImGui::PopID();
        }
        ImGui::SameLine(0, 20);
        ImGui::SetNextItemWidth(120);
        ImGui::SliderFloat("Opacity", &opacity, 0.05f, 1.0f, "%.2f");
        ImGui::SameLine();
        ImGui::Checkbox("Shading", &shading);
        ImGui::SameLine();
        ImGui::Checkbox("Shadows", &shadows);
        ImGui::SameLine();
        ImGui::Checkbox("Perspective", &perspective);
        ImGui::SameLine();
        if (ImGui::Button("Reset view")) reset_view = true;

        ImGui::SetNextItemWidth(130);
        int mode = x_mode;
        if (ImGui::Combo("X axis", &mode, x_lbl, XMode_Count) && mode != x_mode) {
            set_x_mode(mode);
            reset_limits = true;
        }
        if (ImGui::IsItemHovered()) {
            ImGui::SetTooltip("Atom-steps: atoms x configurations computed (1 for a single point, System Time / time step for MD).\n"
                              "System Time: the time span of the system; static calculations sit at the low end.");
        }
        ImGui::SameLine(0, 20);
        ImGui::Checkbox("Reference points", &show_references);
        if (ImGui::IsItemHovered()) {
            ImGui::SetTooltip("Literature cases; lighter when the energy is estimated.\n%d cases miss a value on these axes and are not placed.", num_unplaced());
        }
        ImGui::SameLine();
        ImGui::Checkbox("Own runs", &show_runs);
    }

    void draw_window() {
        if (!show_window) return;
        ImGui::SetNextWindowSize(ImVec2(900, 700), ImGuiCond_FirstUseEver);
        if (ImGui::Begin("CompChem Space", &show_window)) {
            draw_controls();

            const ImPlot3DCond cond = reset_view ? ImPlot3DCond_Always : ImPlot3DCond_Once;
            const ImPlot3DCond lim_cond = reset_view || reset_limits ? ImPlot3DCond_Always : ImPlot3DCond_Once;
            // Opaque, as the Shapespace's: the viewport does not show through
            ImPlot3D::PushStyleColor(ImPlot3DCol_PlotBg, ImVec4(0.11f, 0.11f, 0.12f, 1.0f));
            ImPlot3D::PushStyleColor(ImPlot3DCol_FrameBg, ImVec4(0.11f, 0.11f, 0.12f, 1.0f));
            ImPlot3D::PushStyleVar(ImPlot3DStyleVar_Perspective, perspective ? PERSPECTIVE_FOV : 0.0f);
            if (ImPlot3D::BeginPlot("##CompChemSpace", ImVec2(-1, -1), ImPlot3DFlags_NoLegend | ImPlot3DFlags_NoMouseText)) {
                ImPlot3D::SetupAxes(x_lbl[x_mode], axis_lbl[1], axis_lbl[2]);
                ImPlot3D::SetupAxesLimits(x_min[x_mode], x_max[x_mode], axis_min[1], axis_max[1], axis_min[2], axis_max[2], lim_cond);
                for (int a = 0; a < Axis_Count; ++a) {
                    const Ticks& t = a == Axis_X ? x_ticks[x_mode] : ticks[a];
                    ImPlot3D::SetupAxisTicks((ImAxis3D)a, t.values.data(), (int)t.values.size(), t.ptrs.data());
                }
                ImPlot3D::SetupBoxScale(1.4, 1.0, 1.0);
                ImPlot3D::SetupBoxRotation(20.0, -40.0, reset_view, cond);
                reset_view = false;
                reset_limits = false;

                // Ends the setup: the rotation and the ranges are those of this frame
                ImPlot3D::GetPlotRectPos();
                const ImPlot3DPlot& plot = *ImPlot3D::GetCurrentPlot();
                if (shadows) {
                    for (int i = 0; i < NUM_REGIONS; ++i) {
                        if (regions[i].show) draw_shadows(plot, regions[i]);
                    }
                }
                for (int i = 0; i < NUM_REGIONS; ++i) {
                    if (regions[i].show) draw_region(plot, regions[i]);
                }
                find_hovered(plot);
                draw_points(plot);
                if (hovered >= 0) draw_card(points[hovered]);
                ImPlot3D::EndPlot();
            }
            ImPlot3D::PopStyleVar();
            ImPlot3D::PopStyleColor(2);
        }
        ImGui::End();
    }
};

static CompChemSpace instance;

}  // namespace
