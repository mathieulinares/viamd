// CompChem Space: a map of where computational chemistry calculations live, on three axes
//   X: Atom-steps         (atoms x configurations computed: a single point is atoms x 1, MD atoms x System Time / time step)
//      or System Time     (the time span of the system that is computed; a static calculation sits at the low end)
//      or System Size     (atoms)
//   Y: Execution Time     (wall-clock time of the calculation)
//   Z: Energy Consumption (of the resources used)
// all on log10 scales. The map is drawn in log10 coordinates, the axes labelled in units.
//
// The points are the literature reference cases (data/compchemspace/references.json) and own runs
// (data/compchemspace/runs.json), drawn as spheres with a card on hover. A sphere's radius shows what X does not: the
// atoms, or the steps when X is the System Size (per layer, Auto), fitted to the points shown, with a legend. What is shown is in layers (a sidebar, as the
// Shapespace's): each a filter of the points, split into zones by family, software (CPU / GPU apart) or hardware. A
// zone is the contour of its points, an isosurface of a sum of Gaussians centred on them, joined along their minimum
// spanning tree so that it is in one piece. The default layers: own runs, software zones (hidden), the QM, ML, MM
// regions of the literature, the reference points.

#include <core/md_common.h>
#include <core/md_log.h>
#include <core/md_json.h>
#include <core/md_file.h>
#include <core/md_arena_allocator.h>

#include <resource_path.h>
#include "compchemspace_core.h"
#include <viamd_event.h>
#include <window_menu.h>
#include <viamd.h>
#include <event.h>

#include <imgui.h>
#include <implot3d.h>
#include <property_grid.h>
#include <density_map.h>
#include <implot3d_internal.h>
#include <plot_input.h>

#include <algorithm>
#include <cctype>
#include <cfloat>
#include <climits>
#include <cstdint>
#include <initializer_list>
#include <set>
#include <vector>
#include <string>
#include <cmath>
#include <cstdio>
#include <chrono>
#include <cstdlib>
#include <filesystem>

namespace {

enum Axis { Axis_X, Axis_ExecutionTime, Axis_Energy, Axis_Count };

// What the X axis shows
enum XMode { XMode_AtomSteps, XMode_SystemTime, XMode_SystemSize, XMode_Count };

static const char* x_lbl[XMode_Count] = { "Atom-steps", "System Time", "System Size" };
static const char* axis_lbl[Axis_Count] = { nullptr, "Execution Time", "Energy Consumption" };

// Limits of the map, log10 of atom-steps, seconds or atoms, seconds and kWh
static const float x_min[XMode_Count] = {  0.0f, -16.0f,  0.0f };
static const float x_max[XMode_Count] = { 18.0f,   0.0f, 10.0f };

// What a sphere's radius shows. Auto: what X does not, the atoms, or the steps when X is the System Size.
enum RadiusBy { Radius_Auto, Radius_Atoms, Radius_Steps, Radius_Fixed, Radius_Count };
static const char* radius_lbl[Radius_Count] = { "Auto", "Size (atoms)", "Steps", "Fixed" };
// The radius in NDC: from the smallest to the largest of the points shown, their areas even on a log scale
constexpr double RADIUS_MIN = 0.008;
constexpr double RADIUS_MAX = 0.06;
static const float axis_min[Axis_Count] = { 0.0f, -1.0f, -7.0f };   // X: x_min
static const float axis_max[Axis_Count] = { 0.0f,  8.0f,  8.0f };   // X: x_max

static float lim_min(int a, int mode) { return a == Axis_X ? x_min[mode] : axis_min[a]; }
static float lim_max(int a, int mode) { return a == Axis_X ? x_max[mode] : axis_max[a]; }

// The literature reference points (see load_cases)
static const char* REFERENCES_FILE = "data/compchemspace/references.json";
// Own runs, same format: drawn as points, and in the regions of their family (all QM) as the literature
static const char* RUNS_FILE = "data/compchemspace/runs.json";
// Benchmark runs (the Arrhenius CompChemScale batch), same format plus a "benchmark" object; the energy is estimated
static const char* BENCHMARKS_FILE = "data/compchemspace/benchmarks.json";

// The contour of a region, in the map normalized to [0, 1] along each axis: Gaussians of width CONTOUR_SIGMA around
// its points, cut at CONTOUR_ISO. A lone point is wrapped in a sphere of radius sigma * sqrt(2 ln(1 / iso)).
constexpr float CONTOUR_SIGMA = 0.055f;
constexpr float CONTOUR_ISO = 0.5f;
constexpr int CONTOUR_GRID = 64;        // Grid nodes along each axis
constexpr int SHADOW_GRID = 64;

constexpr float PERSPECTIVE_FOV = 0.5236f;   // Radians, 30 degrees, as the Shapespace's

// The angles to turn to: the first, the default; then facing a pair of axes (%s: the X axis' name)
constexpr int VIEW_PRESETS = 4;
static const char* view_preset_lbl[VIEW_PRESETS] = { "At an angle", "Energy against %s", "Energy against Execution Time",
                                                     "Execution Time against %s (from above)" };
static const double view_preset_el[VIEW_PRESETS] = { 20.0, 0.0, 0.0, 90.0 };
static const double view_preset_az[VIEW_PRESETS] = { -40.0, 0.0, -90.0, 0.0 };
// Zoomed in no further than this many decades along an axis
constexpr double VIEW_MIN_SPAN = 0.3;

// A region's contour for one X mode, in map (log10) coordinates
struct Contour {
    std::vector<double> x, y, z;
    std::vector<double> nx, ny, nz;     // Gradient of the field, along the normalized axes, pointing out
    std::vector<unsigned int> idx;
    double label[3] = {};
    std::vector<float> shadow[Axis_Count];  // The field projected along each axis, on a SHADOW_GRID^2 grid
    int num_refs = 0;
};

// A zone needs a few points to be a volume; with fewer, only its points are drawn
constexpr int MIN_ZONE_POINTS = 3;

enum TaskClass { Task_All, Task_Energy, Task_Gradient, Task_Excited, Task_Correlated, Task_Dynamics, Task_Training, Task_Other, Task_Count };
static const char* task_lbl[Task_Count] = { "All tasks", "SCF / energy", "Gradient / optimization", "Excited states",
                                            "Correlated wavefunction", "Dynamics / sampling", "ML training / data", "Other" };

enum HwClass { Hw_All, Hw_CPU, Hw_GPU, Hw_Other, Hw_Count };
static const char* hw_lbl[Hw_Count] = { "All hardware", "CPU", "GPU", "Unknown / other" };

static bool contains_any(const std::string& s, std::initializer_list<const char*> keys) {
    for (const char* k : keys) {
        if (s.find(k) != std::string::npos) return true;
    }
    return false;
}

// From the free text of the task; the first class that matches, in this order
static int classify_task(const std::string& t) {
    if (contains_any(t, { "Training", "dataset" })) return Task_Training;
    if (contains_any(t, { "MD", "dynamics", "free energy", "Free energy", "sampling" })) return Task_Dynamics;
    if (contains_any(t, { "TDDFT", "excited" })) return Task_Excited;
    if (contains_any(t, { "CC", "CI", "RPA", "MP2" })) return Task_Correlated;
    if (contains_any(t, { "optimization", "gradient", "forces", "scan" })) return Task_Gradient;
    if (contains_any(t, { "SCF", "single point", "ground state" })) return Task_Energy;
    return Task_Other;
}

// GPU when any is used, with CPUs or not
static int classify_hardware(const std::string& h) {
    if (h.empty() || contains_any(h, { "Anton", "volunteer", "Cloud", "unknown", "usage not recorded" })) return Hw_Other;
    if (contains_any(h, { "GPU", "A100", "H100", "V100", "B200", "MI250", "V620", "RTX", "GTX", "A6000" })) return Hw_GPU;
    return Hw_CPU;
}

// The code, without version or variant: "ORCA 6.1.0" and "ORCA (development)" are both ORCA. Empty when not known.
static std::string software_group(const std::string& s) {
    static const char* const known[][2] = {
        { "GPU4PySCF", "GPU4PySCF" }, { "PySCF", "PySCF" }, { "VeloxChem", "VLX" }, { "ORCA", "ORCA" },
        { "TURBOMOLE", "TURBOMOLE" }, { "Q-Chem", "Q-Chem" }, { "Psi4", "Psi4" }, { "TeraChem", "TeraChem" },
        { "QUICK", "QUICK" }, { "GAMESS", "GAMESS" }, { "MRCC", "MRCC" }, { "MiMiC", "MiMiC" }, { "GROMACS", "GROMACS" },
        { "Amber", "Amber" }, { "OpenMM", "OpenMM" }, { "DeePMD", "DeePMD-kit" }, { "Allegro", "Allegro" },
        { "Anton", "Anton" }, { "DFT-FE", "DFT-FE" },
    };
    for (const auto& k : known) {
        if (s.find(k[0]) != std::string::npos) return k[1];
    }
    if (s.empty() || s == "not recorded") return "";
    std::string g = s.substr(0, s.find(" ("));
    const size_t sp = g.rfind(' ');
    if (sp != std::string::npos && sp + 1 < g.size() && std::isdigit((unsigned char)g[sp + 1])) g.resize(sp);
    return g;
}

// VeloxChem's green (of its logo), as your own runs; the other codes in turn, in their order (see init_software_names),
// none of them green. A code on GPUs is its colour, darker.
static const ImVec4 VLX_COLOR(0.0f, 0.635f, 0.529f, 1.0f);   // #00A287
static const ImVec4 software_palette[] = {
    ImVec4(0.95f, 0.40f, 0.35f, 1.0f), ImVec4(0.35f, 0.60f, 1.00f, 1.0f), ImVec4(0.95f, 0.80f, 0.30f, 1.0f),
    ImVec4(0.75f, 0.45f, 0.95f, 1.0f), ImVec4(1.00f, 0.58f, 0.20f, 1.0f), ImVec4(0.95f, 0.55f, 0.75f, 1.0f),
    ImVec4(0.70f, 0.50f, 0.35f, 1.0f), ImVec4(0.60f, 0.68f, 0.85f, 1.0f), ImVec4(0.85f, 0.30f, 0.60f, 1.0f),
    ImVec4(0.55f, 0.80f, 1.00f, 1.0f),
};
constexpr float GPU_SHADE = 0.7f;
static ImVec4 gpu_shade(ImVec4 c) { return ImVec4(c.x * GPU_SHADE, c.y * GPU_SHADE, c.z * GPU_SHADE, c.w); }

// The order of the families in the list of codes
static const char* const family_order[] = { "QM", "QM/MM", "ML", "MM" };
static int family_rank(const std::string& f) {
    for (int i = 0; i < (int)MD_COUNTOF(family_order); ++i) if (f == family_order[i]) return i;
    return (int)MD_COUNTOF(family_order);
}

static const struct { const char* name; ImVec4 color; } family_colors[] = {
    { "QM",    ImVec4(0.95f, 0.55f, 0.20f, 1.0f) },
    { "ML",    ImVec4(0.65f, 0.40f, 0.90f, 1.0f) },
    { "MM",    ImVec4(0.20f, 0.65f, 0.90f, 1.0f) },
    { "QM/MM", ImVec4(0.55f, 0.80f, 0.45f, 1.0f) },
};

// A calculation: a literature reference point or an own run
struct Point {
    std::string family_name, task, method, system, software, hardware, energy_src, assumption, steps_note, citation, link;
    std::string software_name;      // Its software zone's name
    std::string id, execution_status, scope;
    int64_t atoms = -1;
    double steps = -1.0;
    int task_class = Task_Other;
    int hw_class = Hw_Other;
    double x_value[XMode_Count];    // Atom-steps, System Time (s); -1 when not available
    double value[Axis_Count];       // X of the current mode, s, kWh; -1 when not available
    double xpos[XMode_Count];       // On the map (log10), per mode
    double pos[Axis_Count];         // On the map (log10), X of the current mode
    bool xplaced[XMode_Count] = {};
    bool yz_placed = false;
    bool literature = true;
    bool benchmark = false;         // Neither literature nor an own run: a benchmark batch, with estimated energy
    int cores = -1;                 // Of a benchmark
    std::string slurm_job;          // Of a benchmark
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

// LAYERS
// A layer is the points that pass its filter, split into zones (by family, software or hardware): one layer, many
// zones, each a contour of its points, shown or not in the layer's legend. A point in several layers is drawn once,
// in the colour of the topmost.

// The sources of a layer, as bits: literature, own runs and benchmarks, each shown or not
enum Source { Source_Literature = 1, Source_Runs = 2, Source_Benchmarks = 4, Source_All = Source_Literature | Source_Runs };

enum SplitBy { Split_None, Split_Family, Split_Software, Split_Hardware, Split_Count };
static const char* split_lbl[Split_Count] = { "Nothing", "Family", "Software (CPU / GPU)", "Hardware" };

enum Style { Style_Points, Style_Volume, Style_Both, Style_Count };
static const char* style_lbl[Style_Count] = { "Points", "Volume", "Both" };

struct Zone {
    std::string name;
    ImVec4 color;
    bool show = true;
    int num_points = 0;                 // All its points, placed or not
    Contour contour[XMode_Count];
    bool built[XMode_Count] = {};       // Built when first needed
};

struct Layer {
    uint32_t id = 0;
    char name[64] = {};
    bool visible = true;
    ImVec4 color = ImVec4(1, 1, 1, 1);  // Its points and zone when not split
    float opacity = 0.25f;
    int style = Style_Points;
    // Filter
    int source = Source_All;
    std::set<std::string> bench_off;    // The benchmark cells (code and task) left out, see bench_cell
    int family = -1;                    // Index in family_colors; -1 for any
    std::string software;               // Empty for any
    int task = Task_All;
    int hw = Hw_All;
    int split_by = Split_None;
    int radius_by = Radius_Auto;
    bool others_grey = true;            // Of both: the points of zones not shown in grey, as context, else not drawn            // The points' radius by the molecule's size, else all alike

    std::vector<Zone> zones;
    std::vector<int> member;            // Per point: its zone, -1 when not in the layer
    bool dirty = true;                  // Filter or split changed: zones and members to make again

    bool points() const { return style != Style_Volume; }
    bool volumes() const { return style != Style_Points; }
};

struct CompChemSpace : viamd::EventHandler {
    bool show_window = false;

    std::vector<Layer> layers;          // The first on top
    uint32_t next_layer_id = 1;
    uint32_t selected_layer = 0;
    bool show_sidebar = true;
    std::vector<std::string> software_names;    // In order (see init_software_names), with their family and colour
    std::vector<std::string> software_family;
    std::vector<ImVec4> software_color;    // All the codes, the most points first
    bool shading = true;
    bool shadows = true;
    bool perspective = false;
    // The view (plot_input.h): left-drag turns (ImPlot3D), the wheel and middle-drag zoom towards what is under the
    // pointer, right-drag pans, double-click off the box shows all of the map, on a wall turns to face it. Zooming and
    // panning are of the ranges shown; the box stays the same, fitted to the plot.
    struct View {
        double lo[Axis_Count] = {}, hi[Axis_Count] = {};    // The ranges shown, within the map's limits
        float scale = 1.0f;             // ImPlot3D's view scale: the box fitted to the plot
        int preset = -1;                // A rotation to turn to, then -1
        bool panning = false;
        bool dollying = false;
        bool over_box = false;          // Of the last frame: the pointer over a wall of the box
        double anchor[Axis_Count] = {}; // What a middle-drag zooms towards
    } view;
    int x_mode = XMode_AtomSteps;

    Ticks x_ticks[XMode_Count];
    Ticks ticks[Axis_Count];

    std::vector<Point> points;
    std::string live_file, live_error;
    bool live_loaded = false;
    std::filesystem::file_time_type live_stamp{};
    uintmax_t live_size = 0;
    std::chrono::steady_clock::time_point next_refresh{};
    int hovered = -1;
    // Per point, this frame: drawn or not, its colour and whether it is only context (a zone not shown)
    std::vector<ImVec4> point_col;
    std::vector<char> point_vis, point_dim, point_radius_by;   // point_radius_by: resolved, never Auto
    // log10 of the smallest and largest atoms and steps of the points shown, for the radius (see fit_radius)
    double radius_lo[Radius_Count] = {}, radius_hi[Radius_Count] = {};
    bool radius_used[Radius_Count] = {};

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
                if (!live_file.empty() && std::chrono::steady_clock::now() >= next_refresh) {
                    refresh_runs();
                    next_refresh = std::chrono::steady_clock::now() + std::chrono::seconds(2);
                }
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
        load_cases(REFERENCES_FILE, true);
        load_cases(BENCHMARKS_FILE, false, false, true);
        const char* configured = std::getenv("KCSC_IMPACT_DIR");
        const std::string directory = configured ? configured : VIAMD_KCSC_IMPACT_DIR;
        if (configured || !directory.empty()) {
            if (directory.empty() || !std::filesystem::path(directory).is_absolute()) {
                live_error = "KCSC_IMPACT_DIR must be an absolute, nonempty directory; bundled runs are not substituted.";
                MD_LOG_ERROR("%s", live_error.c_str());
            } else {
                live_file = (std::filesystem::path(directory) / "runs.json").string();
                refresh_runs();
                x_mode = XMode_SystemSize;
            }
        } else {
            load_cases(RUNS_FILE, false);
        }
        init_software_names();
        add_default_layers();
        set_x_mode(x_mode);
        view_show_all();

        {
            static const char* units[] = { "", "k", "M", "G", "T", "P", "E" };
            static const int   exps[]  = { 0, 3, 6, 9, 12, 15, 18 };
            decade_ticks(x_ticks[XMode_AtomSteps], 0, 18, units, exps, 7);
            decade_ticks(x_ticks[XMode_SystemSize], 0, 10, units, exps, 4);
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
            t.add(-1.0, "0.1 s");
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
            static const char* units[] = { "mWh", "Wh", "kWh", "MWh", "GWh" };
            static const int   exps[]  = { -6, -3, 0, 3, 6 };
            decade_ticks(ticks[Axis_Energy], (int)axis_min[Axis_Energy], (int)axis_max[Axis_Energy], units, exps, 5);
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

    // The codes: VLX first, then by family (the most common of their points), the most points first; each its colour
    void init_software_names() {
        struct Code { std::string name; int count = 0; std::vector<std::pair<std::string, int>> fams; std::string fam; };
        std::vector<Code> n;
        for (const Point& p : points) {
            if (p.software_name.empty()) continue;
            auto it = std::find_if(n.begin(), n.end(), [&](const Code& c) { return c.name == p.software_name; });
            if (it == n.end()) { n.push_back({ p.software_name }); it = n.end() - 1; }
            it->count += 1;
            auto f = std::find_if(it->fams.begin(), it->fams.end(), [&](const auto& e) { return e.first == p.family_name; });
            if (f == it->fams.end()) it->fams.push_back({ p.family_name, 1 });
            else f->second += 1;
        }
        for (Code& c : n) {
            int best = 0;
            for (auto& f : c.fams) if (f.second > best) { best = f.second; c.fam = f.first; }
        }
        std::stable_sort(n.begin(), n.end(), [](const Code& a, const Code& b) {
            if ((a.name.rfind("VLX", 0) == 0) != (b.name.rfind("VLX", 0) == 0)) return a.name.rfind("VLX", 0) == 0;
            const int fa = family_rank(a.fam), fb = family_rank(b.fam);
            if (fa != fb) return fa < fb;
            return a.count > b.count;
        });
        software_names.clear();
        software_family.clear();
        software_color.clear();
        int pal = 0;
        for (const Code& c : n) {
            software_names.push_back(c.name);
            software_family.push_back(c.fam);
            // VeloxChem's variants (the benchmarks' two installations) are shades of its green
            software_color.push_back(c.name == "VLX" || c.name == "VLX direct" ? VLX_COLOR
                                     : c.name.rfind("VLX", 0) == 0 ? ImVec4(0.45f, 0.85f, 0.72f, 1.0f)
                                     : software_palette[pal++ % (int)MD_COUNTOF(software_palette)]);
        }
    }

    // A software zone's key: the code, and whether on GPUs
    static std::string code_of(const std::string& key, bool* gpu) {
        *gpu = key.size() > 4 && key.compare(key.size() - 4, 4, "-GPU") == 0;
        return *gpu ? key.substr(0, key.size() - 4) : key;
    }

    int software_index(const std::string& code) const {
        for (int i = 0; i < (int)software_names.size(); ++i) if (software_names[i] == code) return i;
        return -1;
    }

    Layer& add_layer(const char* name, int style, int source, int split_by, ImVec4 color) {
        layers.push_back({});
        Layer& l = layers.back();
        l.id = next_layer_id++;
        snprintf(l.name, sizeof(l.name), "%s", name);
        l.style = style;
        l.source = source;
        l.split_by = split_by;
        l.color = color;
        selected_layer = l.id;
        return l;
    }

    // Own runs over the software zones over the family regions; the software zones hidden at first
    void add_default_layers() {
        add_layer("Own runs", Style_Points, Source_Runs, Split_Family, VLX_COLOR);
        add_layer("Benchmarks", Style_Both, Source_Benchmarks, Split_Software, VLX_COLOR);
        add_layer("Software", Style_Both, Source_All, Split_Software, VLX_COLOR).visible = false;
        add_layer("Regions", Style_Volume, Source_All, Split_Family, VLX_COLOR);
        add_layer("Reference points", Style_Points, Source_Literature, Split_Family, VLX_COLOR);
        selected_layer = layers[0].id;
    }

    Layer* find_layer(uint32_t id) {
        for (Layer& l : layers) if (l.id == id) return &l;
        return nullptr;
    }

    // A benchmark's cell in the grid of the filter: its code and the class of its task
    static std::string bench_cell(const Point& p) { return p.software_name + "|" + std::to_string(p.task_class); }

    bool passes_filter(const Layer& l, const Point& p) const {
        if (!(l.source & (p.benchmark ? Source_Benchmarks : p.literature ? Source_Literature : Source_Runs))) return false;
        if (p.benchmark && l.bench_off.count(bench_cell(p))) return false;
        if (l.family >= 0 && p.family_name != family_colors[l.family].name) return false;
        if (!l.software.empty() && p.software_name != l.software) return false;
        return (l.task == Task_All || p.task_class == l.task) && (l.hw == Hw_All || p.hw_class == l.hw);
    }

    // The zone a point of the layer goes to: VLX and VLX-GPU apart
    std::string zone_key(const Layer& l, const Point& p) const {
        switch (l.split_by) {
        case Split_Family:   return p.family_name.empty() ? "Other" : p.family_name;
        case Split_Software: {
            const std::string s = p.software_name.empty() ? "Other" : p.software_name;
            return p.hw_class == Hw_GPU ? s + "-GPU" : s;
        }
        case Split_Hardware: return hw_lbl[p.hw_class == Hw_All ? Hw_Other : p.hw_class];
        default:             return l.name;
        }
    }

    ImVec4 zone_color(const Layer& l, const std::string& key, int k) const {
        static const int np = (int)(sizeof(software_palette) / sizeof(software_palette[0]));
        if (l.split_by == Split_None) return l.color;
        if (l.split_by == Split_Family) {
            for (const auto& f : family_colors) if (key == f.name) return f.color;
        }
        if (l.split_by == Split_Software) {
            bool gpu;
            const int i = software_index(code_of(key, &gpu));
            const ImVec4 c = i >= 0 ? software_color[i] : ImVec4(0.6f, 0.6f, 0.6f, 1.0f);
            return gpu ? gpu_shade(c) : c;
        }
        return software_palette[k % np];
    }

    // The zones from the filter and the split, kept in the order of the codes (the most points first); a zone that was
    // there keeps its colour and whether it is shown
    void update_layer(Layer& l) {
        if (!l.dirty) return;
        l.dirty = false;
        std::vector<Zone> old = std::move(l.zones);
        l.zones.clear();
        l.member.assign(points.size(), -1);
        std::vector<std::string> keys;
        for (const Point& p : points) {
            if (!passes_filter(l, p)) continue;
            const std::string k = zone_key(l, p);
            if (std::find(keys.begin(), keys.end(), k) == keys.end()) keys.push_back(k);
        }
        auto rank = [&](const std::string& k) -> int {
            if (l.split_by == Split_Family) {
                for (int i = 0; i < (int)MD_COUNTOF(family_colors); ++i) if (k == family_colors[i].name) return i;
            } else if (l.split_by == Split_Software) {
                bool gpu;
                const int i = software_index(code_of(k, &gpu));
                if (i >= 0) return 2 * i + gpu;
            } else if (l.split_by == Split_Hardware) {
                for (int i = 0; i < Hw_Count; ++i) if (k == hw_lbl[i]) return i;
            }
            return INT_MAX;
        };
        std::stable_sort(keys.begin(), keys.end(), [&](const std::string& a, const std::string& b) { return rank(a) < rank(b); });
        int pal = 0;
        for (const std::string& k : keys) {
            Zone z;
            z.name = k;
            z.color = zone_color(l, k, l.split_by == Split_Hardware ? pal++ : 0);
            // The codes you would compare against shown at first
            z.show = l.split_by != Split_Software || k == "VLX" || k == "VLX-GPU" || k == "ORCA" || k == "GPU4PySCF"
                     || k.rfind("VLX ", 0) == 0 || k.rfind("Gaussian", 0) == 0;
            for (const Zone& o : old) {
                if (o.name == k) { z.color = o.color; z.show = o.show; }
            }
            l.zones.push_back(std::move(z));
        }
        for (size_t i = 0; i < points.size(); ++i) {
            if (!passes_filter(l, points[i])) continue;
            const std::string k = zone_key(l, points[i]);
            const int zi = (int)(std::find(keys.begin(), keys.end(), k) - keys.begin());
            l.member[i] = zi;
            l.zones[zi].num_points += 1;
        }
    }

    // A zone of family regions is a volume of however few points; any other needs a few
    static bool can_be_volume(const Layer& l, const Zone& z) {
        return z.num_points >= (l.split_by == Split_Family ? 1 : MIN_ZONE_POINTS);
    }

    const Contour& contour(Layer& l, int zi) {
        Zone& z = l.zones[zi];
        if (!z.built[x_mode]) build_contour(l, zi, x_mode);
        return z.contour[x_mode];
    }

    // Per point, the topmost visible layer of points that has it: its zone's colour, or grey and faint when the zone
    // is not shown and the layer is of both (context for the zones shown); not drawn when it is of points only
    void resolve_points() {
        const size_t n = points.size();
        point_col.assign(n, ImVec4(1, 1, 1, 1));
        point_vis.assign(n, 0);
        point_dim.assign(n, 0);
        point_radius_by.assign(n, Radius_Fixed);
        for (size_t i = 0; i < n; ++i) {
            if (!points[i].placed(x_mode)) continue;
            for (const Layer& l : layers) {
                if (!l.visible || !l.points() || l.member[i] < 0) continue;
                const Zone& z = l.zones[l.member[i]];
                if (!z.show && (l.style != Style_Both || !l.others_grey)) continue;
                point_vis[i] = 1;
                point_dim[i] = !z.show;
                point_radius_by[i] = (char)resolved_radius(l);
                point_col[i] = z.show ? z.color : ImVec4(0.55f, 0.55f, 0.58f, 1.0f);
                if (z.show) break;
            }
        }
        fit_radius();
    }

    int resolved_radius(const Layer& l) const {
        if (l.radius_by != Radius_Auto) return l.radius_by;
        return x_mode == XMode_SystemSize ? Radius_Steps : Radius_Atoms;
    }

    // log10 of what a point's radius shows, false when it does not have it
    static bool radius_value(const Point& p, int by, double* v) {
        const double x = by == Radius_Atoms ? (double)p.atoms : by == Radius_Steps ? p.steps : -1.0;
        if (!(x > 0.0)) return false;
        *v = std::log10(x);
        return true;
    }

    // The range of the radius: of the points shown, at least a decade wide
    void fit_radius() {
        for (int b = 0; b < Radius_Count; ++b) {
            radius_lo[b] = DBL_MAX;
            radius_hi[b] = -DBL_MAX;
            radius_used[b] = false;
        }
        for (size_t i = 0; i < points.size(); ++i) {
            if (!point_vis[i]) continue;
            const int b = point_radius_by[i];
            double v;
            if (!radius_value(points[i], b, &v)) continue;
            radius_used[b] = true;
            radius_lo[b] = MD_MIN(radius_lo[b], v);
            radius_hi[b] = MD_MAX(radius_hi[b], v);
        }
        for (int b = 0; b < Radius_Count; ++b) {
            if (!radius_used[b]) continue;
            const double span = radius_hi[b] - radius_lo[b];
            if (span < 1.0) {
                const double mid = 0.5 * (radius_lo[b] + radius_hi[b]);
                radius_lo[b] = mid - 0.5;
                radius_hi[b] = mid + 0.5;
            }
        }
    }

    // The radius, in NDC, of a value (log10) shown by b: its area even between the smallest and the largest
    double radius_of(int b, double v) const {
        const double t = MD_CLAMP((v - radius_lo[b]) / (radius_hi[b] - radius_lo[b]), 0.0, 1.0);
        return std::sqrt(RADIUS_MIN * RADIUS_MIN + t * (RADIUS_MAX * RADIUS_MAX - RADIUS_MIN * RADIUS_MIN));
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

    // The contour of zone zi of layer l for X mode m, from its points placed. Campaigns, aggregates of many jobs, are left out.
    void build_contour(Layer& l, int zi, int m) {
        Zone& r = l.zones[zi];
        r.built[m] = true;
        Contour& ct = r.contour[m];
        ct = Contour{};
        std::vector<double> u[Axis_Count];
        for (size_t pi = 0; pi < points.size(); ++pi) {
            const Point& p = points[pi];
            if (l.member[pi] != zi || p.campaign || !p.placed(m)) continue;
            for (int a = 0; a < Axis_Count; ++a) {
                const double x = a == Axis_X ? p.xpos[m] : p.pos[a];
                u[a].push_back((x - lim_min(a, m)) / (lim_max(a, m) - lim_min(a, m)));
            }
        }
        ct.num_refs = (int)u[0].size();
        if (ct.num_refs == 0 || !can_be_volume(l, r)) return;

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

        // Splatted: each Gaussian, and each tube, only over the nodes within reach (beyond, below 1e-4: nothing that
        // moves the contour), the boundary left at 0 so that the contour closes inside the box, flat against a wall it reaches
        const double reach = std::sqrt(std::log(1e4) / k2);
        auto node_range = [&](double lo, double hi, int& g0, int& g1) {
            g0 = MD_MAX(1, (int)std::ceil((lo - reach) / h));
            g1 = MD_MIN(n - 2, (int)std::floor((hi + reach) / h));
        };
        std::vector<float> f((size_t)n * n * n, 0.0f);
        for (int q = 0; q < np; ++q) {
            int lo[3], hi[3];
            for (int a = 0; a < 3; ++a) node_range(u[a][q], u[a][q], lo[a], hi[a]);
            for (int k = lo[2]; k <= hi[2]; ++k) for (int j = lo[1]; j <= hi[1]; ++j) {
                const float ejk = e[1][(size_t)q * n + j] * e[2][(size_t)q * n + k];
                float* row = &f[((size_t)k * n + j) * n];
                for (int i0 = lo[0]; i0 <= hi[0]; ++i0) row[i0] += e[0][(size_t)q * n + i0] * ejk;
            }
        }
        std::vector<float> tubes((size_t)n * n * n, 0.0f);
        for (int b = 0; b < ne; ++b) {
            const double* pa = &pt[(size_t)edges[2 * b] * 3];
            const double* pb = &pt[(size_t)edges[2 * b + 1] * 3];
            int lo[3], hi[3];
            for (int a = 0; a < 3; ++a) node_range(MD_MIN(pa[a], pb[a]), MD_MAX(pa[a], pb[a]), lo[a], hi[a]);
            for (int k = lo[2]; k <= hi[2]; ++k) for (int j = lo[1]; j <= hi[1]; ++j) for (int i0 = lo[0]; i0 <= hi[0]; ++i0) {
                const double g[3] = { i0 * h, j * h, k * h };
                float& t = tubes[((size_t)k * n + j) * n + i0];
                t = MD_MAX(t, (float)std::exp(-seg_dist2(g, pa, pb, all_axes) * k2));
            }
        }
        for (size_t v = 0; v < f.size(); ++v) f[v] = MD_MAX(f[v], tubes[v]);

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
    void draw_region(const ImPlot3DPlot& plot, const Layer& l, const Zone& r, const Contour& ct) {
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
            const float alpha = MD_MIN(1.0f, l.opacity * (0.4f + 1.8f * edge * edge));
            const ImVec4 col(MD_MIN(1.0f, r.color.x * shade + spec), MD_MIN(1.0f, r.color.y * shade + spec),
                             MD_MIN(1.0f, r.color.z * shade + spec), MD_MIN(1.0f, alpha + spec));
            fill[k] = ImGui::ColorConvertFloat4ToU32(col);
        }

        ImPlot3DSpec spec;
        spec.FillColors = fill.data();
        spec.Flags = ImPlot3DMeshFlags_NoFit | ImPlot3DMeshFlags_NoLines | ImPlot3DMeshFlags_NoMarkers;
        char id[64];
        snprintf(id, sizeof(id), "%s##region%u", r.name.c_str(), l.id);
        ImPlot3D::PlotMesh(id, ct.x.data(), ct.y.data(), ct.z.data(), ct.idx.data(), (int)ct.x.size(), (int)ni, spec);

        ImPlot3D::PushStyleColor(ImPlot3DCol_InlayText, ImVec4(r.color.x, r.color.y, r.color.z, 1.0f));
        ImPlot3D::PlotText(r.name.c_str(), ct.label[0], ct.label[1], ct.label[2], 0.0, ImVec2(0, -10));
        ImPlot3D::PopStyleColor();
    }

    // The region's shadow on each of the three walls at the back of the box (those facing the eye, where ImPlot3D
    // draws the grid): the density of its points seen down the axis, fading from where they gather to nothing
    void draw_shadows(const ImPlot3DPlot& plot, const Layer& l, const Zone& r, const Contour& ct) {
        if (ct.shadow[0].empty()) return;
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

            char id[80];
            snprintf(id, sizeof(id), "%s##shadow%u_%d", r.name.c_str(), l.id, a);
            ImPlot3DSpec fs;
            fs.FillColors = fill.data();
            fs.Flags = ImPlot3DMeshFlags_NoFit | ImPlot3DMeshFlags_NoLines | ImPlot3DMeshFlags_NoMarkers;
            ImPlot3D::PlotMesh(id, vx.data(), vy.data(), vz.data(), shadow_idx.data(), ns * ns, (int)shadow_idx.size(), fs);
        }
    }

    // Reads the cases of a file into points. Literature cases (references.json) also define the regions
    // (build_contour); other files (own runs) are points only.
    bool load_cases(const char* file, bool literature, bool external = false, bool benchmark = false) {
        md_allocator_i* temp = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
        md_str_writer_t sb = md_str_writer_create(temp);
        const md_str_t path = external ? md_str_from_cstr(file)
                                      : viamd::resource_path(&sb, md_str_from_cstr(file));
        const md_str_t text = md_str_empty(path) ? md_str_t{} : md_load_textfile(path, temp);
        md_json_t* doc = text.len ? md_json_parse(text, temp, nullptr) : nullptr;
        if (!doc) {
            MD_LOG_DEBUG("CompChem Space: could not read '%s'", file);
            md_arena_allocator_destroy(temp);
            return false;
        }
        const md_json_val_t root = md_json_root(doc);
        if (external && !compchemspace_validate_runs(root, live_error)) {
            md_arena_allocator_destroy(temp);
            return false;
        }

        auto str = [temp](md_json_val_t v) {
            const md_str_t value = md_json_string(v, temp);
            return std::string(value.ptr ? value.ptr : "", value.len);
        };
        // null or absent: not available (-1)
        auto num = [](md_json_val_t v) {
            double x;
            return md_json_f64(&x, v) && std::isfinite(x) && x >= 0.0 ? x : -1.0;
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
        std::vector<Point> incoming;
        for (md_json_val_t c = md_json_first(cases); md_json_valid(c); c = md_json_next(c)) {
            Point pt;
            pt.id = str(md_json_get(c, MD_STR_LIT("id")));
            pt.execution_status = str(md_json_get(c, MD_STR_LIT("execution_status")));
            pt.scope = str(md_json_get(c, MD_STR_LIT("scope")));
            pt.literature   = literature;
            pt.benchmark    = benchmark;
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
            int64_t atoms;
            pt.atoms = md_json_i64(&atoms, md_json_get(c, MD_STR_LIT("atoms"))) && atoms > 0 ? atoms : -1;
            pt.steps = num(md_json_get(c, MD_STR_LIT("steps")));
            const std::string ref = str(md_json_get(c, MD_STR_LIT("ref")));
            for (size_t k = 0; k < ref_id.size(); ++k) {
                if (ref_id[k] == ref) { pt.citation = ref_cite[k]; pt.link = ref_link[k]; }
            }
            pt.software_name = software_group(pt.software);
            if (benchmark) {
                const md_json_val_t b = md_json_get(c, MD_STR_LIT("benchmark"));
                const std::string variant = str(md_json_get(b, MD_STR_LIT("software_variant")));
                if (!variant.empty()) pt.software_name = variant;   // The installations of one code are zones of their own
                int64_t cores;
                pt.cores = md_json_i64(&cores, md_json_get(b, MD_STR_LIT("cores"))) && cores > 0 ? (int)cores : -1;
                pt.slurm_job = str(md_json_get(b, MD_STR_LIT("slurm_job")));
            }
            pt.task_class = classify_task(pt.task);
            pt.hw_class = classify_hardware(pt.hardware);

            pt.x_value[XMode_AtomSteps] = pt.atoms > 0 && pt.steps > 0.0 ? (double)pt.atoms * pt.steps : -1.0;
            pt.x_value[XMode_SystemTime] = num(md_json_get(c, MD_STR_LIT("system_time_s")));
            pt.x_value[XMode_SystemSize] = pt.atoms > 0 ? (double)pt.atoms : -1.0;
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
            incoming.push_back(std::move(pt));
        }
        points.insert(points.end(), std::make_move_iterator(incoming.begin()), std::make_move_iterator(incoming.end()));
        md_arena_allocator_destroy(temp);
        return true;
    }

    void refresh_runs() {
        std::error_code error;
        const auto stamp = std::filesystem::last_write_time(live_file, error);
        const uintmax_t size = error ? 0 : std::filesystem::file_size(live_file, error);
        if (error || size > 64 * 1024 * 1024) {
            const std::string message = error ? "Live ledger unavailable: " + error.message()
                                             : "Live ledger exceeds the 64 MiB refresh limit";
            if (live_error != message) MD_LOG_ERROR("CompChem Space: %s (%s)", message.c_str(), live_file.c_str());
            live_error = message;
            return;
        }
        if (live_loaded && live_error.empty() && stamp == live_stamp && size == live_size) return;
        std::vector<Point> previous = std::move(points);
        for (const Point& point : previous) if (point.literature || point.benchmark) points.push_back(point);
        const std::string prior_error = live_error;
        live_error.clear();
        if (!load_cases(live_file.c_str(), false, true)) {
            points = std::move(previous);
            if (live_error.empty()) live_error = "Live ledger JSON could not be read or parsed";
            if (live_error != prior_error) MD_LOG_ERROR("CompChem Space: %s (%s)", live_error.c_str(), live_file.c_str());
            return;
        }
        live_loaded = true;
        live_stamp = stamp;
        live_size = size;
        init_software_names();
        set_x_mode(x_mode);
        for (Layer& layer : layers) layer.dirty = true;
        const size_t own_count = std::count_if(points.begin(), points.end(), [](const Point& point) { return !point.literature && !point.benchmark; });
        MD_LOG_INFO("CompChem Space: refreshed live calculation ledger '%s' (%zu calculation attempts)",
                    live_file.c_str(), own_count);
    }

    void draw_live_status() {
        if (!live_file.empty()) ImGui::TextWrapped("Live calculation ledger: %s", live_file.c_str());
        if (!live_error.empty()) {
            ImGui::TextColored(ImVec4(1, 0.35f, 0.3f, 1), "%s", live_loaded ? "LIVE DATA ERROR - showing last valid snapshot" : "LIVE DATA ERROR");
            ImGui::TextWrapped("%s", live_error.c_str());
        }
        int missing = 0;
        for (const Point& point : points) missing += !point.literature && !point.benchmark && !point.placed(x_mode);
        char label[96];
        snprintf(label, sizeof(label), "Unplaced own calculation attempts: %d", missing);
        if (ImGui::Button(label)) ImGui::OpenPopup("##unplaced-runs");
        if (ImGui::BeginPopup("##unplaced-runs")) {
            ImGui::TextDisabled("Missing dimensions do not remove calculations. Execution is not scientific validation.");
            ImGui::BeginChild("##attempts", ImVec2(650, 300));
            for (size_t i = 0; i < points.size(); ++i) {
                const Point& point = points[i];
                if (point.literature || point.benchmark || point.placed(x_mode)) continue;
                ImGui::PushID((int)i);
                if (ImGui::TreeNode("##attempt", "%s | %s", point.task.c_str(),
                                   point.execution_status.empty() ? "historical status not recorded" : point.execution_status.c_str())) {
                    ImGui::TextWrapped("Attempt: %s", point.id.c_str());
                    ImGui::TextWrapped("%s | %s", point.system.c_str(), point.software.c_str());
                    ImGui::Text("Recorded scope: %s", point.scope.empty() ? "not recorded" : point.scope.c_str());
                    ImGui::Text("Missing/invalid dimensions: %s%s%s",
                        point.xplaced[x_mode] ? "" : x_lbl[x_mode],
                        point.value[Axis_ExecutionTime] > 0 ? "" : " execution time",
                        point.value[Axis_Energy] > 0 ? "" : " selected energy");
                    ImGui::TextWrapped("%s", point.assumption.c_str());
                    ImGui::TextWrapped("%s", point.citation.c_str());
                    ImGui::TextWrapped("%s", point.link.c_str());
                    ImGui::TreePop();
                }
                ImGui::PopID();
            }
            ImGui::EndChild();
            ImGui::EndPopup();
        }
    }

    int num_unplaced() const {
        int n = 0;
        for (const Point& p : points) n += p.literature && !p.placed(x_mode);
        return n;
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
            if (!point_vis[k]) continue;
            const double r_ndc = point_radius(k) * ((int)k == hovered ? 1.4 : 1.0);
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
            const ImVec4 c = point_col[k];
            // Estimated energies are lighter: what is measured stands out
            const bool measured = p.energy_src == "measured" || p.energy_src == "derived";
            const float alpha = point_dim[k] ? 0.35f : (measured || (!p.literature && !p.benchmark) ? 1.0f : 0.8f);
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
        if (!plot.Hovered || plot_input_navigating() || view.panning || view.dollying) return;
        const ImVec2 m = ImGui::GetMousePos();
        float best = FLT_MAX;
        for (size_t k = 0; k < points.size(); ++k) {
            if (!point_vis[k]) continue;
            const ImVec2 s = ImPlot3D::PlotToPixels(points[k].pos[0], points[k].pos[1], points[k].pos[2]);
            const float d = (s.x - m.x) * (s.x - m.x) + (s.y - m.y) * (s.y - m.y);
            // Within its radius on screen, at least 6 px
            const float r = MD_MAX(6.0f, (float)point_radius(k) * plot.GetViewScale());
            if (d < r * r && d < best) { best = d; hovered = (int)k; }
        }
    }

    // The radius of a point, in NDC (see radius_of); fixed, or without what it would show: the size of before
    double point_radius(size_t k) const {
        const Point& p = points[k];
        const int b = point_radius_by[k];
        double v;
        if (b == Radius_Fixed || !radius_used[b] || !radius_value(p, b, &v)) return p.benchmark ? 0.018 : p.literature ? 0.022 : 0.03;
        return radius_of(b, v);
    }

    // At the bottom left of the plot, per what the radii of the points shown show: the smallest, middle and largest
    void draw_radius_legend(const ImPlot3DPlot& plot) {
        ImDrawList* dl = ImPlot3D::GetPlotDrawList();
        const float px = plot.GetViewScale();     // Pixels per NDC unit, as the spheres (without perspective)
        const ImRect r = plot.PlotRect;
        float y = r.Max.y - 10.0f;
        const ImU32 fill = IM_COL32(150, 150, 158, 200), text = ImGui::GetColorU32(ImGuiCol_TextDisabled);
        for (int b = Radius_Steps; b >= Radius_Atoms; --b) {
            if (!radius_used[b]) continue;
            const double vals[3] = { radius_lo[b], 0.5 * (radius_lo[b] + radius_hi[b]), radius_hi[b] };
            const float rmax = (float)radius_of(b, vals[2]) * px;
            const float cy = y - rmax;
            float x = r.Min.x + 12.0f;
            const char* title = b == Radius_Atoms ? "Radius: atoms" : "Radius: steps";
            dl->AddText(ImVec2(x, cy - ImGui::GetTextLineHeight() * 0.5f), text, title);
            x += ImGui::CalcTextSize(title).x + 10.0f;
            for (double v : vals) {
                const float rp = (float)radius_of(b, v) * px;
                dl->AddCircleFilled(ImVec2(x + rp, cy), rp, fill);
                const std::string lbl = fmt_count(std::pow(10.0, v));
                dl->AddText(ImVec2(x + 2.0f * rp + 4.0f, cy - ImGui::GetTextLineHeight() * 0.5f), text, lbl.c_str());
                x += 2.0f * rp + 4.0f + ImGui::CalcTextSize(lbl.c_str()).x + 12.0f;
            }
            y = cy - rmax - 8.0f;
        }
    }

    static double estimated_size(const Point& p) { return p.atoms > 0 ? 1.5 * std::cbrt((double)p.atoms) : -1.0; }

    void view_show_all() {
        for (int a = 0; a < Axis_Count; ++a) {
            view.lo[a] = lim_min(a, x_mode);
            view.hi[a] = lim_max(a, x_mode);
        }
    }

    // The ranges scaled by f about the point c (f < 1 zooms in): c stays where it is on the screen. Kept within the map,
    // slid back into it rather than cut, and no narrower than VIEW_MIN_SPAN.
    void view_zoom(const double c[Axis_Count], double f) {
        for (int a = 0; a < Axis_Count; ++a) {
            const double L = lim_min(a, x_mode), H = lim_max(a, x_mode);
            const double span = view.hi[a] - view.lo[a];
            const double ns = MD_CLAMP(span * f, VIEW_MIN_SPAN, H - L);
            const double k = ns / span;
            double lo = c[a] - (c[a] - view.lo[a]) * k;
            lo = MD_CLAMP(lo, L, H - ns);
            view.lo[a] = lo;
            view.hi[a] = lo + ns;
        }
    }

    void view_pan(const double d[Axis_Count]) {
        for (int a = 0; a < Axis_Count; ++a) {
            const double L = lim_min(a, x_mode), H = lim_max(a, x_mode);
            const double span = view.hi[a] - view.lo[a];
            const double lo = MD_CLAMP(view.lo[a] + d[a], L, H - span);
            view.lo[a] = lo;
            view.hi[a] = lo + span;
        }
    }

    // Where the ray through a pixel enters and leaves the box shown (its parameters), false when it misses
    bool view_ray_box(const ImPlot3DRay& ray, double* t_in, double* t_out, int* exit_axis) const {
        const double o[3] = { ray.Origin.x, ray.Origin.y, ray.Origin.z };
        const double d[3] = { ray.Direction.x, ray.Direction.y, ray.Direction.z };
        double a0 = -DBL_MAX, a1 = DBL_MAX;
        int out = -1;
        for (int k = 0; k < 3; ++k) {
            if (std::fabs(d[k]) < 1e-12) {
                if (o[k] < view.lo[k] || o[k] > view.hi[k]) return false;
                continue;
            }
            double a = (view.lo[k] - o[k]) / d[k], b = (view.hi[k] - o[k]) / d[k];
            if (a > b) std::swap(a, b);
            a0 = MD_MAX(a0, a);
            if (b < a1) { a1 = b; out = k; }
        }
        if (!(a0 <= a1)) return false;
        *t_in = a0; *t_out = a1; *exit_axis = out;
        return true;
    }

    // What the pointer points at: the point under it, else the middle of the box along the ray through it, else the
    // middle of the box
    void view_anchor(const ImPlot3DRay& ray, double c[Axis_Count]) const {
        if (hovered >= 0) {
            for (int a = 0; a < Axis_Count; ++a) c[a] = points[hovered].pos[a];
            return;
        }
        double t0, t1;
        int ax;
        if (view_ray_box(ray, &t0, &t1, &ax)) {
            const double t = 0.5 * (t0 + t1);
            c[0] = ray.Origin.x + ray.Direction.x * t;
            c[1] = ray.Origin.y + ray.Direction.y * t;
            c[2] = ray.Origin.z + ray.Direction.z * t;
        } else {
            for (int a = 0; a < Axis_Count; ++a) c[a] = 0.5 * (view.lo[a] + view.hi[a]);
        }
    }

    // Where a ray meets the plane through the middle of the box, across the line of sight: what a pan drags
    static bool ray_plane(const ImPlot3DRay& ray, const double c[3], const ImPlot3DPoint& n, double out[3]) {
        const double dn = ray.Direction.Dot(n);
        if (std::fabs(dn) < 1e-12) return false;
        const double t = ((c[0] - ray.Origin.x) * n.x + (c[1] - ray.Origin.y) * n.y + (c[2] - ray.Origin.z) * n.z) / dn;
        out[0] = ray.Origin.x + ray.Direction.x * t;
        out[1] = ray.Origin.y + ray.Direction.y * t;
        out[2] = ray.Origin.z + ray.Direction.z * t;
        return true;
    }

    // The mouse, once the plot is set up (plot_input.h); what it changes is of the next frame
    void view_input(const ImPlot3DPlot& plot) {
        const ImGuiIO& io = ImGui::GetIO();
        const ImVec2 mouse = ImGui::GetMousePos();
        const ImPlot3DRay ray = ImPlot3D::PixelsToPlotRay(mouse);
        double t0, t1;
        int exit_axis = -1;
        const bool on_box = view_ray_box(ray, &t0, &t1, &exit_axis);
        const bool hov = plot.Hovered && io.KeyMods == ImGuiMod_None;
        view.over_box = hov && on_box;

        if (hov) {
            ImGui::SetKeyOwner(ImGuiKey_MouseWheelY, ImGui::GetCurrentWindow()->ID);
            if (io.MouseWheel != 0.0f) {
                double c[3];
                view_anchor(ray, c);
                view_zoom(c, std::pow(0.85, (double)io.MouseWheel));
            }
            if (ImGui::IsMouseClicked(ImGuiMouseButton_Right)) view.panning = true;
            if (ImGui::IsMouseClicked(ImGuiMouseButton_Middle)) {
                view.dollying = true;
                view_anchor(ray, view.anchor);
            }
            // Off the box: all of the map. On a wall, ImPlot3D turns to face it.
            if (!on_box && ImGui::IsMouseDoubleClicked(ImGuiMouseButton_Left)) view_show_all();
        }
        if (view.dollying) {
            if (!ImGui::IsMouseDown(ImGuiMouseButton_Middle)) view.dollying = false;
            else if (io.MouseDelta.y != 0.0f) view_zoom(view.anchor, std::exp(0.01 * (double)io.MouseDelta.y));
        }
        if (view.panning) {
            if (!ImGui::IsMouseDown(ImGuiMouseButton_Right)) {
                view.panning = false;
            } else if (io.MouseDelta.x != 0.0f || io.MouseDelta.y != 0.0f) {
                // What is under the pointer follows it: the ranges move the other way
                const ImPlot3DRay prev = ImPlot3D::PixelsToPlotRay(mouse - io.MouseDelta);
                const double c[3] = { 0.5 * (view.lo[0] + view.hi[0]), 0.5 * (view.lo[1] + view.hi[1]), 0.5 * (view.lo[2] + view.hi[2]) };
                double p0[3], p1[3];
                if (ray_plane(prev, c, ray.Direction, p0) && ray_plane(ray, c, ray.Direction, p1)) {
                    const double d[3] = { p0[0] - p1[0], p0[1] - p1[1], p0[2] - p1[2] };
                    view_pan(d);
                }
            }
        }

        // The box fills the plot, with room for the labels. Not while it is turned by hand: it settles after.
        ImRect box_px(ImVec2(FLT_MAX, FLT_MAX), ImVec2(-FLT_MAX, -FLT_MAX));
        for (int k = 0; k < 8; ++k) {
            box_px.Add(ImPlot3D::PlotToPixels(k & 1 ? view.hi[0] : view.lo[0], k & 2 ? view.hi[1] : view.lo[1], k & 4 ? view.hi[2] : view.lo[2]));
        }
        const ImVec2 size = ImPlot3D::GetPlotRectSize();
        if (box_px.GetWidth() > 1.0f && box_px.GetHeight() > 1.0f && !(ImGui::IsMouseDown(ImGuiMouseButton_Left) && plot.Held)) {
            const float fit = MD_MIN(size.x * 0.80f / box_px.GetWidth(), size.y * 0.78f / box_px.GetHeight());
            const float target = MD_CLAMP(view.scale * fit, 0.2f, 8.0f);
            view.scale += (target - view.scale) * 0.5f;
        }
    }

    void draw_card(int k) {
        const Point& p = points[k];
        ImGui::BeginTooltip();
        ImGui::PushTextWrapPos(ImGui::GetFontSize() * 32.0f);
        const ImVec4 c = point_dim[k] ? ImVec4(1, 1, 1, 1) : point_col[k];
        ImGui::TextColored(c, "%s", p.family_name.c_str());
        ImGui::SameLine();
        if (p.benchmark) ImGui::TextDisabled("benchmark, %d cores", p.cores);
        else ImGui::TextDisabled(p.literature ? (p.campaign ? "literature, campaign" : "literature") : "own run");
        ImGui::TextUnformatted(p.task.c_str());
        if (!p.execution_status.empty()) ImGui::Text("Execution: %s", p.execution_status.c_str());
        if (!p.id.empty()) ImGui::TextWrapped("Attempt: %s", p.id.c_str());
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
        if (p.atoms > 0) { snprintf(buf, sizeof(buf), "~%.0f \xC3\x85 (guessed from the atoms)", estimated_size(p)); row("Size", buf); }
        row("Software", p.software);
        row("Hardware", p.hardware);
        row("Recorded scope", p.scope);
        ImGui::Separator();
        std::string steps = fmt_count(p.steps);
        if (!p.steps_note.empty()) steps += "  (" + p.steps_note + ")";
        row("Steps", steps);
        row("Atom-steps", fmt_count(p.x_value[XMode_AtomSteps]));
        row("System Time", fmt_system_time(p.x_value[XMode_SystemTime]));
        row("Execution Time", fmt_execution_time(p.value[Axis_ExecutionTime]));
        row("Energy", fmt_energy(p.value[Axis_Energy]) + "  (" + p.energy_src + ")");
        {
            const int b = point_radius_by[k];
            double v;
            row("Radius", b == Radius_Fixed ? "fixed" : !radius_value(p, b, &v) ? "fixed (unknown)" :
                          b == Radius_Atoms ? "atoms" : "steps");
        }
        row("Assumption", p.assumption);
        if (!p.citation.empty()) {
            ImGui::Separator();
            ImGui::TextWrapped("%s", p.citation.c_str());
            if (!p.link.empty()) ImGui::TextDisabled("%s", p.link.c_str());
        }
        ImGui::PopTextWrapPos();
        ImGui::EndTooltip();
    }

    void draw_toolbar() {
        ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, ImVec2(6, 2));
        if (ImGui::Button(ICON_FA_LAYER_GROUP "##layers")) show_sidebar = !show_sidebar;
        ImGui::SetItemTooltip(show_sidebar ? "Hide the layers" : "Show the layers");
        ImGui::SameLine();
        {
            static const int values[XMode_Count] = { XMode_AtomSteps, XMode_SystemTime, XMode_SystemSize };
            static const char* const tips[XMode_Count] = {
                "X: atoms x configurations computed (1 for a single point, System Time / time step for MD)",
                "X: the time span of the system; static calculations sit at the low end",
                "X: the atoms of the system; how the cost scales with the size" };
            int mode = x_mode;
            density_map_segmented("##xmode", x_lbl, values, XMode_Count, &mode, tips, false);
            if (mode != x_mode) {
                set_x_mode(mode);
                view.lo[Axis_X] = lim_min(Axis_X, x_mode);
                view.hi[Axis_X] = lim_max(Axis_X, x_mode);
            }
        }
        ImGui::SameLine();
        if (ImGui::Button(ICON_FA_CUBE " " ICON_FA_CARET_DOWN)) ImGui::OpenPopup("##view3d");
        ImGui::SetItemTooltip("Turn the box to face a pair of axes");
        if (ImGui::BeginPopup("##view3d")) {
            for (int k = 0; k < VIEW_PRESETS; ++k) {
                char lbl[96];
                snprintf(lbl, sizeof(lbl), view_preset_lbl[k], x_lbl[x_mode]);
                if (ImGui::MenuItem(lbl)) view.preset = k;
            }
            ImGui::Separator();
            ImGui::MenuItem("Perspective", nullptr, &perspective);
            ImGui::EndPopup();
        }
        ImGui::SameLine();
        const float bw = ImGui::CalcTextSize(ICON_FA_EXPAND).x + ImGui::CalcTextSize(ICON_FA_GEAR).x + ImGui::GetStyle().FramePadding.x * 4 + ImGui::GetStyle().ItemSpacing.x;
        ImGui::SetCursorPosX(ImGui::GetCursorPosX() + MD_MAX(0.0f, ImGui::GetContentRegionAvail().x - bw));
        if (ImGui::Button(ICON_FA_EXPAND)) {
            view_show_all();
            view.preset = 0;
        }
        ImGui::SetItemTooltip("All of the map, at the first angle (or double-click off the box)");
        ImGui::SameLine();
        if (ImGui::Button(ICON_FA_GEAR)) ImGui::OpenPopup("##settings");
        if (ImGui::BeginPopup("##settings")) {
            ImGui::Checkbox("Shading", &shading);
            ImGui::Checkbox("Shadows", &shadows);
            ImGui::SetItemTooltip("The zones' shadows on the walls at the back");
            ImGui::Checkbox("Perspective", &perspective);
            ImGui::Separator();
            ImGui::TextDisabled("Drag turns, the wheel zooms towards the pointer, right-drag pans, middle-drag zooms.\n"
                                "Double-click off the box shows all of the map; on a wall, turns to face it.");
            ImGui::TextDisabled("Points lighter: estimated energy (all the benchmarks: cores x time x watts per core). "
                                "%d literature cases miss a value on these axes.", num_unplaced());
            ImGui::EndPopup();
        }
        ImGui::PopStyleVar();
    }

    char layer_stats_buf[96];
    const char* layer_stats(const Layer& l) {
        int n = 0;
        for (int m : l.member) n += m >= 0;
        if (l.split_by == Split_None) snprintf(layer_stats_buf, sizeof(layer_stats_buf), "%d points", n);
        else snprintf(layer_stats_buf, sizeof(layer_stats_buf), "%d points \xC2\xB7 %d zones by %s", n, (int)l.zones.size(),
                      l.split_by == Split_Software ? "software" : split_lbl[l.split_by]);
        return layer_stats_buf;
    }

    // What the rows asked for, done once the list is drawn
    struct Actions {
        uint32_t remove = 0, duplicate = 0, up = 0, down = 0;
    };

    void draw_layer_row(Layer& l, Actions* act) {
        ImGui::PushID((int)l.id);
        const float line_h = ImGui::GetTextLineHeight();
        const float row_h = line_h * 2.0f + 8.0f;
        const ImVec2 row_min = ImGui::GetCursorScreenPos();
        const float row_w = ImGui::GetContentRegionAvail().x;

        ImGui::SetNextItemAllowOverlap();
        if (ImGui::Selectable("##row", selected_layer == l.id, ImGuiSelectableFlags_AllowOverlap, ImVec2(row_w, row_h))) selected_layer = l.id;
        if (ImGui::BeginPopupContextItem("##menu")) {
            selected_layer = l.id;
            if (ImGui::MenuItem(ICON_FA_ARROW_UP " Move up", nullptr, false, &l != &layers.front())) act->up = l.id;
            if (ImGui::MenuItem(ICON_FA_ARROW_DOWN " Move down", nullptr, false, &l != &layers.back())) act->down = l.id;
            if (ImGui::MenuItem(ICON_FA_COPY " Duplicate")) act->duplicate = l.id;
            ImGui::Separator();
            if (ImGui::MenuItem(ICON_FA_XMARK " Remove")) act->remove = l.id;
            ImGui::EndPopup();
        }

        ImDrawList* dl = ImGui::GetWindowDrawList();
        const float pad = 4.0f;
        ImGui::SetCursorScreenPos(ImVec2(row_min.x + pad, row_min.y + (row_h - ImGui::GetFrameHeight()) * 0.5f));
        ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0, 0, 0, 0));
        ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, ImVec2(2, ImGui::GetStyle().FramePadding.y));
        if (ImGui::Button(l.visible ? ICON_FA_EYE "##vis" : ICON_FA_EYE_SLASH "##vis")) l.visible = !l.visible;
        ImGui::PopStyleVar();
        ImGui::PopStyleColor();
        ImGui::SetItemTooltip(l.visible ? "Hide" : "Show");

        // The swatch: the layer's colour, or its first zones' when split
        const ImVec2 sw_min = ImVec2(row_min.x + pad + line_h + 8, row_min.y + (row_h - line_h) * 0.5f);
        const ImVec2 sw_max = ImVec2(sw_min.x + line_h, sw_min.y + line_h);
        const float sa = l.visible ? 1.0f : 0.35f;
        const DensityMapSwatch kind = l.style == Style_Points ? DensityMapSwatch_Points : DensityMapSwatch_Contours;
        if (l.split_by == Split_None || l.zones.empty()) {
            density_map_swatch(dl, sw_min, sw_max, kind, l.color, l.style != Style_Points, ImPlotColormap_Deep, sa);
        } else {
            const int nz = MD_MIN(3, (int)l.zones.size());
            const float w = (sw_max.x - sw_min.x) / nz;
            for (int k = 0; k < nz; ++k) {
                const ImVec4 c = l.zones[k].color;
                dl->AddRectFilled(ImVec2(sw_min.x + k * w, sw_min.y), ImVec2(sw_min.x + (k + 1) * w, sw_max.y),
                                  ImGui::ColorConvertFloat4ToU32(ImVec4(c.x, c.y, c.z, sa)), k == 0 ? 3.0f : 0.0f,
                                  k == 0 ? ImDrawFlags_RoundCornersLeft : 0);
            }
        }

        const ImVec2 text_min = ImVec2(sw_max.x + 6, row_min.y + 4);
        const ImVec4 clip = ImVec4(text_min.x, row_min.y, row_min.x + row_w - pad, row_min.y + row_h);
        dl->AddText(ImGui::GetFont(), ImGui::GetFontSize(), text_min, ImGui::GetColorU32(l.visible ? ImGuiCol_Text : ImGuiCol_TextDisabled), l.name, nullptr, 0.0f, &clip);
        const ImU32 dim_col = selected_layer == l.id ? ImGui::GetColorU32(ImGuiCol_Text, 0.7f) : ImGui::GetColorU32(ImGuiCol_TextDisabled);
        dl->AddText(ImGui::GetFont(), ImGui::GetFontSize() * 0.85f, ImVec2(text_min.x, text_min.y + line_h + 1), dim_col, layer_stats(l), nullptr, 0.0f, &clip);

        ImGui::SetCursorScreenPos(ImVec2(row_min.x, row_min.y + row_h + 2));
        ImGui::Dummy(ImVec2(0, 0));
        ImGui::PopID();
    }

    void draw_add_menu() {
        struct Preset { const char* name; int style, source, split; const char* tip; };
        static const Preset presets[] = {
            { "Points",             Style_Points, Source_All,        Split_None,     "Points, one colour" },
            { "Zones by family",    Style_Volume, Source_Literature, Split_Family,   "The QM, ML, MM and QM/MM regions of the literature" },
            { "Zones by software",  Style_Both,   Source_All,        Split_Software, "A zone per code, CPU and GPU apart; check the codes to show" },
            { "Zones by hardware",  Style_Both,   Source_All,        Split_Hardware, "CPU, GPU and special or distributed hardware" },
            { "Benchmarks",         Style_Both,   Source_Benchmarks, Split_Software, "The benchmark batches, a zone per code and installation" },
        };
        for (const Preset& p : presets) {
            if (ImGui::MenuItem(p.name)) {
                static const int np = (int)MD_COUNTOF(software_palette);
                add_layer(p.name, p.style, p.source, p.split, software_palette[(next_layer_id - 1) % np]);
                // On top: the new layer's points over the others
                std::rotate(layers.begin(), layers.end() - 1, layers.end());
            }
            ImGui::SetItemTooltip("%s", p.tip);
        }
    }

    // The benchmarks' grid, code by task, one checkbox per cell with its number of calculations; a cell unchecked is left
    // out of the layer. True when changed.
    bool draw_benchmark_grid(Layer& l) {
        std::vector<std::string> codes;
        std::vector<int> tasks;
        std::vector<std::pair<std::string, int>> count;
        for (const Point& p : points) {
            if (!p.benchmark) continue;
            if (std::find(codes.begin(), codes.end(), p.software_name) == codes.end()) codes.push_back(p.software_name);
            if (std::find(tasks.begin(), tasks.end(), p.task_class) == tasks.end()) tasks.push_back(p.task_class);
            const std::string cell = bench_cell(p);
            auto it = std::find_if(count.begin(), count.end(), [&](const auto& c) { return c.first == cell; });
            if (it == count.end()) count.push_back({ cell, 1 });
            else it->second += 1;
        }
        std::sort(codes.begin(), codes.end(), [&](const std::string& a, const std::string& b) { return software_index(a) < software_index(b); });
        std::sort(tasks.begin(), tasks.end());
        if (codes.empty()) return false;
        bool changed = false;
        prop::row("benchmarks", "Code by task; the number of calculations of each. A cell unchecked is left out.");
        if (ImGui::BeginTable("##benchmark-grid", 1 + (int)tasks.size(), ImGuiTableFlags_SizingFixedFit)) {
            ImGui::TableNextRow();
            for (size_t t = 0; t < tasks.size(); ++t) {
                ImGui::TableSetColumnIndex(1 + (int)t);
                ImGui::TextDisabled("%s", task_lbl[tasks[t]]);
            }
            for (const std::string& code : codes) {
                ImGui::TableNextRow();
                ImGui::TableSetColumnIndex(0);
                ImGui::TextUnformatted(code.c_str());
                for (size_t t = 0; t < tasks.size(); ++t) {
                    const std::string cell = code + "|" + std::to_string(tasks[t]);
                    auto it = std::find_if(count.begin(), count.end(), [&](const auto& c) { return c.first == cell; });
                    ImGui::TableSetColumnIndex(1 + (int)t);
                    if (it == count.end()) { ImGui::TextDisabled("-"); continue; }
                    ImGui::PushID(cell.c_str());
                    bool on = !l.bench_off.count(cell);
                    char label[32];
                    snprintf(label, sizeof(label), "%d##cell", it->second);
                    if (ImGui::Checkbox(label, &on)) {
                        if (on) l.bench_off.erase(cell); else l.bench_off.insert(cell);
                        changed = true;
                    }
                    ImGui::PopID();
                }
            }
            ImGui::EndTable();
        }
        return changed;
    }

    void draw_inspector(Layer& l) {
        bool changed = false;
        prop::begin("compchemspace");
        prop::row("name");
        ImGui::InputText("##name", l.name, sizeof(l.name));
        prop::row("style");
        {
            static const int values[Style_Count] = { Style_Points, Style_Volume, Style_Both };
            static const char* const tips[Style_Count] = { "The points only", "The zones' volumes only",
                                                           "Volumes and points; the points of zones not shown grey, as context" };
            density_map_segmented("##style", style_lbl, values, Style_Count, &l.style, tips, true);
        }
        if (l.split_by == Split_None) {
            prop::row("color");
            if (prop::color("##color", &l.color.x)) {
                for (Zone& z : l.zones) z.color = l.color;
            }
        }
        if (l.volumes()) {
            prop::row("opacity");
            ImGui::SliderFloat("##opacity", &l.opacity, 0.05f, 1.0f, "%.2f");
        }

        if (prop::section("Filter")) {
            prop::row("source");
            {
                static const struct { int bit; const char* name; } sources[] = {
                    { Source_Literature, "Literature" }, { Source_Runs, "Own runs" }, { Source_Benchmarks, "Benchmarks" } };
                for (const auto& s : sources) {
                    ImGui::PushID(s.bit);
                    bool on = (l.source & s.bit) != 0;
                    if (ImGui::Checkbox(s.name, &on)) { l.source = on ? (l.source | s.bit) : (l.source & ~s.bit); changed = true; }
                    ImGui::PopID();
                    ImGui::SameLine();
                }
                ImGui::NewLine();
            }
            if (l.source & Source_Benchmarks) changed |= draw_benchmark_grid(l);
            prop::row("family");
            {
                const char* cur = l.family < 0 ? "Any" : family_colors[l.family].name;
                if (ImGui::BeginCombo("##family", cur)) {
                    if (ImGui::Selectable("Any", l.family < 0)) { l.family = -1; changed = true; }
                    for (int i = 0; i < (int)MD_COUNTOF(family_colors); ++i) {
                        if (ImGui::Selectable(family_colors[i].name, l.family == i)) { l.family = i; changed = true; }
                    }
                    ImGui::EndCombo();
                }
            }
            prop::row("software");
            if (ImGui::BeginCombo("##software", l.software.empty() ? "Any" : l.software.c_str())) {
                if (ImGui::Selectable("Any", l.software.empty())) { l.software.clear(); changed = true; }
                for (const std::string& n : software_names) {
                    if (ImGui::Selectable(n.c_str(), l.software == n)) { l.software = n; changed = true; }
                }
                ImGui::EndCombo();
            }
            prop::row("task");
            changed |= ImGui::Combo("##task", &l.task, task_lbl, Task_Count);
            prop::row("hardware", "GPU: any GPU used, with CPUs or not");
            changed |= ImGui::Combo("##hw", &l.hw, hw_lbl, Hw_Count);
            prop::section_end();
        }

        if (l.points()) {
            prop::row("radius", "What the spheres' radius shows, from the smallest to the largest of the points shown.\n"
                                "Auto: the atoms, or the steps when X is the System Size.");
            ImGui::Combo("##radius", &l.radius_by, radius_lbl, Radius_Count);
        }
        prop::row("split by", "One zone per family, code or hardware: a contour of its points each");
        changed |= ImGui::Combo("##split", &l.split_by, split_lbl, Split_Count);

        if (changed) {
            l.dirty = true;
            update_layer(l);
            hovered = -1;
        }

        if (l.split_by != Split_None && prop::section("Zones")) {
            prop::row("");
            if (ImGui::SmallButton("All")) for (Zone& z : l.zones) z.show = true;
            ImGui::SameLine();
            if (ImGui::SmallButton("None")) for (Zone& z : l.zones) z.show = false;
            if (l.style == Style_Both) {
                ImGui::SameLine();
                ImGui::Checkbox("others in grey", &l.others_grey);
                ImGui::SetItemTooltip("The points of the zones not checked, in grey as context; else not drawn by this layer");
            }
            if (l.split_by == Split_Software) {
                draw_software_table(l);
            } else for (int i = 0; i < (int)l.zones.size(); ++i) {
                Zone& z = l.zones[i];
                ImGui::PushID(i);
                prop::row("");
                ImGui::ColorEdit3("##col", &z.color.x, ImGuiColorEditFlags_NoInputs);
                ImGui::SameLine(0, 4);
                ImGui::Checkbox(z.name.c_str(), &z.show);
                ImGui::SameLine();
                if (can_be_volume(l, z)) ImGui::TextDisabled("%d", z.num_points);
                else ImGui::TextDisabled("%d, points only", z.num_points);
                if (!can_be_volume(l, z)) ImGui::SetItemTooltip("A volume needs %d points", MIN_ZONE_POINTS);
                ImGui::PopID();
            }
            prop::section_end();
        }
        prop::end();
    }

    // A layer split by software: a code per row, its zones on CPUs and on GPUs in two columns, by family. A column's
    // header shows or hides all of it, a code's name its row.
    void draw_software_table(Layer& l) {
        struct Row { std::string code, family; int zone[2] = { -1, -1 }; };
        std::vector<Row> rows;
        for (int i = 0; i < (int)l.zones.size(); ++i) {
            bool gpu;
            const std::string code = code_of(l.zones[i].name, &gpu);
            auto it = std::find_if(rows.begin(), rows.end(), [&](const Row& r) { return r.code == code; });
            if (it == rows.end()) {
                const int si = software_index(code);
                rows.push_back({ code, si >= 0 ? software_family[si] : "" });
                it = rows.end() - 1;
            }
            it->zone[gpu] = i;
        }
        auto set_all = [&](auto pick, auto in) {
            bool any = false;
            for (const Row& r : rows) for (int c = 0; c < 2; ++c) if (r.zone[c] >= 0 && in(r, c)) any |= l.zones[r.zone[c]].show;
            for (const Row& r : rows) for (int c = 0; c < 2; ++c) if (r.zone[c] >= 0 && in(r, c)) pick(l.zones[r.zone[c]], !any);
        };
        auto set = [](Zone& z, bool v) { z.show = v; };

        const ImGuiTableFlags flags = ImGuiTableFlags_SizingFixedFit | ImGuiTableFlags_RowBg | ImGuiTableFlags_BordersInnerH;
        if (!ImGui::BeginTable("##software", 3, flags)) return;
        ImGui::TableSetupColumn("Code", ImGuiTableColumnFlags_WidthStretch);
        ImGui::TableSetupColumn("CPU", ImGuiTableColumnFlags_WidthFixed);
        ImGui::TableSetupColumn("GPU", ImGuiTableColumnFlags_WidthFixed);
        ImGui::TableNextRow(ImGuiTableRowFlags_Headers);
        ImGui::TableNextColumn();
        ImGui::TextDisabled("Code");
        for (int c = 0; c < 2; ++c) {
            ImGui::TableNextColumn();
            if (ImGui::SmallButton(c ? "GPU" : "CPU")) set_all(set, [c](const Row&, int cc) { return cc == c; });
            ImGui::SetItemTooltip(c ? "Show or hide all on GPUs" : "Show or hide all on CPUs only");
        }
        std::string family = "\x01";
        for (int ri = 0; ri < (int)rows.size(); ++ri) {
            const Row& r = rows[ri];
            ImGui::PushID(ri);
            if (r.family != family && r.code != "VLX") {
                family = r.family;
                ImGui::TableNextRow();
                ImGui::TableNextColumn();
                ImGui::TextDisabled("%s", family.empty() ? "Other" : family.c_str());
            } else if (r.code == "VLX") {
                family = "\x01";
            }
            ImGui::TableNextRow();
            ImGui::TableNextColumn();
            if (ImGui::Selectable(r.code.c_str(), false, ImGuiSelectableFlags_None)) {
                set_all(set, [&r](const Row& o, int) { return &o == &r; });
            }
            ImGui::SetItemTooltip("Show or hide %s", r.code.c_str());
            for (int c = 0; c < 2; ++c) {
                ImGui::TableNextColumn();
                if (r.zone[c] < 0) {
                    ImGui::TextDisabled("  -");
                    continue;
                }
                Zone& z = l.zones[r.zone[c]];
                ImGui::PushID(c);
                ImGui::ColorEdit3("##col", &z.color.x, ImGuiColorEditFlags_NoInputs);
                ImGui::SameLine(0, 2);
                ImGui::Checkbox("##show", &z.show);
                if (can_be_volume(l, z)) ImGui::SetItemTooltip("%s, %d points", z.name.c_str(), z.num_points);
                else ImGui::SetItemTooltip("%s, %d points: points only (a volume needs %d)", z.name.c_str(), z.num_points, MIN_ZONE_POINTS);
                ImGui::PopID();
            }
            ImGui::PopID();
        }
        ImGui::EndTable();
    }

    void draw_sidebar() {
        ImGui::AlignTextToFramePadding();
        ImGui::TextDisabled("LAYERS");
        ImGui::SameLine();
        ImGui::SetCursorPosX(ImGui::GetCursorPosX() + MD_MAX(0.0f, ImGui::GetContentRegionAvail().x - ImGui::GetFrameHeight()));
        if (ImGui::Button(ICON_FA_PLUS "##add", ImVec2(ImGui::GetFrameHeight(), 0))) ImGui::OpenPopup("##add_menu");
        ImGui::SetItemTooltip("Add a layer, on top");
        if (ImGui::BeginPopup("##add_menu")) {
            draw_add_menu();
            ImGui::EndPopup();
        }

        Actions act;
        for (Layer& l : layers) draw_layer_row(l, &act);
        if (layers.empty()) ImGui::TextDisabled("No layers: add one with +");

        auto index_of = [&](uint32_t id) {
            for (int i = 0; i < (int)layers.size(); ++i) if (layers[i].id == id) return i;
            return -1;
        };
        if (act.up)   { const int i = index_of(act.up);   std::swap(layers[i], layers[i - 1]); }
        if (act.down) { const int i = index_of(act.down); std::swap(layers[i], layers[i + 1]); }
        if (act.duplicate) {
            const int i = index_of(act.duplicate);
            Layer copy = layers[i];
            copy.id = next_layer_id++;
            copy.dirty = true;
            for (Zone& z : copy.zones) for (bool& b : z.built) b = false;
            layers.insert(layers.begin() + i, std::move(copy));
            selected_layer = layers[i].id;
        }
        // Delete takes the selected layer away
        if (!act.remove && ImGui::IsWindowFocused(ImGuiFocusedFlags_ChildWindows) && !ImGui::GetIO().WantTextInput && ImGui::IsKeyPressed(ImGuiKey_Delete)) {
            act.remove = selected_layer;
        }
        if (act.remove) {
            const int i = index_of(act.remove);
            if (i >= 0) {
                layers.erase(layers.begin() + i);
                if (selected_layer == act.remove) selected_layer = layers.empty() ? 0 : layers[MD_MIN(i, (int)layers.size() - 1)].id;
                hovered = -1;
            }
        }

        if (Layer* l = find_layer(selected_layer)) {
            ImGui::Spacing();
            ImGui::Separator();
            ImGui::Spacing();
            draw_inspector(*l);
        }
    }

    void draw_window() {
        if (!show_window) return;
        ImGui::SetNextWindowSize(ImVec2(900, 700), ImGuiCond_FirstUseEver);
        if (ImGui::Begin("CompChem Space", &show_window, ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoScrollWithMouse)) {
            for (Layer& l : layers) update_layer(l);
            draw_toolbar();
            draw_live_status();
            if (show_sidebar) {
                ImGui::BeginChild("##sidebar", ImVec2(320, 0), ImGuiChildFlags_ResizeX | ImGuiChildFlags_Borders);
                draw_sidebar();
                ImGui::EndChild();
                ImGui::SameLine();
            }
            // The sidebar may have changed a layer
            for (Layer& l : layers) update_layer(l);
            resolve_points();

            // Turning is ImPlot3D's (plot_input.h); zooming, panning and fitting are ours, and there is no menu. A
            // double-click on a wall turns to face it (ImPlot3D); off the box it is ours: all of the map.
            ImPlot3DInputMap& input_map = ImPlot3D::GetInputMap();
            const ImPlot3DInputMap saved_map = input_map;
            input_map.Pan = -1;
            input_map.Fit = -1;
            input_map.Menu = -1;
            if (!view.over_box) input_map.ResetRotation = -1;
            ImPlot3DFlags flags = ImPlot3DFlags_NoLegend | ImPlot3DFlags_NoMouseText | ImPlot3DFlags_NoMenus | ImPlot3DFlags_NoPan | ImPlot3DFlags_NoZoom;
            if (ImGui::GetIO().KeyMods != ImGuiMod_None || view.panning || view.dollying) flags |= ImPlot3DFlags_NoRotate;
            // Opaque, as the Shapespace's: the viewport does not show through
            ImPlot3D::PushStyleColor(ImPlot3DCol_PlotBg, ImVec4(0.11f, 0.11f, 0.12f, 1.0f));
            ImPlot3D::PushStyleColor(ImPlot3DCol_FrameBg, ImVec4(0.11f, 0.11f, 0.12f, 1.0f));
            ImPlot3D::PushStyleVar(ImPlot3DStyleVar_Perspective, perspective ? PERSPECTIVE_FOV : 0.0f);
            ImPlot3D::PushStyleVar(ImPlot3DStyleVar_ViewScaleFactor, view.scale);
            if (ImPlot3D::BeginPlot("##CompChemSpace", ImVec2(-1, -1), flags)) {
                ImPlot3D::SetupAxes(x_lbl[x_mode], axis_lbl[1], axis_lbl[2]);
                ImPlot3D::SetupAxesLimits(view.lo[0], view.hi[0], view.lo[1], view.hi[1], view.lo[2], view.hi[2], ImPlot3DCond_Always);
                for (int a = 0; a < Axis_Count; ++a) {
                    const Ticks& t = a == Axis_X ? x_ticks[x_mode] : ticks[a];
                    ImPlot3D::SetupAxisTicks((ImAxis3D)a, t.values.data(), (int)t.values.size(), t.ptrs.data());
                }
                ImPlot3D::SetupBoxScale(1.4, 1.0, 1.0);
                ImPlot3D::SetupBoxInitialRotation(view_preset_el[0], view_preset_az[0]);
                if (view.preset >= 0) {
                    ImPlot3D::SetupBoxRotation(view_preset_el[view.preset], view_preset_az[view.preset], true, ImPlot3DCond_Always);
                    view.preset = -1;
                } else {
                    ImPlot3D::SetupBoxRotation(view_preset_el[0], view_preset_az[0], false, ImPlot3DCond_Once);
                }

                // Ends the setup: the rotation and the ranges are those of this frame
                ImPlot3D::GetPlotRectPos();
                const ImPlot3DPlot& plot = *ImPlot3D::GetCurrentPlot();
                for (int pass = 0; pass < 2; ++pass) {
                    if (pass == 0 && !shadows) continue;
                    for (Layer& l : layers) {
                        if (!l.visible || !l.volumes()) continue;
                        for (int i = 0; i < (int)l.zones.size(); ++i) {
                            if (!l.zones[i].show || !can_be_volume(l, l.zones[i])) continue;
                            const Contour& ct = contour(l, i);
                            if (pass == 0) draw_shadows(plot, l, l.zones[i], ct);
                            else draw_region(plot, l, l.zones[i], ct);
                        }
                    }
                }
                find_hovered(plot);
                view_input(plot);
                draw_points(plot);
                draw_radius_legend(plot);
                if (hovered >= 0) draw_card(hovered);
                ImPlot3D::EndPlot();
            }
            ImPlot3D::PopStyleVar(2);
            ImPlot3D::PopStyleColor(2);
            input_map = saved_map;
        }
        ImGui::End();
    }
};

static CompChemSpace instance;

}  // namespace
