// Optional Linux diagnostic interposer for the installed RDKit shared library.
// It delegates every energy/gradient call unchanged and times only the interval
// enabled by Python. No RDKit layout or internal data structures are accessed.
// Build with: g++ -O2 -shared -fPIC uff_counts.cpp -ldl -o uff_counts.so
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <dlfcn.h>
#include <time.h>

static bool enabled = false;
static uint64_t energy_calls = 0, gradient_calls = 0;
static double energy_seconds = 0, gradient_seconds = 0;

static double now() {
    timespec stamp;
    clock_gettime(CLOCK_MONOTONIC, &stamp);
    return stamp.tv_sec + stamp.tv_nsec * 1e-9;
}

static void* resolve(const char* symbol) {
    // RDKit is loaded in a local dlopen scope by Python; RTLD_NEXT alone cannot
    // reliably find it. Resolve against its explicit, already loaded library.
    const char* path = std::getenv("MAKRO_UFF_LIBRARY");
    void* handle = path ? dlopen(path, RTLD_NOW | RTLD_NOLOAD) : nullptr;
    void* function = handle ? dlsym(handle, symbol) : nullptr;
    if (!function) {
        std::fprintf(stderr, "Cannot resolve RDKit profiling symbol %s\n", symbol);
        std::abort();
    }
    return function;
}

extern "C" double energy(void*, double*) asm("_ZN11ForceFields10ForceField10calcEnergyEPd");
extern "C" double energy(void* self, double* xyz) {
    static auto real = reinterpret_cast<double (*)(void*, double*)>(
        resolve("_ZN11ForceFields10ForceField10calcEnergyEPd"));
    if (!enabled) return real(self, xyz);
    const double began = now();
    const double value = real(self, xyz);
    energy_seconds += now() - began;
    ++energy_calls;
    return value;
}

extern "C" void gradient(void*, double*, double*) asm("_ZN11ForceFields10ForceField8calcGradEPdS1_");
extern "C" void gradient(void* self, double* xyz, double* grad) {
    static auto real = reinterpret_cast<void (*)(void*, double*, double*)>(
        resolve("_ZN11ForceFields10ForceField8calcGradEPdS1_"));
    if (!enabled) { real(self, xyz, grad); return; }
    const double began = now();
    real(self, xyz, grad);
    gradient_seconds += now() - began;
    ++gradient_calls;
}

extern "C" void uff_profile_reset() {
    energy_calls = gradient_calls = 0;
    energy_seconds = gradient_seconds = 0;
    enabled = true;
}
extern "C" void uff_profile_stop() { enabled = false; }
extern "C" uint64_t uff_profile_energy_calls() { return energy_calls; }
extern "C" uint64_t uff_profile_gradient_calls() { return gradient_calls; }
extern "C" double uff_profile_energy_seconds() { return energy_seconds; }
extern "C" double uff_profile_gradient_seconds() { return gradient_seconds; }
