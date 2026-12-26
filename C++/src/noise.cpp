#include "noise.hpp"
#include <cmath>
#include <stdexcept>

namespace oq {
namespace {
void validate_probability(double p) {
    if (!std::isfinite(p) || p < 0.0 || p > 1.0)
        throw std::invalid_argument("OQubit: noise parameter must be finite and in [0, 1]");
}
}
DensityMatrix Noise::bit_flip(const DensityMatrix& r, double p) { validate_probability(p); return DensityMatrix(noise_bit_flip(r.native_handle(),p)); }
DensityMatrix Noise::phase_flip(const DensityMatrix& r, double p) { validate_probability(p); return DensityMatrix(noise_phase_flip(r.native_handle(),p)); }
DensityMatrix Noise::bit_phase_flip(const DensityMatrix& r, double p) { validate_probability(p); return DensityMatrix(noise_bit_phase_flip(r.native_handle(),p)); }
DensityMatrix Noise::depolarizing(const DensityMatrix& r, double p) { validate_probability(p); return DensityMatrix(noise_depolarizing(r.native_handle(),p)); }
DensityMatrix Noise::amplitude_damping(const DensityMatrix& r, double g) { validate_probability(g); return DensityMatrix(noise_amplitude_damping(r.native_handle(),g)); }
DensityMatrix Noise::phase_damping(const DensityMatrix& r, double g) { validate_probability(g); return DensityMatrix(noise_phase_damping(r.native_handle(),g)); }
} // namespace oq
