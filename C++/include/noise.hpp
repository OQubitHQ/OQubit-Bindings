#pragma once
#include "density_matrix.hpp"
#include <noise.h>
namespace oq {
class Noise final {
public:
    static DensityMatrix bit_flip(const DensityMatrix& rho, double probability);
    static DensityMatrix phase_flip(const DensityMatrix& rho, double probability);
    static DensityMatrix bit_phase_flip(const DensityMatrix& rho, double probability);
    static DensityMatrix depolarizing(const DensityMatrix& rho, double probability);
    static DensityMatrix amplitude_damping(const DensityMatrix& rho, double gamma);
    static DensityMatrix phase_damping(const DensityMatrix& rho, double gamma);
};
}
