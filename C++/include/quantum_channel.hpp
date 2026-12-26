#pragma once
#include "density_matrix.hpp"
#include <quantum_channel.h>
#include <complex>
#include <cstddef>
#include <vector>
namespace oq {
class QuantumChannel {
public:
    using Matrix = std::vector<std::vector<std::complex<double>>>;
    using KrausOperators = std::vector<Matrix>;
    QuantumChannel(std::size_t dimension, const KrausOperators& operators);
    QuantumChannel(const QuantumChannel& other);
    QuantumChannel(QuantumChannel&& other) noexcept;
    QuantumChannel& operator=(const QuantumChannel& other);
    QuantumChannel& operator=(QuantumChannel&& other) noexcept;
    ~QuantumChannel();
    static QuantumChannel identity(std::size_t dimension);
    std::size_t dimension() const noexcept;
    std::size_t kraus_count() const noexcept;
    DensityMatrix apply(const DensityMatrix& rho) const;
    static QuantumChannel compose(const QuantumChannel& after,const QuantumChannel& before);
private:
    ::QuantumChannel* handle_ = nullptr;
    explicit QuantumChannel(::QuantumChannel* handle);
};
}