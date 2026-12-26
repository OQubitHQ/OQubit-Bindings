#pragma once
#include <complex>
#include <cstddef>
#include <iosfwd>
#include <vector>
#include <density_matrix.h>
#include "qubit.hpp"
namespace oq {
class DensityMatrix {
public:
    explicit DensityMatrix(std::size_t dimension);
    explicit DensityMatrix(const Qubit& qubit);
    DensityMatrix(const DensityMatrix& other);
    DensityMatrix(DensityMatrix&& other) noexcept;
    DensityMatrix& operator=(const DensityMatrix& other);
    DensityMatrix& operator=(DensityMatrix&& other) noexcept;
    ~DensityMatrix();
    static DensityMatrix from_qubit(const Qubit& qubit);
    std::size_t dimension() const noexcept;
    std::complex<double> get(std::size_t row,std::size_t col) const;
    void set(std::size_t row,std::size_t col,std::complex<double> value);
    double trace() const noexcept;
    void print(std::ostream& out) const;
    void print() const;
    ::DensityMatrix* native_handle() noexcept;
    const ::DensityMatrix* native_handle() const noexcept;
private:
    ::DensityMatrix* handle_ = nullptr;
    explicit DensityMatrix(::DensityMatrix* handle);
    friend class Noise;
    friend class QuantumChannel;
};
}