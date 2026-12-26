
#include "density_matrix.hpp"

#include <complex>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

inline oq_complex to_native(std::complex<double> z) {
    oq_complex value;
    __real__ value = z.real();
    __imag__ value = z.imag();
    return value;
}

inline std::complex<double> from_native(oq_complex z) {
    return {__real__ z, __imag__ z};
}

inline std::string basis_label(
    std::size_t index,
    std::size_t qubits
) {
    std::string result;
    result.reserve(qubits);

    for (std::size_t i = qubits; i > 0; --i) {
        result += ((index >> (i - 1)) & 1) ? '1' : '0';
    }

    return result;
}

}

namespace oq {

DensityMatrix::DensityMatrix(std::size_t dimension)
    : handle_(density_matrix_create(dimension)) {
    if (!handle_)
        throw std::invalid_argument(
            "OQubit: invalid density-matrix dimension or allocation failure"
        );
}

DensityMatrix::DensityMatrix(const Qubit& qubit)
    : handle_(nullptr) {

    const ::Qubit* native = qubit.native_handle();

    if (!native)
        throw std::invalid_argument(
            "OQubit: invalid or moved-from qubit"
        );

    handle_ = density_matrix_from_qubit(native);

    if (!handle_)
        throw std::runtime_error(
            "OQubit: failed to construct density matrix from qubit"
        );
}

DensityMatrix::DensityMatrix(::DensityMatrix* handle)
    : handle_(handle) {
    if (!handle_)
        throw std::runtime_error(
            "OQubit: density-matrix operation failed"
        );
}

DensityMatrix::DensityMatrix(const DensityMatrix& other)
    : handle_(density_matrix_copy(other.handle_)) {
    if (!handle_) throw std::bad_alloc();
}

DensityMatrix::DensityMatrix(DensityMatrix&& other) noexcept
    : handle_(other.handle_) {
    other.handle_ = nullptr;
}

DensityMatrix& DensityMatrix::operator=(const DensityMatrix& other) {
    if (this == &other) return *this;

    auto* copy = density_matrix_copy(other.handle_);
    if (!copy) throw std::bad_alloc();

    density_matrix_free(handle_);
    handle_ = copy;

    return *this;
}

DensityMatrix& DensityMatrix::operator=(DensityMatrix&& other) noexcept {
    if (this == &other) return *this;

    density_matrix_free(handle_);
    handle_ = other.handle_;
    other.handle_ = nullptr;

    return *this;
}

DensityMatrix::~DensityMatrix() {
    density_matrix_free(handle_);
}

DensityMatrix DensityMatrix::from_qubit(const Qubit& qubit) {
    return DensityMatrix(qubit);
}

std::size_t DensityMatrix::dimension() const noexcept {
    return handle_ ? handle_->dimension : 0;
}

std::complex<double> DensityMatrix::get(
    std::size_t row,
    std::size_t col
) const {
    if (!handle_ || row >= dimension() || col >= dimension())
        throw std::out_of_range(
            "OQubit: density-matrix index out of range"
        );

    return from_native(density_matrix_get(handle_, row, col));
}

void DensityMatrix::set(
    std::size_t row,
    std::size_t col,
    std::complex<double> value
) {
    if (!handle_ || row >= dimension() || col >= dimension())
        throw std::out_of_range(
            "OQubit: density-matrix index out of range"
        );

    density_matrix_set(handle_, row, col, to_native(value));
}

double DensityMatrix::trace() const noexcept {
    return density_matrix_trace(handle_);
}

void DensityMatrix::print(std::ostream& out) const {
    if (!handle_)
        throw std::runtime_error(
            "OQubit: density matrix is moved-from"
        );

    const std::size_t dim = dimension();

    const bool power_of_two =
        dim > 0 && (dim & (dim - 1)) == 0;

    std::size_t qubits = 0;

    if (power_of_two) {
        for (std::size_t n = dim; n > 1; n >>= 1)
            ++qubits;
    }

    out << "Density Matrix:\n\n";

    if (power_of_two) {
        out << "       ";

        for (std::size_t c = 0; c < dim; ++c)
            out << "|" << basis_label(c, qubits) << ">   ";

        out << '\n';
    }

    for (std::size_t r = 0; r < dim; ++r) {
        if (power_of_two)
            out << "<" << basis_label(r, qubits) << "|  ";
        else
            out << "Row " << r << "  ";

        for (std::size_t c = 0; c < dim; ++c)
            out << get(r, c)
                << (c + 1 == dim ? "" : "  ");

        out << '\n';
    }
}

void DensityMatrix::print() const {
    print(std::cout);
}

::DensityMatrix* DensityMatrix::native_handle() noexcept {
    return handle_;
}

const ::DensityMatrix* DensityMatrix::native_handle() const noexcept {
    return handle_;
}

}
