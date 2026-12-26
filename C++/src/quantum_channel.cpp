
#include "quantum_channel.hpp"

#include <limits>
#include <new>
#include <stdexcept>
#include <utility>

namespace {

inline oq_complex to_native(std::complex<double> value) {
    oq_complex result;
    __real__ result = value.real();
    __imag__ result = value.imag();
    return result;
}

} // namespace

namespace oq {

QuantumChannel::QuantumChannel(
    std::size_t dimension,
    const KrausOperators& operators
) : handle_(nullptr) {

    if (dimension == 0 || operators.empty())
        throw std::invalid_argument(
            "OQubit: invalid quantum channel dimensions or empty Kraus operators"
        );

    if (dimension > std::numeric_limits<std::size_t>::max() / dimension)
        throw std::overflow_error("OQubit: matrix size overflow");

    const std::size_t matrix_size = dimension * dimension;

    if (operators.size() >
        std::numeric_limits<std::size_t>::max() / matrix_size)
        throw std::overflow_error("OQubit: Kraus array size overflow");

    std::vector<oq_complex> flattened;
    flattened.reserve(operators.size() * matrix_size);

    for (const auto& matrix : operators) {

        if (matrix.size() != dimension)
            throw std::invalid_argument(
                "OQubit: invalid Kraus matrix row count"
            );

        for (const auto& row : matrix) {

            if (row.size() != dimension)
                throw std::invalid_argument(
                    "OQubit: invalid Kraus matrix column count"
                );

            for (const auto& value : row)
                flattened.push_back(to_native(value));
        }
    }

    handle_ = quantum_channel_create(
        dimension,
        operators.size(),
        flattened.data()
    );

    if (!handle_)
        throw std::invalid_argument(
            "OQubit: invalid Kraus operators or channel creation failed"
        );
}

QuantumChannel::QuantumChannel(::QuantumChannel* handle)
    : handle_(handle) {
    if (!handle_)
        throw std::runtime_error(
            "OQubit: quantum channel operation failed"
        );
}

QuantumChannel::QuantumChannel(const QuantumChannel& other)
    : handle_(nullptr) {

    if (!other.handle_)
        throw std::runtime_error(
            "OQubit: cannot copy moved-from quantum channel"
        );

    handle_ = quantum_channel_create(
        other.handle_->dimension,
        other.handle_->kraus_count,
        other.handle_->operators
    );

    if (!handle_)
        throw std::bad_alloc();
}

QuantumChannel::QuantumChannel(QuantumChannel&& other) noexcept
    : handle_(other.handle_) {
    other.handle_ = nullptr;
}

QuantumChannel& QuantumChannel::operator=(
    const QuantumChannel& other
) {
    if (this == &other) return *this;

    if (!other.handle_)
        throw std::runtime_error(
            "OQubit: cannot copy moved-from quantum channel"
        );

    auto* copy = quantum_channel_create(
        other.handle_->dimension,
        other.handle_->kraus_count,
        other.handle_->operators
    );

    if (!copy) throw std::bad_alloc();

    quantum_channel_free(handle_);
    handle_ = copy;

    return *this;
}

QuantumChannel& QuantumChannel::operator=(
    QuantumChannel&& other
) noexcept {
    if (this == &other) return *this;

    quantum_channel_free(handle_);

    handle_ = other.handle_;
    other.handle_ = nullptr;

    return *this;
}

QuantumChannel::~QuantumChannel() {
    quantum_channel_free(handle_);
}

QuantumChannel QuantumChannel::identity(std::size_t dimension) {
    return QuantumChannel(quantum_channel_identity(dimension));
}

std::size_t QuantumChannel::dimension() const noexcept {
    return handle_ ? handle_->dimension : 0;
}

std::size_t QuantumChannel::kraus_count() const noexcept {
    return handle_ ? handle_->kraus_count : 0;
}

DensityMatrix QuantumChannel::apply(const DensityMatrix& rho) const {

    if (!handle_ || !rho.native_handle())
        throw std::runtime_error(
            "OQubit: invalid or moved-from quantum channel or density matrix"
        );

    if (dimension() != rho.dimension())
        throw std::invalid_argument(
            "OQubit: quantum channel and density matrix dimensions differ"
        );

    auto* result = quantum_channel_apply(
        handle_,
        rho.native_handle()
    );

    if (!result)
        throw std::runtime_error(
            "OQubit: quantum channel application failed"
        );

    return DensityMatrix(result);
}

QuantumChannel QuantumChannel::compose(
    const QuantumChannel& after,
    const QuantumChannel& before
) {
    if (!after.handle_ || !before.handle_)
        throw std::runtime_error(
            "OQubit: cannot compose moved-from quantum channels"
        );

    if (after.dimension() != before.dimension())
        throw std::invalid_argument(
            "OQubit: quantum channel dimensions differ"
        );

    auto* result = quantum_channel_compose(
        after.handle_,
        before.handle_
    );

    if (!result)
        throw std::runtime_error(
            "OQubit: quantum channel composition failed"
        );

    return QuantumChannel(result);
}

} // namespace oq
