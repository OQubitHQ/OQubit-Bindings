#pragma once
#include "oqubit.h"
#include "qubit.hpp"
#include "statevector.hpp"
#include <initializer_list>
namespace oq {
class Gate {
public:
    static bool init();
    static void shutdown();
    static bool ID(Qubit& q);
    static bool H(Qubit& q);
    static bool X(Qubit& q);
    static bool Y(Qubit& q);
    static bool Z(Qubit& q);
    static bool S(Qubit& q);
    static bool T(Qubit& q);
    static bool T_DAGGER(Qubit& q);
    static bool S_DAGGER(Qubit& q);
    static bool CNOT(StateVector& sv,std::initializer_list<size_t> controls,std::initializer_list<size_t> targets);
    static bool CY(StateVector& sv,std::initializer_list<size_t> controls,std::initializer_list<size_t> targets);
    static bool CZ(StateVector& sv,std::initializer_list<size_t> controls,std::initializer_list<size_t> targets);
    static bool CH(StateVector& sv,std::initializer_list<size_t> controls,std::initializer_list<size_t> targets);
    static bool SWAP(StateVector& sv,std::initializer_list<size_t> targets);
    static bool TOFFOLI(StateVector& sv,std::initializer_list<size_t> controls,std::initializer_list<size_t> targets);
    static bool CSWAP(StateVector& sv,std::initializer_list<size_t> controls,std::initializer_list<size_t> targets);
    static Qubit R(const Qubit& q, std::size_t k);
    private:
    static bool apply_single(::Gate* gate, Qubit& q);
    static bool apply_multi(::Gate* gate,StateVector& sv,std::initializer_list<size_t> controls,std::initializer_list<size_t> targets);
};
}