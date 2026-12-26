#pragma once
#include "oqubit.h"
#include "qubit.hpp"
#include "statevector.hpp"
#include <vector>
#include <cstddef>
namespace oq {
class Measure {
public:
    static int qubit(Qubit& q);
    static int statevector(StateVector& sv, size_t qubit);
    static bool all(StateVector& sv,std::vector<int>& results,size_t count);
};
}