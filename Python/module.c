
#define PY_SSIZE_T_CLEAN

#include <Python.h>
#include <complex.h>
#include <stdlib.h>
#include <stdint.h>
#include <limits.h>
#include <time.h>
#include <oqubit.h>

/* ============================================================
 * Python object structures
 * ============================================================ */

typedef struct {
    PyObject_HEAD
    Qubit q;
} PyQubit;

typedef struct {
    PyObject_HEAD
    Gate *gate;
} PyGate;

typedef struct {
    PyObject_HEAD
    StateVector *sv;
} PyStateVector;

typedef struct {
    PyObject_HEAD
    DensityMatrix *rho;
} PyDensityMatrix;

typedef struct {
    PyObject_HEAD
    QuantumChannel *channel;
} PyQuantumChannel;


/* ============================================================
 * Python types
 * ============================================================ */

static PyTypeObject PyQubitType = {
    PyVarObject_HEAD_INIT(NULL, 0)
};

static PyTypeObject PyGateType = {
    PyVarObject_HEAD_INIT(NULL, 0)
};

static PyTypeObject PyStateVectorType = {
    PyVarObject_HEAD_INIT(NULL, 0)
};

static PyTypeObject PyDensityMatrixType = {
    PyVarObject_HEAD_INIT(NULL, 0)
};

static PyTypeObject PyQuantumChannelType = {
    PyVarObject_HEAD_INIT(NULL, 0)
};


/* ============================================================
 * Qubit wrapper
 * ============================================================ */

static PyObject *native_qubit_from_c(Qubit *q)
{
    if (q == NULL)
        return PyErr_NoMemory();

    PyQubit *obj = PyObject_New(PyQubit, &PyQubitType);

    if (obj == NULL) {
        qubit_free(q);
        return NULL;
    }

    obj->q = *q;
    qubit_free(q);

    return (PyObject *)obj;
}

static PyObject *oq_get_alpha(PyQubit *self, void *closure)
{
    return PyComplex_FromDoubles(
        creal(self->q.alpha),
        cimag(self->q.alpha)
    );
}

static PyObject *oq_get_beta(PyQubit *self, void *closure)
{
    return PyComplex_FromDoubles(
        creal(self->q.beta),
        cimag(self->q.beta)
    );
}

static PyObject *oq_qubit_normalize(PyQubit *self, PyObject *args)
{
    if (qubit_normalize(&self->q))
        Py_RETURN_TRUE;

    Py_RETURN_FALSE;
}

static PyObject *oq_qubit_is_normalized(PyQubit *self, PyObject *args)
{
    if (qubit_is_normalized(&self->q))
        Py_RETURN_TRUE;

    Py_RETURN_FALSE;
}

static PyMethodDef oq_qubit_instance_methods[] = {
    {
        "normalize",
        (PyCFunction)oq_qubit_normalize,
        METH_NOARGS,
        "Normalize the qubit."
    },
    {
        "is_normalized",
        (PyCFunction)oq_qubit_is_normalized,
        METH_NOARGS,
        "Check whether the qubit is normalized."
    },
    {NULL, NULL, 0, NULL}
};

static PyGetSetDef oq_qubit_getset[] = {
    {
        "alpha",
        (getter)oq_get_alpha,
        NULL,
        "Qubit alpha amplitude.",
        NULL
    },
    {
        "beta",
        (getter)oq_get_beta,
        NULL,
        "Qubit beta amplitude.",
        NULL
    },
    {NULL, NULL, NULL, NULL, NULL}
};


/* ============================================================
 * Gate wrapper
 * ============================================================ */

static PyObject *gate_wrap(Gate *gate)
{
    if (gate == NULL) {
        PyErr_SetString(
            PyExc_RuntimeError,
            "Gate is not initialized."
        );
        return NULL;
    }

    PyGate *obj = PyObject_New(PyGate, &PyGateType);

    if (obj == NULL)
        return NULL;

    obj->gate = gate;

    return (PyObject *)obj;
}

/*
 * Gate factories are assumed to return library-managed gates
 * initialized by gates_init(). Do not free individual gates here.
 */

static void gate_dealloc(PyGate *self)
{
    self->gate = NULL;
    Py_TYPE(self)->tp_free((PyObject *)self);
}

#define DEFINE_GATE_FUNCTION(name, symbol)                  \
static PyObject *py_gate_##name(                             \
    PyObject *self, PyObject *args)                          \
{                                                            \
    (void)self;                                              \
    (void)args;                                              \
    return gate_wrap(symbol);                                \
}

DEFINE_GATE_FUNCTION(ID, ID)
DEFINE_GATE_FUNCTION(H, H)
DEFINE_GATE_FUNCTION(X, X)
DEFINE_GATE_FUNCTION(Y, Y)
DEFINE_GATE_FUNCTION(Z, Z)
DEFINE_GATE_FUNCTION(S, S)
DEFINE_GATE_FUNCTION(T, T)
DEFINE_GATE_FUNCTION(S_DAGGER, S_DAGGER)
DEFINE_GATE_FUNCTION(T_DAGGER, T_DAGGER)
DEFINE_GATE_FUNCTION(CNOT, CNOT)
DEFINE_GATE_FUNCTION(CY, CY)
DEFINE_GATE_FUNCTION(CZ, CZ)
DEFINE_GATE_FUNCTION(CH, CH)
DEFINE_GATE_FUNCTION(SWAP, SWAP)
DEFINE_GATE_FUNCTION(TOFFOLI, TOFFOLI)
DEFINE_GATE_FUNCTION(CSWAP, CSWAP)


/* ============================================================
 * Single-qubit gate application
 * ============================================================ */

static PyObject *py_gate_apply(PyObject *self, PyObject *args)
{
    (void)self;

    PyGate *gate;
    PyQubit *qubit;

    if (!PyArg_ParseTuple(
        args,
        "O!O!",
        &PyGateType, &gate,
        &PyQubitType, &qubit
    ))
        return NULL;

    if (gate->gate == NULL) {
        PyErr_SetString(
            PyExc_RuntimeError,
            "Invalid Gate."
        );
        return NULL;
    }

    Qubit *result = apply_single_gate(
        gate->gate,
        &qubit->q
    );

    return native_qubit_from_c(result);
}


/* ============================================================
 * Index sequence parsing
 * ============================================================ */

static int py_indices_from_sequence(
    PyObject *sequence,
    size_t num_qubits,
    size_t **indices,
    size_t *count,
    const char *name
)
{
    *indices = NULL;
    *count = 0;

    if (sequence == Py_None)
        return 1;

    PyObject *fast = PySequence_Fast(
        sequence,
        "Expected a sequence of qubit indices."
    );

    if (fast == NULL)
        return 0;

    Py_ssize_t n = PySequence_Fast_GET_SIZE(fast);

    if ((size_t)n > SIZE_MAX / sizeof(size_t)) {
        Py_DECREF(fast);

        PyErr_SetString(
            PyExc_OverflowError,
            "Too many indices."
        );

        return 0;
    }

    if (n > 0) {
        *indices = malloc((size_t)n * sizeof(size_t));

        if (*indices == NULL) {
            Py_DECREF(fast);
            PyErr_NoMemory();
            return 0;
        }
    }

    for (Py_ssize_t i = 0; i < n; i++) {
        PyObject *item = PySequence_Fast_GET_ITEM(fast, i);

        if (!PyLong_Check(item) || PyBool_Check(item)) {
            PyErr_Format(
                PyExc_TypeError,
                "%s indices must be integers.",
                name
            );
            goto error;
        }

        size_t index = PyLong_AsSize_t(item);

        if (PyErr_Occurred())
            goto error;

        if (index >= num_qubits) {
            PyErr_Format(
                PyExc_IndexError,
                "%s index %zu is outside the StateVector.",
                name,
                index
            );
            goto error;
        }

        for (Py_ssize_t j = 0; j < i; j++) {
            if ((*indices)[j] == index) {
                PyErr_Format(
                    PyExc_ValueError,
                    "Duplicate %s index: %zu.",
                    name,
                    index
                );
                goto error;
            }
        }

        (*indices)[i] = index;
    }

    *count = (size_t)n;

    Py_DECREF(fast);
    return 1;

error:
    free(*indices);
    *indices = NULL;

    Py_DECREF(fast);
    return 0;
}


/* ============================================================
 * StateVector gate application
 * ============================================================ */
static PyObject *py_gate_Rk(PyObject *self, PyObject *args)
{
    (void)self;

    PyObject *qubit_obj;
    Py_ssize_t k;

    if (!PyArg_ParseTuple(args, "On:Rk", &qubit_obj, &k))
        return NULL;

    if (!PyObject_TypeCheck(qubit_obj, &PyQubitType)) {
        PyErr_SetString(
            PyExc_TypeError,
            "Rk() expects a Qubit as its first argument."
        );
        return NULL;
    }

    if (k <= 0) {
        PyErr_SetString(
            PyExc_ValueError,
            "Rk() requires k >= 1."
        );
        return NULL;
    }

    PyQubit *input = (PyQubit *)qubit_obj;

    Qubit *result = apply_rk(&input->q, (size_t)k);

    if (result == NULL) {
        PyErr_SetString(
            PyExc_RuntimeError,
            "Failed to apply the Rk gate."
        );
        return NULL;
    }

    PyQubit *output = PyObject_New(PyQubit, &PyQubitType);

    if (output == NULL) {
        free(result);
        return NULL;
    }

    output->q = *result;
    free(result);

    return (PyObject *)output;
}
static PyObject *py_gate_apply_sv(
    PyObject *self,
    PyObject *args,
    PyObject *kwargs
)
{
    (void)self;

    PyGate *gate;
    PyStateVector *sv;

    PyObject *controls_obj = Py_None;
    PyObject *targets_obj = Py_None;

    static char *kwlist[] = {
        "gate",
        "sv",
        "controls",
        "targets",
        NULL
    };

    if (!PyArg_ParseTupleAndKeywords(
        args,
        kwargs,
        "O!O!|OO",
        kwlist,
        &PyGateType, &gate,
        &PyStateVectorType, &sv,
        &controls_obj,
        &targets_obj
    ))
        return NULL;

    if (gate->gate == NULL || sv->sv == NULL) {
        PyErr_SetString(
            PyExc_RuntimeError,
            "Invalid Gate or StateVector."
        );
        return NULL;
    }

    if (targets_obj == Py_None) {
        PyErr_SetString(
            PyExc_TypeError,
            "targets must be provided."
        );
        return NULL;
    }

    size_t *control_indices = NULL;
    size_t *target_indices = NULL;

    size_t num_controls = 0;
    size_t num_targets = 0;

    if (!py_indices_from_sequence(
        controls_obj,
        sv->sv->num_qubits,
        &control_indices,
        &num_controls,
        "Control"
    ))
        return NULL;

    if (!py_indices_from_sequence(
        targets_obj,
        sv->sv->num_qubits,
        &target_indices,
        &num_targets,
        "Target"
    )) {
        free(control_indices);
        return NULL;
    }

    if (num_controls != gate->gate->num_controls ||
        num_targets != gate->gate->num_targets) {

        PyErr_Format(
            PyExc_ValueError,
            "Gate %s requires %zu controls and %zu targets.",
            gate->gate->name,
            gate->gate->num_controls,
            gate->gate->num_targets
        );

        goto error;
    }

    for (size_t i = 0; i < num_controls; i++) {
        for (size_t j = 0; j < num_targets; j++) {
            if (control_indices[i] == target_indices[j]) {
                PyErr_SetString(
                    PyExc_ValueError,
                    "Control and target indices cannot overlap."
                );

                goto error;
            }
        }
    }

    size_t size_bits = sizeof(size_t) * CHAR_BIT;
    size_t local_qubits = num_controls + num_targets;

    if (local_qubits >= size_bits) {
        PyErr_SetString(
            PyExc_OverflowError,
            "Gate dimension exceeds supported size."
        );

        goto error;
    }

    size_t local_dimension = (size_t)1 << local_qubits;

    if (gate->gate->m == NULL ||
        gate->gate->m->rows != local_dimension ||
        gate->gate->m->cols != local_dimension) {

        PyErr_SetString(
            PyExc_ValueError,
            "Gate matrix dimensions do not match its arity."
        );

        goto error;
    }

    QubitIndices controls = {
        num_controls,
        control_indices
    };

    QubitIndices targets = {
        num_targets,
        target_indices
    };

    StateVector *old_sv = sv->sv;

    StateVector *result = apply_multi_gates(
        gate->gate,
        old_sv,
        controls,
        targets
    );

    free(control_indices);
    free(target_indices);

    if (result == NULL) {
        PyErr_SetString(
            PyExc_RuntimeError,
            "Native gate application failed."
        );

        return NULL;
    }

    /*
     * Assumes apply_multi_gates() returns a newly allocated
     * StateVector and leaves old_sv valid.
     */

    sv->sv = result;
    statevector_free(old_sv);

    Py_INCREF(sv);

    return (PyObject *)sv;

error:
    free(control_indices);
    free(target_indices);

    return NULL;
}


/* ============================================================
 * Gate module methods
 * ============================================================ */

static PyMethodDef gate_methods[] = {
    {"ID", py_gate_ID, METH_NOARGS, "Identity gate."},
    {"H", py_gate_H, METH_NOARGS, "Hadamard gate."},
    {"X", py_gate_X, METH_NOARGS, "Pauli-X gate."},
    {"Y", py_gate_Y, METH_NOARGS, "Pauli-Y gate."},
    {"Z", py_gate_Z, METH_NOARGS, "Pauli-Z gate."},
    {"S", py_gate_S, METH_NOARGS, "S Phase gate."},
    {"S_DAGGER", py_gate_S_DAGGER, METH_NOARGS, "S_DAGGER Phase gate."},
    {"T", py_gate_T, METH_NOARGS, "T Phase gate."},
    {"T_DAGGER", py_gate_T_DAGGER, METH_NOARGS, "T_DAGGER Phase gate."},
    {"CNOT", py_gate_CNOT, METH_NOARGS, "Controlled NOT gate."},
    {"CY", py_gate_CY, METH_NOARGS, "Controlled Y gate."},
    {"CZ", py_gate_CZ, METH_NOARGS, "Controlled Z gate."},
    {"CH", py_gate_CH, METH_NOARGS, "Controlled Hadamard gate."},
    {"SWAP", py_gate_SWAP, METH_NOARGS, "SWAP gate."},
    {"TOFFOLI", py_gate_TOFFOLI, METH_NOARGS, "Toffoli gate."},
    {"CSWAP", py_gate_CSWAP, METH_NOARGS, "Controlled SWAP gate."},
    {
        "apply",
        py_gate_apply,
        METH_VARARGS,
        "Apply a single-qubit gate."
    },
    {
        "apply_sv",
        (PyCFunction)py_gate_apply_sv,
        METH_VARARGS | METH_KEYWORDS,
        "Apply a quantum gate to a StateVector."
    },
    {"Rk", py_gate_Rk, METH_VARARGS,
 "Apply the Rk phase gate to a Qubit."},
    {NULL, NULL, 0, NULL}
};



/* ============================================================
 * DensityMatrix wrapper and operations
 * ============================================================ */

static PyObject *native_density_matrix_from_c(DensityMatrix *rho)
{
    if (rho == NULL)
        return PyErr_NoMemory();

    PyDensityMatrix *obj = PyObject_New(
        PyDensityMatrix,
        &PyDensityMatrixType
    );

    if (obj == NULL) {
        density_matrix_free(rho);
        return NULL;
    }

    obj->rho = rho;
    return (PyObject *)obj;
}

static void density_matrix_dealloc(PyDensityMatrix *self)
{
    if (self->rho != NULL) {
        density_matrix_free(self->rho);
        self->rho = NULL;
    }

    Py_TYPE(self)->tp_free((PyObject *)self);
}

static PyObject *py_density_matrix_from_qubit(
    PyObject *self,
    PyObject *args
)
{
    (void)self;
    PyQubit *q;

    if (!PyArg_ParseTuple(args, "O!", &PyQubitType, &q))
        return NULL;

    return native_density_matrix_from_c(
        density_matrix_from_qubit(&q->q)
    );
}

static PyObject *py_density_matrix_get(
    PyDensityMatrix *self,
    PyObject *args
)
{
    Py_ssize_t row, col;

    if (!PyArg_ParseTuple(args, "nn", &row, &col))
        return NULL;

    if (self->rho == NULL) {
        PyErr_SetString(PyExc_RuntimeError, "Invalid DensityMatrix.");
        return NULL;
    }

    if (row < 0 || col < 0 ||
        (size_t)row >= self->rho->dimension ||
        (size_t)col >= self->rho->dimension) {
        PyErr_SetString(PyExc_IndexError,
                        "DensityMatrix index is out of range.");
        return NULL;
    }

    oq_complex value = density_matrix_get(
        self->rho, (size_t)row, (size_t)col
    );

    return PyComplex_FromDoubles(creal(value), cimag(value));
}

static PyObject *py_density_matrix_set(
    PyDensityMatrix *self,
    PyObject *args
)
{
    Py_ssize_t row, col;
    PyObject *value_obj;

    if (!PyArg_ParseTuple(args, "nnO", &row, &col, &value_obj))
        return NULL;

    if (self->rho == NULL) {
        PyErr_SetString(PyExc_RuntimeError, "Invalid DensityMatrix.");
        return NULL;
    }

    if (row < 0 || col < 0 ||
        (size_t)row >= self->rho->dimension ||
        (size_t)col >= self->rho->dimension) {
        PyErr_SetString(PyExc_IndexError,
                        "DensityMatrix index is out of range.");
        return NULL;
    }

    Py_complex value = PyComplex_AsCComplex(value_obj);
    if (PyErr_Occurred())
        return NULL;

    density_matrix_set(
        self->rho,
        (size_t)row,
        (size_t)col,
        value.real + value.imag * I
    );

    Py_RETURN_NONE;
}

static PyObject *py_density_matrix_trace(
    PyDensityMatrix *self,
    PyObject *ignored
)
{
    (void)ignored;

    if (self->rho == NULL) {
        PyErr_SetString(PyExc_RuntimeError, "Invalid DensityMatrix.");
        return NULL;
    }

    return PyFloat_FromDouble(density_matrix_trace(self->rho));
}

static PyObject *py_density_matrix_copy(
    PyDensityMatrix *self,
    PyObject *ignored
)
{
    (void)ignored;

    if (self->rho == NULL) {
        PyErr_SetString(PyExc_RuntimeError, "Invalid DensityMatrix.");
        return NULL;
    }

    return native_density_matrix_from_c(
        density_matrix_copy(self->rho)
    );
}

static PyObject *py_density_matrix_dimension(
    PyDensityMatrix *self,
    void *closure
)
{
    (void)closure;

    if (self->rho == NULL) {
        PyErr_SetString(PyExc_RuntimeError, "Invalid DensityMatrix.");
        return NULL;
    }

    return PyLong_FromSize_t(self->rho->dimension);
}

static PyMethodDef density_matrix_methods[] = {
    {"get", (PyCFunction)py_density_matrix_get, METH_VARARGS,
     "Get a complex matrix element."},
    {"set", (PyCFunction)py_density_matrix_set, METH_VARARGS,
     "Set a complex matrix element."},
    {"trace", (PyCFunction)py_density_matrix_trace, METH_NOARGS,
     "Return the trace of the density matrix."},
    {"copy", (PyCFunction)py_density_matrix_copy, METH_NOARGS,
     "Return a copy of the density matrix."},
    {NULL, NULL, 0, NULL}
};

static PyGetSetDef density_matrix_getset[] = {
    {"dimension", (getter)py_density_matrix_dimension, NULL,
     "Density matrix dimension.", NULL},
    {NULL, NULL, NULL, NULL, NULL}
};

static PyMethodDef density_matrix_module_methods[] = {
    {"from_qubit", py_density_matrix_from_qubit, METH_VARARGS,
     "Create a density matrix from a Qubit."},
    {NULL, NULL, 0, NULL}
};


/* ============================================================
 * Quantum noise bindings
 * ============================================================ */

typedef DensityMatrix *(*NoiseFunction)(const DensityMatrix *, double);

static PyObject *py_noise_apply(
    PyObject *args,
    NoiseFunction function,
    const char *operation
)
{
    PyDensityMatrix *rho;
    double probability;

    if (!PyArg_ParseTuple(args, "O!d",
                          &PyDensityMatrixType, &rho,
                          &probability))
        return NULL;

    if (rho->rho == NULL) {
        PyErr_SetString(PyExc_RuntimeError, "Invalid DensityMatrix.");
        return NULL;
    }

    /* The current native noise implementations operate on one qubit. */
    if (rho->rho->dimension != 2) {
        PyErr_SetString(PyExc_ValueError,
                        "Noise operations currently require a 2x2 DensityMatrix.");
        return NULL;
    }

    DensityMatrix *result = function(rho->rho, probability);

    if (result == NULL) {
        PyErr_Format(PyExc_ValueError,
                     "%s failed. Probability must be in [0, 1].",
                     operation);
        return NULL;
    }

    return native_density_matrix_from_c(result);
}

#define DEFINE_NOISE_BINDING(name, native_function, description) \
static PyObject *py_noise_##name(PyObject *self, PyObject *args) \
{ \
    (void)self; \
    return py_noise_apply(args, native_function, description); \
}

DEFINE_NOISE_BINDING(bit_flip, noise_bit_flip, "Bit-flip noise")
DEFINE_NOISE_BINDING(phase_flip, noise_phase_flip, "Phase-flip noise")
DEFINE_NOISE_BINDING(bit_phase_flip, noise_bit_phase_flip,
                     "Bit-phase-flip noise")
DEFINE_NOISE_BINDING(depolarizing, noise_depolarizing,
                     "Depolarizing noise")
DEFINE_NOISE_BINDING(amplitude_damping, noise_amplitude_damping,
                     "Amplitude damping")
DEFINE_NOISE_BINDING(phase_damping, noise_phase_damping,
                     "Phase damping")

static PyMethodDef noise_methods[] = {
    {"bit_flip", py_noise_bit_flip, METH_VARARGS,
     "Apply bit-flip noise to a density matrix."},
    {"phase_flip", py_noise_phase_flip, METH_VARARGS,
     "Apply phase-flip noise to a density matrix."},
    {"bit_phase_flip", py_noise_bit_phase_flip, METH_VARARGS,
     "Apply bit-phase-flip noise to a density matrix."},
    {"depolarizing", py_noise_depolarizing, METH_VARARGS,
     "Apply depolarizing noise to a density matrix."},
    {"amplitude_damping", py_noise_amplitude_damping, METH_VARARGS,
     "Apply amplitude damping to a density matrix."},
    {"phase_damping", py_noise_phase_damping, METH_VARARGS,
     "Apply phase damping to a density matrix."},
    {NULL, NULL, 0, NULL}
};

/* ============================================================
 * QuantumChannel wrapper and operations
 * ============================================================ */

static PyObject *native_quantum_channel_from_c(QuantumChannel *channel)
{
    if (channel == NULL)
        return PyErr_NoMemory();

    PyQuantumChannel *obj = PyObject_New(
        PyQuantumChannel, &PyQuantumChannelType
    );
    if (obj == NULL) {
        quantum_channel_free(channel);
        return NULL;
    }

    obj->channel = channel;
    return (PyObject *)obj;
}

static void quantum_channel_dealloc(PyQuantumChannel *self)
{
    if (self->channel != NULL) {
        quantum_channel_free(self->channel);
        self->channel = NULL;
    }
    Py_TYPE(self)->tp_free((PyObject *)self);
}

/* kraus_operators is a sequence of matrices, each represented by
   dimension rows, each containing dimension complex-compatible values. */
static PyObject *py_quantum_channel_create(PyObject *self, PyObject *args)
{
    (void)self;
    Py_ssize_t dimension_ssize;
    PyObject *operators_obj;

    if (!PyArg_ParseTuple(args, "nO", &dimension_ssize, &operators_obj))
        return NULL;
    if (dimension_ssize <= 0) {
        PyErr_SetString(PyExc_ValueError, "dimension must be positive.");
        return NULL;
    }

    size_t dimension = (size_t)dimension_ssize;
    PyObject *operators = PySequence_Fast(
        operators_obj, "kraus_operators must be a sequence of matrices.");
    if (operators == NULL)
        return NULL;

    Py_ssize_t kraus_count_ssize = PySequence_Fast_GET_SIZE(operators);
    if (kraus_count_ssize <= 0) {
        Py_DECREF(operators);
        PyErr_SetString(PyExc_ValueError, "At least one Kraus operator is required.");
        return NULL;
    }
    if ((size_t)kraus_count_ssize > SIZE_MAX / dimension ||
        (size_t)kraus_count_ssize * dimension > SIZE_MAX / dimension ||
        (size_t)kraus_count_ssize * dimension * dimension > SIZE_MAX / sizeof(oq_complex)) {
        Py_DECREF(operators);
        return PyErr_NoMemory();
    }

    size_t kraus_count = (size_t)kraus_count_ssize;
    size_t total = kraus_count * dimension * dimension;
    oq_complex *flat = PyMem_Malloc(total * sizeof(*flat));
    if (flat == NULL) {
        Py_DECREF(operators);
        return PyErr_NoMemory();
    }

    int failed = 0;
    for (size_t k = 0; k < kraus_count && !failed; ++k) {
        PyObject *matrix = PySequence_Fast(
            PySequence_Fast_GET_ITEM(operators, (Py_ssize_t)k),
            "Each Kraus operator must be a matrix.");
        if (matrix == NULL) {
            failed = 1;
            break;
        }
        if (PySequence_Fast_GET_SIZE(matrix) != dimension_ssize) {
            PyErr_SetString(PyExc_ValueError,
                            "Each Kraus operator must have dimension rows.");
            Py_DECREF(matrix);
            failed = 1;
            break;
        }

        for (size_t row = 0; row < dimension && !failed; ++row) {
            PyObject *values = PySequence_Fast(
                PySequence_Fast_GET_ITEM(matrix, (Py_ssize_t)row),
                "Each Kraus matrix row must be a sequence.");
            if (values == NULL) {
                failed = 1;
                break;
            }
            if (PySequence_Fast_GET_SIZE(values) != dimension_ssize) {
                PyErr_SetString(PyExc_ValueError,
                                "Each Kraus operator must be square.");
                Py_DECREF(values);
                failed = 1;
                break;
            }
            for (size_t col = 0; col < dimension; ++col) {
                PyObject *value_obj = PySequence_Fast_GET_ITEM(
                    values, (Py_ssize_t)col);
                Py_complex value = PyComplex_AsCComplex(value_obj);
                if (PyErr_Occurred()) {
                    failed = 1;
                    break;
                }
                flat[k * dimension * dimension + row * dimension + col] =
                    value.real + value.imag * I;
            }
            Py_DECREF(values);
        }
        Py_DECREF(matrix);
    }

    Py_DECREF(operators);
    if (failed) {
        PyMem_Free(flat);
        return NULL;
    }

    QuantumChannel *channel = quantum_channel_create(
        dimension, kraus_count, flat);
    PyMem_Free(flat);
    if (channel == NULL) {
        PyErr_SetString(PyExc_ValueError,
                        "Could not create QuantumChannel; check its dimensions and Kraus operators.");
        return NULL;
    }
    return native_quantum_channel_from_c(channel);
}

static PyObject *py_quantum_channel_identity(PyObject *self, PyObject *args)
{
    (void)self;
    Py_ssize_t dimension;
    if (!PyArg_ParseTuple(args, "n", &dimension))
        return NULL;
    if (dimension <= 0) {
        PyErr_SetString(PyExc_ValueError, "dimension must be positive.");
        return NULL;
    }
    return native_quantum_channel_from_c(
        quantum_channel_identity((size_t)dimension));
}

static PyObject *py_quantum_channel_apply_method(PyObject *self, PyObject *rho_obj)
{
    PyQuantumChannel *channel = (PyQuantumChannel *)self;

    if (!PyObject_TypeCheck(rho_obj, &PyDensityMatrixType)) {
        PyErr_SetString(PyExc_TypeError,
                        "apply() expects an oqubit.density_matrix.DensityMatrix.");
        return NULL;
    }

    PyDensityMatrix *rho = (PyDensityMatrix *)rho_obj;
    if (channel->channel == NULL || rho->rho == NULL) {
        PyErr_SetString(PyExc_RuntimeError,
                        "Invalid QuantumChannel or DensityMatrix.");
        return NULL;
    }

    DensityMatrix *result = quantum_channel_apply(channel->channel, rho->rho);
    if (result == NULL) {
        PyErr_SetString(PyExc_ValueError,
                        "QuantumChannel could not be applied; check dimensions.");
        return NULL;
    }

    return native_density_matrix_from_c(result);
}

static PyObject *py_quantum_channel_apply(PyObject *self, PyObject *args)
{
    (void)self;
    PyQuantumChannel *channel;
    PyDensityMatrix *rho;
    if (!PyArg_ParseTuple(args, "O!O!",
                          &PyQuantumChannelType, &channel,
                          &PyDensityMatrixType, &rho))
        return NULL;
    if (channel->channel == NULL || rho->rho == NULL) {
        PyErr_SetString(PyExc_RuntimeError, "Invalid QuantumChannel or DensityMatrix.");
        return NULL;
    }
    DensityMatrix *result = quantum_channel_apply(channel->channel, rho->rho);
    if (result == NULL) {
        PyErr_SetString(PyExc_ValueError,
                        "QuantumChannel could not be applied; check dimensions.");
        return NULL;
    }
    return native_density_matrix_from_c(result);
}

static PyObject *py_quantum_channel_compose(PyObject *self, PyObject *args)
{
    (void)self;
    PyQuantumChannel *after, *before;
    if (!PyArg_ParseTuple(args, "O!O!",
                          &PyQuantumChannelType, &after,
                          &PyQuantumChannelType, &before))
        return NULL;
    if (after->channel == NULL || before->channel == NULL) {
        PyErr_SetString(PyExc_RuntimeError, "Invalid QuantumChannel.");
        return NULL;
    }
    QuantumChannel *result = quantum_channel_compose(
        after->channel, before->channel);
    if (result == NULL) {
        PyErr_SetString(PyExc_ValueError,
                        "QuantumChannel composition failed; check dimensions.");
        return NULL;
    }
    return native_quantum_channel_from_c(result);
}

static PyObject *py_quantum_channel_dimension(PyQuantumChannel *self, void *closure)
{
    (void)closure;
    if (self->channel == NULL) {
        PyErr_SetString(PyExc_RuntimeError, "Invalid QuantumChannel.");
        return NULL;
    }
    return PyLong_FromSize_t(self->channel->dimension);
}

static PyObject *py_quantum_channel_kraus_count(PyQuantumChannel *self, void *closure)
{
    (void)closure;
    if (self->channel == NULL) {
        PyErr_SetString(PyExc_RuntimeError, "Invalid QuantumChannel.");
        return NULL;
    }
    return PyLong_FromSize_t(self->channel->kraus_count);
}

static PyGetSetDef quantum_channel_getset[] = {
    {"dimension", (getter)py_quantum_channel_dimension, NULL,
     "Channel Hilbert-space dimension.", NULL},
    {"kraus_count", (getter)py_quantum_channel_kraus_count, NULL,
     "Number of Kraus operators.", NULL},
    {NULL, NULL, NULL, NULL, NULL}
};

static PyMethodDef quantum_channel_object_methods[] = {
    {"apply", py_quantum_channel_apply_method, METH_O,
     "Apply this channel to a DensityMatrix."},
    {NULL, NULL, 0, NULL}
};

static PyMethodDef quantum_channel_methods[] = {
    {"create", py_quantum_channel_create, METH_VARARGS,
     "Create a channel from a sequence of Kraus matrices."},
    {"identity", py_quantum_channel_identity, METH_VARARGS,
     "Create an identity quantum channel."},
    {"apply", py_quantum_channel_apply, METH_VARARGS,
     "Apply a channel to a DensityMatrix."},
    {"compose", py_quantum_channel_compose, METH_VARARGS,
     "Compose channels: compose(after, before)."},
    {NULL, NULL, 0, NULL}
};

/* ============================================================
 * Probability functions
 * ============================================================ */

static PyObject *py_prob_q0(PyObject *self, PyObject *args)
{
    (void)self;

    PyQubit *q;

    if (!PyArg_ParseTuple(
        args,
        "O!",
        &PyQubitType,
        &q
    ))
        return NULL;

    return PyFloat_FromDouble(prob_q0(&q->q));
}

static PyObject *py_prob_q1(PyObject *self, PyObject *args)
{
    (void)self;

    PyQubit *q;

    if (!PyArg_ParseTuple(
        args,
        "O!",
        &PyQubitType,
        &q
    ))
        return NULL;

    return PyFloat_FromDouble(prob_q1(&q->q));
}

static PyObject *py_prob_sv(PyObject *self, PyObject *args)
{
    (void)self;

    const char *basis;
    PyStateVector *sv;

    if (!PyArg_ParseTuple(
        args,
        "sO!",
        &basis,
        &PyStateVectorType,
        &sv
    ))
        return NULL;

    if (sv->sv == NULL) {
        PyErr_SetString(
            PyExc_RuntimeError,
            "Invalid StateVector."
        );
        return NULL;
    }

    return PyFloat_FromDouble(
        prob_sv(basis, sv->sv)
    );
}

static PyMethodDef probability_methods[] = {
    {
        "prob_q0",
        py_prob_q0,
        METH_VARARGS,
        "Probability of qubit being in |0>."
    },
    {
        "prob_q1",
        py_prob_q1,
        METH_VARARGS,
        "Probability of qubit being in |1>."
    },
    {
        "prob_sv",
        py_prob_sv,
        METH_VARARGS,
        "Probability of a StateVector basis state."
    },
    {NULL, NULL, 0, NULL}
};


/* ============================================================
 * Predefined qubit states
 * ============================================================ */

static PyObject *py_zero(PyObject *self, PyObject *args)
{
    (void)self;
    (void)args;
    return native_qubit_from_c(zero());
}

static PyObject *py_one(PyObject *self, PyObject *args)
{
    (void)self;
    (void)args;
    return native_qubit_from_c(one());
}

static PyObject *py_plus(PyObject *self, PyObject *args)
{
    (void)self;
    (void)args;
    return native_qubit_from_c(plus());
}

static PyObject *py_minus(PyObject *self, PyObject *args)
{
    (void)self;
    (void)args;
    return native_qubit_from_c(minus());
}

static PyObject *py_plus_i(PyObject *self, PyObject *args)
{
    (void)self;
    (void)args;
    return native_qubit_from_c(plus_i());
}

static PyObject *py_minus_i(PyObject *self, PyObject *args)
{
    (void)self;
    (void)args;
    return native_qubit_from_c(minus_i());
}

static PyMethodDef oq_qubit_module_methods[] = {
    {"zero", py_zero, METH_NOARGS, "Return zero state."},
    {"one", py_one, METH_NOARGS, "Return one state."},
    {"plus", py_plus, METH_NOARGS, "Return plus state."},
    {"minus", py_minus, METH_NOARGS, "Return minus state."},
    {"plus_i", py_plus_i, METH_NOARGS, "Return plus i state."},
    {"minus_i", py_minus_i, METH_NOARGS, "Return minus i state."},
    {NULL, NULL, 0, NULL}
};


/* ============================================================
 * Qubit creation and measurement
 * ============================================================ */

static PyObject *oq_create(PyObject *self, PyObject *args)
{
    (void)self;

    Py_ssize_t argc = PyTuple_GET_SIZE(args);

    if (argc != 1 && argc != 2) {
        PyErr_SetString(
            PyExc_TypeError,
            "create() takes either one Qubit or two amplitudes."
        );
        return NULL;
    }

    Qubit q = {0};

    if (argc == 1) {
        PyObject *arg = PyTuple_GET_ITEM(args, 0);

        if (!PyObject_TypeCheck(arg, &PyQubitType)) {
            PyErr_SetString(
                PyExc_TypeError,
                "Expected a Qubit object."
            );
            return NULL;
        }

        q = ((PyQubit *)arg)->q;
    }
    else {
        Py_complex alpha = PyComplex_AsCComplex(
            PyTuple_GET_ITEM(args, 0)
        );

        if (PyErr_Occurred())
            return NULL;

        Py_complex beta = PyComplex_AsCComplex(
            PyTuple_GET_ITEM(args, 1)
        );

        if (PyErr_Occurred())
            return NULL;

        q.alpha = alpha.real + alpha.imag * I;
        q.beta = beta.real + beta.imag * I;
    }

    PyQubit *result = PyObject_New(
        PyQubit,
        &PyQubitType
    );

    if (result == NULL)
        return NULL;

    result->q = q;

    return (PyObject *)result;
}

static PyObject *py_measure_qubit(PyObject *self, PyObject *args)
{
    (void)self;

    PyQubit *q;

    if (!PyArg_ParseTuple(
        args,
        "O!",
        &PyQubitType,
        &q
    ))
        return NULL;

    int result = measure_qubit(&q->q);

    if (result < 0) {
        PyErr_SetString(
            PyExc_RuntimeError,
            "Native qubit measurement failed."
        );
        return NULL;
    }

    return PyLong_FromLong(result);
}


/* ============================================================
 * Main module methods
 * ============================================================ */

static PyObject *oq_version(PyObject *self, PyObject *args)
{
    (void)self;
    (void)args;

    return PyUnicode_FromString("0.5.0");
}

static PyMethodDef oq_methods[] = {
    {"version", oq_version, METH_NOARGS, "Return OQubit version."},
    {"create", oq_create, METH_VARARGS, "Create a Python Qubit."},
    {"measure", py_measure_qubit, METH_VARARGS, "Measure a Qubit."},
    {NULL, NULL, 0, NULL}
};


/* ============================================================
 * StateVector lifecycle
 * ============================================================ */

static void statevector_dealloc(PyStateVector *self)
{
    if (self->sv != NULL) {
        statevector_free(self->sv);
        self->sv = NULL;
    }

    Py_TYPE(self)->tp_free((PyObject *)self);
}


/* ============================================================
 * StateVector creation
 * ============================================================ */

static PyObject *py_statevector_create(
    PyObject *self,
    PyObject *args
)
{
    (void)self;

    Py_ssize_t n = PyTuple_GET_SIZE(args);

    if (n <= 0) {
        PyErr_SetString(
            PyExc_ValueError,
            "At least one qubit is required."
        );
        return NULL;
    }

    if ((size_t)n > SIZE_MAX / sizeof(Qubit *)) {
        PyErr_SetString(
            PyExc_OverflowError,
            "Too many qubits."
        );
        return NULL;
    }

    Qubit **qubits = malloc(
        (size_t)n * sizeof(Qubit *)
    );

    if (qubits == NULL)
        return PyErr_NoMemory();

    for (Py_ssize_t i = 0; i < n; i++) {
        PyObject *obj = PyTuple_GET_ITEM(args, i);

        if (!PyObject_TypeCheck(obj, &PyQubitType)) {
            free(qubits);

            PyErr_SetString(
                PyExc_TypeError,
                "All arguments must be OQubit Qubit objects."
            );

            return NULL;
        }

        qubits[i] = &((PyQubit *)obj)->q;
    }

    StateVector *sv = statevector_create_array(
        (size_t)n,
        qubits
    );

    free(qubits);

    if (sv == NULL) {
        PyErr_SetString(
            PyExc_ValueError,
            "Failed to create StateVector. Check qubit normalization."
        );
        return NULL;
    }

    PyStateVector *result = PyObject_New(
        PyStateVector,
        &PyStateVectorType
    );

    if (result == NULL) {
        statevector_free(sv);
        return NULL;
    }

    result->sv = sv;

    return (PyObject *)result;
}


/* ============================================================
 * StateVector properties
 * ============================================================ */

static PyObject *py_statevector_num_qubits(
    PyStateVector *self,
    void *closure
)
{
    (void)closure;

    if (self->sv == NULL) {
        PyErr_SetString(
            PyExc_RuntimeError,
            "Invalid StateVector."
        );
        return NULL;
    }

    return PyLong_FromSize_t(self->sv->num_qubits);
}

static PyObject *py_statevector_dimension(
    PyStateVector *self,
    void *closure
)
{
    (void)closure;

    if (self->sv == NULL) {
        PyErr_SetString(
            PyExc_RuntimeError,
            "Invalid StateVector."
        );
        return NULL;
    }

    return PyLong_FromSize_t(self->sv->dimension);
}


/* ============================================================
 * StateVector methods
 * ============================================================ */

static PyObject *py_statevector_print(
    PyStateVector *self,
    PyObject *ignored
)
{
    (void)ignored;

    if (self->sv == NULL) {
        PyErr_SetString(
            PyExc_RuntimeError,
            "Invalid StateVector."
        );
        return NULL;
    }

    statevector_print(self->sv);

    Py_RETURN_NONE;
}

static PyObject *py_statevector_measure(
    PyStateVector *self,
    PyObject *args
)
{
    Py_ssize_t qubit;

    if (!PyArg_ParseTuple(args, "n", &qubit))
        return NULL;

    if (self->sv == NULL) {
        PyErr_SetString(
            PyExc_RuntimeError,
            "Invalid StateVector."
        );
        return NULL;
    }

    if (qubit < 0 ||
        (size_t)qubit >= self->sv->num_qubits) {

        PyErr_SetString(
            PyExc_IndexError,
            "Qubit index is outside the StateVector."
        );

        return NULL;
    }

    int result = measure_statevector(
        self->sv,
        (size_t)qubit
    );

    if (result < 0) {
        PyErr_SetString(
            PyExc_RuntimeError,
            "StateVector measurement failed."
        );
        return NULL;
    }

    return PyLong_FromLong(result);
}

static PyObject *py_statevector_measure_all(
    PyStateVector *self,
    PyObject *ignored
)
{
    (void)ignored;

    if (self->sv == NULL) {
        PyErr_SetString(
            PyExc_RuntimeError,
            "Invalid StateVector."
        );
        return NULL;
    }

    size_t count = self->sv->num_qubits;

    if (count > (size_t)PY_SSIZE_T_MAX ||
        count > SIZE_MAX / sizeof(int)) {

        PyErr_SetString(
            PyExc_OverflowError,
            "Too many qubits to measure."
        );

        return NULL;
    }

    int *results = PyMem_Malloc(count * sizeof(int));

    if (results == NULL && count != 0)
        return PyErr_NoMemory();

    if (!measure_all(self->sv, results, count)) {
        PyMem_Free(results);

        PyErr_SetString(
            PyExc_RuntimeError,
            "Native StateVector measurement failed."
        );

        return NULL;
    }

    PyObject *list = PyList_New((Py_ssize_t)count);

    if (list == NULL) {
        PyMem_Free(results);
        return NULL;
    }

    for (size_t i = 0; i < count; i++) {
        PyObject *value = PyLong_FromLong(results[i]);

        if (value == NULL) {
            PyMem_Free(results);
            Py_DECREF(list);
            return NULL;
        }

        PyList_SET_ITEM(list, (Py_ssize_t)i, value);
    }

    PyMem_Free(results);

    return list;
}

static PyMethodDef statevector_methods[] = {
    {
        "print",
        (PyCFunction)py_statevector_print,
        METH_NOARGS,
        "Print the StateVector."
    },
    {
        "measure",
        (PyCFunction)py_statevector_measure,
        METH_VARARGS,
        "Measure a selected qubit."
    },
    {
        "measure_all",
        (PyCFunction)py_statevector_measure_all,
        METH_NOARGS,
        "Measure all qubits."
    },
    {NULL, NULL, 0, NULL}
};

static PyGetSetDef statevector_getset[] = {
    {
        "num_qubits",
        (getter)py_statevector_num_qubits,
        NULL,
        "Number of qubits.",
        NULL
    },
    {
        "dimension",
        (getter)py_statevector_dimension,
        NULL,
        "StateVector dimension.",
        NULL
    },
    {NULL, NULL, NULL, NULL, NULL}
};

static PyMethodDef statevector_module_methods[] = {
    {
        "create",
        py_statevector_create,
        METH_VARARGS,
        "Create a StateVector from Qubit objects."
    },
    {NULL, NULL, 0, NULL}
};


/* ============================================================
 * Quantum algorithms
 * ============================================================ */

static PyObject *py_apply_algorithm(
    PyObject *self,
    PyObject *args
)
{
    (void)self;

    int algo;

    if (!PyArg_ParseTuple(args, "i", &algo))
        return NULL;

    if (algo < ALGORITHM_BELL_STATE ||
        algo > ALGORITHM_DEUTSCH_JOZSA) {

        PyErr_SetString(
            PyExc_ValueError,
            "Invalid algorithm type."
        );

        return NULL;
    }

    StateVector *sv = apply_algorithm(
        (ALGORITHM_TYPE)algo
    );

    if (sv == NULL) {
        PyErr_SetString(
            PyExc_RuntimeError,
            "Algorithm execution failed."
        );
        return NULL;
    }

    PyStateVector *result = PyObject_New(
        PyStateVector,
        &PyStateVectorType
    );

    if (result == NULL) {
        statevector_free(sv);
        return NULL;
    }

    result->sv = sv;

    return (PyObject *)result;
}

static PyMethodDef algorithms_methods[] = {
    {
        "apply",
        py_apply_algorithm,
        METH_VARARGS,
        "Execute a quantum algorithm."
    },
    {NULL, NULL, 0, NULL}
};


/* ============================================================
 * Module definitions
 * ============================================================ */

static struct PyModuleDef oq_module = {
    PyModuleDef_HEAD_INIT,
    "oqubit",
    "OQubit Python bindings.",
    -1,
    oq_methods
};

static struct PyModuleDef oq_qubit_module = {
    PyModuleDef_HEAD_INIT,
    "oqubit.qubit",
    "OQubit predefined qubit states.",
    -1,
    oq_qubit_module_methods
};

static struct PyModuleDef gate_module = {
    PyModuleDef_HEAD_INIT,
    "oqubit.gates",
    "OQubit quantum gates.",
    -1,
    gate_methods
};

static struct PyModuleDef density_matrix_module = {
    PyModuleDef_HEAD_INIT,
    "oqubit.density_matrix",
    "OQubit density matrix operations.",
    -1,
    density_matrix_module_methods
};

static struct PyModuleDef noise_module = {
    PyModuleDef_HEAD_INIT,
    "oqubit.noise",
    "OQubit quantum noise operations.",
    -1,
    noise_methods
};

static struct PyModuleDef quantum_channel_module = {
    PyModuleDef_HEAD_INIT,
    "oqubit.quantum_channel",
    "OQubit quantum channel operations.",
    -1,
    quantum_channel_methods
};

static struct PyModuleDef probability_module = {
    PyModuleDef_HEAD_INIT,
    "oqubit.probability",
    "OQubit probability calculations.",
    -1,
    probability_methods
};

static struct PyModuleDef statevector_module = {
    PyModuleDef_HEAD_INIT,
    "oqubit.statevector",
    "OQubit StateVector module.",
    -1,
    statevector_module_methods
};

static struct PyModuleDef algorithms_module = {
    PyModuleDef_HEAD_INIT,
    "oqubit.algorithms",
    "OQubit quantum algorithms.",
    -1,
    algorithms_methods
};


/* ============================================================
 * Submodule registration
 * ============================================================ */

static int register_submodule(
    PyObject *parent,
    const char *short_name,
    const char *full_name,
    struct PyModuleDef *definition
)
{
    PyObject *submodule = PyModule_Create(definition);

    if (submodule == NULL)
        return -1;

    if (PyDict_SetItemString(
        PyImport_GetModuleDict(),
        full_name,
        submodule
    ) < 0) {
        Py_DECREF(submodule);
        return -1;
    }

    if (PyModule_AddObject(
        parent,
        short_name,
        submodule
    ) < 0) {
        PyDict_DelItemString(
            PyImport_GetModuleDict(),
            full_name
        );

        Py_DECREF(submodule);
        return -1;
    }

    return 0;
}


/* ============================================================
 * Type initialization
 * ============================================================ */

static int prepare_types(void)
{
    PyQubitType.tp_name = "oqubit.Qubit";
    PyQubitType.tp_basicsize = sizeof(PyQubit);
    PyQubitType.tp_flags = Py_TPFLAGS_DEFAULT;
    PyQubitType.tp_methods = oq_qubit_instance_methods;
    PyQubitType.tp_getset = oq_qubit_getset;

    PyGateType.tp_name = "oqubit.Gate";
    PyGateType.tp_basicsize = sizeof(PyGate);
    PyGateType.tp_flags = Py_TPFLAGS_DEFAULT;
    PyGateType.tp_dealloc = (destructor)gate_dealloc;

    PyStateVectorType.tp_name =
        "oqubit.statevector.StateVector";

    PyStateVectorType.tp_basicsize = sizeof(PyStateVector);
    PyStateVectorType.tp_flags = Py_TPFLAGS_DEFAULT;
    PyStateVectorType.tp_dealloc =
        (destructor)statevector_dealloc;

    PyStateVectorType.tp_methods = statevector_methods;
    PyStateVectorType.tp_getset = statevector_getset;

    PyDensityMatrixType.tp_name = "oqubit.DensityMatrix";
    PyDensityMatrixType.tp_basicsize = sizeof(PyDensityMatrix);
    PyDensityMatrixType.tp_flags = Py_TPFLAGS_DEFAULT;
    PyDensityMatrixType.tp_dealloc = (destructor)density_matrix_dealloc;
    PyDensityMatrixType.tp_methods = density_matrix_methods;
    PyDensityMatrixType.tp_getset = density_matrix_getset;

    if (PyType_Ready(&PyQubitType) < 0)
        return -1;

    if (PyType_Ready(&PyGateType) < 0)
        return -1;

    if (PyType_Ready(&PyStateVectorType) < 0)
        return -1;

    if (PyType_Ready(&PyDensityMatrixType) < 0)
        return -1;

    PyQuantumChannelType.tp_name = "oqubit.quantum_channel.QuantumChannel";
    PyQuantumChannelType.tp_basicsize = sizeof(PyQuantumChannel);
    PyQuantumChannelType.tp_flags = Py_TPFLAGS_DEFAULT;
    PyQuantumChannelType.tp_dealloc = (destructor)quantum_channel_dealloc;
    PyQuantumChannelType.tp_getset = quantum_channel_getset;
    PyQuantumChannelType.tp_methods = quantum_channel_object_methods;

    if (PyType_Ready(&PyQuantumChannelType) <  0)
        return -1;

    return 0;
}


/* ============================================================
 * Python extension initialization
 * ============================================================ */

PyMODINIT_FUNC PyInit_oqubit(void)
{
    srand((unsigned int)time(NULL));

    if (!gates_init()) {
        PyErr_SetString(
            PyExc_RuntimeError,
            "Failed to initialize OQubit gates."
        );
        return NULL;
    }

    if (prepare_types() < 0)
        return NULL;

    PyObject *m = PyModule_Create(&oq_module);

    if (m == NULL)
        return NULL;

    /* Register Qubit type. */

    Py_INCREF(&PyQubitType);

    if (PyModule_AddObject(
        m,
        "Qubit",
        (PyObject *)&PyQubitType
    ) < 0) {
        Py_DECREF(&PyQubitType);
        Py_DECREF(m);
        return NULL;
    }

    /* Register DensityMatrix type. */

    Py_INCREF(&PyDensityMatrixType);
    if (PyModule_AddObject(
        m,
        "DensityMatrix",
        (PyObject *)&PyDensityMatrixType
    ) < 0) {
        Py_DECREF(&PyDensityMatrixType);
        Py_DECREF(m);
        return NULL;
    }

    Py_INCREF(&PyQuantumChannelType);
    if (PyModule_AddObject(m, "QuantumChannel",
                           (PyObject *)&PyQuantumChannelType) < 0) {
        Py_DECREF(&PyQuantumChannelType);
        Py_DECREF(m);
        return NULL;
    }

    if (register_submodule(m, "quantum_channel", "oqubit.quantum_channel",
                           &quantum_channel_module) < 0) {
        Py_DECREF(m);
        return NULL;
    }

    /* Register density matrix and noise submodules. */

    if (register_submodule(
        m,
        "density_matrix",
        "oqubit.density_matrix",
        &density_matrix_module
    ) < 0) {
        Py_DECREF(m);
        return NULL;
    }

    if (register_submodule(
        m,
        "noise",
        "oqubit.noise",
        &noise_module
    ) < 0) {
        Py_DECREF(m);
        return NULL;
    }

    /* Register predefined qubit states. */

    if (register_submodule(
        m,
        "qubit",
        "oqubit.qubit",
        &oq_qubit_module
    ) < 0) {
        Py_DECREF(m);
        return NULL;
    }

    /* Register gates. */

    if (register_submodule(
        m,
        "gates",
        "oqubit.gates",
        &gate_module
    ) < 0) {
        Py_DECREF(m);
        return NULL;
    }

    /* Register probabilities. */

    if (register_submodule(
        m,
        "probability",
        "oqubit.probability",
        &probability_module
    ) < 0) {
        Py_DECREF(m);
        return NULL;
    }

    /* Register StateVector. */

    Py_INCREF(&PyStateVectorType);

    if (register_submodule(
        m,
        "statevector",
        "oqubit.statevector",
        &statevector_module
    ) < 0) {
        Py_DECREF(&PyStateVectorType);
        Py_DECREF(m);
        return NULL;
    }

    /* Register algorithms. */

    PyObject *am = PyModule_Create(&algorithms_module);

    if (am == NULL) {
        Py_DECREF(m);
        return NULL;
    }

    if (PyModule_AddIntConstant(
        am,
        "BELL_STATE",
        ALGORITHM_BELL_STATE
    ) < 0 ||
        PyModule_AddIntConstant(
            am,
            "DEUTSCH",
            ALGORITHM_DEUTSCH
        ) < 0 ||
        PyModule_AddIntConstant(
            am,
            "BERNSTEIN_VAZIRANI",
            ALGORITHM_BERNSTEIN_VAZIRANI
        ) < 0 ||
        PyModule_AddIntConstant(
            am,
            "DEUTSCH_JOZSA",
            ALGORITHM_DEUTSCH_JOZSA
        ) < 0) {

        Py_DECREF(am);
        Py_DECREF(m);
        return NULL;
    }

    if (PyDict_SetItemString(
        PyImport_GetModuleDict(),
        "oqubit.algorithms",
        am
    ) < 0) {
        Py_DECREF(am);
        Py_DECREF(m);
        return NULL;
    }

    if (PyModule_AddObject(m, "algorithms", am) < 0) {
        PyDict_DelItemString(
            PyImport_GetModuleDict(),
            "oqubit.algorithms"
        );

        Py_DECREF(am);
        Py_DECREF(m);
        return NULL;
    }

    return m;
}