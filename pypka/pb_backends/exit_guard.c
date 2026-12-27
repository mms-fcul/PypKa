/*
 * DelPhi reports some errors with a Fortran STOP, which ends the whole process
 * with status 0. Python cannot intercept it, but a C exit handler can turn it
 * into a failure.
 */
#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <stdio.h>
#include <stdlib.h>

#ifdef _MSC_VER
#define THREAD_LOCAL __declspec(thread)
#else
#define THREAD_LOCAL __thread
#endif

/* Per thread, so that other threads can still exit normally. */
static THREAD_LOCAL int running = 0;

static void
fail_if_running(void)
{
    if (running) {
        fflush(NULL);
        fputs("\nPypKa error: DelPhi stopped before finishing the calculation.\n",
              stderr);
        fflush(stderr);
        _Exit(1);
    }
}

static PyObject *
set_running(PyObject *module, PyObject *value)
{
    int truth = PyObject_IsTrue(value);
    if (truth < 0)
        return NULL;
    running = truth;
    Py_RETURN_NONE;
}

static int
register_handler(PyObject *module)
{
    static int registered = 0;
    if (!registered) {
        if (atexit(fail_if_running) != 0) {
            PyErr_SetString(PyExc_RuntimeError, "Cannot register the exit handler");
            return -1;
        }
        registered = 1;
    }
    return 0;
}

static PyMethodDef methods[] = {
    {"set_running", set_running, METH_O,
     "Make the process fail if this thread exits it while this is true."},
    {NULL, NULL, 0, NULL},
};

static PyModuleDef_Slot slots[] = {
    {Py_mod_exec, register_handler},
#ifdef Py_mod_gil
    {Py_mod_gil, Py_MOD_GIL_NOT_USED},
#endif
    {0, NULL},
};

static struct PyModuleDef module = {
    PyModuleDef_HEAD_INIT,
    .m_name = "exit_guard",
    .m_methods = methods,
    .m_slots = slots,
};

PyMODINIT_FUNC
PyInit_exit_guard(void)
{
    return PyModuleDef_Init(&module);
}
