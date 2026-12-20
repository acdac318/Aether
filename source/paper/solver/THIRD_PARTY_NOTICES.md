# Distribution scope

The accompanying LICENSE and NOTICE are the original Aether notices.
This archive contains the periodic NEO solver subset. It omits the web
interface, fonts, map assets and the separate adapted NMR module mentioned
in the wider project's notices. It includes no compiled library, Python
runtime, third-party source distribution or bundled basis set.

NumPy, SciPy and PySCF are separate dependencies. PySCF provides the
electronic basis data, pseudopotentials and electronic structure routines
used in the examples. The parallel launcher also requires mpi4py and an MPI
implementation. An OpenCL loader and device runtime are relevant only to
optional initial-density prediction. Obtain these components separately
and retain their own notices and licences when redistributing them.
