"""h4_adapt: VQE adaptativo certificado para la curva de disociación de H4.

Proyecto del equipo Schrödinger's Cats para el QuantumJam 2026.
"""
import os as _os

# Un solo hilo para el álgebra lineal: así ADAPT da exactamente lo mismo en cada corrida en una misma máquina.
# Solo tiene efecto si numpy todavía no fue importado.
for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    _os.environ.setdefault(_v, "1")

from .constantes import N_ORB, N_QUBITS, BASE_COMPUERTAS
from .molecula import cadena_h4, molecula, hamiltoniano_qubits, destruccion_jordan_wigner, fijar_signo_orbitales
from .adapt import POOL, adapt_vqe, circuito_ansatz, estado_ansatz, matriz_subespacio
from .medicion import medir_energia, preparar_grupos

__all__ = ["N_ORB", "N_QUBITS", "BASE_COMPUERTAS", "cadena_h4", "molecula", "hamiltoniano_qubits",
           "destruccion_jordan_wigner", "fijar_signo_orbitales", "POOL", "adapt_vqe", "circuito_ansatz",
           "estado_ansatz", "matriz_subespacio", "medir_energia", "preparar_grupos"]
