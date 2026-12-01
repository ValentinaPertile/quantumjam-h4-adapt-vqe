"""ADAPT-VQE: pool de excitaciones, simulación rápida en el subespacio de 2 electrones alfa y 2 beta,
criterio de corte certificado (cota de Weinstein) y construcción del circuito real."""
import itertools
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import PauliEvolutionGate
from qiskit.quantum_info import SparsePauliOp

from .constantes import N_ORB, N_QUBITS, BASE_COMPUERTAS
from .molecula import destruccion_jordan_wigner


_a = [destruccion_jordan_wigner(p, N_QUBITS) for p in range(N_QUBITS)]
# Configuraciones con 2 electrones alfa y 2 beta (las únicas que importan): 36 de 256
SUBESPACIO = np.array([x for x in range(2 ** N_QUBITS)
                       if bin(x & 0b1111).count("1") == 2 and bin(x >> 4).count("1") == 2])
HF_INDICE = int(np.flatnonzero(SUBESPACIO == 0b00110011)[0])


def _generador(desde, hacia):
    T = SparsePauliOp("I" * N_QUBITS)
    for p in hacia:
        T = T.dot(_a[p].adjoint())
    for p in reversed(desde):
        T = T.dot(_a[p])
    return (T - T.adjoint()).simplify()


def armar_pool():
    """Excitaciones generalizadas de 1 y 2 electrones que conservan el spin (anti-hermíticas)."""
    spin = lambda p: p // N_ORB
    saltos = [((p,), (q,)) for p, q in itertools.combinations(range(N_QUBITS), 2) if spin(p) == spin(q)]
    pares = list(itertools.combinations(range(N_QUBITS), 2))
    for (p, q), (r, s) in itertools.combinations(pares, 2):
        if sorted([spin(p), spin(q)]) == sorted([spin(r), spin(s)]) and len({p, q, r, s}) == 4:
            saltos.append(((p, q), (r, s)))
    pool = []
    for salto in saltos:
        A = _generador(*salto)
        if len(A) and np.abs(A.coeffs).max() > 1e-12:
            M = A.to_matrix(sparse=True)[SUBESPACIO][:, SUBESPACIO].toarray().real
            pool.append({"salto": salto, "A": A, "M": M})
    return pool


POOL = armar_pool()


def matriz_subespacio(H):
    return H.to_matrix(sparse=True)[SUBESPACIO][:, SUBESPACIO].toarray().real


def estado_ansatz(ops, theta):
    v = np.zeros(len(SUBESPACIO)); v[HF_INDICE] = 1.0
    for k, t in zip(ops, theta):
        v = expm(t * POOL[k]["M"]) @ v
    return v


def adapt_vqe(H, tol_desvio=1e-3, tol_gradiente=1e-6, max_ops=40):
    """ADAPT-VQE sin ruido (la consigna lo permite para buscar parámetros).
    Corta cuando la desviación de la energía sqrt(<H^2> - <H>^2) baja de tol_desvio
    (cota de Weinstein: la energía queda a menos de eso de un autovalor) o cuando ninguna
    excitación del pool baja la energía (gradiente < tol_gradiente). No usa FCI."""
    Hs = matriz_subespacio(H); H2 = Hs @ Hs
    energia = lambda th, ops: float(estado_ansatz(ops, th) @ Hs @ estado_ansatz(ops, th))
    ops, theta, historial = [], np.array([]), []
    while True:
        v = estado_ansatz(ops, theta); Hv = Hs @ v; e = float(v @ Hv)
        desvio = float(np.sqrt(max(v @ H2 @ v - e ** 2, 0.0)))
        grad = np.array([abs(2 * Hv @ (op["M"] @ v)) for op in POOL])
        k = int(grad.argmax())
        historial.append({"n_ops": len(ops), "energia": e, "gradiente": float(grad[k]), "desvio": desvio})
        if desvio < tol_desvio or grad[k] < tol_gradiente or len(ops) >= max_ops:
            break
        ops.append(k); theta = np.append(theta, 0.0)
        theta = minimize(energia, theta, args=(ops,), method="BFGS").x
    return ops, theta, historial


def circuito_ansatz(ops, theta):
    qc = QuantumCircuit(N_QUBITS)
    for q in [0, 1, 4, 5]:          # Hartree-Fock: 2 alfa y 2 beta en los orbitales más bajos
        qc.x(q)
    for k, t in zip(ops, theta):
        G = (1j * POOL[k]["A"]).simplify()   # exp(-i t G) = exp(t A)
        qc.append(PauliEvolutionGate(G, time=float(t)), range(N_QUBITS))
    return transpile(qc, basis_gates=BASE_COMPUERTAS, optimization_level=3, seed_transpiler=7)
