"""Menos qubits: mapeo de paridad y eliminación de los 2 qubits de paridad conocida (8 -> 6 qubits)."""

import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import PauliEvolutionGate
from qiskit.quantum_info import SparsePauliOp


def destruccion_paridad(p, n_qubits):
    """Del repo: operador de destrucción del spin-orbital p con el mapeo de paridad."""
    resto = list(range(p + 1, n_qubits))
    if p == 0:
        local = [("X", [0], 0.5), ("Y", [0], 0.5j)]
    else:
        local = [("ZX", [p - 1, p], 0.5), ("Y", [p], 0.5j)]
    return SparsePauliOp.from_sparse_list(
        [(letras + "X" * len(resto), qubits + resto, coef) for letras, qubits, coef in local], n_qubits)


def reducir_dos_qubits(H, m):
    """Del repo: reemplaza los qubits de paridad conocida (alfa y total) por su valor ±1 y los elimina."""
    norb = m["norb"]; n_alfa, n_beta = m["nelec"]
    conocidos = {norb - 1: (-1) ** n_alfa, 2 * norb - 1: (-1) ** (n_alfa + n_beta)}
    quedan = [k for k in range(2 * norb) if k not in conocidos]
    etiquetas, coefs = [], []
    for etiqueta, coef in H.to_list():
        letras = etiqueta[::-1]
        for k, valor in conocidos.items():
            if letras[k] == "Z":
                coef = coef * valor
        etiquetas.append("".join(letras[k] for k in quedan)[::-1])
        coefs.append(coef)
    return SparsePauliOp(etiquetas, coefs).simplify()


def _generador_paridad(desde, hacia, n_qubits=8):
    a = [destruccion_paridad(p, n_qubits) for p in range(n_qubits)]
    T = SparsePauliOp("I" * n_qubits)
    for p in hacia:
        T = T.dot(a[p].adjoint())
    for p in reversed(desde):
        T = T.dot(a[p])
    return (T - T.adjoint()).simplify()


def estado_hf_reducido(m):
    """Hartree-Fock en el mapeo de paridad: el qubit j guarda la paridad de las ocupaciones 0..j."""
    norb = m["norb"]; n_alfa, n_beta = m["nelec"]
    ocup = [1 if (k < n_alfa) or (norb <= k < norb + n_beta) else 0 for k in range(2 * norb)]
    paridad = list(np.cumsum(ocup) % 2)
    quedan = [k for k in range(2 * norb) if k not in (norb - 1, 2 * norb - 1)]
    return [i for i, k in enumerate(quedan) if paridad[k] == 1]


def circuito_6_qubits(m, saltos, theta, base_compuertas):
    """Mismas excitaciones y ángulos que encontró ADAPT, escritas en 6 qubits."""
    qc = QuantumCircuit(6)
    for q in estado_hf_reducido(m):
        qc.x(q)
    for salto, t in zip(saltos, theta):
        A6 = reducir_dos_qubits(_generador_paridad(*salto), m)
        G = (1j * A6).simplify()
        if len(G) == 0 or np.abs(G.coeffs).max() < 1e-12:
            continue
        qc.append(PauliEvolutionGate(G, time=float(t)), range(6))
    return transpile(qc, basis_gates=base_compuertas, optimization_level=3, seed_transpiler=7)
