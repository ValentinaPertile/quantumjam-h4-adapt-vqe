"""Ejemplo mínimo: un punto de la curva de H4 con ADAPT-VQE certificado y medición con shots reales.

Uso:
    python ejemplo.py            # d = 2,5 Å, barra de error de 1 mHa (~1 minuto)
    python ejemplo.py 1.8 1e-3   # otra distancia (Å) y otra barra de error (Ha)
"""
import sys

import h4_adapt as h4

d = float(sys.argv[1]) if len(sys.argv) > 1 else 2.5
sigma = float(sys.argv[2]) if len(sys.argv) > 2 else 1e-3

m = h4.molecula(h4.cadena_h4(d))
H = h4.hamiltoniano_qubits(m)
print(f"H4 lineal, d = {d} Å: {H.num_qubits} qubits, {len(H)} términos de Pauli")

# 1) ADAPT-VQE: arma el circuito hasta certificar la energía (sin usar FCI)
ops, theta, historial = h4.adapt_vqe(H)
circ = h4.circuito_ansatz(ops, theta)
print(f"ADAPT: {len(ops)} excitaciones, {circ.count_ops().get('cz', 0)} CZ, "
      f"cota de Weinstein {1000 * historial[-1]['desvio']:.3f} mHa")

# 2) Energía medida con shots reales (SamplerV2) y reparto óptimo de shots
r = h4.medir_energia(circ, H, sigma)
print(f"Energía medida: {r['energia']:.6f} ± {1000 * r['sigma']:.2f} mHa ({r['shots']:.2e} shots, {r['n_grupos']} grupos)")

# 3) Comparación (solo para comparar: los métodos clásicos no son el resultado)
print(f"Error contra FCI: {1000 * (r['energia'] - m['e_fci']):+.2f} mHa (incluye el azar de los shots, ±σ) · error de CCSD: {1000 * (m['e_ccsd'] - m['e_fci']):+.2f} mHa")
