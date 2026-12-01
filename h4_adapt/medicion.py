"""Medición de la energía con shots reales (SamplerV2 de qiskit_aer): agrupamiento de términos de Pauli,
reparto óptimo de shots (regla de Neyman) y barra de error."""
import numpy as np
from qiskit import transpile
from qiskit_aer.primitives import SamplerV2 as AerSampler

from .constantes import BASE_COMPUERTAS


def preparar_grupos(H):
    """Separa la constante y agrupa los términos que se pueden medir juntos (qubit por qubit)."""
    etiquetas = H.paulis.to_labels()
    ident = [i for i, l in enumerate(etiquetas) if set(l) == {"I"}]
    constante = float(sum(H.coeffs[i].real for i in ident))
    resto = H[[i for i in range(len(H)) if i not in ident]]
    grupos = []
    n = H.num_qubits
    for g in resto.group_commuting(qubit_wise=True):
        base = ["Z"] * n                              # base por qubit (índice = número de qubit)
        mascaras = []
        for p in g.paulis:
            m = 0
            for q in range(n):
                if p.x[q] or p.z[q]:
                    base[q] = "X" if (p.x[q] and not p.z[q]) else ("Y" if p.x[q] else "Z")
                    m |= 1 << q
            mascaras.append(m)
        grupos.append({"coefs": g.coeffs.real.copy(), "mascaras": np.array(mascaras), "base": base})
    return constante, grupos


def circuito_medicion(circ, base, backend=None):
    qc = circ.copy()
    for q, b in enumerate(base):
        if b == "X":
            qc.h(q)
        elif b == "Y":
            qc.sdg(q); qc.h(q)
    qc.measure_all()
    # optimization_level=0: solo traduce los giros; no toca el circuito (si optimizara,
    # cancelaría las CZ duplicadas que agrega el plegado de ZNE)
    if backend is not None:   # hardware simulado: se transpila al chip completo (cada qubit lógico se mide en su bit)
        return transpile(qc, backend=backend, optimization_level=3, seed_transpiler=7)
    return transpile(qc, basis_gates=BASE_COMPUERTAS, optimization_level=0)


_popcount = np.vectorize(lambda x: bin(int(x)).count("1"))


def estadistica_grupo(cuentas, grupo):
    """Media y varianza por shot del valor del grupo, a partir de las cuentas medidas."""
    x = np.array([int(k, 2) for k in cuentas]); n = np.array(list(cuentas.values()), float)
    paridad = _popcount(x[:, None] & grupo["mascaras"][None, :]) % 2
    valor = ((1 - 2 * paridad) * grupo["coefs"][None, :]).sum(axis=1)
    p = n / n.sum()
    media = float(p @ valor)
    return media, float(p @ (valor - media) ** 2)


def medir_energia(circ, H, sigma_objetivo, shots_piloto=2000, semilla=1234, opciones_backend=None, backend=None):
    """1) piloto parejo para estimar la dispersión de cada grupo;
       2) reparto óptimo N_g ∝ sd_g para llegar a sigma_objetivo con la menor cantidad de shots;
       3) medición final independiente del piloto.
    Cada corrida usa su propia semilla: si todas comparten semilla, los errores de los grupos
    quedan correlacionados y la barra de error sale subestimada (nos pasó)."""
    rng = np.random.default_rng(semilla)
    def correr(c, shots):
        if backend is not None:
            s = AerSampler.from_backend(backend, options={"backend_options": {"method": "density_matrix"},
                                                          "run_options": {"seed_simulator": int(rng.integers(2**31))}})
        else:
            s = AerSampler(options={"backend_options": dict(opciones_backend or {}),
                                    "run_options": {"seed_simulator": int(rng.integers(2**31))}})
        return s.run([(c,)], shots=int(shots)).result()[0].data.meas.get_counts()
    constante, grupos = preparar_grupos(H)
    circs = [circuito_medicion(circ, g["base"], backend) for g in grupos]
    sd = np.array([np.sqrt(estadistica_grupo(correr(c, shots_piloto), g)[1]) for c, g in zip(circs, grupos)])
    sd = np.maximum(sd, 1e-4)
    total = (sd.sum() / sigma_objetivo) ** 2
    shots = np.maximum(np.ceil(total * sd / sd.sum()).astype(int), 100)
    energia, var = constante, 0.0
    for c, g, n in zip(circs, grupos, shots):
        media, v = estadistica_grupo(correr(c, n), g)
        energia += media; var += v / n
    return {"energia": energia, "sigma": float(np.sqrt(var)),
            "shots": int(shots.sum() + shots_piloto * len(grupos)),
            "shots_finales": int(shots.sum()), "n_grupos": len(grupos)}
