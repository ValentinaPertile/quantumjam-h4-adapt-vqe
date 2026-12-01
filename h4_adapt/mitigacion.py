"""Extras de ruido: modelo de ruido de la consigna (reconstruido), ruteo a qubits en línea,
ZNE con plegado global y CDR (corrección aprendida con circuitos casi-Clifford)."""
import numpy as np
from qiskit import transpile
from qiskit.transpiler import CouplingMap
from qiskit.quantum_info import Statevector
from qiskit_aer.noise import NoiseModel, depolarizing_error

from .constantes import N_QUBITS, BASE_COMPUERTAS
from .medicion import medir_energia

LINEA = CouplingMap.from_line(N_QUBITS)


def modelo_ruido_consigna():
    """Reconstrucción del modelo descrito en la consigna (no tenemos ruido.py):
    compuertas cz, sx, x, rz; 0,1 % de error por cz y 0,005 % por compuerta de 1 qubit (depolarizante)."""
    nm = NoiseModel(basis_gates=BASE_COMPUERTAS)
    nm.add_all_qubit_quantum_error(depolarizing_error(1e-3, 2), ["cz"])
    nm.add_all_qubit_quantum_error(depolarizing_error(5e-5, 1), ["sx", "x", "rz"])
    return nm


def a_linea(circ, semilla=7):
    """Transpila a qubits conectados en línea. El transpilador elige la mejor asignación de qubits."""
    return transpile(circ, basis_gates=BASE_COMPUERTAS, coupling_map=LINEA,
                     optimization_level=3, seed_transpiler=semilla)


def plegar_cz(circ, factor, semilla=0):
    """ZNE por plegado parcial: se eligen al azar algunas CZ y cada una se reemplaza por CZ·CZ·CZ
    (CZ es su propia inversa, así que el circuito hace lo mismo con más ruido).
    Plegando una fracción (factor-1)/2 de las CZ, el total de CZ se multiplica por `factor`."""
    rng = np.random.default_rng(semilla)
    idx = [i for i, ins in enumerate(circ.data) if ins.operation.name == "cz"]
    n_plegar = int(round((factor - 1) / 2 * len(idx)))
    plegar = set(rng.choice(idx, size=min(n_plegar, len(idx)), replace=False).tolist()) if n_plegar else set()
    extra = 1 if factor <= 3 else int(round((factor - 1) / 2))   # factores > 3: plegado completo
    qc = circ.copy_empty_like()
    for i, ins in enumerate(circ.data):
        qc.append(ins)
        if i in plegar or (factor > 3 and ins.operation.name == "cz"):
            for _ in range(2 * extra):
                qc.append(ins)
    return qc


def energia_con_ruido(circ_fisico, H_fisico, sigma, modelo, semilla):
    opciones = {"noise_model": modelo, "method": "density_matrix"}
    return medir_energia(circ_fisico, H_fisico, sigma, semilla=semilla, opciones_backend=opciones)


def plegar_global(circ, factor):
    """Plegado global: U -> U (U^-1 U)^k, factor = 2k+1. Amplifica por igual el ruido de todas las compuertas."""
    base = circ.remove_final_measurements(inplace=False)
    inv = transpile(base.inverse(), basis_gates=BASE_COMPUERTAS, optimization_level=0)
    qc = base.copy()
    for _ in range((int(factor) - 1) // 2):
        qc.compose(inv, inplace=True); qc.compose(base, inplace=True)
    return qc


def zne(circ_fisico, H_fisico, sigma, modelo, factores=(1, 3, 5), semilla=0, plegado="global"):
    """Mide con cada factor de ruido y extrapola a ruido cero.
    Con ruido depolarizante la energía decae exponencialmente hacia la energía del estado
    totalmente mezclado (E_mezcla = término constante de H), así que ajustamos
    E(f) = E_mezcla + A·exp(-k f) y evaluamos en f = 0. Error por bootstrap."""
    from scipy.optimize import curve_fit
    plegar = (lambda c, x, i: plegar_global(c, x)) if plegado == "global" else (lambda c, x, i: plegar_cz(c, x, semilla + i))
    circs = [plegar(circ_fisico, f, i) for i, f in enumerate(factores)]
    medidas = [energia_con_ruido(c, H_fisico, sigma, modelo, semilla + 10 * i) for i, c in enumerate(circs)]
    E = np.array([m["energia"] for m in medidas]); S = np.array([m["sigma"] for m in medidas])
    f = np.array(factores, float)
    etiquetas = H_fisico.paulis.to_labels()
    E_mezcla = float(sum(H_fisico.coeffs[i].real for i, l in enumerate(etiquetas) if set(l) == {"I"}))
    modelo_exp = lambda x, A, k: E_mezcla + A * np.exp(-k * x)
    def extrapolar(e):
        p, _ = curve_fit(modelo_exp, f, e, p0=[e[0] - E_mezcla, 0.3], sigma=S, maxfev=20000)
        return modelo_exp(0.0, *p)
    rng = np.random.default_rng(semilla)
    boot = [extrapolar(rng.normal(E, S)) for _ in range(1000)]
    return {"factores": factores, "E": E, "S": S, "shots": sum(m["shots"] for m in medidas),
            "cz": [c.count_ops().get("cz", 0) for c in circs],
            "E_zne": float(extrapolar(E)), "S_zne": float(np.std(boot)),
            "E_lineal": float(np.polyval(np.polyfit(f, E, 1, w=1 / S), 0)), "E_mezcla": E_mezcla}


# ---------------------------------------------------------------- CDR: mitigación aprendida (ML)
def circuito_entrenamiento(circ, n_no_clifford, rng):
    """Copia del circuito donde casi todas las rotaciones rz se redondean al múltiplo de π/2 más cercano
    (circuito de Clifford, simulable en una computadora clásica aun para muchos qubits).
    Se dejan `n_no_clifford` rotaciones sin tocar, elegidas al azar, para que se parezca al original."""
    idx = [i for i, ins in enumerate(circ.data) if ins.operation.name == "rz"]
    dejar = set(rng.choice(idx, size=min(n_no_clifford, len(idx)), replace=False).tolist())
    qc = circ.copy_empty_like()
    for i, ins in enumerate(circ.data):
        if ins.operation.name == "rz" and i not in dejar:
            ang = float(ins.operation.params[0])
            qc.rz(np.pi / 2 * np.round(ang / (np.pi / 2)), ins.qubits[0])
        else:
            qc.append(ins)
    return qc


def cdr(circ_fisico, H_fisico, sigma, modelo, n_entrenamiento=8, n_no_clifford=20, sigma_entrenamiento=None, semilla=0):
    """Clifford Data Regression (Czarnik et al., Quantum 5, 592, 2021).
    1) arma circuitos de entrenamiento casi-Clifford parecidos al nuestro;
    2) para cada uno: energía ideal (simulación clásica) y energía con ruido (medida con shots);
    3) aprende la relación lineal E_ideal = a·E_ruido + b;
    4) mide nuestro circuito con ruido y le aplica el modelo aprendido."""
    rng = np.random.default_rng(semilla)
    sigma_entrenamiento = sigma_entrenamiento or sigma
    X, Y, SX = [], [], []
    shots = 0
    for k in range(n_entrenamiento):
        tc = circuito_entrenamiento(circ_fisico, n_no_clifford, rng)
        Y.append(float(Statevector(tc).expectation_value(H_fisico).real))   # ideal: cálculo clásico
        r = energia_con_ruido(tc, H_fisico, sigma_entrenamiento, modelo, semilla + 100 + k)
        X.append(r["energia"]); SX.append(r["sigma"]); shots += r["shots"]
    X, Y, SX = map(np.array, (X, Y, SX))
    a, b = np.polyfit(X, Y, 1)
    objetivo = energia_con_ruido(circ_fisico, H_fisico, sigma, modelo, semilla + 999)
    shots += objetivo["shots"]
    E_cdr = a * objetivo["energia"] + b
    # incertidumbre: bootstrap sobre los puntos de entrenamiento y el ruido de la medición objetivo
    boot = []
    for _ in range(2000):
        j = rng.integers(0, len(X), len(X))
        if len(set(j)) < 2:
            continue
        aa, bb = np.polyfit(rng.normal(X[j], SX[j]), Y[j], 1)
        boot.append(aa * rng.normal(objetivo["energia"], objetivo["sigma"]) + bb)
    return {"X": X, "Y": Y, "SX": SX, "a": a, "b": b, "E_ruido": objetivo["energia"],
            "S_ruido": objetivo["sigma"], "E_cdr": float(E_cdr), "S_cdr": float(np.std(boot)), "shots": shots}
