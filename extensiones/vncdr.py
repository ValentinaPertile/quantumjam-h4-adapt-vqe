"""Extensión posterior al QuantumJam 2026: vnCDR (variable-noise Clifford Data Regression).

CDR (lo que usamos en la competencia) aprende una recta E_ideal = a·E_ruido + b con circuitos de entrenamiento
medidos a un solo nivel de ruido. vnCDR (Lowe et al., Phys. Rev. Research 3, 033098, 2021) combina esa idea con ZNE:
cada circuito de entrenamiento se mide a varios niveles de ruido (factores 1, 3 y 5, con plegado global) y el modelo
aprende E_ideal = c0 + c1·E(1) + c3·E(3) + c5·E(5).

Para que corra en minutos, la simulación con ruido calcula la matriz densidad una sola vez por circuito y después
muestrea los shots de cada grupo de medición a partir de ella. Estadísticamente es lo mismo que SamplerV2 (shots
reales, con su barra de error); la diferencia es que los giros de base del final no llevan ruido (0,005 % por
compuerta, despreciable frente a las ~340 CZ).
"""
import numpy as np
from qiskit import transpile
from qiskit.quantum_info import DensityMatrix, Statevector
from qiskit_aer import AerSimulator

from h4_adapt.constantes import BASE_COMPUERTAS
from h4_adapt.medicion import preparar_grupos, estadistica_grupo
from h4_adapt.mitigacion import plegar_global, circuito_entrenamiento


def matriz_densidad_con_ruido(circ, modelo):
    """Estado final del circuito con ruido (una sola simulación)."""
    qc = circ.remove_final_measurements(inplace=False)
    qc.save_density_matrix()
    sim = AerSimulator(method="density_matrix", noise_model=modelo)
    res = sim.run(transpile(qc, sim, optimization_level=0)).result()
    return DensityMatrix(res.data()["density_matrix"])


def _rotacion(base):
    from qiskit import QuantumCircuit
    qc = QuantumCircuit(len(base))
    for q, b in enumerate(base):
        if b == "X":
            qc.h(q)
        elif b == "Y":
            qc.sdg(q); qc.h(q)
    return qc


def medir_desde_estado(rho, H, sigma_objetivo, shots_piloto=2000, semilla=0):
    """Misma receta que h4_adapt.medir_energia (piloto + reparto óptimo + medición final independiente),
    pero muestreando los shots de cada grupo de la distribución del estado con ruido."""
    rng = np.random.default_rng(semilla)
    constante, grupos = preparar_grupos(H)
    n = H.num_qubits
    probs = []
    for g in grupos:
        p = np.clip(rho.evolve(_rotacion(g["base"])).probabilities(), 0, None)
        probs.append(p / p.sum())

    def muestrear(p, shots):
        cuentas = rng.multinomial(int(shots), p)
        return {format(i, f"0{n}b"): int(c) for i, c in enumerate(cuentas) if c}

    sd = np.array([np.sqrt(estadistica_grupo(muestrear(p, shots_piloto), g)[1]) for p, g in zip(probs, grupos)])
    sd = np.maximum(sd, 1e-4)
    total = (sd.sum() / sigma_objetivo) ** 2
    shots = np.maximum(np.ceil(total * sd / sd.sum()).astype(int), 100)
    energia, var = constante, 0.0
    for p, g, N in zip(probs, grupos, shots):
        media, v = estadistica_grupo(muestrear(p, N), g)
        energia += media; var += v / N
    return energia, float(np.sqrt(var)), int(shots.sum() + shots_piloto * len(grupos))


def energias_a_varios_ruidos(circ, H, modelo, factores, sigma, semilla):
    out = []
    for i, f in enumerate(factores):
        rho = matriz_densidad_con_ruido(plegar_global(circ, f), modelo)
        out.append(medir_desde_estado(rho, H, sigma, semilla=semilla + i))
    return out


def datos_entrenamiento(circ, H, modelo, n_circuitos, n_no_clifford, factores, sigma, semilla=0):
    """Circuitos casi-Clifford: energía ideal (cálculo clásico) y energías con ruido a cada factor."""
    rng = np.random.default_rng(semilla)
    ideal, ruido, err = [], [], []
    for k in range(n_circuitos):
        tc = circuito_entrenamiento(circ, n_no_clifford, rng)
        ideal.append(float(Statevector(tc).expectation_value(H).real))
        med = energias_a_varios_ruidos(tc, H, modelo, factores, sigma, semilla=1000 + 10 * k)
        ruido.append([m[0] for m in med]); err.append([m[1] for m in med])
    return np.array(ideal), np.array(ruido), np.array(err)


def ajustar(X, y):
    """Regresión lineal por mínimos cuadrados con término independiente."""
    A = np.column_stack([np.ones(len(X)), X])
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    return coef


def predecir(coef, X):
    return coef[0] + np.atleast_2d(X) @ coef[1:]


def validacion_cruzada(X, y):
    """Error de predicción dejando afuera un circuito de entrenamiento por vez (leave-one-out)."""
    errores = []
    for i in range(len(y)):
        m = np.ones(len(y), bool); m[i] = False
        errores.append(predecir(ajustar(X[m], y[m]), X[i])[0] - y[i])
    return np.array(errores)
