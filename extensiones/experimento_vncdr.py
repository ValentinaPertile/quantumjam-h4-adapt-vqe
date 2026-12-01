"""Compara sin mitigar, ZNE, CDR y vnCDR para H4 lineal (extensión posterior al QuantumJam 2026).

Uso:  python extensiones/experimento_vncdr.py 3.0
Guarda extensiones/resultados_vncdr_<d>.json y figuras/vncdr_h4_<d>.png
"""
import json, os, sys, time
from pathlib import Path

import numpy as np
from scipy.optimize import curve_fit

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import h4_adapt as h4
from h4_adapt.mitigacion import a_linea, modelo_ruido_consigna
from vncdr import datos_entrenamiento, energias_a_varios_ruidos, ajustar, predecir, validacion_cruzada

D = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
FACTORES = (1, 3, 5)
SIGMA = 3e-3            # error de shots por energía medida
N_ENTRENAMIENTO = int(os.environ.get("N_ENTRENAMIENTO", 40))  # circuitos casi-Clifford
N_NO_CLIFFORD = 235     # rotaciones rz que se mantienen (de 265), igual que el CDR de la competencia
REPETICIONES = int(os.environ.get("REPETICIONES", 10))  # mediciones independientes del objetivo
N_BOOT = 2000

raiz = Path(__file__).resolve().parents[1]
t0 = time.time()
mol = h4.molecula(h4.cadena_h4(D)); H = h4.hamiltoniano_qubits(mol)
ops, theta, _ = h4.adapt_vqe(H)
circ = a_linea(h4.circuito_ansatz(ops, theta)); Hf = H.apply_layout(circ.layout)
modelo = modelo_ruido_consigna()
fci = mol["e_fci"]
etiq = Hf.paulis.to_labels()
E_mezcla = float(sum(Hf.coeffs[i].real for i, l in enumerate(etiq) if set(l) == {"I"}))
print(f"d = {D} Å · {len(ops)} piezas · {circ.count_ops().get('cz', 0)} CZ en línea")

# 1) Datos de entrenamiento: energía ideal (clásica) y energías con ruido a factores 1, 3, 5
y, X, SX = datos_entrenamiento(circ, Hf, modelo, N_ENTRENAMIENTO, N_NO_CLIFFORD, FACTORES, SIGMA, semilla=11)
print(f"entrenamiento listo ({time.time() - t0:.0f} s)")

# 2) Circuito objetivo medido varias veces, cada una con semillas nuevas
objetivo = np.array([[e for e, _, _ in energias_a_varios_ruidos(circ, Hf, modelo, FACTORES, SIGMA, semilla=5000 + 100 * r)]
                     for r in range(REPETICIONES)])

f = np.array(FACTORES, float)
def zne(e):
    m = lambda x, A, k: E_mezcla + A * np.exp(-k * x)
    p, _ = curve_fit(m, f, e, p0=[e[0] - E_mezcla, 0.3], maxfev=20000)
    return m(0.0, *p)

coef_cdr = ajustar(X[:, :1], y)
coef_vn = ajustar(X, y)
est = {
    "Sin mitigar": objetivo[:, 0],
    "ZNE": np.array([zne(e) for e in objetivo]),
    "CDR": predecir(coef_cdr, objetivo[:, :1]),
    "vnCDR": predecir(coef_vn, objetivo),
}

# Barra de error: bootstrap sobre los circuitos de entrenamiento y sobre las repeticiones del objetivo
rng = np.random.default_rng(0)
boot = {k: [] for k in est}
for _ in range(N_BOOT):
    i = rng.integers(0, len(y), len(y)); r = rng.integers(0, REPETICIONES)
    o = objetivo[r]
    boot["Sin mitigar"].append(o[0])
    boot["ZNE"].append(est["ZNE"][r])
    boot["CDR"].append(predecir(ajustar(X[i, :1], y[i]), o[:1])[0])
    boot["vnCDR"].append(predecir(ajustar(X[i], y[i]), o)[0])

# Validación cruzada dejando uno afuera (qué tan bien predice cada modelo un circuito que no vio)
loo = {"CDR": validacion_cruzada(X[:, :1], y), "vnCDR": validacion_cruzada(X, y)}

res = {"d": D, "fci": fci, "cz": int(circ.count_ops().get("cz", 0)), "piezas": len(ops),
       "metodos": {k: {"error_mHa": 1000 * (float(np.mean(v)) - fci),
                       "barra_mHa": 1000 * float(np.std(boot[k]))} for k, v in est.items()},
       "loo_rmse_mHa": {k: 1000 * float(np.sqrt(np.mean(v ** 2))) for k, v in loo.items()},
       "coef_vncdr": coef_vn.tolist(), "coef_cdr": coef_cdr.tolist(),
       "entrenamiento": {"y": y.tolist(), "X": X.tolist()},
       "loo": {k: v.tolist() for k, v in loo.items()},
       "config": {"factores": FACTORES, "sigma": SIGMA, "n_entrenamiento": N_ENTRENAMIENTO,
                  "n_no_clifford": N_NO_CLIFFORD, "repeticiones": REPETICIONES},
       "segundos": round(time.time() - t0)}
(Path(__file__).parent / f"resultados_vncdr_{D}.json").write_text(json.dumps(res, indent=1, ensure_ascii=False))
for k, v in res["metodos"].items():
    print(f"{k:12s} {v['error_mHa']:8.1f} ± {v['barra_mHa']:.1f} mHa")
print("LOO RMSE:", {k: round(v, 1) for k, v in res["loo_rmse_mHa"].items()}, f"· {res['segundos']} s")
