# Romper una molécula, un qubit a la vez: H₄ con ADAPT-VQE

🥈 **Segundo puesto en el [QuantumJam 2026](https://quantumjam.com.ar)** (ITBA Computer Society)

**Equipo Schrödinger's Cats**

- Valentina Pértile de la Vega
- Luana Suárez Pavicich
- Brenda Conti
- Macarena Romero Olmo

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/ValentinaPertile/quantumjam-h4-adapt-vqe/blob/main/QuantumJam2026_H4_ADAPT_VQE.ipynb)

<p align="center">
  <img src="figuras/h4_animacion.gif" alt="Curva de energía de H4 mientras se separan los átomos" width="560">
</p>

## Qué hicimos

Calculamos con VQE la curva de energía de **H₄ lineal** (8 qubits, STO-3G) mientras se rompe el enlace, la zona donde métodos clásicos como CCSD fallan.

- **ADAPT-VQE:** el circuito se arma solo, agregando de a una la excitación que más baja la energía.
- **Energías certificadas sin conocer la respuesta exacta:** ADAPT se detiene cuando la desviación de la energía baja de 1 mHa (cota de Weinstein).
- **Mediciones reales:** todas las energías salen de `SamplerV2` con shots, con reparto óptimo entre 46 grupos de medición.

## Resultados

- **Precisión química en los 6 puntos de la zona estirada** (d ≥ 1,8 Å), donde CCSD llega a 31 mHa de error.
- Rₑ = 0,897 ± 0,002 Å y Dₑ = 313,8 ± 0,9 mHa (FCI: 0,890 Å y 313,2 mHa).
- **Con el ruido de la consigna**, el error sube de 0,1 a 191 mHa. La mitigación con ZNE y con machine learning (CDR) recupera ~90 %, pero no llega a precisión química.

## Lo que aprendimos

- `EstimatorV2` de Aer no mide de verdad: calcula el valor exacto y le suma ruido. Por eso usamos `SamplerV2`.
- Una semilla compartida entre mediciones subestimaba la barra de error un 50 %. Lo detectamos repitiendo la medición 20 veces.
- Una energía mitigada también hay que chequearla: ZNE dio un valor por debajo de la energía exacta, algo imposible.
- El límite hoy no es el algoritmo sino el ruido: menos compuertas de dos qubits pesa más que menos qubits.

## Extensión posterior al QuantumJam: vnCDR

> Esto lo agregamos **después de la competencia**. No es parte de lo que presentamos.

En la Jam usamos CDR: un modelo aprende a corregir la energía con ruido a partir de circuitos casi-Clifford, cuya energía exacta se calcula en una computadora clásica. **vnCDR** ([Lowe et al., 2021](https://doi.org/10.1103/PhysRevResearch.3.033098)) combina esa idea con ZNE. Cada circuito de entrenamiento se mide a tres niveles de ruido (×1, ×3, ×5) y el modelo aprende E_exacta ≈ c₀ + c₁·E(×1) + c₃·E(×3) + c₅·E(×5).

Resultados a 3,0 Å, con 343 CZ y el ruido de la consigna (40 circuitos de entrenamiento y 10 mediciones independientes):

| Método | Error vs energía exacta |
|---|---|
| Sin mitigar | 186 ± 3 mHa |
| ZNE | −14 ± 6 mHa |
| CDR | 7 ± 4 mHa |
| **vnCDR** | **5 ± 5 mHa** |

vnCDR queda más cerca de la exacta que CDR. La diferencia es chica y entra dentro de las barras de error. En validación cruzada (predecir circuitos que el modelo no vio), vnCDR erra 5,8 mHa y CDR 6,3 mHa.

<p align="center">
  <img src="figuras/vncdr_h4.png" alt="Comparación de ZNE, CDR y vnCDR a 3,0 Å y según la distancia" width="900">
</p>

A 1,0 y 2,0 Å el circuito tiene más del doble de CZ (~760) y el error sin mitigar sube a 360–560 mHa. Ahí ningún método llega a precisión química:

- **vnCDR mejora a CDR a 2,0 Å** (53 contra 79 mHa), y a 1,0 Å empatan.
- **ZNE siempre se pasa por debajo de la energía exacta.** Ese resultado es físicamente imposible.
- **El modelo puede validar bien y aun así errarle al circuito real.** A 2,0 Å, CDR predice los circuitos de entrenamiento con 13 mHa de error, pero se equivoca por 79 mHa en el circuito real, porque los circuitos casi-Clifford no se parecen lo suficiente al circuito real. Es el problema clásico de machine learning cuando los datos de entrenamiento no representan el caso real.

A 1,0 y 2,0 Å usamos 24 circuitos de entrenamiento y 6 mediciones del objetivo para que cada distancia tarde ~15 minutos.

```bash
python extensiones/experimento_vncdr.py 3.0   # ~3 minutos
python extensiones/figura_vncdr.py
```

## Presentación

Las 12 diapositivas que presentamos en la final están en [`presentacion/Presentacion_QuantumJam2026_H4.pdf`](presentacion/Presentacion_QuantumJam2026_H4.pdf), con los valores finales del notebook.

## Cómo usarlo

El notebook ya está ejecutado. Para correrlo, abrilo en Colab con el botón de arriba (~30 min). El código también está como módulo de Python en `h4_adapt/`:

```bash
pip install -r requirements.txt
python ejemplo.py 2.5      # un punto de la curva en ~20 segundos
```

---

Gracias a ITBA Computer Society por la organización y el material de los [workshops](https://github.com/Computer-Society-ITBA/quantumjam-workshops).

## Referencias

- Grimsley et al., *An adaptive variational algorithm for exact molecular simulations on a quantum computer*, Nature Communications 10, 3007 (2019).
- Weinstein, *Modified Ritz method*, PNAS 20, 529 (1934).
- Temme, Bravyi, Gambetta, *Error mitigation for short-depth quantum circuits*, Physical Review Letters 119, 180509 (2017).
- Czarnik et al., *Error mitigation with Clifford quantum-circuit data*, Quantum 5, 592 (2021).
- Lowe et al., *Unified approach to data-driven quantum error mitigation*, Physical Review Research 3, 033098 (2021).
- Kandala et al., *Hardware-efficient variational quantum eigensolver for small molecules and quantum magnets*, Nature 549, 242 (2017).
