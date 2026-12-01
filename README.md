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
- Kandala et al., *Hardware-efficient variational quantum eigensolver for small molecules and quantum magnets*, Nature 549, 242 (2017).
